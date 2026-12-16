from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib.utils import get_value

from .base import BaseHelper

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


class SlicePack(BaseHelper):
    """How a reconstruction's slices are grouped, and how far apart they are.

    Slice packages are geometry: more than one means the reconstruction holds
    several distinct orientations and cannot be a single NIfTI, and each pack's
    slice count and distance set the third column of its affine.

    Dependencies:
        dataset
        method
        visu_pars
    """
    def __init__(self, analobj: ScanInfoAnalyzer):
        super().__init__()
        method = analobj.method
        visu_pars = analobj.visu_pars
        acqp = getattr(analobj, 'acqp', None)
        reco = getattr(analobj, 'reco', None)
        imnd = getattr(analobj, 'imnd', None)
        d3proc = getattr(analobj, 'd3proc', None)

        # How the frames divide into packages and their centre-to-centre step
        # are `brukerapi`'s to say (ADR 0002, amended). When `dataset.slice_distance`
        # succeeds (modern Visu or future `brukerapi` with legacy geometry), take
        # both package indices and distances directly from `brukerapi`. On legacy
        # PV2/3 datasets without `visu_pars` in `brukerapi` 0.5.0, derive both
        # from the shared legacy acquisition geometry so multi-pack counts and 3D
        # partition steps match the affine instead of slab ACQ_slice_thick.
        distances = None
        try:
            distances = [float(distance) for distance in analobj.dataset.slice_distance]
            packages = analobj.dataset.slice_packages_index() or [(0, None)]
        except Exception:
            if visu_pars is None:
                packages, distances = self._legacy_packages_and_distances(
                    analobj.dataset, acqp=acqp, reco=reco, imnd=imnd, d3proc=d3proc)
            else:
                try:
                    packages = analobj.dataset.slice_packages_index() or [(0, None)]
                except Exception:
                    packages = [(0, None)]

        self.num_slice_packs = len(packages)
        self.num_slices_each_pack = [
            count if count is not None else (
                get_value(visu_pars, "VisuCoreFrameCount")
                or get_value(acqp, 'NSLICES')
                or 1
            )
            for _, count in packages
        ]

        self.slice_distances_each_pack = (
            distances if distances is not None
            else self._fallback_pack_distances(
                visu_pars, acqp=acqp, reco=reco, imnd=imnd, d3proc=d3proc,
                dataset=analobj.dataset)
        )

        self.slice_order_scheme = (get_value(method, "PVM_ObjOrderScheme") if method else None)
        disk_slice_order = get_value(visu_pars, "VisuCoreDiskSliceOrder")
        if disk_slice_order is None:
            disk_slice_order = 'normal'
        self.is_reverse = 'reverse' in str(disk_slice_order).lower()

    @staticmethod
    def _legacy_packages_and_distances(dataset, *, acqp=None, reco=None, imnd=None, d3proc=None):
        """Derive ``(packages, distances)`` for legacy PV2/3 without ``visu_pars``."""
        from pvraw.api.analyzer.affine import _legacy_2dseq_geometry

        try:
            packages, affines = _legacy_2dseq_geometry(dataset)
            distances = [float(np.linalg.norm(aff[:3, 2])) for aff in affines]
            return packages, distances
        except Exception:
            nslices = (get_value(acqp, 'NSLICES')
                       or get_value(imnd, 'IMND_n_slices')
                       or get_value(d3proc, 'IM_SIZ')
                       or 1)
            return [(0, int(nslices))], None

    def _fallback_pack_distances(self, visu_pars, *, acqp=None, reco=None,
                                 imnd=None, d3proc=None, dataset=None):
        """Centre-to-centre slice step of each pack, in mm, when affine is absent.

        A reconstruction whose frames are not spatial has no affine, and
        ``slice_distance`` says so rather than inventing one. There the
        parameters are all there is -- collapsing any per-frame
        VisuCoreFrameThickness (an ISA parametric map such as an MGE T2* map
        stores one per frame) to a scalar so the resolution is not ragged.
        """
        distance = get_value(visu_pars, "VisuCoreSlicePacksSliceDist")
        if distance is None:
            distance = get_value(visu_pars, "VisuCoreFrameThickness")
        if distance is None:
            shape_block = tuple(getattr(dataset, 'shape_block', ()) or ())
            dim = int(get_value(acqp, 'ACQ_dim') or get_value(imnd, 'IMND_dim') or len(shape_block) or 2)
            if dim == 3:
                fov_cm = (get_value(reco, 'RECO_fov')
                          or get_value(imnd, 'IMND_fov')
                          or get_value(acqp, 'ACQ_fov'))
                if fov_cm is None and d3proc is not None:
                    pr_sta = get_value(d3proc, 'PR_STA')
                    if pr_sta is not None and len(np.atleast_1d(pr_sta)) >= 3:
                        fov_cm = np.atleast_1d(pr_sta)[:3]
                size = get_value(reco, 'RECO_size')
                if size is None or len(np.atleast_1d(size)) < 3:
                    size = shape_block
                if fov_cm is not None and len(np.atleast_1d(fov_cm)) >= 3 and len(np.atleast_1d(size)) >= 3:
                    fov_arr = np.atleast_1d(np.asarray(fov_cm, dtype=float))
                    size_arr = np.atleast_1d(np.asarray(size, dtype=float))
                    if fov_arr[2] > 0 and size_arr[2] > 0:
                        distance = float(fov_arr[2] * 10.0 / size_arr[2])
        if distance is None:
            ns = self.num_slices_each_pack[0] if self.num_slices_each_pack else 1
            if ns and ns > 1:
                distance = get_value(acqp, 'ACQ_slice_sepn')
                if distance is not None:
                    val = distance[0] if hasattr(distance, '__len__') and len(distance) else distance
                    if not val:
                        distance = None
            if distance is None:
                distance = get_value(acqp, 'ACQ_slice_thick') or get_value(imnd, 'IMND_slice_thick')
        distance = distance[0] if hasattr(distance, '__len__') and len(distance) else distance
        return [float(distance) if distance is not None else None] * self.num_slice_packs

    def get_info(self):
        return {
            'num_slice_packs': self.num_slice_packs,
            'num_slices_each_pack': self.num_slices_each_pack,
            'slice_distances_each_pack': self.slice_distances_each_pack,
            'slice_distance_unit': 'mm',
            'slice_order_scheme': self.slice_order_scheme,
            'reverse_slice_order': self.is_reverse,
            'warns': self.warns
        }
