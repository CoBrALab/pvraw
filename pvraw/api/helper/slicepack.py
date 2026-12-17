from __future__ import annotations

import contextlib
from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib.utils import get_value

from .base import BaseHelper, _positive_int

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


def _parse_order_list(raw) -> list[int] | None:
    """Convert ``PVM_ObjOrderList`` into a 1-D list of ints, or None."""
    if raw is None:
        return None
    try:
        arr = np.atleast_1d(np.asarray(raw, dtype=int)).reshape(-1)
    except (TypeError, ValueError):
        return None
    return [int(x) for x in arr] if arr.size else None


def _pack_reverse_flags(dataset, visu_pars, pack_ranges: list[tuple[int, int]]) -> list[bool]:
    """Resolve per-package ``disk_reverse_slice_order`` flags."""
    n_packs = len(pack_ranges)
    if dataset is not None and hasattr(dataset, '_disk_reverse_flags_for_packages'):
        with contextlib.suppress(Exception):
            flags = dataset._disk_reverse_flags_for_packages(pack_ranges)
            if len(flags) == n_packs:
                return [bool(f) for f in flags]

    raw = get_value(visu_pars, "VisuCoreDiskSliceOrder")
    if raw is None:
        return [False] * n_packs
    values = [str(v).strip().lower() for v in np.atleast_1d(raw).reshape(-1)]
    flags = ['reverse' in v for v in values]
    if not flags or not any(flags):
        return [False] * n_packs
    if len(flags) == 1 or all(flags):
        return [True] * n_packs
    if len(flags) == n_packs:
        return flags
    total_slices = sum(count for _, count in pack_ranges)
    if len(flags) == total_slices:
        return [bool(flags[first]) if 0 <= first < len(flags) else False for first, _ in pack_ranges]
    return [bool(flags[min(i, len(flags) - 1)]) for i in range(n_packs)]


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
            int(count) if count is not None else (
                _positive_int(get_value(visu_pars, "VisuCoreFrameCount"))
                or _positive_int(get_value(acqp, 'NSLICES'))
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
        self.slice_order_list = (_parse_order_list(get_value(method, "PVM_ObjOrderList"))
                                 if method else None)
        pack_ranges: list[tuple[int, int]] = []
        offset = 0
        for (start, _), count in zip(packages, self.num_slices_each_pack):
            pack_ranges.append((int(start) if start is not None else offset, int(count)))
            offset += int(count)
        self.reverse_slice_order_each_pack = _pack_reverse_flags(
            analobj.dataset, visu_pars, pack_ranges
        )
        self.is_reverse = any(self.reverse_slice_order_each_pack)

    @staticmethod
    def _legacy_packages_and_distances(dataset, *, acqp=None, reco=None, imnd=None, d3proc=None):
        """Derive ``(packages, distances)`` for legacy PV2/3 without ``visu_pars``."""
        from pvraw.api.analyzer.affine import _legacy_2dseq_geometry

        try:
            packages, affines = _legacy_2dseq_geometry(dataset)
            distances = [float(np.linalg.norm(aff[:3, 2])) for aff in affines]
            return packages, distances
        except Exception:
            nslices = (
                _positive_int(get_value(acqp, 'NSLICES'))
                or _positive_int(get_value(imnd, 'IMND_n_slices'))
                or _positive_int(get_value(d3proc, 'IM_SIZ'))
                or 1
            )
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
            dim = (
                _positive_int(get_value(acqp, 'ACQ_dim'))
                or _positive_int(get_value(imnd, 'IMND_dim'))
                or len(shape_block)
                or 2
            )
            if dim == 3:
                fov_cm = get_value(reco, 'RECO_fov')
                if fov_cm is None:
                    fov_cm = get_value(imnd, 'IMND_fov')
                if fov_cm is None:
                    fov_cm = get_value(acqp, 'ACQ_fov')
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
                distance = get_value(acqp, 'ACQ_slice_thick')
            if distance is None:
                distance = get_value(imnd, 'IMND_slice_thick')
        distance = distance[0] if hasattr(distance, '__len__') and len(distance) else distance
        return [float(distance) if distance is not None else None] * self.num_slice_packs

    def get_info(self):
        return {
            'num_slice_packs': self.num_slice_packs,
            'num_slices_each_pack': self.num_slices_each_pack,
            'slice_distances_each_pack': self.slice_distances_each_pack,
            'slice_distance_unit': 'mm',
            'slice_order_scheme': self.slice_order_scheme,
            'slice_order_list': self.slice_order_list,
            'reverse_slice_order': self.is_reverse,
            'reverse_slice_order_each_pack': self.reverse_slice_order_each_pack,
            'warns': self.warns
        }
