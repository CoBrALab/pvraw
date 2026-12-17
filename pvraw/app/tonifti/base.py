from __future__ import annotations

import warnings
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
from nibabel.nifti1 import Nifti1Image

from pvraw.api.data import Scan
from pvraw.api.helper import axis_labels
from pvraw.api.helper.base import (
    _expanded_shape,
    collapse_scale,
    dataset_scale,
    legacy_frame_layout,
    normalized_axes,
)
from pvraw.lib.errors import UnexpectedError
from pvraw.lib.subject_orient import ASSUMED_POSITION
from pvraw.lib.utils import get_value

from .header import Header

if TYPE_CHECKING:
    from typing import Literal

    from numpy.typing import NDArray


class NiftiImageItem(NamedTuple):
    """One assembled NIfTI image paired with its 0-based split indices.

    ``echo_index`` and ``pack_index`` are 0-based integers when that axis was
    split across output images, or ``None`` when unsplit.
    """
    image: Nifti1Image
    echo_index: int | None
    pack_index: int | None


class BaseMethods:
    def set_scale_mode(self, 
                       scale_mode: Literal['header', 'apply', 'none'] | None = None):
        self.scale_mode = scale_mode or 'header'
    
    @staticmethod
    def get_dataobj(scanobj:Scan,
                    reco_id:int | None = None,
                    scale_correction:bool = False):
        return BaseMethods.get_data_dict(
            scanobj, reco_id, scale_correction=scale_correction
        )['data_array']

    @staticmethod
    def _apply_scale(dataobj: NDArray, slope, offset):
        """Bake intensity slope/offset into the data array.

        Scalar factors broadcast trivially. Per-frame factors (one value per
        frame, which the scalar NIfTI scl_slope/scl_inter cannot represent) are
        reshaped onto the trailing frame axes in Fortran order -- the order
        get_dataarray reads the 2dseq buffer in -- matching the BrukerLoader
        scaling. Falls back to leaving the data unscaled (with a warning) if the
        factors do not map onto the frame axes.
        """
        def broadcast(v):
            v = np.asarray(v)
            if v.ndim == 0:
                return v
            # frames occupy the trailing axes whose product equals v.size
            k = dataobj.ndim
            prod = 1
            while k > 0 and prod < v.size:
                k -= 1
                prod *= dataobj.shape[k]
            frame_shape = dataobj.shape[k:]
            if int(np.prod(frame_shape)) != v.size:
                raise ValueError('scale factor size does not map to frame axes')
            return v.reshape(frame_shape, order='F').reshape((1,) * k + tuple(frame_shape))
        try:
            return dataobj * broadcast(slope) + broadcast(offset)
        except ValueError:
            warnings.warn(
                "Scale correction not applied. The 'slope' and 'offset' provided are not in a tested condition. "
                "For further assistance, contact the developer via issue at: https://github.com/CoBrALab/pvraw.git",
                UserWarning)
            return dataobj
    
    @staticmethod
    def get_affine(scanobj:Scan, reco_id: int | None = None, 
                   subj_type: str | None=None, 
                   subj_position: str | None=None):
        return BaseMethods.get_affine_dict(scanobj, reco_id, 
                                           subj_type, subj_position)['affine']
    
    @staticmethod
    def _ensure_image_data(scanobj: Scan, reco_id: int | None = None):
        """Reject non-image (spectroscopic/temporal) scans before the image pipeline.

        A frame is a conventional image only when every VisuCoreDimDesc entry is
        'spatial'. On legacy PV2.x-3.x datasets without ``visu_pars``, fall back
        to ``ACQ_dim_desc`` / ``dataset.dim_type``. Spectroscopy and temporal data
        cannot become a spatial NIfTI and are rejected with a clear error.
        """
        visu_pars = scanobj.get_visu_pars(reco_id)
        if visu_pars is not None:
            dim_desc = get_value(visu_pars, 'VisuCoreDimDesc')
            non_spatial = [str(d) for d in np.atleast_1d(dim_desc) if str(d) != 'spatial']
        else:
            dataset = scanobj.get_dataset(reco_id)
            acqp = dataset.parameters.get('acqp')
            acq_desc = get_value(acqp, 'ACQ_dim_desc')
            if acq_desc is not None:
                non_spatial = [str(d).lower() for d in np.atleast_1d(acq_desc)
                               if str(d).lower() != 'spatial']
            else:
                non_spatial = [str(d).lower() for d in dataset.dim_type
                               if str(d).lower() not in ('spatial', 'frame')
                               and not str(d).upper().startswith('FG_')]
        if non_spatial:
            raise UnexpectedError(
                'non-image data (contains {}); skipped for NIfTI conversion'
                ''.format(', '.join(sorted(set(non_spatial)))))

    @staticmethod
    def get_data_dict(scanobj: Scan,
                      reco_id: int | None = None,
                      scale_correction: bool = False):
        """The image array of one reconstruction, with one named axis per Frame Group.

        `brukerapi` returns the array already assembled -- frames folded into
        their Frame Groups, in the word type the scanner wrote (or scaled when
        ``scale_correction=True``, before Frame Group reshape and
        ``disk_reverse_slice_order`` flip), in the order its affine describes --
        and names every axis (ADR 0002). All that is left is to factor any
        collapsed legacy PV2/3 frame axis and put the slice axis where the
        affine expects it.
        """
        BaseMethods._ensure_image_data(scanobj, reco_id)
        dataset = scanobj.get_dataset(reco_id, with_data=True, scale=scale_correction)
        labels = axis_labels(dataset)
        dataarray = dataset.data
        legacy_axes = legacy_frame_layout(dataset)
        if legacy_axes is not None:
            raw_len = len(dataset.dim_type)
            fg_sizes = tuple(size for _, size in legacy_axes)
            if dataarray.ndim == raw_len and int(np.prod(fg_sizes)) == dataarray.shape[-1]:
                dataarray = dataarray.reshape(dataarray.shape[:-1] + fg_sizes, order='F')
        if dataarray.ndim > len(labels) and all(s == 1 for s in dataarray.shape[len(labels):]):
            # the trailing size-1 placeholder axis of a frame-group-less reco
            dataarray = dataarray.reshape(dataarray.shape[:len(labels)])
        dataarray = BaseMethods._normalize_slice_axis(dataarray, labels)
        slope, offset = dataset_scale(dataset)
        return {
            'data_array': dataarray,
            'data_slope': collapse_scale(slope),
            'data_offset': collapse_scale(offset),
            'axis_labels': labels
        }

    @staticmethod
    def _normalize_slice_axis(dataarray: NDArray, axis_labels: list):
        """Move the array onto the axis order ``normalized_axes`` describes:
        the slice axis at position k (2), inserted when the acquisition stores
        none. Mutates ``axis_labels`` in place and returns the array."""
        normalized, _ = normalized_axes(axis_labels, dataarray.shape)
        if len(normalized) > len(axis_labels):
            dataarray = np.expand_dims(dataarray, 2)
        elif normalized != axis_labels:
            dataarray = np.swapaxes(dataarray, axis_labels.index('slice'), 2)
        axis_labels[:] = normalized
        return dataarray

    @staticmethod
    def get_affine_dict(scanobj: Scan, reco_id: int | None = None,
                        subj_type: str | None = None, 
                        subj_position: str | None = None):
        # Geometry is only meaningful for image data; rejecting here (rather
        # than when the scan is first addressed) keeps parameter reads working
        # for a spectroscopic scan, which a study listing still has to describe.
        BaseMethods._ensure_image_data(scanobj, reco_id)
        affine_analyzer = scanobj.get_affine_analyzer(reco_id)
        subj_type = subj_type or affine_analyzer.subj_type
        # subj_position is the position the animal was actually in (--position);
        # the analyzer reads the declared VisuSubjectPosition itself and rotates
        # from that to this (ADR 0001, as amended 2026-08-21).
        affine = affine_analyzer.get_affine(subj_type, subj_position)
        return {
            "num_slicepacks": len(affine) if isinstance(affine, list) else 1,
            "affine": affine,
            "subj_type": subj_type,
            "subj_position": subj_position or ASSUMED_POSITION
        }
        
    @staticmethod
    def update_nifti1header(scanobj: Scan, 
                            nifti1image: Nifti1Image, 
                            reco_id: int | None = None, 
                            scale_mode: Literal['header', 'apply', 'none'] | None = None,
                            pack_index: int = 0):
        scaninfo = scanobj.get_scaninfo(reco_id) if reco_id is not None else scanobj.info
        scale_mode = scale_mode or 'header'
        return Header(
            scaninfo=scaninfo,
            nifti1image=nifti1image,
            scale_mode=scale_mode,
            pack_index=pack_index,
        ).get()

    @staticmethod
    def get_split_indices(scanobj: Scan,
                          reco_id: int | None = None) -> list[tuple[int | None, int | None]]:
        """Return ``(echo_index, pack_index)`` pairs matching ``get_nifti1image`` order.

        Each index is 0-based when that axis is split across output images, or
        ``None`` when unsplit (single echo or single slice package). Uses cached
        dataset properties only, without reading ``2dseq``.
        """
        dataset = scanobj.get_dataset(reco_id, with_data=False)
        labels = axis_labels(dataset)
        shape = _expanded_shape(dataset, labels)
        echo_axis = labels.index('echo') if 'echo' in labels else None
        n_echoes = (int(shape[echo_axis])
                    if (echo_axis is not None and echo_axis < len(shape) and shape[echo_axis] > 1)
                    else 0)
        scaninfo = scanobj.get_scaninfo(reco_id) if reco_id is not None else scanobj.info
        n_packs = int(scaninfo.slicepack.get('num_slice_packs') or 1)
        if n_echoes > 1 and n_packs > 1:
            return [(e, p) for e in range(n_echoes) for p in range(n_packs)]
        if n_echoes > 1:
            return [(e, None) for e in range(n_echoes)]
        if n_packs > 1:
            return [(None, p) for p in range(n_packs)]
        return [(None, None)]

    @staticmethod
    def get_nifti1image(scanobj: Scan, 
                        reco_id: int | None = None, 
                        scale_mode: Literal['header', 'apply', 'none'] | None = None,
                        subj_type: str | None = None, 
                        subj_position: str | None = None,
                        return_indices: bool = False) -> Nifti1Image | list[Nifti1Image] | list[NiftiImageItem] | None:
        scale_mode = scale_mode or 'header'
        BaseMethods._ensure_image_data(scanobj, reco_id)
        # Inspect cached properties first to decide whether scaling must be
        # baked into pixel data so 2dseq is only read once and `brukerapi`
        # scales frames before Frame Group reshape, disk_reverse_slice_order
        # flip, and slice-axis swap (ADR 0002). Scalar 'header' scaling stays
        # in scl_slope/scl_inter; 'none' leaves stored values unscaled.
        props = scanobj.get_dataset(reco_id, with_data=False)
        raw_slope, raw_offset = dataset_scale(props)
        slope = collapse_scale(raw_slope)
        offset = collapse_scale(raw_offset)
        bake_scale = (scale_mode != 'none'
                      and (scale_mode == 'apply'
                           or bool(np.ndim(slope))
                           or bool(np.ndim(offset))))
        data_dict = BaseMethods.get_data_dict(scanobj, reco_id, scale_correction=bake_scale)
        dataobj = data_dict['data_array']
        header_scale_mode = 'apply' if bake_scale else scale_mode
        affine = BaseMethods.get_affine(scanobj=scanobj,
                                        reco_id=reco_id,
                                        subj_type=subj_type,
                                        subj_position=subj_position)
        return BaseMethods._assemble_nifti1image(scanobj, dataobj, affine, header_scale_mode,
                                                 axis_labels=data_dict['axis_labels'],
                                                 reco_id=reco_id,
                                                 return_indices=return_indices)
        
    @staticmethod
    def _warn_if_complex(axis_labels):
        """Warn that COMPLEX_IMAGE data is not split into BIDS part- entities.

        A COMPLEX_IMAGE reconstruction stores all real frames then all imaginary
        frames in one 2dseq (FILE_FORMAT.md 3.4), which becomes a single
        multi-volume NIfTI here. Auto-splitting into part-real/part-imag is not
        done -- the real/imag volume order cannot be validated against the
        available sample data, and a wrong split is worse than the (non
        data-losing) stacked volume. The BIDS-correct route is separate
        real/imaginary/phase/magnitude reconstructions with the 'part' datasheet
        column.
        """
        if axis_labels and 'complex' in axis_labels:
            warnings.warn(
                "Complex (real+imaginary) reconstruction written as one "
                "multi-volume image (real volume(s) first, then imaginary). BIDS "
                "'part-real'/'part-imag' splitting is not automated; use separate "
                "real/imaginary/phase/magnitude reconstructions and set the 'part' "
                "column in the datasheet for part-labelled outputs.", UserWarning)

    @staticmethod
    def _assemble_nifti1image(scanobj: Scan,
                              dataobj: NDArray,
                              affine: NDArray,
                              scale_mode: Literal['header', 'apply', 'none'] | None = None,
                              axis_labels: list | None = None,
                              reco_id: int | None = None,
                              return_indices: bool = False):
        BaseMethods._warn_if_complex(axis_labels)
        echo_axis = axis_labels.index('echo') if (axis_labels and 'echo' in axis_labels) else None
        remaining_labels = axis_labels
        if not isinstance(dataobj, list) and echo_axis is not None and dataobj.shape[echo_axis] > 1:
            # BIDS emits one file per echo, so split the echo axis into separate
            # images. A single-echo FG_ECHO group is not multi-echo data and is
            # left as one volume. Other non-spatial axes (diffusion directions,
            # fMRI cycles, movie/IR frames) collapse into a single 4D image below.
            dataobj = [np.take(dataobj, e, axis=echo_axis)
                       for e in range(dataobj.shape[echo_axis])]
            remaining_labels = [lbl for i, lbl in enumerate(axis_labels) if i != echo_axis]
        if isinstance(dataobj, list):
            items: list[NiftiImageItem] = []
            if isinstance(affine, list) and len(affine) > 1:
                # Both multi-echo and multi-slice-package: split each echo
                # volume across slice packages instead of pairing package
                # affines directly with echoes.
                scaninfo = scanobj.get_scaninfo(reco_id) if reco_id is not None else scanobj.info
                counts = scaninfo.slicepack['num_slices_each_pack']
                pack_axis = (remaining_labels.index('slice')
                             if (remaining_labels and 'slice' in remaining_labels) else 2)
                for echo_idx, echo_arr in enumerate(dataobj):
                    pack_niis = BaseMethods._assemble_ms(echo_arr, affine, counts, pack_axis=pack_axis)
                    for pack_idx, nii in enumerate(pack_niis):
                        updated = BaseMethods.update_nifti1header(
                            nifti1image=nii,
                            scanobj=scanobj,
                            reco_id=reco_id,
                            scale_mode=scale_mode,
                            pack_index=pack_idx,
                        )
                        items.append(NiftiImageItem(updated, echo_idx, pack_idx))
            else:
                # one image per echo; collapse any remaining frame axes to 4D
                dataobj = [BaseMethods._flatten_frames(d) for d in dataobj]
                niis = BaseMethods._assemble_msme(dataobj, affine)
                for echo_idx, nii in enumerate(niis):
                    updated = BaseMethods.update_nifti1header(
                        nifti1image=nii,
                        scanobj=scanobj,
                        reco_id=reco_id,
                        scale_mode=scale_mode,
                        pack_index=0,
                    )
                    items.append(NiftiImageItem(updated, echo_idx, None))
            return items if return_indices else [item.image for item in items]
        if isinstance(affine, list):
            # multi-slicepacks: one image per package, using the target reco's
            # own ScanInfo so a secondary reco never inherits reco 1's slice counts.
            scaninfo = scanobj.get_scaninfo(reco_id) if reco_id is not None else scanobj.info
            counts = scaninfo.slicepack['num_slices_each_pack']
            pack_axis = (axis_labels.index('slice')
                         if (axis_labels and 'slice' in axis_labels) else 2)
            niis = BaseMethods._assemble_ms(dataobj, affine, counts, pack_axis=pack_axis)
            items = [
                NiftiImageItem(
                    BaseMethods.update_nifti1header(
                        nifti1image=nii,
                        scanobj=scanobj,
                        reco_id=reco_id,
                        scale_mode=scale_mode,
                        pack_index=pack_idx,
                    ),
                    None,
                    pack_idx,
                )
                for pack_idx, nii in enumerate(niis)
            ]
            return items if return_indices else [item.image for item in items]
        # single image: collapse any frame axes (movie/IR/cycle/diffusion) to 4D
        dataobj = BaseMethods._flatten_frames(dataobj)
        nii = Nifti1Image(dataobj=dataobj, affine=affine)
        updated = BaseMethods.update_nifti1header(
            nifti1image=nii,
            scanobj=scanobj,
            reco_id=reco_id,
            scale_mode=scale_mode,
            pack_index=0,
        )
        return [NiftiImageItem(updated, None, None)] if return_indices else updated

    @staticmethod
    def _flatten_frames(dataobj: NDArray):
        """Collapse any axes beyond [x, y, slice] into one trailing 4D axis, so
        multi-frame data (movie/IR/cycle/diffusion) becomes a single 4D image
        rather than a >4D array. Echo is split into separate images first."""
        if dataobj.ndim <= 3:
            return dataobj
        x, y, z = dataobj.shape[:3]
        return dataobj.reshape(x, y, z, -1, order='F')

    @staticmethod
    def _assemble_msme(dataobj: NDArray, affine: NDArray):
        if isinstance(affine, list):
            if len(affine) == 1:
                affines = [affine[0] for _ in range(len(dataobj))]
            else:
                affines = [affine[0] for _ in range(len(dataobj))]
                warnings.warn(
                    f'Multi-echo reconstruction has {len(dataobj)} echoes and '
                    f'{len(affine)} slice packages; using first package affine for each echo.',
                    UserWarning)
        else:
            affines = [affine for _ in range(len(dataobj))]
        return [Nifti1Image(dataobj=dobj, affine=affines[i]) for i, dobj in enumerate(dataobj)]

    @staticmethod
    def _assemble_ms(dataobj: NDArray, affine: NDArray, num_slices_each_pack: list,
                     pack_axis: int = 2):
        """One image per slice package.

        For 2D multi-pack stacks (``pack_axis == 2``), slices along k with a
        cumulative offset so packages of differing size keep all their slices.
        For 3D multi-pack stacks (``pack_axis > 2``, e.g. OrthoReformating),
        each package is an entire 3D volume indexed along ``pack_axis``.
        """
        niis = []
        for i, aff in enumerate(affine):
            if pack_axis > 2 and pack_axis < dataobj.ndim:
                chunk = np.take(dataobj, i, axis=pack_axis)
            else:
                start = sum(num_slices_each_pack[:i])
                end = start + num_slices_each_pack[i]
                chunk = dataobj[:, :, start:end, ...]
            chunk = BaseMethods._flatten_frames(chunk)
            niis.append(Nifti1Image(dataobj=chunk, affine=aff))
        return niis
