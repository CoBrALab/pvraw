import contextlib
import os
import re
import warnings
from functools import partial, reduce

import numpy as np

from .errors import InvalidApproach, InvalidValueInField
from .reference import ERROR_MESSAGES


def get_value(parameters, key, default=None):
    """The value of `key`, with the JCAMP-DX representation resolved.

    Two things happen here. A string parameter comes back as the format writes
    it -- ``<Bruker:FLASH>`` -- and is unquoted; a struct array -- ``(a, b)
    (c, d)`` -- is returned as a list of rows even when it has only one row,
    which the plain value accessor flattens.

    `default` matters as much as either: which parameters a file carries is
    ParaVision-version dependent, so a read a PV6 dataset satisfies can be
    absent on PV5.1. Absence (missing key or empty ``<>``) returns `default`
    rather than raising.
    """
    if parameters is None or key not in parameters:
        return default
    parameter = parameters.get_parameter(key)
    is_struct = str(getattr(parameter, 'val_str', '')).lstrip().startswith('(')
    value = unquote(parameter.nested if is_struct else parameter.value)
    return default if value is None else value


def unquote(value):
    """Resolve a JCAMP-DX scalar to absence or itself.

    `brukerapi` types the value: a bare numeric literal arrives as an int or a
    float, a ``<...>`` string arrives as a str without its delimiters (ADR
    0002; isi-nmr/brukerapi-python#176). All that is left to decide is absence
    -- an empty literal (``<>``, or a parameter written with no value) is
    absence rather than the empty string.

    Notably *not* re-typed. A numeric-looking string is a string: ParaVision
    writes identifiers such as ``<01>``, and coercing those to numbers dropped
    the leading zeros that BIDS turns into ``sub-``/``ses-`` names.
    """
    if isinstance(value, str):
        return value or None
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in ('U', 'S', 'O'):
            return value
        unquoted = [unquote(v) for v in value.ravel().tolist()]
        return np.array(unquoted, dtype=object).reshape(value.shape)
    if isinstance(value, (list, tuple)):
        return type(value)(unquote(v) for v in value)
    return value


def is_all_element_same(listobj):
    if listobj is None:
        return True
    else:
        return all(map(partial(lambda x, y: x == y, y=listobj[0]), listobj))


def is_numeric(x):
    return any([isinstance(x, float), isinstance(x, int)])


def multiply_all(list):
    return reduce(lambda x, y: x*y, list)


# META handler
def meta_get_value(value, *sources):
    """Resolve one ``*_META_REF`` entry against the scan's parameter files.

    ``sources`` are parameter objects in priority order -- ``acqp``, ``method``,
    ``visu_pars``, and optionally ``reco``. Taking them variadically rather than as
    fixed arguments is what lets a mapping reach a parameter that lives outside the
    original three (``RecoCombineMode`` is in ``pdata/N/reco``) without touching
    every resolver in this module.
    """
    if isinstance(value, str):
        return meta_check_source(value, *sources)
    elif isinstance(value, dict):
        if is_keywhere(value):
            return meta_check_where(value, *sources)
        elif is_keyindex(value):
            return meta_check_index(value, *sources)
        elif is_express(value):
            return meta_check_express(value, *sources)
        else:
            parser = {}
            for k, v in value.items():
                sub = meta_get_value(v, *sources)
                if sub is not None:
                    parser[k] = sub
            # Drop the whole group when nothing resolved, so empty objects are omitted.
            return parser if parser else None
    elif isinstance(value, list):
        # Fallback list: try each candidate in order, return the first resolved value.
        for vi in value:
            val = meta_get_value(vi, *sources)
            if val is not None:
                return val
        return None
    else:
        return value


def is_keywhere(value):
    return all(k in value for k in ['key', 'where'])


def is_keyindex(value):
    return all(k in value for k in ['key', 'idx'])


def is_express(value):
    return 'Equation' in value


def meta_check_where(value, *sources):
    """The position of a marker within a parameter's values (e.g. the phase axis)."""
    val = meta_get_value(value['key'], *sources)
    if val is None:
        return None
    # a multi-valued parameter reads back as an array; index it as a sequence
    values = list(np.atleast_1d(val))
    where = value['where'] if isinstance(value['where'], str) \
        else meta_get_value(value['where'], *sources)
    return values.index(where) if where in values else None


def meta_check_index(value, *sources):
    val = meta_get_value(value['key'], *sources)
    if val is None:
        return None
    idx = value['idx'] if isinstance(value['idx'], int) \
        else meta_get_value(value['idx'], *sources)
    if idx is None:
        return None
    try:
        return val[idx]
    except (IndexError, KeyError, TypeError):
        # The index misses the parameter's shape -- a 2-element PVM_Matrix
        # indexed at the slice axis, or a scalar that is not subscriptable at
        # all. An unresolvable field is omitted, not fatal: raising here killed
        # the whole sidecar of four lego_phantom scans (#80).
        return None


def meta_check_express(value, *sources):
    # Resolve every non-Equation key to a variable, then eval the Equation
    # against them. The previous implementation assigned the variables with
    # exec() into locals() and read the result back from locals(); PEP 667
    # (Python 3.13+) made locals() a snapshot, so that pathway silently produced
    # None for every equation-based field (EchoTime, MagneticFieldStrength,
    # SliceTiming, EffectiveEchoSpacing, TotalReadoutTime, DwellTime, ...).
    namespace = {}
    for k, v in value.items():
        if k == 'Equation':
            continue
        # String values reach the equation intact. They used to be replaced with
        # None, which made every Bruker enum unusable in an equation -- and Bruker
        # states most of its yes/no and mode parameters as enums (PVM_MagTransOnOff,
        # VisuAcqSpoiling, PVM_WsMode). Nothing relied on the old behaviour: every
        # equation predating this took numeric input, and one whose input is
        # unexpectedly a string still yields None, now by raising inside eval and
        # being caught below rather than by being blanked beforehand.
        namespace[k] = meta_get_value(v, *sources)
    equation = value['Equation']
    if any(v is None and re.search(rf'\b{re.escape(k)}\b', equation)
           for k, v in namespace.items()):
        # A parameter *used by the equation* is missing; omit the field rather
        # than evaluating with None (which would emit 'None'/nan into the
        # sidecar). Unused declared variables do not suppress the field.
        return None
    try:
        return eval(equation, {'np': np}, namespace)
    except Exception:
        return None


def meta_check_source(key_string, *sources):
    """The first of `sources` carrying `key_string`, else None.

    A parameter absent from every source omits the field rather than echoing
    the Bruker parameter name as the metadata value.
    """
    for parameters in sources:
        if parameters is not None and key_string in parameters:
            return get_value(parameters, key_string)
    return None


def yes_or_no(question):
    while True:
        reply = str(input(question + ' (y/n): ')).lower().strip()
        if reply[:1] == 'y':
            return True
        elif reply[:1] == 'n':
            return False
        else:
            print('  The answer is invalid!')


def convert_unit(size_in_bytes, unit):
    """ Convert the size from bytes to other units like KB, MB or GB"""
    size = float(size_in_bytes)
    if unit == 1:
        return size / 1024
    elif unit == 2:
        return size / (1024 * 1024)
    elif unit == 3:
        return size / (1024 * 1024 * 1024)
    elif unit == 4:
        return size / (1024**unit)
    else:
        return int(size)


def get_dirsize(dir_path):
    unit_dict = {0: 'B',
                 1: 'KB',
                 2: 'MB',
                 3: 'GB',
                 4: 'TB'}
    dir_size = 0
    for root, dirs, files in os.walk(dir_path):
        for f in files:
            fp = os.path.join(root, f)
            if not os.path.islink(fp):
                dir_size += os.path.getsize(fp)

    unit = int(len(str(dir_size)) / 3)
    return convert_unit(dir_size, unit), unit_dict[unit]


def get_filesize(file_path):
    unit_dict = {0: 'B',
                 1: 'KB',
                 2: 'MB',
                 3: 'GB'}
    file_size = os.path.getsize(file_path)

    unit = int(len(str(file_size)) / 3)
    return convert_unit(file_size, unit), unit_dict[unit]


def _excel_col(index):
    """0-based column index -> spreadsheet column label (A..Z, AA..AZ, ...)."""
    label = ''
    n = index + 1
    while n > 0:
        n, rem = divmod(n - 1, 26)
        label = chr(ord('A') + rem) + label
    return label


def bids_validation(df, idx, key, val, num_char_allowed, dtype=None):
    col = _excel_col(df.columns.tolist().index(key))
    special_char = re.compile(r'[^0-9a-zA-Z+]')
    str_val = str(val)
    loc = f'col,row:[{col},{idx + 2}]'
    if len(str_val) > num_char_allowed:
        message = f"{loc} You can't use more than {num_char_allowed} characters."
        raise InvalidValueInField(message)
    matched = special_char.search(str_val)
    if matched is not None:
        if ' ' in matched.group():
            message = f"{loc} Empty string is not allowed."
        else:
            message = f"{loc} Special characters are not allowed."
        raise InvalidValueInField(message)
    if dtype is not None:
        try:
            dtype(val)
        except Exception:
            message = f"{loc} Invalid data type. Value must be {dtype.__name__}."
            raise InvalidValueInField(message)
    return True


def get_bids_ref_obj(ref_path, row):
    import json

    from .reference import COMMON_META_REF, FIELDMAP_META_REF, FMRI_META_REF

    if ref_path and os.path.exists(ref_path) and ref_path.lower().endswith('.json'):
        with open(ref_path) as f:
            ref_data = json.load(f)
        ref = dict(ref_data['common'])
        func_ref = ref_data.get('func')
        fmap_ref = ref_data.get('fmap')
    elif not ref_path:
        # Without an external -j template, still merge the built-in modality tables
        # and drop func-deprecated AcquisitionDuration so -j and non-j stay consistent.
        ref = dict(COMMON_META_REF)
        func_ref = FMRI_META_REF
        fmap_ref = FIELDMAP_META_REF
    else:
        return None

    if row.modality in ['bold', 'cbv', 'epi'] and func_ref is not None:
        # AcquisitionDuration is deprecated by BIDS for func (superseded by
        # FrameAcquisitionDuration, which Bruker never writes) while staying
        # optional elsewhere -- so it is dropped here and kept for anat/dwi.
        ref.pop('AcquisitionDuration', None)
        for k, v in func_ref.items():
            if k in ref:
                raise InvalidApproach(f'Duplicated key is found at func: {k}')
            ref[k] = v
    if row.modality in ['fieldmap', 'phase1', 'phase2',
                        'phasediff', 'magnitude',
                        'magnitude1', 'magnitude2'] and fmap_ref is not None:
        for k, v in fmap_ref.items():
            if k in ref:
                raise InvalidApproach(f'Duplicated key is found at fmap: {k}')
            ref[k] = v
    return ref


def _uncropped_volume_count(dset, scan_id, reco_id, fallback_nvol, *,
                            split_echo=False, split_complex=False):
    """Total acquired volume count per output file BEFORE any Start/End cropping."""
    if hasattr(dset, 'get_frame_groups'):
        try:
            groups = dset.get_frame_groups(scan_id, reco_id) or []
        except Exception:
            groups = []
        if groups:
            skip = set()
            if split_echo:
                skip.add('echo')
            if split_complex:
                skip.add('complex')
            vol_sizes = [
                int(size) for name, size in groups
                if not re.search('slice', str(name), re.IGNORECASE)
                and str(name).lower() not in skip
            ]
            if vol_sizes:
                return int(np.prod(vol_sizes))
    visu_pars = dset.get_visu_pars(scan_id, reco_id) if hasattr(dset, 'get_visu_pars') else None
    desc = get_value(visu_pars, 'VisuFGOrderDesc')
    if desc is not None and len(desc) > 0:
        rows = desc if isinstance(desc[0], (list, tuple, np.ndarray)) else [desc]
        skip_fg = {'FG_SLICE'}
        if split_echo:
            skip_fg.add('FG_ECHO')
        if split_complex:
            skip_fg.add('FG_COMPLEX')
        vol_sizes = [int(r[0]) for r in rows if str(r[1]) not in skip_fg]
        if vol_sizes:
            return int(np.prod(vol_sizes))
    nr = None
    if hasattr(dset, 'get_method'):
        try:
            nr = get_value(dset.get_method(scan_id), 'PVM_NRepetitions')
        except Exception:
            nr = None
    if nr is None and hasattr(dset, 'get_acqp'):
        try:
            nr = get_value(dset.get_acqp(scan_id), 'NR')
        except Exception:
            nr = None
    if isinstance(nr, (int, float, np.number)) and not isinstance(nr, (bool, np.bool_)) and int(nr) >= 2:
        return int(nr)
    return fallback_nvol


def _is_set_value(val):
    """True when a datasheet field value is present (not None and not NaN)."""
    if val is None:
        return False
    return not (isinstance(val, (float, np.floating)) and np.isnan(val))


def func_volume_tr(dset, row, num_volumes):
    """BIDS func RepetitionTime (seconds): the wall-clock time between volumes.

    For func this is ScanTime/uncropped_num_volumes, which matches the NIfTI
    pixdim[4] and, unlike the sequence VisuAcqRepetitionTime, is correct for
    multi-shot/segmented or averaged EPI (where one volume spans several TRs).
    Returns None for non-func, non-4D, or when ScanTime is unavailable -- those
    keep the sequence TR.
    """
    if not re.search('func', str(row.DataType), re.IGNORECASE):
        return None
    if _is_set_value(getattr(row, 'Start', None)) or _is_set_value(getattr(row, 'End', None)):
        split_echo = False
        if hasattr(dset, 'is_multi_echo'):
            try:
                split_echo = bool(dset.is_multi_echo(row.ScanID, row.RecoID))
            except Exception:
                split_echo = False
        row_part = getattr(row, 'part', None)
        split_complex = (
            _is_set_value(row_part)
            and str(row_part).strip().lower() in ('real', 'imag', 'mag', 'phase')
        )
        num_volumes = _uncropped_volume_count(
            dset, row.ScanID, row.RecoID, num_volumes,
            split_echo=split_echo, split_complex=split_complex)
    if not num_volumes or num_volumes < 2:
        return None
    scan_time = get_value(dset.get_visu_pars(row.ScanID, row.RecoID), 'VisuAcqScanTime')
    if not isinstance(scan_time, (int, float, np.number)) or isinstance(scan_time, (bool, np.bool_)) or scan_time <= 0:
        return None
    return (float(scan_time) / num_volumes) / 1000.0


def _stem_for(fname, modality, entities=None, **extra_entities):
    """Build a canonical BIDS stem when ``entities`` is provided, else append."""
    if entities is not None:
        from . import bids

        merged = dict(entities)
        for k, v in extra_entities.items():
            if v is not None:
                merged[k] = v
        return bids.build_stem(merged, str(modality))
    parts = [fname]
    for short, key in (('echo', 'echo'), ('chunk', 'chunk'), ('part', 'part')):
        val = extra_entities.get(key)
        if val is not None:
            parts.append(f'{short}-{val}')
    parts.append(str(modality))
    return '_'.join(parts)


def _split_indices_for(dset, scan_id, reco_id, count, is_me):
    """Return ``[(echo_idx, pack_idx), ...]`` for ``count`` split images.

    Uses ``BaseMethods.get_split_indices`` when available and consistent with
    ``count`` (so multi-echo + multi-slicepack reconstructions carry exact echo
    and package indices); otherwise falls back to ``(i, None)`` for multi-echo
    or ``(None, i)`` for multi-package splits.
    """
    from pvraw.app.tonifti.base import BaseMethods

    if hasattr(BaseMethods, 'get_split_indices') and hasattr(dset, '_scan_bridge'):
        with contextlib.suppress(Exception):
            scanobj = dset._scan_bridge(scan_id, reco_id)
            indices = BaseMethods.get_split_indices(scanobj, reco_id)
            if isinstance(indices, list) and len(indices) == count:
                return indices
    if is_me:
        return [(i, None) for i in range(count)]
    if count > 1:
        return [(None, i) for i in range(count)]
    return [(None, None)]


def _rebuild_nifti_preserving_scale(data, affine, header):
    """Build a ``Nifti1Image`` while keeping scalar ``scl_slope``/``scl_inter``."""
    from nibabel import Nifti1Image

    slope, inter = header.get_slope_inter()
    out = Nifti1Image(data, affine, header)
    if slope is not None or inter is not None:
        out.header.set_slope_inter(slope, inter)
    return out


def _extract_complex_part_nifti(dset, scan_id, reco_id, part_label, crop=None,
                                scale_mode='header'):
    """Extract one complex part (``real``/``imag``/``mag``/``phase``) along the ``complex`` axis."""
    from pvraw.api.helper.base import collapse_scale
    from pvraw.app.tonifti.base import BaseMethods

    from . import bids

    visu_pars = dset.get_visu_pars(scan_id, reco_id)
    parts = bids.complex_parts(visu_pars, dset.get_frame_groups(scan_id, reco_id))
    if part_label not in parts:
        raise InvalidValueInField(
            f"ScanID:[{scan_id}] RecoID:[{reco_id}] does not carry part '{part_label}' "
            f"(available: {parts}).")
    part_idx = parts.index(part_label)
    scanobj = dset._scan_bridge(scan_id, reco_id)
    props = scanobj.get_dataset(reco_id, with_data=False)
    slope = collapse_scale(props.slope)
    offset = collapse_scale(props.offset)
    bake_scale = (scale_mode != 'none'
                  and (scale_mode == 'apply'
                       or bool(np.ndim(slope))
                       or bool(np.ndim(offset))))
    data_dict = BaseMethods.get_data_dict(scanobj, reco_id, scale_correction=bake_scale)
    labels = list(data_dict['axis_labels'])
    dataobj = data_dict['data_array']
    header_scale_mode = 'apply' if bake_scale else scale_mode
    complex_axis = labels.index('complex')
    dataobj = np.take(dataobj, part_idx, axis=complex_axis)
    labels.pop(complex_axis)
    affine = dset.get_affine(scan_id, reco_id)
    niiobj = BaseMethods._assemble_nifti1image(
        scanobj, dataobj, affine, header_scale_mode, axis_labels=labels, reco_id=reco_id)
    if crop is not None:
        sl = slice(crop[0], crop[1])
        objs = niiobj if isinstance(niiobj, list) else [niiobj]
        cropped = []
        for o in objs:
            if o.ndim < 4:
                raise InvalidApproach(
                    f'Cannot crop volumes on a {o.ndim}D image (shape={o.shape}); '
                    'Start/End cropping requires a 4D volume axis.')
            cropped.append(_rebuild_nifti_preserving_scale(
                np.asarray(o.dataobj)[..., sl], o.affine, o.header))
        niiobj = cropped if isinstance(niiobj, list) else cropped[0]
    return niiobj


def _write_parametric_volume(volume, affine, out_path):
    """Write a single scaled 3D float32 parametric/derivative map with a clean NIfTI header."""
    import nibabel as nib

    arr = np.asarray(volume, dtype=np.float32)
    nii = nib.Nifti1Image(arr, affine)
    nii.header.set_data_dtype(np.float32)
    nii.header.set_xyzt_units('mm')
    nii.header.set_qform(affine, code=1)
    nii.header.set_sform(affine, code=1)
    nii.header['descrip'] = b'pvraw'
    if arr.size:
        nii.header['cal_min'] = float(np.nanmin(arr))
        nii.header['cal_max'] = float(np.nanmax(arr))
    nii.to_filename(out_path)
    return nii


def build_bids_json(dset, row, fname, json_path, scale_mode='header', intended_for=None,
                    entities=None):
    """Convert one datasheet row and return the NIfTI paths written.

    The paths are what ``_scans.tsv`` is built from: only the converter knows how
    many files one row becomes, since echoes and slice-pack chunks each get their own.
    When ``entities`` (long-name BIDS entity dict) is provided, every output stem is
    built through ``bids.build_stem`` so ``run``, ``echo``, ``chunk``, ``inv``,
    ``flip``, ``mt``, and ``part`` always land in canonical BIDS entity order.
    """
    import pandas as pd

    from . import derived

    written = []
    # The sidecar is always written. The -j template chooses a custom metadata
    # table; without one, get_bids_ref_obj merges the built-in modality tables.
    ref = get_bids_ref_obj(json_path, row)

    # TaskName is required for func and must equal the task- entity label.
    task_name = row.task if (pd.notnull(row.task) and re.search('func', str(row.DataType),
                                                                re.IGNORECASE)) else None

    if pd.notnull(row.Start) or pd.notnull(row.End):
        crop = [
            int(row.Start) if pd.notnull(row.Start) else None,
            int(row.End) if pd.notnull(row.End) else None,
        ]
    else:
        crop = None
    modality = str(row.modality)
    if str(row.DataType).lower() == 'mrs' or modality in ('svs', 'mrsi', 'unloc', 'mrsref'):
        current = _stem_for(fname, modality, entities=entities)
        reco_id = int(row.RecoID) if pd.notnull(row.RecoID) else None
        nii_path, _ = dset.save_mrs(
            int(row.ScanID), current, dir=row.Dir, reco_id=reco_id,
            suffix=modality, is_ref=(modality == 'mrsref'),
        )
        written.append(nii_path)
        return written

    # Legacy 1.2.0 datasheets used Start/End (e.g. 0,1 and 1,2) to split dual-frame
    # fieldmap/magnitude rows. Fieldmap/magnitude selection is now automatic by
    # modality; ignore Start/End with a warning so existing datasheets still convert.
    if crop is not None and modality in ('fieldmap', 'magnitude', 'magnitude1', 'magnitude2'):
        warnings.warn(
            f'ScanID:[{row.ScanID}] RecoID:[{row.RecoID}] ({modality}): ignoring '
            f'Start/End={crop} on fieldmap row; fieldmap/magnitude volumes are now '
            'selected automatically by modality.',
            UserWarning,
            stacklevel=2,
        )
        crop = None

    row_part = (str(row.part).strip().lower()
                if (hasattr(row, 'part') and pd.notnull(row.part)) else None)
    axis_labels = dset.get_axis_labels(row.ScanID, row.RecoID)
    is_complex_split = (
        'complex' in axis_labels and row_part in ('real', 'imag', 'mag', 'phase')
    )

    if dset.is_multi_echo(row.ScanID, row.RecoID):  # multi_echo
        if is_complex_split:
            nii_objs = _extract_complex_part_nifti(
                dset, row.ScanID, row.RecoID, row_part, crop=crop, scale_mode=scale_mode)
        else:
            nii_objs = dset.get_niftiobj(row.ScanID, row.RecoID, crop=crop, scale_mode=scale_mode)
        if not isinstance(nii_objs, list):
            nii_objs = [nii_objs]
        split_indices = _split_indices_for(
            dset, row.ScanID, row.RecoID, len(nii_objs), is_me=True)
        for idx, nii in enumerate(nii_objs):
            e_idx, p_idx = split_indices[idx]
            echo_idx = e_idx if e_idx is not None else idx
            chunk_label = str(p_idx + 1).zfill(2) if p_idx is not None else None
            currentFileName = _stem_for(
                fname, modality, entities=entities, echo=echo_idx + 1, chunk=chunk_label)
            output_path = os.path.join(row.Dir, currentFileName)
            nii.to_filename(f'{output_path}.nii.gz')
            written.append(f'{output_path}.nii.gz')
            nslices = nii.shape[2] if nii.ndim >= 3 else 1
            nvol = nii.shape[3] if nii.ndim >= 4 else 1
            uncropped_nvol = (
                _uncropped_volume_count(
                    dset, row.ScanID, row.RecoID, nvol,
                    split_echo=True, split_complex=is_complex_split)
                if crop is not None else nvol
            )
            dset.save_json(row.ScanID, row.RecoID, currentFileName, dir=row.Dir,
                           metadata=ref, condition=['me', echo_idx], task_name=task_name,
                           num_slices=nslices,
                           repetition_time=func_volume_tr(dset, row, uncropped_nvol))
    elif re.fullmatch(r'(?:T1|T2|T2star)map', modality):
        # A parametric map is one volume of an ISA fit, not the whole stack, and
        # BIDS states T1map/T2map/T2starmap "In seconds (s)" while ParaVision fits
        # in ms. Bake Bruker's scl_slope/scl_inter first ('apply'), then scale to
        # seconds, clearing scl_slope/scl_inter and recomputing cal_min/cal_max.
        if crop is not None:
            raise InvalidApproach(
                f'ScanID:[{row.ScanID}] RecoID:[{row.RecoID}] ({modality}): '
                'Start/End cropping is not supported on derived parametric map rows.')
        visu_pars = dset.get_visu_pars(row.ScanID, row.RecoID)
        found = derived.isa_map(visu_pars, method=dset.get_method(row.ScanID))
        if found is None:
            raise InvalidValueInField(
                f'ScanID:[{row.ScanID}] RecoID:[{row.RecoID}] is labelled '
                f'{row.modality} but carries no recognisable ISA relaxation map.')
        index, _, scale = found
        stack = dset.get_niftiobj(row.ScanID, row.RecoID, crop=None, scale_mode='apply')
        packs = stack if isinstance(stack, list) else [stack]
        for i, pack in enumerate(packs):
            chunk_label = str(i + 1).zfill(2) if len(packs) > 1 else None
            volume = np.asarray(pack.get_fdata(), dtype=np.float32)[..., index] * scale
            current = _stem_for(fname, modality, entities=entities, chunk=chunk_label)
            out_path = os.path.join(row.Dir, f'{current}.nii.gz')
            _write_parametric_volume(volume, pack.affine, out_path)
            written.append(out_path)
            dset.save_json(row.ScanID, row.RecoID, current, dir=row.Dir, metadata=ref,
                           num_slices=volume.shape[2] if volume.ndim >= 3 else 1)
    elif modality in derived.DTI_SUFFIXES:
        # BIDS 1.11.2 raw dwi/ScannerDerivatives (FA, ADC, S0map, trace, ...):
        # single 3D map extracted from ParaVision's FG_DTI stack, no bval/bvec.
        if crop is not None:
            raise InvalidApproach(
                f'ScanID:[{row.ScanID}] RecoID:[{row.RecoID}] ({modality}): '
                'Start/End cropping is not supported on derived DTI map rows.')
        visu_pars = dset.get_visu_pars(row.ScanID, row.RecoID)
        maps = {sfx: idx for idx, sfx in derived.dti_maps(visu_pars)}
        if modality not in maps:
            raise InvalidValueInField(
                f'ScanID:[{row.ScanID}] RecoID:[{row.RecoID}] is labelled '
                f'{row.modality} but carries no matching FG_DTI element.')
        index = maps[modality]
        stack = dset.get_niftiobj(row.ScanID, row.RecoID, crop=None, scale_mode='apply')
        packs = stack if isinstance(stack, list) else [stack]
        for i, pack in enumerate(packs):
            chunk_label = str(i + 1).zfill(2) if len(packs) > 1 else None
            volume = np.asarray(pack.get_fdata(), dtype=np.float32)[..., index]
            current = _stem_for(fname, modality, entities=entities, chunk=chunk_label)
            out_path = os.path.join(row.Dir, f'{current}.nii.gz')
            _write_parametric_volume(volume, pack.affine, out_path)
            written.append(out_path)
            dset.save_json(row.ScanID, row.RecoID, current, dir=row.Dir, metadata=ref,
                           num_slices=volume.shape[2] if volume.ndim >= 3 else 1)
    else:
        if is_complex_split:
            niiobj = _extract_complex_part_nifti(
                dset, row.ScanID, row.RecoID, row_part, crop=crop, scale_mode=scale_mode)
        else:
            niiobj = dset.get_niftiobj(row.ScanID, row.RecoID, crop=crop, scale_mode=scale_mode)
        condition_override = None
        # Bruker FieldMap dual-frame reconstructions (PV5.1 ['Hz', 'a.u.'] or
        # PV6+ 2-echo magnitude/phase pdata/2) split across FG_ECHO into a
        # 2-element list of 3D volumes. Pick the matching volume rather than
        # emitting invalid chunk-01/-02.
        if isinstance(niiobj, list) and len(niiobj) == 2 and modality in (
            'fieldmap', 'magnitude', 'magnitude1', 'magnitude2', 'phase1', 'phase2'
        ):
            if modality == 'fieldmap':
                niiobj = niiobj[0]
            elif modality == 'magnitude':
                from .loader import _bids_fieldmap_units

                raw_u = get_value(dset.get_visu_pars(row.ScanID, row.RecoID), 'VisuCoreDataUnits')
                u0 = (raw_u[0]
                      if (isinstance(raw_u, (list, tuple)) or hasattr(raw_u, '__array__')) and len(raw_u)
                      else raw_u)
                if _bids_fieldmap_units(u0) is not None:
                    # PV5.1 ['Hz', 'a.u.'] dual-frame reco: frame 1 is the magnitude volume.
                    niiobj = niiobj[1]
                else:
                    # PV6+ 2-echo pure-magnitude companion reco: echo 1 (higher SNR).
                    niiobj = niiobj[0]
                    condition_override = ['me', 0]
            elif modality in ('magnitude1', 'phase1'):
                niiobj = niiobj[0]
                condition_override = ['me', 0]
            elif modality in ('magnitude2', 'phase2'):
                niiobj = niiobj[1]
                condition_override = ['me', 1]

        # A multi-slicepack acquisition reconstructs to several images. Give each a
        # BIDS ``chunk-`` entity (with its own sidecar / bval-bvec) rather than
        # appending an invalid ``-NN`` suffix to the stem and leaving one shared
        # sidecar with no matching data file.
        chunks = niiobj if isinstance(niiobj, list) else [niiobj]
        for i, nii in enumerate(chunks):
            # Squeeze a trailing size-1 4th axis left by single-volume cropping on
            # 3D fieldmap/magnitude/phase images.
            if nii.ndim == 4 and nii.shape[3] == 1 and modality in (
                'fieldmap', 'magnitude', 'magnitude1', 'magnitude2',
                'phase1', 'phase2', 'phasediff'
            ):
                nii = _rebuild_nifti_preserving_scale(
                    np.asarray(nii.dataobj)[..., 0], nii.affine, nii.header)
            chunk_label = str(i + 1).zfill(2) if len(chunks) > 1 else None
            current = _stem_for(fname, modality, entities=entities, chunk=chunk_label)
            # Validate ASL context BEFORE writing the NIfTI so a failing ASL scan
            # never leaves an orphan .nii.gz on disk without aslcontext.tsv / JSON.
            asl_extra = None
            if re.fullmatch('asl', modality, re.IGNORECASE):
                asl_extra = _write_asl_context(dset, row, current, nii, crop=crop)

            nii.to_filename(os.path.join(row.Dir, f'{current}.nii.gz'))
            written.append(os.path.join(row.Dir, f'{current}.nii.gz'))
            if re.fullmatch('dwi', modality, re.IGNORECASE):
                # DTI parameter (FSL style); one bval/bvec per written volume
                nvol = nii.shape[3] if nii.ndim >= 4 else 1
                bkwargs = {'dir': row.Dir, 'reco_id': row.RecoID, 'num_volumes': nvol}
                if crop is not None:
                    bkwargs['crop'] = crop
                if len(chunks) > 1:
                    bkwargs['pack_idx'] = i
                dset.save_bdata(row.ScanID, current, **bkwargs)

            # Write JSON sidecars for magnitude images too so they carry scanner
            # metadata and B0FieldIdentifier / EchoTime without validator warnings.
            condition = condition_override
            if condition is None and re.search('fieldmap', modality, re.IGNORECASE):
                condition = ['fm', None]
            # Slice/volume counts from the written image (authoritative for the
            # SliceTiming length check inside save_json).
            num_slices = nii.shape[2] if nii.ndim >= 3 else 1
            nvol = nii.shape[3] if nii.ndim >= 4 else 1
            uncropped_nvol = (
                _uncropped_volume_count(
                    dset, row.ScanID, row.RecoID, nvol,
                    split_echo=False, split_complex=is_complex_split)
                if crop is not None else nvol
            )
            dset.save_json(row.ScanID, row.RecoID, current, dir=row.Dir,
                           metadata=ref, condition=condition,
                           task_name=task_name, intended_for=intended_for,
                           num_slices=num_slices,
                           repetition_time=func_volume_tr(dset, row, uncropped_nvol),
                           extra=asl_extra)
    return written


def _write_asl_context(dset, row, stem, nii, crop=None):
    """Write ``<stem>_aslcontext.tsv`` and return the ASL sidecar fields.

    The context file must have exactly one row per written volume: the validator's
    ASLCONTEXT_TSV_NOT_CONSISTENT compares it against the NIfTI's 4th dimension and
    that one IS an error.
    """
    from . import asl
    from .errors import InvalidValueInField

    visu_pars = dset.get_visu_pars(row.ScanID, row.RecoID)
    method = dset.get_method(row.ScanID)
    types = asl.volume_types(visu_pars)
    n_volumes = nii.shape[3] if nii.ndim >= 4 else 1
    if types is None:
        raise InvalidValueInField(
            f'ScanID:[{row.ScanID}] is labelled asl but declares no control/label axis.')
    if crop is not None:
        types = types[slice(crop[0], crop[1])]
    if len(types) != n_volumes:
        raise InvalidValueInField(
            f'ScanID:[{row.ScanID}] resolved {len(types)} ASL volume types for '
            f'{n_volumes} written volumes; refusing to write a context file that '
            'would not describe the image.')

    # aslcontext takes no echo- or part- entity, so a split scan shares one file.
    context = re.sub(r'_(echo|part)-[0-9a-zA-Z]+', '', stem)
    context = re.sub(r'_asl$', '', context)
    with open(os.path.join(row.Dir, f'{context}_aslcontext.tsv'), 'w') as f:
        f.write('volume_type\n')
        f.writelines(f'{t}\n' for t in types)

    return asl.sidecar_fields(str(get_value(method, 'Method') or ''), method,
                              visu_pars, types,
                              n_slices=nii.shape[2] if nii.ndim >= 3 else 1,
                              crop=crop)


def encdir_code_converter(enc_param):
    """Convert a PV5.1 ``VisuAcqImagePhaseEncDir`` code to a PV6-style axis list.

    ``row_col_dir`` (2D CSI), ``row_col_slice_dir`` (3D CSI), and
    ``no_phase_dir`` (SVS / unencoded) have no single phase-encoding axis;
    returning ``[]`` omits ``PhaseEncodingAxis`` without raising.
    """
    if enc_param == 'col_dir':
        return ['read_enc', 'phase_enc']
    elif enc_param == 'row_dir':
        return ['phase_enc', 'read_enc']
    elif enc_param == 'col_slice_dir':
        return ['read_enc', 'phase_enc', 'slice_enc']
    elif enc_param == 'row_slice_dir':
        return ['phase_enc', 'read_enc', 'slice_enc']
    elif enc_param in ('row_col_dir', 'row_col_slice_dir', 'no_phase_dir'):
        return []
    else:
        raise InvalidValueInField(ERROR_MESSAGES['PhaseEncDir'])


def mkdir(path):
    os.makedirs(path, exist_ok=True)


# pvraw script
def set_rescale(args):
    """The scale mode the --ignore-* options select.

    Intensity rescaling is one switch now: `brukerapi` exposes a single scaling
    boolean, so slope cannot be suppressed without offset (ADR 0002).
    --ignore-slope and --ignore-offset are kept as aliases of --ignore-rescale.
    """
    if args.ignore_rescale or args.ignore_slope or args.ignore_offset:
        return 'none'
    return 'header'


def save_meta_files(study, args, scan_id, reco_id, output_fname, written=None):
    """Write the files that go next to a converted NIfTI.

    The JSON sidecar is always written; ``-b/--bids`` no longer gates it and is
    kept only so existing command lines still parse. When ``save_nifti`` split
    a scan across multiple files (echoes or slice packages), pass ``written``
    so each file receives a matched sidecar with its own EchoTime/num_slices.
    """
    method = str(get_value(study.get_method(scan_id), 'Method') or '')
    if not method and hasattr(study, 'get_acqp'):
        method = str(get_value(study.get_acqp(scan_id), 'ACQ_method') or '')
    entries = written if written else [(output_fname, None)]
    is_me = False
    if len(entries) > 1 and hasattr(study, 'is_multi_echo'):
        try:
            is_me = bool(study.is_multi_echo(scan_id, reco_id))
        except Exception:
            is_me = False

    is_derived_reco = False
    if hasattr(study, 'get_frame_groups'):
        try:
            from . import derived

            is_derived_reco = derived.is_derived(study.get_frame_groups(scan_id, reco_id))
        except Exception:
            is_derived_reco = False
    if not is_derived_reco and hasattr(study, 'get_visu_pars'):
        with contextlib.suppress(Exception):
            vp = study.get_visu_pars(scan_id, reco_id)
            if str(get_value(vp, 'VisuSeriesTypeId') or '').strip().upper() == 'DERIVED_DTI':
                is_derived_reco = True

    split_indices = _split_indices_for(
        study, scan_id, reco_id, len(entries), is_me=is_me)

    for idx, (stem, nii) in enumerate(entries):
        e_idx, p_idx = split_indices[idx]
        nvol = nii.shape[3] if (nii is not None and nii.ndim >= 4) else None
        nslices = nii.shape[2] if (nii is not None and nii.ndim >= 3) else None
        if re.search('dti', method, re.IGNORECASE) and not is_derived_reco:
            bkwargs = {'reco_id': reco_id}
            if nvol is not None:
                bkwargs['num_volumes'] = nvol
            if p_idx is not None:
                bkwargs['pack_idx'] = p_idx
            elif not is_me and len(entries) > 1:
                bkwargs['pack_idx'] = idx
            study.save_bdata(scan_id, stem, **bkwargs)
        try:
            jkwargs = {}
            if is_me:
                jkwargs['condition'] = ['me', e_idx if e_idx is not None else idx]
            elif re.search('fieldmap', method, re.IGNORECASE) and hasattr(study, 'get_visu_pars'):
                visu_pars = study.get_visu_pars(scan_id, reco_id)
                from .loader import _bids_fieldmap_units
                raw_units = get_value(visu_pars, 'VisuCoreDataUnits')
                unit_at_idx = (raw_units[idx]
                               if (isinstance(raw_units, (list, tuple, np.ndarray))
                                   and idx < len(raw_units))
                               else raw_units)
                if _bids_fieldmap_units(unit_at_idx) is not None:
                    jkwargs['condition'] = ['fm', None]
            if nslices is not None:
                jkwargs['num_slices'] = nslices
            study.save_json(scan_id, reco_id, stem, **jkwargs)
        except Exception as e:
            warnings.warn(f'JSON sidecar not written for ScanID:{scan_id}, '
                          f'RecoID:{reco_id} ({e})', stacklevel=2)
