"""BIDS-MRS and NIfTI-MRS conversion for Bruker spectroscopy scans.

Handles ParaVision 5.1 through PV360 spectroscopy datasets across all
supported Bruker binary sources (FILE_FORMAT.md §§3.5, 4.2, 5.3, 7.12):

1. PV360 3.0+ processed FIDs: ``pdata/<n>/fid_proc.64`` (plus optional water
   reference ``pdata/<n>/fid_refscan.64`` -> BIDS ``_mrsref``).
2. PV360 3.0+ TopSpin exports: ``pv2tsdata/<n>/ser`` or ``fid``.
3. Pre-PV360 standard spectroscopy: ``fid`` or ``ser`` (plus ``fid.refscan``,
   which requires a ``brukerapi`` release carrying isi-nmr/brukerapi-python#236;
   on ``brukerapi==0.5.0``, ``find_mrs_sources`` emits a warning when an
   existing ``fid.refscan`` cannot be read).
4. PV360 raw acquisition fallback: ``rawdata.job0``.

All binary reading and JCAMP-DX parsing are delegated to ``brukerapi``
(ADR 0002). Output conforms to NIfTI-MRS v0.9 (NIfTI-2, ``complex64``,
``intent_name=b'mrs_v0_9'``, header extension code 44, Levitt frequency
convention via complex conjugation, and RAS voxel geometry via
``AffineAnalyzer._correct_orientation``) and BIDS 1.11.2 ``mrs/``.
"""

from __future__ import annotations

import json
import re
import warnings
from typing import Any

import nibabel as nib
import numpy as np
from brukerapi.dataset import VISU_DICOM_PV_MATRIX, Dataset

from ..api.analyzer.affine import AffineAnalyzer
from .utils import get_value

#: BIDS 1.11.2 valid suffixes under the ``mrs`` datatype.
MRS_SUFFIXES = ('svs', 'mrsi', 'unloc', 'mrsref')

#: NIfTI-MRS format version written into ``intent_name``.
NIFTI_MRS_INTENT_NAME = b'mrs_v0_9'

#: NIfTI header extension code reserved for NIfTI-MRS JSON metadata.
NIFTI_MRS_ECODE = 44

#: Default spatial voxel extent (mm) for unlocalised or unknown-geometry MRS
#: dimensions per the NIfTI-MRS v0.9 specification (10 m = 10000 mm).
UNLOCALIZED_VOXEL_MM = 10000.0

#: Gyromagnetic ratios (MHz/T) used to derive MagneticFieldStrength from
#: SpectrometerFrequency when VisuMagneticFieldStrength is absent.
_GAMMA_MHZ_PER_T = {
    '1H': 42.5774785,
    '2H': 6.5359013,
    '3HE': 32.4341,
    '7LI': 16.5466,
    '13C': 10.7084,
    '15N': 4.3172657,
    '17O': 5.774268,
    '19F': 40.07757,
    '23NA': 11.2686,
    '31P': 17.25144,
    '129XE': 11.8604,
}

_MRS_METHOD_RE = re.compile(
    r'(?:^|[:_\s])(press|steam|isis|s?laser|d?special|csi|epsi|nspect|singlepulse|mrsi)',
    re.IGNORECASE,
)
_MRS_EXCLUDE_RE = re.compile(r'rfprofile|b0profile|adj|shim|localizer|tripilot', re.IGNORECASE)
_MRSI_METHOD_RE = re.compile(r'csi|epsi|mrsi', re.IGNORECASE)
_SVS_METHOD_RE = re.compile(r'press|steam|isis|s?laser|d?special|mega', re.IGNORECASE)
_UNLOC_METHOD_RE = re.compile(r'nspect|singlepulse|cpmg', re.IGNORECASE)

_VLT_MAP = {
    'MRS_VLT_PRESS': 'PRESS',
    'MRS_VLT_STEAM': 'STEAM',
    'MRS_VLT_ISIS': 'ISIS',
    'MRS_VLT_SLASER': 'sLASER',
    'MRS_VLT_LASER': 'LASER',
    'MRS_VLT_SPECIAL': 'SPECIAL',
}


def _dim_desc_tokens(params, key) -> list[str]:
    raw = get_value(params, key)
    if raw is None:
        return []
    if isinstance(raw, str):
        return [raw.strip().lower()]
    if isinstance(raw, (list, tuple)) or hasattr(raw, '__array__'):
        return [str(x).strip().lower() for x in raw]
    return [str(raw).strip().lower()]


def _first_scalar(value):
    """Extract a scalar Python float/int/str from a scalar or 1-element sequence."""
    if value is None:
        return None
    if isinstance(value, (list, tuple)) or hasattr(value, '__array__'):
        arr = np.atleast_1d(value).reshape(-1)
        if arr.size == 0:
            return None
        val = arr[0]
        return val.item() if hasattr(val, 'item') else val
    return value.item() if hasattr(value, 'item') else value


def _positive_float(value) -> float | None:
    val = _first_scalar(value)
    if val is None:
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if np.isfinite(f) and f > 0 else None


def _has_voxel_geometry(method=None, visu_pars=None) -> bool:
    """True when an SVS scan records explicit localization voxel geometry."""
    return any(
        get_value(params, key) is not None
        for params, key in (
            (method, 'PVM_VoxArrSize'),
            (method, 'PVM_VoxelGeoCub'),
            (visu_pars, 'VisuMrsLocalization'),
        )
    )


def is_mrs_scan(method=None, acqp=None, visu_pars=None) -> bool:
    """Return True when parameter files declare an MR spectroscopy scan.

    Follows FILE_FORMAT.md §4.2: detect spectroscopy primarily from a
    ``Spectroscopic`` entry in ``ACQ_dim_desc`` or ``spectroscopic`` in
    ``VisuCoreDimDesc`` (or PV360 ``VisuMrsResonantNuclei``), falling back to
    well-known spectroscopy method names when dimension descriptors are absent.
    Non-spectroscopy user methods such as ``User:bruker_pulseq`` inherit
    ParaVision's ``MRS_ACQ_SINGLE_VOXEL`` boilerplate without any voxel
    geometry and are excluded here.
    """
    method_name = get_value(method, 'Method') or get_value(acqp, 'ACQ_method')
    if method_name and _MRS_EXCLUDE_RE.search(str(method_name)):
        return False
    acq_type = str(get_value(visu_pars, 'VisuMrsAcquisitionType') or '').strip().upper()
    if 'SINGLE_VOXEL' in acq_type and not _has_voxel_geometry(method, visu_pars):
        return False
    if 'spectroscopic' in _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc'):
        return True
    if 'spectroscopic' in _dim_desc_tokens(acqp, 'ACQ_dim_desc'):
        return True
    if get_value(visu_pars, 'VisuMrsResonantNuclei') is not None:
        return True
    return bool(method_name and _MRS_METHOD_RE.search(str(method_name)))


def _probe_loadable_with_reason(path) -> tuple[bool, str | None]:
    """Return ``(ok, error_reason)`` for probing ``path`` with ``brukerapi.Dataset``.

    ``error_reason`` is ``None`` both when the file loads cleanly and when the
    file simply does not exist; it is a string only when an existing file
    cannot be read by ``brukerapi``.
    """
    if path is None or not path.exists() or not path.is_file():
        return False, None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', FutureWarning)
            ds = Dataset(path)
            _ = ds.data.shape
        return True, None
    except Exception as exc:
        return False, f'{type(exc).__name__}: {exc}'


def _probe_loadable(path) -> bool:
    """True when ``path`` exists and ``brukerapi.Dataset`` can read its data."""
    ok, _ = _probe_loadable_with_reason(path)
    return ok


def _numbered_subdirs(parent) -> list[tuple[int, Any]]:
    if parent is None or not parent.exists() or not parent.is_dir():
        return []
    out = []
    for child in parent.iterdir():
        if child.is_dir() and child.name.isdigit():
            out.append((int(child.name), child))
    return sorted(out, key=lambda x: x[0])


def find_mrs_sources(scan_path, reco_id: int | None = None) -> dict[str, Any]:
    """Locate the highest-priority loadable MRS binary and optional reference scan.

    Priority order:
    1. ``pdata/<n>/fid_proc.64`` (PV360 3.0+ processed complex FIDs)
    2. ``pv2tsdata/<n>/ser`` or ``pv2tsdata/<n>/fid`` (PV360 TopSpin export)
    3. ``fid`` or ``ser`` in the scan root (pre-PV360 spectroscopy)
    4. ``rawdata.job0`` in the scan root (uncombined raw acquisition fallback)

    Reference scan priority: ``pdata/<n>/fid_refscan.64``, then ``fid.refscan``.
    """
    result: dict[str, Any] = {
        'primary': None,
        'reference': None,
        'reco_id': reco_id,
        'source_type': None,
        'probe_errors': [],
    }
    if scan_path is None or not scan_path.exists():
        return result

    def _try_probe(fp) -> bool:
        ok, err = _probe_loadable_with_reason(fp)
        if not ok and err is not None:
            result['probe_errors'].append((getattr(fp, 'name', str(fp)), err))
        return ok

    pdata = scan_path / 'pdata'
    proc_dirs = _numbered_subdirs(pdata)
    if reco_id is not None:
        selected = [(rid, d) for rid, d in proc_dirs if rid == int(reco_id)]
        if not selected:
            cand = pdata / str(int(reco_id))
            if cand.exists() and cand.is_dir():
                selected = [(int(reco_id), cand)]
    else:
        selected = proc_dirs

    # 1. PV360 pdata/<n>/fid_proc.64
    for rid, pdir in selected:
        fp = pdir / 'fid_proc.64'
        if _try_probe(fp):
            result['primary'] = fp
            result['reco_id'] = rid
            result['source_type'] = 'fid_proc'
            ref_cand = pdir / 'fid_refscan.64'
            ref_ok, ref_err = _probe_loadable_with_reason(ref_cand)
            if ref_ok:
                result['reference'] = ref_cand
            elif ref_err is not None:
                warnings.warn(
                    f'MRS reference scan {ref_cand} exists but could not be read '
                    f'({ref_err}); omitting _mrsref.',
                    UserWarning,
                    stacklevel=2,
                )
            break

    # 2. PV360 pv2tsdata/<n>/ser or fid
    if result['primary'] is None:
        ts_root = scan_path / 'pv2tsdata'
        ts_dirs = _numbered_subdirs(ts_root)
        if reco_id is not None:
            ts_dirs = [(rid, d) for rid, d in ts_dirs if rid == int(reco_id)] or ts_dirs
        for rid, tdir in ts_dirs:
            for name in ('ser', 'fid'):
                fp = tdir / name
                if _try_probe(fp):
                    result['primary'] = fp
                    result['reco_id'] = reco_id or rid
                    result['source_type'] = f'pv2tsdata_{name}'
                    break
            if result['primary'] is not None:
                break

    # 3. Pre-PV360 scan-level fid / ser
    if result['primary'] is None:
        for name in ('fid', 'ser'):
            fp = scan_path / name
            if _try_probe(fp):
                result['primary'] = fp
                result['reco_id'] = reco_id or (proc_dirs[0][0] if proc_dirs else 1)
                result['source_type'] = name
                break

    # 4. PV360 rawdata.job0 fallback
    if result['primary'] is None:
        fp = scan_path / 'rawdata.job0'
        if _try_probe(fp):
            result['primary'] = fp
            result['reco_id'] = reco_id or (proc_dirs[0][0] if proc_dirs else 1)
            result['source_type'] = 'rawdata'

    # Companion reference scan fallback (when not already found next to fid_proc.64)
    if result['primary'] is not None and result['reference'] is None:
        for _, pdir in selected:
            ref_cand = pdir / 'fid_refscan.64'
            ref_ok, ref_err = _probe_loadable_with_reason(ref_cand)
            if ref_ok:
                result['reference'] = ref_cand
                break
            if ref_err is not None:
                warnings.warn(
                    f'MRS reference scan {ref_cand} exists but could not be read '
                    f'({ref_err}); omitting _mrsref.',
                    UserWarning,
                    stacklevel=2,
                )
        if result['reference'] is None:
            ref_legacy = scan_path / 'fid.refscan'
            ref_ok, ref_err = _probe_loadable_with_reason(ref_legacy)
            if ref_ok:
                result['reference'] = ref_legacy
            elif ref_err is not None:
                warnings.warn(
                    f'MRS reference scan {ref_legacy} exists but could not be read '
                    f'by the installed brukerapi ({ref_err}); fid.refscan support '
                    'requires isi-nmr/brukerapi-python#236. Omitting _mrsref.',
                    UserWarning,
                    stacklevel=2,
                )

    return result


def classify_mrs(method=None, acqp=None, visu_pars=None, *, is_ref: bool = False) -> str:
    """Map an MRS scan onto a BIDS 1.11.2 ``mrs`` suffix."""
    if is_ref:
        return 'mrsref'

    acq_type = get_value(visu_pars, 'VisuMrsAcquisitionType')
    if acq_type is not None:
        token = str(acq_type).strip().upper()
        if 'SINGLE_VOXEL' in token and _has_voxel_geometry(method, visu_pars):
            return 'svs'
        if 'IMAGING' in token or 'CSI' in token or 'EPSI' in token:
            return 'mrsi'
        if 'UNLOC' in token or 'NON_LOCAL' in token:
            return 'unloc'

    visu_desc = _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
    acq_desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc')
    if 'spatial' in visu_desc or 'spatial' in acq_desc:
        return 'mrsi'

    method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '')
    if _MRSI_METHOD_RE.search(method_name):
        return 'mrsi'
    if _UNLOC_METHOD_RE.search(method_name):
        return 'unloc'
    if _SVS_METHOD_RE.search(method_name):
        return 'svs'
    if _has_voxel_geometry(method, visu_pars):
        return 'svs'
    return 'unloc'


def nucleus_label(method=None, acqp=None, visu_pars=None) -> str:
    """Extract an uppercase NIfTI-MRS/BIDS nucleus string (e.g. ``'1H'``, ``'23NA'``, ``'129XE'``)."""
    for params, key in (
        (visu_pars, 'VisuMrsResonantNuclei'),
        (method, 'PVM_Nucleus1'),
        (method, 'PVM_Nucleus1Enum'),
        (acqp, 'NUC1'),
        (visu_pars, 'VisuAcqImagedNucleus'),
    ):
        val = _first_scalar(get_value(params, key))
        if val is None:
            continue
        cleaned = re.sub(r'[^0-9A-Za-z]', '', str(val).strip())
        if cleaned and cleaned.lower() not in ('off', 'none', 'unknown'):
            return cleaned.upper()
    return '1H'


def group_delay_points(method=None, acqp=None) -> float:
    """Digital-filter group delay in complex spectral points, or 0.0 if absent."""
    grpdly = _first_scalar(get_value(acqp, 'GRPDLY'))
    if grpdly is not None:
        try:
            g = float(grpdly)
            if np.isfinite(g) and g > 0:
                return g
        except (TypeError, ValueError):
            pass

    rx_info = get_value(acqp, 'ACQ_RxFilterInfo')
    if rx_info is not None:
        try:
            first = rx_info[0]
            g = float(first[0] if isinstance(first, (list, tuple)) or hasattr(first, '__array__') else first)
            if np.isfinite(g) and g > 0:
                return g
        except (TypeError, ValueError, IndexError):
            pass

    dig_shift = _first_scalar(get_value(method, 'PVM_DigShift'))
    if dig_shift is not None:
        try:
            g = float(dig_shift)
            if np.isfinite(g) and g > 0:
                return g
        except (TypeError, ValueError):
            pass
    return 0.0


def remove_digital_filter_delay(fid: np.ndarray, grpdly: float, axis: int = 0) -> np.ndarray:
    """Remove Bruker's fractional digital-filter group delay along ``axis``.

    Applies an exact linear phase shift in the frequency domain so ``t = 0``
    lands at sample index 0, then zeros the wrapped pre-delay ramp at the tail
    so the spectral point count stays unchanged.
    """
    n = fid.shape[axis]
    if grpdly <= 0 or n < 4 or grpdly >= n / 2:
        return fid

    k = np.fft.fftfreq(n) * n
    phase = np.exp(1j * 2.0 * np.pi * k * grpdly / n)
    shape = [1] * fid.ndim
    shape[axis] = n
    spec = np.fft.fft(fid, axis=axis)
    shifted = np.fft.ifft(spec * phase.reshape(shape), axis=axis)

    n_tail = int(np.floor(grpdly))
    if 0 < n_tail < n:
        slc = [slice(None)] * shifted.ndim
        slc[axis] = slice(n - n_tail, n)
        shifted[tuple(slc)] = 0.0
    return shifted


def _spectral_width_hz(method=None, acqp=None, visu_pars=None) -> float | None:
    for params, key in (
        (visu_pars, 'VisuMrsSpectralWidth'),
        (method, 'PVM_SpecSWH'),
        (method, 'SpecBand'),
        (method, 'PVM_DigSw'),
        (acqp, 'SW_h'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val
    jobs = get_value(acqp, 'ACQ_jobs')
    if jobs is not None:
        try:
            job0 = jobs[0]
            if len(job0) > 5:
                val = _positive_float(job0[5])
                if val is not None:
                    return val
        except (TypeError, IndexError):
            pass
    # Fallback to real-sample dwell time (µs): complex SW_h = 1e6 / (2 * dwell_us)
    dwell_us = _positive_float(get_value(method, 'PVM_SpecDwellTime'))
    if dwell_us is not None:
        return 1e6 / (2.0 * dwell_us)
    return None


def _transmitter_freq_mhz(method=None, acqp=None, visu_pars=None) -> float | None:
    for params, key in (
        (visu_pars, 'VisuMrsTransmitterFreq'),
        (acqp, 'SFO1'),
        (acqp, 'BF1'),
        (method, 'PVM_FrqWork'),
        (method, 'PVM_FrqRef'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val
    return None


def _transpose_csi_spatial(arr: np.ndarray, reco, visu_pars, spatial_ndim: int) -> np.ndarray:
    """Match CSI spatial axes ``(X, Y[, Z])`` to ``VisuCoreOrientation``."""
    if spatial_ndim != 2 or visu_pars is None or reco is None:
        return arr
    transp = get_value(reco, 'RECO_transposition')
    if transp is None:
        return arr
    t0 = int(_first_scalar(transp) or 0)
    # For 3D (spec, ph1, ph2), RECO_transposition=2 swaps axes 1 and 2 (spatial X and Y).
    if t0 == 2:
        return np.swapaxes(arr, 0, 1)
    return arr


def _reshape_to_nifti_mrs(
    raw_arr: np.ndarray,
    ds_type: str,
    dim_type: list[str] | None,
    suffix: str,
    method=None,
    reco=None,
    visu_pars=None,
) -> tuple[np.ndarray, list[str]]:
    """Arrange Bruker complex FID array into NIfTI-MRS ``(X, Y, Z, N_spec[, ...])``.

    Returns ``(data_nd, extra_dim_tags)`` where ``len(extra_dim_tags) == data_nd.ndim - 4``.
    """
    arr = np.asarray(raw_arr, dtype=np.complex128)
    dtypes = [str(d) for d in (dim_type or [])]

    if ds_type in ('fid_proc', 'fid_refscan'):
        if arr.ndim == 1:
            return arr.reshape(1, 1, 1, arr.shape[0]), []
        if suffix == 'mrsi':
            if arr.ndim == 3:
                # (N_spec, Nx, Ny) -> (Nx, Ny, 1, N_spec)
                out = np.transpose(arr, (1, 2, 0))
                out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=2)
                return out[:, :, np.newaxis, :], []
            if arr.ndim == 4:
                spat_dim = str(get_value(method, 'PVM_SpatDimEnum') or '').upper()
                if spat_dim == '3D' or 'k_space_encode_step_3' in dtypes:
                    return np.transpose(arr, (1, 2, 3, 0)), []
                # 2D CSI + repetition: (N_spec, Nx, Ny, N_dyn) -> (Nx, Ny, 1, N_spec, N_dyn)
                out = np.transpose(arr, (1, 2, 0, 3))
                out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=2)
                return out[:, :, np.newaxis, :, :], ['DIM_DYN']
            if arr.ndim == 5:
                # 3D CSI + repetition: (N_spec, Nx, Ny, Nz, N_dyn) -> (Nx, Ny, Nz, N_spec, N_dyn)
                return np.transpose(arr, (1, 2, 3, 0, 4)), ['DIM_DYN']
        # SVS / unloc with dynamics or extra dims: (N_spec, ...) -> (1, 1, 1, N_spec, ...)
        extra_shape = tuple(s for s in arr.shape[1:] if s > 1)
        out = arr.reshape((1, 1, 1, arr.shape[0], *extra_shape))
        tags = ['DIM_DYN'] if len(extra_shape) >= 1 else []
        for idx in range(1, len(extra_shape)):
            tags.append(f'DIM_USER_{idx - 1}')
        return out, tags

    if ds_type == 'fid' and len(dtypes) == arr.ndim:
        # Map named brukerapi FID axes onto (X, Y, Z, N_spec, [DIM_DYN], [DIM_COIL]).
        k_axes = [i for i, d in enumerate(dtypes) if d.startswith('k_space_encode_step_')]
        spec_ax = 0
        # EPSI encodes spatial readout on axis 0 and spectral echo-train on a later k-axis.
        spec_size = _first_scalar(get_value(method, 'SpecSize'))
        if spec_size is None and visu_pars is not None:
            vdesc = _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
            vsize = get_value(visu_pars, 'VisuCoreSize')
            if 'spectroscopic' in vdesc and vdesc.index('spectroscopic') > 0 and vsize is not None:
                vsize_arr = np.atleast_1d(vsize).reshape(-1)
                idx = vdesc.index('spectroscopic')
                if idx < vsize_arr.size:
                    spec_size = int(vsize_arr[idx])
        if spec_size is not None and len(k_axes) >= 2:
            matches = [i for i in k_axes if arr.shape[i] == int(spec_size)]
            if matches and 0 not in matches:
                spec_ax = matches[0]

        spat_axes = [i for i in k_axes if i != spec_ax]
        dyn_axes = [i for i, d in enumerate(dtypes) if d == 'repetition' and arr.shape[i] > 1]
        coil_axes = [i for i, d in enumerate(dtypes) if d == 'channel' and arr.shape[i] > 1]
        other_axes = [
            i for i in range(arr.ndim)
            if i != spec_ax and i not in spat_axes and i not in dyn_axes and i not in coil_axes
            and arr.shape[i] > 1
        ]

        # Collapse unused singleton axes first by indexing 0.
        keep = spat_axes + [spec_ax] + dyn_axes + coil_axes + other_axes
        # Transpose kept axes to front, squeeze dropped singleton axes.
        dropped = [i for i in range(arr.ndim) if i not in keep]
        perm = keep + dropped
        work = np.transpose(arr, perm)
        if dropped:
            work = work[(slice(None),) * len(keep) + (0,) * len(dropped)]

        n_spat = len(spat_axes)
        if suffix == 'mrsi' and n_spat >= 2:
            work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat)
            if n_spat == 2:
                # Insert Z=1 after (X, Y)
                work = np.expand_dims(work, axis=2)
            # n_spat == 3 already has (X, Y, Z)
        else:
            # Pad missing spatial dims up to 3 (X, Y, Z)
            while n_spat < 3:
                work = np.expand_dims(work, axis=n_spat)
                n_spat += 1

        tags = (
            ['DIM_DYN'] * len(dyn_axes)
            + ['DIM_COIL'] * len(coil_axes)
            + [f'DIM_USER_{i}' for i in range(len(other_axes))]
        )
        # NIfTI-MRS supports at most 7 dimensions (3 extra beyond X, Y, Z, N_spec).
        while work.ndim > 7:
            work = work.reshape(*work.shape[:6], -1)
            tags = tags[:2] + ['DIM_USER_0']
        return work, tags

    if ds_type == 'rawdata' and arr.ndim == 3:
        # brukerapi rawdata: (sample, channel, scan)
        n_spec, n_ch, n_scan = arr.shape
        if suffix == 'mrsi':
            mat = get_value(method, 'PVM_Matrix')
            mat_arr = np.atleast_1d(np.asarray(mat, dtype=int)).reshape(-1) if mat is not None else np.array([])
            if mat_arr.size == 2 and int(mat_arr[0] * mat_arr[1]) == n_scan:
                nx, ny = int(mat_arr[0]), int(mat_arr[1])
                work = arr.reshape(n_spec, n_ch, nx, ny, order='F')
                work = np.transpose(work, (2, 3, 0, 1))
                work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=2)
                work = work[:, :, np.newaxis, :, :]
                if n_ch == 1:
                    return work[..., 0], []
                return work, ['DIM_COIL']
            if mat_arr.size == 3 and int(np.prod(mat_arr)) == n_scan:
                nx, ny, nz = int(mat_arr[0]), int(mat_arr[1]), int(mat_arr[2])
                work = arr.reshape(n_spec, n_ch, nx, ny, nz, order='F')
                work = np.transpose(work, (2, 3, 4, 0, 1))
                if n_ch == 1:
                    return work[..., 0], []
                return work, ['DIM_COIL']
        # SVS / unloc / general rawdata: (1, 1, 1, N_spec[, DIM_DYN][, DIM_COIL])
        work = np.transpose(arr, (0, 2, 1))  # (N_spec, n_scan, n_ch)
        shape = [1, 1, 1, n_spec]
        tags = []
        if n_scan > 1:
            shape.append(n_scan)
            tags.append('DIM_DYN')
        if n_ch > 1:
            shape.append(n_ch)
            tags.append('DIM_COIL')
        return work.reshape(shape), tags

    if ds_type == 'ser':
        if arr.ndim == 3 and suffix == 'mrsi':
            # (N_spec, Nx, Ny) -> (Nx, Ny, 1, N_spec)
            work = np.transpose(arr, (1, 2, 0))
            work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=2)
            return work[:, :, np.newaxis, :], []
        if arr.ndim == 2:
            n_spec, n_ind = arr.shape
            if suffix == 'mrsi':
                side = round(float(np.sqrt(n_ind)))
                if side * side == n_ind and side > 1:
                    work = arr.reshape(n_spec, side, side, order='F')
                    work = np.transpose(work, (1, 2, 0))
                    return work[:, :, np.newaxis, :], []
            if n_ind == 1:
                return arr.reshape(1, 1, 1, n_spec), []
            return arr.reshape(1, 1, 1, n_spec, n_ind), ['DIM_DYN']

    # Generic fallback: axis 0 is spectral, remaining non-singleton axes are dynamics.
    n_spec = arr.shape[0]
    tail = int(np.prod(arr.shape[1:])) if arr.ndim > 1 else 1
    if tail == 1:
        return arr.reshape(1, 1, 1, n_spec), []
    return arr.reshape(1, 1, 1, n_spec, tail), ['DIM_DYN']


def load_mrs_data(
    source_path,
    *,
    suffix: str | None = None,
    method=None,
    acqp=None,
    reco=None,
    visu_pars=None,
    remove_group_delay: bool = True,
) -> tuple[np.ndarray, list[str], Dataset]:
    """Load complex MRS time-domain FIDs in NIfTI-MRS layout and sign convention."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FutureWarning)
        ds = Dataset(source_path)
        raw = np.asarray(ds.data, dtype=np.complex128)

    method = ds.parameters.get('method') or method
    acqp = ds.parameters.get('acqp') or acqp
    reco = reco or ds.parameters.get('reco')
    is_ref_ds = (
        ds.type == 'fid_refscan'
        or (ds.type == 'fid' and getattr(ds, 'subtype', '') == 'refscan')
    )
    if suffix is None:
        suffix = classify_mrs(method, acqp, visu_pars, is_ref=is_ref_ds)

    # 1. Remove Bruker digital-filter group delay along spectral axis 0
    #    (only when axis 0 is spectroscopic; EPSI encodes readout on axis 0).
    acq_desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc')
    axis0_is_spectral = (not acq_desc) or acq_desc[0] == 'spectroscopic'
    if remove_group_delay and axis0_is_spectral:
        grpdly = group_delay_points(method, acqp)
        if grpdly > 0:
            raw = remove_digital_filter_delay(raw, grpdly, axis=0)

    # 2. Apply complex conjugation for the NIfTI-MRS Levitt frequency convention.
    #    Verified empirically against ParaVision 2dseq spectra (r = +1.0000).
    raw = np.conj(raw)

    # 3. Arrange into NIfTI-MRS (X, Y, Z, N_spec[, dim_5, ...]).
    ds_type = 'fid_refscan' if is_ref_ds else ds.type
    data, dim_tags = _reshape_to_nifti_mrs(
        raw, ds_type, getattr(ds, 'dim_type', None), suffix,
        method=method, reco=reco, visu_pars=visu_pars,
    )
    return data.astype(np.complex64), dim_tags, ds


def _unlocalized_geometry() -> tuple[np.ndarray, list[float]]:
    """NIfTI-MRS v0.9 default geometry (10 m = 10000 mm voxel) for unlocalised/unknown scans."""
    return (
        np.diag([UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, 1.0]),
        [UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM],
    )


def _mrsi_affine_lps(spatial_shape, method, visu_pars) -> tuple[np.ndarray, list[float], bool]:
    """Build 4x4 DICOM LPS affine, ``[dx, dy, dz]`` (mm), and ``known`` flag for MRSI/CSI."""
    nx, ny, nz = (int(spatial_shape[0]), int(spatial_shape[1]), int(spatial_shape[2]))

    # Preferred: VisuCoreOrientation / VisuCorePosition / VisuCoreExtent from visu_pars.
    orient = get_value(visu_pars, 'VisuCoreOrientation')
    pos = get_value(visu_pars, 'VisuCorePosition')
    extent = get_value(visu_pars, 'VisuCoreExtent')
    desc = _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
    if orient is not None and pos is not None and extent is not None:
        R = np.asarray(orient, dtype=float).reshape(-1, 3, 3)[0].T
        origin = np.asarray(pos, dtype=float).reshape(-1, 3)[0]
        ext = np.atleast_1d(np.asarray(extent, dtype=float)).reshape(-1)
        spat_idx = [i for i, d in enumerate(desc) if d == 'spatial']
        if len(spat_idx) < 2 and ext.size >= 3:
            spat_idx = [1, 2] if ext.size == 3 else [1, 2, 3]
        if len(spat_idx) >= 2:
            fov_x = float(ext[spat_idx[0]])
            fov_y = float(ext[spat_idx[1]])
            dx = fov_x / max(nx, 1)
            dy = fov_y / max(ny, 1)
            if len(spat_idx) >= 3 and nz > 1:
                dz = float(ext[spat_idx[2]]) / max(nz, 1)
            else:
                thick = _positive_float(get_value(visu_pars, 'VisuCoreFrameThickness')) \
                    or _positive_float(get_value(method, 'PVM_SliceThick')) or 1.0
                dz = float(thick)
            aff = np.eye(4)
            aff[:3, :3] = np.column_stack([R[:, 0] * dx, R[:, 1] * dy, R[:, 2] * dz])
            aff[:3, 3] = origin
            return aff, [dx, dy, dz], True

    # Fallback: method PVM_SPackArr* / PVM_Fov / PVM_SliceThick (e.g. visu_pars-less PV5.1 ser).
    fov = get_value(method, 'PVM_Fov')
    grad = get_value(method, 'PVM_SPackArrGradOrient')
    if fov is not None and grad is not None:
        fov_arr = np.atleast_1d(np.asarray(fov, dtype=float)).reshape(-1)
        G = np.asarray(grad, dtype=float).reshape(-1, 3, 3)[0]
        read, phase, normal = (VISU_DICOM_PV_MATRIX @ G.T).T
        dx = float(fov_arr[0]) / max(nx, 1) if fov_arr.size >= 1 else 1.0
        dy = float(fov_arr[1]) / max(ny, 1) if fov_arr.size >= 2 else dx
        dz = (float(fov_arr[2]) / max(nz, 1)
              if fov_arr.size >= 3 and nz > 1
              else (_positive_float(get_value(method, 'PVM_SliceThick')) or 1.0))
        offs = [
            float(_first_scalar(get_value(method, k)) or 0.0)
            for k in ('PVM_SPackArrReadOffset', 'PVM_SPackArrPhase1Offset', 'PVM_SPackArrSliceOffset')
        ]
        centre = VISU_DICOM_PV_MATRIX @ (G.T @ np.asarray(offs, dtype=float))
        origin = centre + read * (dx * nx) / 2.0 + phase * (dy * ny) / 2.0
        if nz > 1:
            origin = origin - normal * (dz * nz) / 2.0
        aff = np.eye(4)
        aff[:3, :3] = np.column_stack([-read * dx, -phase * dy, normal * dz])
        aff[:3, 3] = origin
        return aff, [dx, dy, dz], True

    aff, vox = _unlocalized_geometry()
    return aff, vox, False


def _svs_affine_lps(method, visu_pars) -> tuple[np.ndarray, list[float], bool]:
    """Build 4x4 DICOM LPS affine, ``[dx, dy, dz]`` (mm), and ``known`` flag for SVS."""
    # Preferred: PV360 VisuMrsLocalization (3 orthogonal slabs already in DICOM LPS).
    vml = get_value(visu_pars, 'VisuMrsLocalization')
    if vml is not None and len(vml) >= 3:
        try:
            sizes = [float(vml[i][0]) for i in range(3)]
            cols = [np.asarray(vml[i][1], dtype=float).reshape(3) for i in range(3)]
            center = np.asarray(vml[0][2], dtype=float).reshape(3)
            R = np.column_stack(cols)
            if np.linalg.det(R) < 0:
                R[:, 2] = -R[:, 2]
            if all(s > 0 for s in sizes):
                aff = np.eye(4)
                aff[:3, :3] = R @ np.diag(sizes)
                aff[:3, 3] = center
                return aff, sizes, True
        except (TypeError, ValueError, IndexError):
            pass

    # Fallback: PVM_VoxArrSize / PVM_VoxArrPosition / PVM_VoxArrGradOrient.
    vsize = get_value(method, 'PVM_VoxArrSize')
    if vsize is not None:
        sizes = [float(x) for x in np.asarray(vsize, dtype=float).reshape(-1, 3)[0]]
        if all(s > 0 for s in sizes):
            vpos = get_value(method, 'PVM_VoxArrPosition')
            center = (np.asarray(vpos, dtype=float).reshape(-1, 3)[0]
                      if vpos is not None else np.zeros(3))
            vgrad = get_value(method, 'PVM_VoxArrGradOrient')
            if vgrad is not None:
                G = np.asarray(vgrad, dtype=float).reshape(-1, 3, 3)[0]
                R = VISU_DICOM_PV_MATRIX @ G.T
                if np.linalg.det(R) < 0:
                    R[:, 2] = -R[:, 2]
            else:
                R = np.eye(3)
            aff = np.eye(4)
            aff[:3, :3] = R @ np.diag(sizes)
            aff[:3, 3] = center
            return aff, sizes, True

    aff, vox = _unlocalized_geometry()
    return aff, vox, False


def _mrs_affine_with_known(
    suffix: str,
    spatial_shape: tuple[int, int, int],
    method=None,
    acqp=None,
    visu_pars=None,
    *,
    subj_type: str | None = None,
    subj_position: str | None = None,
    actual_pose: str | None = None,
) -> tuple[np.ndarray, list[float], bool]:
    """Compute ``(affine_ras, voxel_size_mm, has_geometry)`` for an MRS scan."""
    if suffix == 'mrsi':
        aff_lps, vox, known = _mrsi_affine_lps(spatial_shape, method, visu_pars)
    elif suffix == 'unloc':
        aff_lps, vox = _unlocalized_geometry()
        known = False
    else:
        # svs or mrsref (which shares the parent scan's voxel geometry)
        aff_lps, vox, known = _svs_affine_lps(method, visu_pars)

    if not known:
        return aff_lps, vox, False

    decl_pos = (
        subj_position
        or get_value(visu_pars, 'VisuSubjectPosition')
        or get_value(acqp, 'ACQ_patient_pos')
    )
    decl_type = subj_type or get_value(visu_pars, 'VisuSubjectType')
    aff_ras = AffineAnalyzer._correct_orientation(aff_lps, decl_pos, decl_type, actual_pose)
    return aff_ras, vox, True


def build_mrs_affine(
    suffix: str,
    spatial_shape: tuple[int, int, int],
    method=None,
    acqp=None,
    visu_pars=None,
    *,
    subj_type: str | None = None,
    subj_position: str | None = None,
    actual_pose: str | None = None,
) -> tuple[np.ndarray, list[float]]:
    """Compute the NIfTI RAS 4x4 affine and voxel size (mm) for an MRS scan."""
    aff_ras, vox, _ = _mrs_affine_with_known(
        suffix,
        spatial_shape,
        method=method,
        acqp=acqp,
        visu_pars=visu_pars,
        subj_type=subj_type,
        subj_position=subj_position,
        actual_pose=actual_pose,
    )
    return aff_ras, vox


def _pulse_sequence_type(method=None, acqp=None, visu_pars=None) -> str | None:
    vlt = get_value(visu_pars, 'VisuMrsLocalizationTechnique')
    if vlt is not None:
        mapped = _VLT_MAP.get(str(vlt).strip().upper())
        if mapped:
            return mapped
    method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '').strip()
    if not method_name:
        return None
    short = method_name.split(':')[-1]
    return short or None


def _echo_time_s(method=None, acqp=None, visu_pars=None) -> float | None:
    method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '')
    # For EPSI, PVM_EchoTime is the EPI echo spacing (0.48 ms) while EchoTime is the spin-echo TE.
    order = (
        ((method, 'EchoTime'), (method, 'PVM_EchoTime'), (visu_pars, 'VisuAcqEchoTime'))
        if re.search('epsi', method_name, re.IGNORECASE)
        else ((method, 'PVM_EchoTime'), (method, 'EchoTime'), (visu_pars, 'VisuAcqEchoTime'))
    )
    for params, key in order:
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val / 1000.0
    # Unlocalized pulse-acquire (NSPECT/SINGLEPULSE) has no spin echo; use pre-scan delay DE (µs).
    de_us = _positive_float(get_value(acqp, 'DE'))
    if de_us is not None:
        return de_us / 1e6
    return None


def _repetition_time_s(method=None, acqp=None, visu_pars=None) -> float | None:
    for params, key in (
        (method, 'PVM_RepetitionTime'),
        (visu_pars, 'VisuAcqRepetitionTime'),
        (acqp, 'ACQ_repetition_time'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val / 1000.0
    return None


def _mixing_time_s(method=None) -> float | None:
    for key in ('StTM', 'PVM_MixingTime', 'TM'):
        val = _positive_float(get_value(method, key))
        if val is not None:
            return val / 1000.0
    return None


def _flip_angle_deg(method=None, acqp=None, visu_pars=None) -> float | None:
    for params, key in (
        (visu_pars, 'VisuAcqFlipAngle'),
        (acqp, 'ACQ_flip_angle'),
        (method, 'PVM_ExcPulseAngle'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None and val <= 360.0:
            return val
    exc = get_value(method, 'ExcPulse1')
    if exc is not None:
        try:
            row = exc[0] if isinstance(exc[0], (list, tuple)) or hasattr(exc[0], '__array__') else exc
            val = _positive_float(row[2])
            if val is not None and val <= 360.0:
                return val
        except (TypeError, IndexError):
            pass
    return None


def _magnetic_field_strength_t(freq_mhz: float | None, nuc: str, visu_pars=None) -> float | None:
    direct = _positive_float(get_value(visu_pars, 'VisuMagneticFieldStrength'))
    if direct is not None:
        return direct
    if freq_mhz is None:
        return None
    gamma = _GAMMA_MHZ_PER_T.get(nuc.upper())
    if gamma:
        return round(freq_mhz / gamma, 4)
    return None


def build_mrs_metadata(
    suffix: str,
    data_shape: tuple[int, ...],
    dim_tags: list[str],
    affine: np.ndarray,
    voxel_size_mm: list[float],
    method=None,
    acqp=None,
    visu_pars=None,
    *,
    is_ref: bool = False,
    source_name: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build synchronized ``(bids_sidecar, nifti_mrs_extension)`` dictionaries.

    Guarantees that ``ResonantNucleus`` and ``SpectrometerFrequency`` are
    identical between the NIfTI-MRS extension and BIDS JSON sidecar
    (``MRS_NIFTI_CONSISTENCY``), and ``MatrixSize == dim[1:4]`` for MRSI
    (``MRS_MATRIX_SIZE``).
    """
    nuc = nucleus_label(method, acqp, visu_pars)
    freq_mhz = _transmitter_freq_mhz(method, acqp, visu_pars)
    sw_hz = _spectral_width_hz(method, acqp, visu_pars)
    te_s = _echo_time_s(method, acqp, visu_pars)
    tr_s = _repetition_time_s(method, acqp, visu_pars)
    tm_s = _mixing_time_s(method)
    fa_deg = _flip_angle_deg(method, acqp, visu_pars)
    b0_t = _magnetic_field_strength_t(freq_mhz, nuc, visu_pars)

    sidecar: dict[str, Any] = {}
    ext: dict[str, Any] = {}

    # Core required fields (synchronized between sidecar and NIfTI-MRS extension).
    sidecar['ResonantNucleus'] = [nuc]
    ext['ResonantNucleus'] = [nuc]
    if freq_mhz is not None:
        sidecar['SpectrometerFrequency'] = [float(freq_mhz)]
        ext['SpectrometerFrequency'] = [float(freq_mhz)]
    if sw_hz is not None:
        sidecar['SpectralWidth'] = float(sw_hz)
    if te_s is not None:
        sidecar['EchoTime'] = float(te_s)
        ext['EchoTime'] = float(te_s)
    if tr_s is not None:
        sidecar['RepetitionTime'] = float(tr_s)
        ext['RepetitionTime'] = float(tr_s)
    if tm_s is not None:
        sidecar['MixingTime'] = float(tm_s)
        ext['MixingTime'] = float(tm_s)
    if fa_deg is not None:
        sidecar['FlipAngle'] = float(fa_deg)
        ext['ExcitationFlipAngle'] = float(fa_deg)

    sidecar['NumberOfSpectralPoints'] = int(data_shape[3])

    # Hardware & institution metadata
    manufacturer = (
        get_value(visu_pars, 'VisuManufacturer')
        or get_value(acqp, 'ORIGIN')
        or 'Bruker BioSpin MRI GmbH'
    )
    sidecar['Manufacturer'] = str(manufacturer)
    ext['Manufacturer'] = str(manufacturer)

    for key, cands in (
        ('ManufacturersModelName', ((visu_pars, 'VisuSystemOrderNumber'), (acqp, 'ACQ_station'))),
        ('StationName', ((visu_pars, 'VisuStation'), (acqp, 'ACQ_station'))),
        ('InstitutionName', ((visu_pars, 'VisuInstitution'), (acqp, 'ACQ_institution'))),
        ('SoftwareVersions', ((visu_pars, 'VisuCreatorVersion'), (acqp, 'ACQ_sw_version'))),
        ('ReceiveCoilName', ((visu_pars, 'VisuCoilReceiveName'),)),
    ):
        for params, pkey in cands:
            val = _first_scalar(get_value(params, pkey))
            if val is not None and str(val).strip():
                sidecar[key] = str(val).strip()
                break
    if b0_t is not None:
        sidecar['MagneticFieldStrength'] = float(b0_t)
        ext['MagneticFieldStrength'] = float(b0_t)

    # Sequence & localization metadata
    pst = _pulse_sequence_type(method, acqp, visu_pars)
    if pst:
        sidecar['PulseSequenceType'] = pst
        ext['SequenceName'] = pst
    method_name = get_value(method, 'Method') or get_value(acqp, 'ACQ_method')
    if method_name:
        sidecar['SequenceName'] = str(method_name)

    scan_seq_map = {'svs': 'SVS', 'mrsi': 'MRSI', 'unloc': 'Unlocalized MRS'}
    if suffix in scan_seq_map:
        sidecar['ScanningSequence'] = scan_seq_map[suffix]
    elif suffix == 'mrsref':
        parent_suffix = classify_mrs(method, acqp, visu_pars, is_ref=False)
        sidecar['ScanningSequence'] = scan_seq_map.get(parent_suffix, 'SVS')

    if (suffix != 'unloc'
            and len(voxel_size_mm) == 3
            and all(v > 0 for v in voxel_size_mm)
            and not all(v == UNLOCALIZED_VOXEL_MM for v in voxel_size_mm)):
        sidecar['AcquisitionVoxelSize'] = [float(v) for v in voxel_size_mm]

    # NumberOfTransients (recommended for svs and unloc): total single applications
    # of the pulse sequence (averages * stored repetitions).
    if suffix in ('svs', 'unloc', 'mrsref'):
        if is_ref:
            n_tr = _first_scalar(get_value(method, 'PVM_RefScanNA')) or 1
        else:
            na = _first_scalar(get_value(method, 'PVM_NAverages')) or _first_scalar(get_value(acqp, 'NA'))
            nr = _first_scalar(get_value(method, 'PVM_NRepetitions')) or _first_scalar(get_value(acqp, 'NR')) or 1
            if na is not None:
                try:
                    n_tr = int(na) * max(int(nr), 1)
                except (TypeError, ValueError):
                    n_tr = None
            else:
                n_tr = None
        if n_tr is not None:
            try:
                n_int = int(n_tr)
                if n_int >= 1:
                    sidecar['NumberOfTransients'] = n_int
            except (TypeError, ValueError):
                pass

    # Water suppression & OVS
    if is_ref:
        sidecar['WaterSuppression'] = False
        ext['WaterSuppressed'] = False
    else:
        ws_on = str(get_value(method, 'PVM_WsOnOff') or '').strip()
        ws_mode = str(get_value(method, 'PVM_WsMode') or '').strip()
        if ws_on:
            is_ws = (ws_on == 'On') and (ws_mode != 'NO_SUPPRESSION')
            sidecar['WaterSuppression'] = is_ws
            ext['WaterSuppressed'] = is_ws
            if is_ws and ws_mode:
                sidecar['WaterSuppressionTechnique'] = ws_mode

    ovs_on = get_value(method, 'PVM_OvsOnOff')
    if ovs_on is not None:
        sidecar['OuterVolumeSuppression'] = (str(ovs_on).strip() == 'On')

    # Chemical shift reference / offset (synchronized with NIfTI-MRS SpecFreqChemShift)
    cs_ref = _first_scalar(get_value(visu_pars, 'VisuMrsChemicalShiftReference'))
    if cs_ref is not None:
        try:
            cs_ref_f = float(cs_ref)
            sidecar['ChemicalShiftReference'] = cs_ref_f
            ext['SpecFreqChemShift'] = cs_ref_f
        except (TypeError, ValueError):
            pass
    cs_off = _first_scalar(get_value(method, 'PVM_SpecOffsetppm'))
    if cs_off is not None:
        try:
            sidecar['ChemicalShiftOffset'] = float(cs_off)
        except (TypeError, ValueError):
            pass

    # MRSI-specific recommended fields
    if suffix == 'mrsi':
        nx, ny, nz = int(data_shape[0]), int(data_shape[1]), int(data_shape[2])
        sidecar['MatrixSize'] = [nx, ny, nz]
        sidecar['MRAcquisitionType'] = '3D' if nz > 1 else '2D'
        sidecar['VolumeAffineMatrix'] = [[float(x) for x in row] for row in affine]
        sidecar['EncodingTechnique'] = (
            'EPSI' if re.search('epsi', str(method_name or ''), re.IGNORECASE) else 'Cartesian'
        )

    # NIfTI-MRS higher-dimension tags (dim_5, dim_6, dim_7)
    for idx, tag in enumerate(dim_tags[:3], start=5):
        ext[f'dim_{idx}'] = tag

    ext['ConversionMethod'] = 'pvraw'
    if source_name:
        ext['OriginalFile'] = [str(source_name)]

    return sidecar, ext


def build_nifti_mrs(
    source_path,
    *,
    suffix: str | None = None,
    method=None,
    acqp=None,
    reco=None,
    visu_pars=None,
    subj_type: str | None = None,
    subj_position: str | None = None,
    actual_pose: str | None = None,
    is_ref: bool = False,
    remove_group_delay: bool = True,
) -> tuple[nib.Nifti2Image, dict[str, Any]]:
    """Build a NIfTI-MRS ``Nifti2Image`` and BIDS JSON sidecar from a Bruker MRS file."""
    data, dim_tags, ds = load_mrs_data(
        source_path,
        suffix=suffix,
        method=method,
        acqp=acqp,
        reco=reco,
        visu_pars=visu_pars,
        remove_group_delay=remove_group_delay,
    )
    method = ds.parameters.get('method') or method
    acqp = ds.parameters.get('acqp') or acqp
    if suffix is None:
        suffix = classify_mrs(method, acqp, visu_pars, is_ref=is_ref)

    affine, vox, has_geometry = _mrs_affine_with_known(
        suffix,
        (data.shape[0], data.shape[1], data.shape[2]),
        method=method,
        acqp=acqp,
        visu_pars=visu_pars,
        subj_type=subj_type,
        subj_position=subj_position,
        actual_pose=actual_pose,
    )
    sidecar, ext = build_mrs_metadata(
        suffix,
        data.shape,
        dim_tags,
        affine,
        vox,
        method=method,
        acqp=acqp,
        visu_pars=visu_pars,
        is_ref=is_ref,
        source_name=getattr(source_path, 'name', str(source_path)),
    )

    sw_hz = sidecar.get('SpectralWidth')
    dwell_s = (1.0 / sw_hz) if (sw_hz and sw_hz > 0) else 1.0

    img = nib.Nifti2Image(data, affine)
    img.header['intent_name'] = NIFTI_MRS_INTENT_NAME
    img.header.set_xyzt_units('mm', 'sec')
    zooms = [float(vox[0]), float(vox[1]), float(vox[2]), float(dwell_s)] + [1.0] * (data.ndim - 4)
    img.header.set_zooms(tuple(zooms))
    xform_code = 1 if has_geometry else 0
    img.set_sform(affine, code=xform_code)
    img.set_qform(affine, code=xform_code)

    ext_bytes = json.dumps(ext, sort_keys=True).encode('utf-8')
    img.header.extensions.append(nib.nifti1.Nifti1Extension(NIFTI_MRS_ECODE, ext_bytes))

    return img, sidecar
