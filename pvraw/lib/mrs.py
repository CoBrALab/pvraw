"""BIDS-MRS and NIfTI-MRS conversion for Bruker spectroscopy scans.

Handles ParaVision 5.1 through PV360 spectroscopy datasets across all
supported Bruker binary sources (FILE_FORMAT.md §§3.1–3.5, 4.2, 5.3, 7.12, 10.2, 12):

1. PV360 3.0+ processed FIDs: ``pdata/<n>/fid_proc.64`` (plus optional water
   reference ``pdata/<n>/fid_refscan.64`` -> BIDS ``_mrsref``).
2. PV360 3.0+ TopSpin exports: ``pv2tsdata/<n>/ser`` or ``fid``.
3. Pre-PV360 3.0 spectroscopy (PV5.1–PV7 and PV360 1.0–2.x): ``fid`` or ``ser``
   (plus ``fid.refscan``, which requires a ``brukerapi`` release carrying
   isi-nmr/brukerapi-python#236; on ``brukerapi==0.5.0``, ``find_mrs_sources``
   emits a warning when an existing ``fid.refscan`` cannot be read).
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

#: Magnet-to-ParaVision-subject rotation matrices (``subject = M_pos @ magnet``,
#: ``GTB_ObjPosMatrix`` in ``PvGeoTools.h``, FILE_FORMAT.md §12).
_M_POS: dict[str, np.ndarray] = {
    'Head_Supine': np.array([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]]),
    'Head_Prone': np.array([[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]),
    'Head_Left': np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]]),
    'Head_Right': np.array([[0.0, -1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, -1.0]]),
    'Foot_Supine': np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
    'Foot_Prone': np.array([[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]]),
    'Foot_Left': np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
    'Foot_Right': np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
}
for _pos_key in list(_M_POS):
    if _pos_key.startswith('Foot_'):
        _M_POS['Tail_' + _pos_key[5:]] = _M_POS[_pos_key]

_NON_CARTESIAN_METHOD_RE = re.compile(r'spiral|radial|rosette|concentric', re.IGNORECASE)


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
    3. ``fid`` or ``ser`` in the scan root (pre-PV360 3.0 spectroscopy)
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

    # 3. Pre-PV360 3.0 scan-level fid / ser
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


def nucleus_label(method=None, acqp=None, visu_pars=None, acqus=None) -> str:
    """Extract an uppercase NIfTI-MRS/BIDS nucleus string (e.g. ``'1H'``, ``'23NA'``, ``'129XE'``)."""
    for params, key in (
        (visu_pars, 'VisuMrsResonantNuclei'),
        (method, 'PVM_Nucleus1'),
        (method, 'PVM_Nucleus1Enum'),
        (acqp, 'NUC1'),
        (acqus, 'NUC1'),
        (visu_pars, 'VisuAcqImagedNucleus'),
    ):
        val = _first_scalar(get_value(params, key))
        if val is None:
            continue
        cleaned = re.sub(r'[^0-9A-Za-z]', '', str(val).strip())
        if cleaned and cleaned.lower() not in ('off', 'none', 'unknown'):
            return cleaned.upper()
    return '1H'


def _extract_job0(acqp):
    """Return the first ``ACQ_jobs`` struct row as a list, or ``None``."""
    jobs = get_value(acqp, 'ACQ_jobs')
    if jobs is None:
        return None
    if isinstance(jobs, (list, tuple)) or hasattr(jobs, '__array__'):
        if len(jobs) == 0:
            return None
        first = jobs[0]
        if isinstance(first, (list, tuple)) or hasattr(first, '__array__'):
            return list(first)
        return list(jobs)
    return None


def _is_pv360(acqp) -> bool:
    """True when ``acqp`` indicates a ParaVision 360 acquisition."""
    if acqp is None:
        return False
    if get_value(acqp, 'ACQ_GradientMatrix') is not None:
        return True
    sw = str(get_value(acqp, 'ACQ_sw_version') or '')
    if '360' in sw:
        return True
    job0 = _extract_job0(acqp)
    return job0 is not None and len(job0) >= 9


def _is_pv7_or_360(acqp) -> bool:
    """True when ``acqp`` indicates ParaVision 7.x or ParaVision 360."""
    if _is_pv360(acqp):
        return True
    sw = str(get_value(acqp, 'ACQ_sw_version') or '')
    return bool(re.search(r'PV[\s_-]*7', sw, re.IGNORECASE))


def group_delay_points(method=None, acqp=None, acqus=None) -> float:
    """Digital-filter group delay in complex spectral points, or 0.0 if compensated/absent.

    Respects Bruker's compensation flags (FILE_FORMAT.md §§3.3, 5.3):
    - Negative ``ACQ_scan_shift`` (PV5.1–PV7, e.g. CPMG/EPSI) means the hardware
      already shifted out the group delay.
    - Negative ``ACQ_jobs[0].scanShift`` (PV6/PV7 8-field active job, index 6)
      means job-level acquisition shift already compensated the group delay.
    - ``ACQ_RxFilterInfo[0][0] == 0.0`` (PV360 ``compensateGrpDelay=True``)
      explicitly reports zero remaining group delay and does not fall through
      to ``PVM_DigShift``.
    - TopSpin ``acqus.GRPDLY`` is consulted for standalone TopSpin ``ser``/``fid``.
    """
    # 1. PV5.1–PV7 hardware scan shift (< 0 means delay already compensated).
    scan_shift = _first_scalar(get_value(acqp, 'ACQ_scan_shift'))
    if scan_shift is not None:
        try:
            if int(float(scan_shift)) < 0:
                return 0.0
        except (TypeError, ValueError):
            pass

    # 2. PV6/PV7 8-field ACQ_jobs[0]: [0]=scanSize (>0 active), [6]=scanShift (<0 compensated).
    job0 = _extract_job0(acqp)
    if job0 is not None and len(job0) == 8:
        try:
            if int(float(job0[0])) > 0 and int(float(job0[6])) < 0:
                return 0.0
        except (TypeError, ValueError):
            pass

    # 3. PV5.1–PV7 acqp GRPDLY (> 0; PV360 writes sentinel -1).
    grpdly = _first_scalar(get_value(acqp, 'GRPDLY'))
    if grpdly is not None:
        try:
            g = float(grpdly)
            if np.isfinite(g) and g > 0:
                return g
        except (TypeError, ValueError):
            pass

    # 4. PV360 ACQ_RxFilterInfo[0][0]: remaining uncompensated group delay (>= 0).
    #    An explicit 0.0 means compensateGrpDelay=True and MUST return 0.0 directly.
    rx_info = get_value(acqp, 'ACQ_RxFilterInfo')
    if rx_info is not None:
        try:
            first = rx_info[0]
            g = float(first[0] if isinstance(first, (list, tuple)) or hasattr(first, '__array__') else first)
            if np.isfinite(g) and g >= 0:
                return g
        except (TypeError, ValueError, IndexError):
            pass

    # 5. TopSpin acqus GRPDLY (for standalone TopSpin ser/fid without acqp).
    acqus_grpdly = _first_scalar(get_value(acqus, 'GRPDLY'))
    if acqus_grpdly is not None:
        try:
            g = float(acqus_grpdly)
            if np.isfinite(g) and g > 0:
                return g
        except (TypeError, ValueError):
            pass

    # 6. Method PVM_DigShift fallback.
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


def _spectral_width_hz(method=None, acqp=None, visu_pars=None, acqus=None) -> float | None:
    for params, key in (
        (visu_pars, 'VisuMrsSpectralWidth'),
        (method, 'PVM_SpecSWH'),
        (method, 'SpecBand'),
        (method, 'PVM_DigSw'),
        (acqp, 'SW_h'),
        (acqus, 'SW_h'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val
    job0 = _extract_job0(acqp)
    if job0 is not None and len(job0) > 5:
        try:
            if int(float(job0[0])) > 0:
                val = _positive_float(job0[5])
                if val is not None:
                    return val
        except (TypeError, ValueError):
            pass
    # Fallback to real-sample dwell time (µs): complex SW_h = 1e6 / (2 * dwell_us)
    dwell_us = _positive_float(get_value(method, 'PVM_SpecDwellTime'))
    if dwell_us is not None:
        return 1e6 / (2.0 * dwell_us)
    return None


def _transmitter_freq_mhz(method=None, acqp=None, visu_pars=None, acqus=None) -> float | None:
    for params, key in (
        (visu_pars, 'VisuMrsTransmitterFreq'),
        (acqp, 'SFO1'),
        (acqp, 'BF1'),
        (acqus, 'SFO1'),
        (acqus, 'BF1'),
        (method, 'PVM_FrqWork'),
        (method, 'PVM_FrqRef'),
    ):
        val = _positive_float(get_value(params, key))
        if val is not None:
            return val
    return None


def _acq_spatial_transposition_pair(
    reco,
    spatial_ndim: int,
    acqp=None,
    visu_pars=None,
) -> tuple[int, int] | None:
    """Return the 0-based spatial axis pair ``(sa, sb)`` swapped by ``RECO_transposition``.

    Follows FILE_FORMAT.md §6.9: for ``ACQ_dim = d``, value ``0 < v < d``
    transposes 0-based acquisition axes ``(v - 1, v)``, and ``v == d``
    transposes ``(0, d - 1)``. Only swaps between two spatial axes are applied
    to NIfTI-MRS spatial dimensions ``(X, Y[, Z])``.
    """
    if spatial_ndim < 2 or reco is None:
        return None
    transp = get_value(reco, 'RECO_transposition')
    if transp is None:
        return None
    t0 = int(_first_scalar(transp) or 0)
    if t0 <= 0:
        return None

    desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc') or _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
    d = spatial_ndim + 1
    if len(desc) == d and desc.count('spatial') == spatial_ndim:
        spat_acq = [i for i, tok in enumerate(desc) if tok == 'spatial']
    else:
        # Standard CSI layout: axis 0 is spectroscopic, axes 1..spatial_ndim are spatial.
        spat_acq = list(range(1, d))

    if t0 > d:
        return None
    pair = (t0 - 1, t0) if t0 < d else (0, d - 1)
    if pair[0] in spat_acq and pair[1] in spat_acq:
        return (spat_acq.index(pair[0]), spat_acq.index(pair[1]))
    return None


def _transpose_csi_spatial(
    arr: np.ndarray,
    reco,
    visu_pars,
    spatial_ndim: int,
    acqp=None,
) -> np.ndarray:
    """Match 2D/3D CSI spatial axes ``(X, Y[, Z])`` to ``RECO_transposition``."""
    pair = _acq_spatial_transposition_pair(reco, spatial_ndim, acqp=acqp, visu_pars=visu_pars)
    if pair is not None:
        return np.swapaxes(arr, pair[0], pair[1])
    return arr


def _reco_spatial_needs_ft(reco, acqp=None, visu_pars=None) -> bool | None:
    """Inspect ``RECO_ft_mode`` on spatial axes: True if FT needed, False if all NO_FT, else None."""
    ft_mode = get_value(reco, 'RECO_ft_mode')
    if ft_mode is None:
        return None
    modes = [str(m).strip().upper() for m in np.atleast_1d(ft_mode).reshape(-1)]
    if len(modes) < 2:
        return None
    desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc') or _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
    if len(desc) == len(modes) and 'spatial' in desc:
        spat_modes = [modes[i] for i, tok in enumerate(desc) if tok == 'spatial']
    else:
        spat_modes = modes[1:]
    if not spat_modes:
        return None
    return any(m != 'NO_FT' for m in spat_modes)


def _is_spatial_kspace(
    ds_type: str,
    source_path=None,
    method=None,
    acqp=None,
    reco=None,
    visu_pars=None,
) -> bool:
    """True when an MRSI binary stores spatial k-space rather than image-space FIDs.

    Follows FILE_FORMAT.md §§3.1–3.5:
    - ``fid_proc.64`` / ``fid_refscan.64`` and ``pv2tsdata/<n>/ser`` are always
      already spatially reconstructed.
    - ``rawdata.job0`` is always raw spatial k-space.
    - Pre-PV360 3.0 ``fid`` for CSI is already spatially reconstructed when paired
      with a sibling ``rawdata.job0`` (PV6/PV7 and PV360 1.0–2.x job-based CSI
      predecessor of ``fid_proc.64``), and is spatial k-space when no
      ``rawdata.job0`` exists (PV5.1 CSI, PV6/PV7 EPSI).
    - Scan-root ``ser`` follows ``RECO_ft_mode`` on its spatial axes.
    """
    if ds_type in ('fid_proc', 'fid_refscan'):
        return False
    if ds_type == 'rawdata':
        return True

    parts = getattr(source_path, 'parts', ()) if source_path is not None else ()
    path_str = str(source_path).replace('\\', '/') if source_path is not None else ''
    if 'pv2tsdata' in parts or '/pv2tsdata/' in path_str:
        return False

    method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '')
    acq_desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc')
    is_epsi = bool(re.search('epsi', method_name, re.IGNORECASE)) or (
        len(acq_desc) >= 2 and acq_desc[0] == 'spatial' and 'spectroscopic' in acq_desc[1:]
    )

    if ds_type == 'fid':
        if is_epsi:
            return True
        if source_path is not None:
            parent = getattr(source_path, 'parent', None)
            if parent is not None and (parent / 'rawdata.job0').is_file():
                return False
        ft_needed = _reco_spatial_needs_ft(reco, acqp=acqp, visu_pars=visu_pars)
        return ft_needed is not False

    if ds_type == 'ser':
        ft_needed = _reco_spatial_needs_ft(reco, acqp=acqp, visu_pars=visu_pars)
        if ft_needed is not None:
            return ft_needed
        # Scan-root ser without reco: PV5.1 CSI exports with CSITotalMatrix are k-space.
        return get_value(method, 'CSITotalMatrix') is not None

    return False


def _reorder_kspace_axis(arr: np.ndarray, axis: int, steps) -> np.ndarray:
    """Reorder k-space along ``axis`` from acquisition order to ascending k-index."""
    if steps is None:
        return arr
    st = np.atleast_1d(np.asarray(steps, dtype=int)).reshape(-1)
    n = arr.shape[axis]
    if st.size != n or np.unique(st).size != n:
        return arr
    order = np.argsort(st)
    if np.array_equal(order, np.arange(n)):
        return arr
    return np.take(arr, order, axis=axis)


def _spatial_rotations(
    n_spat: int,
    *,
    reco=None,
    method=None,
    acqp=None,
    visu_pars=None,
    is_epsi: bool = False,
) -> tuple[float, ...]:
    """Return per-axis fractional FOV shift ``r_i`` (default 0.5) for spatial k-space IFFT.

    ParaVision aligns voxel index ``r_i * N_i`` with magnet isocenter
    (``0.5 + offset_i / FOV_i``), placing the planned FOV center at ``N_i / 2`` as
    encoded in ``VisuCorePosition`` (FILE_FORMAT.md §§6.7, 12).
    """
    rot = get_value(reco, 'RECO_rotate')
    if rot is not None:
        try:
            rot_arr = np.asarray(rot, dtype=float)
            # FILE_FORMAT.md §6.7: RECO_rotate is 2-D [direction][nRotations].
            if rot_arr.ndim == 2 and rot_arr.shape[1] > 0:
                vals = [float(rot_arr[i, 0]) for i in range(rot_arr.shape[0])]
            else:
                vals = [float(x) for x in rot_arr.reshape(-1)]
            desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc') or _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
            spat_vals: list[float] | None = None
            if len(desc) == len(vals) and desc.count('spatial') == n_spat:
                spat_vals = [vals[i] for i, tok in enumerate(desc) if tok == 'spatial']
            elif is_epsi and len(vals) >= n_spat + 1:
                spat_vals = [vals[0], *vals[2:1 + n_spat]]
            elif len(vals) >= n_spat + 1:
                spat_vals = vals[1:1 + n_spat]
            elif len(vals) == n_spat:
                spat_vals = vals
            if spat_vals is not None and len(spat_vals) == n_spat and all(np.isfinite(v) for v in spat_vals):
                return tuple(spat_vals)
        except (TypeError, ValueError, IndexError):
            pass

    # Fallback when RECO_rotate is absent on phase-encoded CSI (e.g. direct
    # rawdata.job0 / ser load without reco): derive 0.5 + offset / FOV for the
    # two in-plane axes so image voxels still align with VisuCorePosition.
    if not is_epsi:
        fov = get_value(method, 'PVM_Fov')
        if fov is None:
            acq_fov = get_value(acqp, 'ACQ_fov')
            if acq_fov is not None:
                fov = np.asarray(acq_fov, dtype=float) * 10.0
        if fov is not None:
            try:
                fov_arr = np.atleast_1d(np.asarray(fov, dtype=float)).reshape(-1)
                off_pairs = (
                    ('PVM_SPackArrReadOffset', 'ACQ_read_offset'),
                    ('PVM_SPackArrPhase1Offset', 'ACQ_phase1_offset'),
                )
                rots = [0.5] * n_spat
                for idx, (mkey, akey) in enumerate(off_pairs):
                    if idx >= n_spat or idx >= fov_arr.size:
                        break
                    f_val = float(fov_arr[idx])
                    if not (np.isfinite(f_val) and f_val > 0):
                        continue
                    off = _first_scalar(get_value(method, mkey))
                    if off is None:
                        off = _first_scalar(get_value(acqp, akey))
                    if off is not None:
                        off_f = float(off)
                        if np.isfinite(off_f):
                            rots[idx] = 0.5 + off_f / f_val
                return tuple(rots)
            except (TypeError, ValueError):
                pass

    return (0.5,) * n_spat


def _spatial_ifft(
    arr: np.ndarray,
    axes: tuple[int, ...],
    rotations: tuple[float, ...] | None = None,
) -> np.ndarray:
    """Spatial inverse FFT from Bruker k-space to image space aligned with ``VisuCorePosition``.

    Applies the linear k-space phase ``exp(-2j * pi * k * r_i)`` along each
    spatial axis before unshifted ``ifftn``, where ``r_i`` is ``RECO_rotate``
    (default ``0.5``). This shifts voxel index ``r_i * N_i`` to magnet
    isocenter and places the planned FOV center at ``N_i / 2`` (covering both
    the half-voxel shift for odd ``N_i`` and the planned in-plane FOV offset
    from ``RECO_rotate``).
    """
    rots = rotations if (rotations is not None and len(rotations) == len(axes)) else (0.5,) * len(axes)
    work = np.fft.ifftshift(arr, axes=axes)
    for ax, rot in zip(axes, rots):
        n = work.shape[ax]
        k = np.fft.ifftshift(np.arange(n, dtype=np.float64) - (n // 2))
        phase = np.exp(-2j * np.pi * k * float(rot))
        shape = [1] * work.ndim
        shape[ax] = n
        work = work * phase.reshape(shape)
    return np.fft.ifftn(work, axes=axes)


def _reconstruct_cartesian_kspace(
    arr: np.ndarray,
    spat_axes: tuple[int, ...],
    method=None,
    *,
    is_epsi: bool = False,
    spec_axis: int = 3,
    reco=None,
    acqp=None,
    visu_pars=None,
) -> np.ndarray:
    """Reorder k-space encoding steps and transform spatial axes to image space."""
    work = arr
    if is_epsi:
        # Bipolar EPSI alternates readout gradient polarity between even and odd echoes.
        even_g = _first_scalar(get_value(method, 'PVM_EpiReadEvenGrad'))
        odd_g = _first_scalar(get_value(method, 'PVM_EpiReadOddGrad'))
        is_bipolar = (
            even_g is not None and odd_g is not None and float(even_g) * float(odd_g) < 0
        )
        if is_bipolar and len(spat_axes) >= 2:
            n_shots = max(int(_first_scalar(get_value(method, 'PVM_EpiNShots')) or 1), 1)
            n_t = work.shape[spec_axis]
            odd_mask = ((np.arange(n_t) // n_shots) % 2) == 1
            if np.any(odd_mask) and np.any(~odd_mask):
                kx_ax = spat_axes[0]
                work = np.array(work, copy=True)
                # Move kx to axis 0 and t to axis 1 temporarily for clean indexing.
                other = [i for i in range(work.ndim) if i not in (kx_ax, spec_axis)]
                perm = [kx_ax, spec_axis, *other]
                inv_perm = np.argsort(perm)
                tmp = np.transpose(work, perm)
                sum_axes = tuple(range(1, tmp.ndim))
                even_prof = np.sqrt(np.sum(np.abs(tmp[:, ~odd_mask]) ** 2, axis=sum_axes))
                odd_rev = tmp[::-1, odd_mask]
                odd_prof = np.sqrt(np.sum(np.abs(odd_rev) ** 2, axis=sum_axes))
                shift = int(np.argmax(even_prof) - np.argmax(odd_prof))
                if shift != 0:
                    odd_rev = np.roll(odd_rev, shift, axis=0)
                tmp[:, odd_mask] = odd_rev
                work = np.transpose(tmp, inv_perm)
        # Reorder phase-encode axes (PVM_EncSteps1, PVM_EncSteps2) for EPSI.
        for idx, ax in enumerate(spat_axes[1:], start=1):
            work = _reorder_kspace_axis(work, ax, get_value(method, f'PVM_EncSteps{idx}'))
    else:
        # CSI uses 0-based PVM_EncSteps0/1/2 when PVM_EncSteps0 is present, else 1-based 1/2/3.
        has_zero = get_value(method, 'PVM_EncSteps0') is not None
        step_keys = (
            ('PVM_EncSteps0', 'PVM_EncSteps1', 'PVM_EncSteps2')
            if has_zero
            else ('PVM_EncSteps1', 'PVM_EncSteps2', 'PVM_EncSteps3')
        )
        for ax, key in zip(spat_axes, step_keys):
            work = _reorder_kspace_axis(work, ax, get_value(method, key))

    rotations = _spatial_rotations(
        len(spat_axes),
        reco=reco,
        method=method,
        acqp=acqp,
        visu_pars=visu_pars,
        is_epsi=is_epsi,
    )
    return _spatial_ifft(work, axes=spat_axes, rotations=rotations)


def _check_mrsi_kspace_reconstructible(method, acqp, n_scan: int) -> tuple[tuple[int, ...], int]:
    """Validate that raw MRSI k-space can be reconstructed by Cartesian FFT.

    Returns ``(grid_shape, n_rep)`` or raises ``ValueError`` for non-Cartesian,
    compressed-sensing, parallel-accelerated, weighted, or incomplete k-space.
    """
    method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '')
    if _NON_CARTESIAN_METHOD_RE.search(method_name):
        raise ValueError(
            f'Cannot FFT-reconstruct non-Cartesian raw MRSI k-space ({method_name}); '
            'provide reconstructed fid_proc.64 instead.')
    if str(get_value(method, 'SpiralEncOrder_OnOff') or '').strip().lower() == 'on':
        raise ValueError(
            'Cannot FFT-reconstruct spiral raw MRSI k-space; '
            'provide reconstructed fid_proc.64 instead.')
    if str(get_value(method, 'PVM_EncCS') or '').strip().lower() == 'yes':
        raise ValueError(
            'Cannot FFT-reconstruct compressed-sensing raw MRSI k-space; '
            'provide reconstructed fid_proc.64 instead.')
    for flag in ('PVM_EncGenPpi', 'PVM_EncGenCaipirinha'):
        if str(get_value(method, flag) or '').strip().lower() == 'yes':
            raise ValueError(
                f'Cannot FFT-reconstruct parallel-accelerated ({flag}=Yes) raw MRSI k-space; '
                'provide reconstructed fid_proc.64 instead.')
    accel = _positive_float(get_value(method, 'PVM_EncTotalAccel'))
    if accel is not None and accel > 1.0 + 1e-6:
        raise ValueError(
            f'Cannot FFT-reconstruct accelerated (PVM_EncTotalAccel={accel}) raw MRSI k-space; '
            'provide reconstructed fid_proc.64 instead.')

    mat = get_value(method, 'PVM_Matrix')
    if mat is None:
        raise ValueError(
            'Cannot FFT-reconstruct raw MRSI k-space without PVM_Matrix; '
            'provide reconstructed fid_proc.64 instead.')
    mat_arr = [int(x) for x in np.atleast_1d(np.asarray(mat, dtype=int)).reshape(-1) if int(x) > 0]
    if len(mat_arr) not in (2, 3):
        raise ValueError(
            f'Cannot FFT-reconstruct raw MRSI k-space with PVM_Matrix={mat_arr}; '
            'provide reconstructed fid_proc.64 instead.')

    n_vox = int(np.prod(mat_arr))
    if n_scan == n_vox:
        return tuple(mat_arr), 1

    n_rep_decl = _first_scalar(get_value(method, 'PVM_NRepetitions')) or _first_scalar(get_value(acqp, 'NR'))
    if n_rep_decl is not None:
        try:
            n_rep = int(n_rep_decl)
            if n_rep > 1 and n_scan == n_vox * n_rep:
                return tuple(mat_arr), n_rep
        except (TypeError, ValueError):
            pass

    raise ValueError(
        f'Cannot FFT-reconstruct weighted or incomplete raw MRSI k-space '
        f'(n_scan={n_scan} does not match PVM_Matrix={mat_arr}, n_vox={n_vox}); '
        'provide reconstructed fid_proc.64 instead.')


def _scatter_encgen_kspace(
    arr: np.ndarray,
    grid_shape: tuple[int, ...],
    n_rep: int,
    method,
) -> np.ndarray | None:
    """Scatter ``(n_spec, n_ch, n_scan)`` rawdata onto Cartesian grid via ``PVM_EncGenSteps*``."""
    n_spat = len(grid_shape)
    steps_raw = [get_value(method, f'PVM_EncGenSteps{i}') for i in range(n_spat)]
    if any(s is None for s in steps_raw):
        return None
    n_vox = int(np.prod(grid_shape))
    steps = [np.atleast_1d(np.asarray(s, dtype=int)).reshape(-1) for s in steps_raw]
    if any(st.size != n_vox for st in steps):
        return None
    coords = []
    for st, dim in zip(steps, grid_shape):
        idx = st - int(np.min(st))
        if int(np.max(idx)) >= dim:
            return None
        coords.append(idx)
    if len(set(zip(*coords))) != n_vox:
        return None

    n_spec, n_ch, _ = arr.shape
    if n_rep == 1:
        grid = np.zeros((n_spec, n_ch, *grid_shape), dtype=arr.dtype)
        grid[(slice(None), slice(None), *coords)] = arr
        return grid

    grid = np.zeros((n_spec, n_ch, *grid_shape, n_rep), dtype=arr.dtype)
    for rep in range(n_rep):
        slc = arr[:, :, rep * n_vox:(rep + 1) * n_vox]
        grid[(slice(None), slice(None), *coords, rep)] = slc
    return grid


def _resolve_ser_mrsi_grid(
    n_ind: int,
    method=None,
    visu_pars=None,
    is_kspace: bool = False,
) -> tuple[int, ...] | None:
    """Resolve 2D/3D spatial grid dimensions whose product equals ``n_ind`` for 2D ``ser``."""
    candidates: list[list[int]] = []

    vsize = get_value(visu_pars, 'VisuCoreSize')
    vdesc = _dim_desc_tokens(visu_pars, 'VisuCoreDimDesc')
    if vsize is not None:
        vs = [int(x) for x in np.atleast_1d(np.asarray(vsize, dtype=int)).reshape(-1)]
        spat = [vs[i] for i, d in enumerate(vdesc) if d == 'spatial' and i < len(vs)]
        if len(spat) in (2, 3):
            candidates.append(spat)

    key_order = (
        ('CSITotalMatrix', 'PVM_Matrix', 'CSIRecoMatrix')
        if is_kspace
        else ('CSIRecoMatrix', 'PVM_Matrix', 'CSITotalMatrix')
    )
    for key in key_order:
        val = get_value(method, key)
        if val is not None:
            dims = [int(x) for x in np.atleast_1d(np.asarray(val, dtype=int)).reshape(-1) if int(x) > 0]
            if len(dims) in (2, 3):
                candidates.append(dims)

    for dims in candidates:
        if int(np.prod(dims)) == n_ind:
            return tuple(dims)

    side = round(float(np.sqrt(n_ind)))
    if side * side == n_ind and side > 1:
        return (side, side)
    return None


def _reshape_to_nifti_mrs(
    raw_arr: np.ndarray,
    ds_type: str,
    dim_type: list[str] | None,
    suffix: str,
    method=None,
    acqp=None,
    reco=None,
    visu_pars=None,
    *,
    source_path=None,
    ds_raw: np.ndarray | None = None,
    ds=None,
) -> tuple[np.ndarray, list[str]]:
    """Arrange Bruker complex FID array into NIfTI-MRS ``(X, Y, Z, N_spec[, ...])``.

    For MRSI inputs that are still in spatial k-space (PV5.1 CSI ``fid``/``ser``,
    PV6/PV7 EPSI ``fid``, PV360 ``rawdata.job0``), applies k-space step
    reordering and centered spatial inverse FFT before returning image-space
    voxels. Returns ``(data_nd, extra_dim_tags)`` where
    ``len(extra_dim_tags) == data_nd.ndim - 4``.
    """
    arr = np.asarray(raw_arr, dtype=np.complex128)
    dtypes = [str(d) for d in (dim_type or [])]
    is_kspace = (
        suffix == 'mrsi'
        and _is_spatial_kspace(
            ds_type, source_path=source_path, method=method, acqp=acqp,
            reco=reco, visu_pars=visu_pars,
        )
    )

    if ds_type in ('fid_proc', 'fid_refscan'):
        if arr.ndim == 1:
            return arr.reshape(1, 1, 1, arr.shape[0]), []
        if suffix == 'mrsi':
            if len(dtypes) == arr.ndim:
                spec_ax = 0
                ph_axes = [i for i in range(1, arr.ndim) if dtypes[i].startswith('k_space_encode_step_')]
                sl_axes = [i for i in range(1, arr.ndim) if dtypes[i] == 'slice']
                dyn_axes = [i for i in range(1, arr.ndim) if dtypes[i] == 'repetition' and arr.shape[i] > 1]
                other_axes = [
                    i for i in range(1, arr.ndim)
                    if i not in ph_axes and i not in sl_axes and i not in dyn_axes and arr.shape[i] > 1
                ]
                if len(ph_axes) == 2 and len(sl_axes) == 1:
                    # Multi-slice 2D CSI: (N_spec, nSlices, Nx, Ny[, N_dyn]) -> (Nx, Ny, nSlices, N_spec[, DIM_DYN])
                    keep = [ph_axes[0], ph_axes[1], sl_axes[0], spec_ax, *dyn_axes, *other_axes]
                    dropped = [i for i in range(arr.ndim) if i not in keep]
                    work = np.transpose(arr, keep + dropped)
                    if dropped:
                        work = work[(slice(None),) * len(keep) + (0,) * len(dropped)]
                    work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=2, acqp=acqp)
                    tags = ['DIM_DYN'] * len(dyn_axes) + [f'DIM_USER_{i}' for i in range(len(other_axes))]
                    return work, tags
                if len(ph_axes) == 3:
                    # 3D CSI: (N_spec, Nx, Ny, Nz[, N_dyn]) -> (Nx, Ny, Nz, N_spec[, DIM_DYN])
                    keep = [ph_axes[0], ph_axes[1], ph_axes[2], spec_ax, *dyn_axes, *other_axes]
                    dropped = [i for i in range(arr.ndim) if i not in keep]
                    work = np.transpose(arr, keep + dropped)
                    if dropped:
                        work = work[(slice(None),) * len(keep) + (0,) * len(dropped)]
                    work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=3, acqp=acqp)
                    tags = ['DIM_DYN'] * len(dyn_axes) + [f'DIM_USER_{i}' for i in range(len(other_axes))]
                    return work, tags
                if len(ph_axes) == 2:
                    # Single-slice 2D CSI: (N_spec, Nx, Ny[, N_dyn]) -> (Nx, Ny, 1, N_spec[, DIM_DYN])
                    keep = [ph_axes[0], ph_axes[1], spec_ax, *dyn_axes, *other_axes]
                    dropped = [i for i in range(arr.ndim) if i not in keep]
                    work = np.transpose(arr, keep + dropped)
                    if dropped:
                        work = work[(slice(None),) * len(keep) + (0,) * len(dropped)]
                    work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=2, acqp=acqp)
                    work = np.expand_dims(work, axis=2)
                    tags = ['DIM_DYN'] * len(dyn_axes) + [f'DIM_USER_{i}' for i in range(len(other_axes))]
                    return work, tags
            # Fallback when dim_type is absent
            if arr.ndim == 3:
                out = np.transpose(arr, (1, 2, 0))
                out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=2, acqp=acqp)
                return out[:, :, np.newaxis, :], []
            if arr.ndim == 4:
                spat_dim = str(get_value(method, 'PVM_SpatDimEnum') or '').upper()
                if spat_dim == '3D' or 'k_space_encode_step_3' in dtypes:
                    out = np.transpose(arr, (1, 2, 3, 0))
                    out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=3, acqp=acqp)
                    return out, []
                out = np.transpose(arr, (1, 2, 0, 3))
                out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=2, acqp=acqp)
                return out[:, :, np.newaxis, :, :], ['DIM_DYN']
            if arr.ndim == 5:
                out = np.transpose(arr, (1, 2, 3, 0, 4))
                out = _transpose_csi_spatial(out, reco, visu_pars, spatial_ndim=3, acqp=acqp)
                return out, ['DIM_DYN']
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
        is_epsi = False
        method_name = str(get_value(method, 'Method') or get_value(acqp, 'ACQ_method') or '')
        acq_desc = _dim_desc_tokens(acqp, 'ACQ_dim_desc')
        epsi_hint = bool(re.search('epsi', method_name, re.IGNORECASE)) or (
            len(acq_desc) >= 2 and acq_desc[0] == 'spatial' and 'spectroscopic' in acq_desc[1:]
        )
        if spec_size is not None and len(k_axes) >= 2:
            if epsi_hint:
                matches = [i for i in k_axes if i != 0 and arr.shape[i] == int(spec_size)]
                if matches:
                    spec_ax = matches[-1]
                    is_epsi = True
            else:
                matches = [i for i in k_axes if arr.shape[i] == int(spec_size)]
                if matches and 0 not in matches:
                    spec_ax = matches[0]
                    is_epsi = True

        # TEMPORARY ADR 0002 WORKAROUND (isi-nmr/brukerapi-python#239):
        # On brukerapi==0.5.0, SchemaFid._mirror_odd_lines reverses odd rows along
        # k_space axis 1 (ky) instead of odd readout echoes along the EPSI echo
        # train, corrupting ds.data on bipolar EPSI scans (spatial corr 0.5511 vs
        # 0.9987 against 2dseq on Zenodo 4048253 expno 34). Load ds.raw ONLY inside
        # this EPSI branch so non-EPSI fid scans avoid an extra complex128 copy and
        # EPSI errors are not hidden by a silent fallback to ds.data.
        # Removal condition: delete this ds.raw block and use ds.data directly once
        # a brukerapi release containing the fix for isi-nmr/brukerapi-python#239
        # is published on PyPI and pyproject.toml raises the brukerapi floor to
        # that version.
        if is_epsi:
            n_shots = max(int(_first_scalar(get_value(method, 'PVM_EpiNShots')) or 1), 1)
            n_echoes = int(_first_scalar(get_value(method, 'PVM_EpiNEchoes')) or 0)
            pmat = get_value(method, 'PVM_Matrix')
            pmat_arr = [int(x) for x in np.atleast_1d(pmat).reshape(-1)] if pmat is not None else []
            n_ch = int(arr.shape[dtypes.index('channel')]) if 'channel' in dtypes else 1
            expected_raw_size = (
                pmat_arr[0] * n_echoes * n_shots * pmat_arr[1] * n_ch
                if (len(pmat_arr) == 2 and n_echoes > 0 and n_echoes * n_shots == int(spec_size))
                else 0
            )
            epsi_raw = ds_raw
            if (
                epsi_raw is None
                and expected_raw_size > 0
                and ds is not None
                and ('raw' in getattr(ds, '__dict__', ()) or hasattr(type(ds), 'raw'))
            ):
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', FutureWarning)
                    raw_val = ds.raw
                if raw_val is not None:
                    epsi_raw = np.asarray(raw_val, dtype=np.complex128)
            if epsi_raw is not None and expected_raw_size > 0 and epsi_raw.size == expected_raw_size:
                nx_e, ny_e = pmat_arr[0], pmat_arr[1]
                raw_e = np.asarray(epsi_raw, dtype=np.complex128).reshape(
                    (nx_e, n_echoes, n_shots, ny_e, n_ch), order='F',
                )
                # Interleave shots x echoes -> (nx, ny, n_spec, n_ch)
                work = np.transpose(raw_e, (0, 3, 2, 1, 4)).reshape(
                    (nx_e, ny_e, n_echoes * n_shots, n_ch), order='F',
                )
                work = work[:, :, np.newaxis, :, :]  # (nx, ny, 1, n_spec, n_ch)
                work = _reconstruct_cartesian_kspace(
                    work,
                    spat_axes=(0, 1),
                    method=method,
                    is_epsi=True,
                    spec_axis=3,
                    reco=reco,
                    acqp=acqp,
                    visu_pars=visu_pars,
                )
                work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=2, acqp=acqp)
                if n_ch == 1:
                    return work[..., 0], []
                return work, ['DIM_COIL']

        spat_axes = [i for i in k_axes if i != spec_ax]
        dyn_axes = [i for i, d in enumerate(dtypes) if d == 'repetition' and arr.shape[i] > 1]
        coil_axes = [i for i, d in enumerate(dtypes) if d == 'channel' and arr.shape[i] > 1]
        other_axes = [
            i for i in range(arr.ndim)
            if i != spec_ax and i not in spat_axes and i not in dyn_axes and i not in coil_axes
            and arr.shape[i] > 1
        ]

        keep = spat_axes + [spec_ax] + dyn_axes + coil_axes + other_axes
        dropped = [i for i in range(arr.ndim) if i not in keep]
        perm = keep + dropped
        work = np.transpose(arr, perm)
        if dropped:
            work = work[(slice(None),) * len(keep) + (0,) * len(dropped)]

        n_spat = len(spat_axes)
        if suffix == 'mrsi' and n_spat >= 2:
            if is_kspace:
                work = _reconstruct_cartesian_kspace(
                    work,
                    spat_axes=tuple(range(n_spat)),
                    method=method,
                    is_epsi=is_epsi,
                    spec_axis=n_spat,
                    reco=reco,
                    acqp=acqp,
                    visu_pars=visu_pars,
                )
            work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat, acqp=acqp)
            if n_spat == 2:
                work = np.expand_dims(work, axis=2)
        else:
            while n_spat < 3:
                work = np.expand_dims(work, axis=n_spat)
                n_spat += 1

        tags = (
            ['DIM_DYN'] * len(dyn_axes)
            + ['DIM_COIL'] * len(coil_axes)
            + [f'DIM_USER_{i}' for i in range(len(other_axes))]
        )
        while work.ndim > 7:
            work = work.reshape(*work.shape[:6], -1)
            tags = tags[:2] + ['DIM_USER_0']
        return work, tags

    if ds_type == 'rawdata' and arr.ndim == 3:
        # brukerapi rawdata: (sample, channel, scan)
        n_spec, n_ch, n_scan = arr.shape
        if suffix == 'mrsi':
            grid_shape, n_rep = _check_mrsi_kspace_reconstructible(method, acqp, n_scan)
            n_spat = len(grid_shape)
            scattered = _scatter_encgen_kspace(arr, grid_shape, n_rep, method)
            if scattered is not None:
                work = scattered
                spat_axes_k = tuple(range(2, 2 + n_spat))
                rotations = _spatial_rotations(
                    n_spat, reco=reco, method=method, acqp=acqp, visu_pars=visu_pars, is_epsi=False,
                )
                work = _spatial_ifft(work, axes=spat_axes_k, rotations=rotations)
            else:
                if n_rep == 1:
                    work = arr.reshape((n_spec, n_ch, *grid_shape), order='F')
                else:
                    work = arr.reshape((n_spec, n_ch, *grid_shape, n_rep), order='F')
                spat_axes_k = tuple(range(2, 2 + n_spat))
                work = _reconstruct_cartesian_kspace(
                    work,
                    spat_axes=spat_axes_k,
                    method=method,
                    is_epsi=False,
                    spec_axis=0,
                    reco=reco,
                    acqp=acqp,
                    visu_pars=visu_pars,
                )

            # Arrange (n_spec, n_ch, X, Y[, Z][, n_rep]) -> (X, Y, Z, n_spec[, DIM_DYN][, DIM_COIL])
            if n_rep == 1:
                perm = [*range(2, 2 + n_spat), 0, 1]
                work = np.transpose(work, perm)
                work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat, acqp=acqp)
                if n_spat == 2:
                    work = np.expand_dims(work, axis=2)
                if n_ch == 1:
                    return work[..., 0], []
                return work, ['DIM_COIL']
            else:
                rep_ax = 2 + n_spat
                perm = [*range(2, 2 + n_spat), 0, rep_ax, 1]
                work = np.transpose(work, perm)
                work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat, acqp=acqp)
                if n_spat == 2:
                    work = np.expand_dims(work, axis=2)
                if n_ch == 1:
                    return work[..., 0], ['DIM_DYN']
                return work, ['DIM_DYN', 'DIM_COIL']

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
        if suffix == 'mrsi' and arr.ndim in (3, 4):
            n_spat = arr.ndim - 1
            perm = [*range(1, arr.ndim), 0]
            work = np.transpose(arr, perm)
            if is_kspace:
                work = _reconstruct_cartesian_kspace(
                    work,
                    spat_axes=tuple(range(n_spat)),
                    method=method,
                    is_epsi=False,
                    spec_axis=n_spat,
                    reco=reco,
                    acqp=acqp,
                    visu_pars=visu_pars,
                )
            work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat, acqp=acqp)
            if n_spat == 2:
                work = np.expand_dims(work, axis=2)
            return work, []
        if arr.ndim == 2:
            n_spec, n_ind = arr.shape
            if suffix == 'mrsi':
                grid = _resolve_ser_mrsi_grid(n_ind, method=method, visu_pars=visu_pars, is_kspace=is_kspace)
                if grid is not None:
                    n_spat = len(grid)
                    work = arr.reshape((n_spec, *grid), order='F')
                    perm = [*range(1, 1 + n_spat), 0]
                    work = np.transpose(work, perm)
                    if is_kspace:
                        work = _reconstruct_cartesian_kspace(
                            work,
                            spat_axes=tuple(range(n_spat)),
                            method=method,
                            is_epsi=False,
                            spec_axis=n_spat,
                            reco=reco,
                            acqp=acqp,
                            visu_pars=visu_pars,
                        )
                    work = _transpose_csi_spatial(work, reco, visu_pars, spatial_ndim=n_spat, acqp=acqp)
                    if n_spat == 2:
                        work = np.expand_dims(work, axis=2)
                    return work, []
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
    acqus = ds.parameters.get('acqus') or ds.parameters.get('acqu')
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
        grpdly = group_delay_points(method, acqp, acqus=acqus)
        if grpdly > 0:
            raw = remove_digital_filter_delay(raw, grpdly, axis=0)

    # 2. Arrange into NIfTI-MRS (X, Y, Z, N_spec[, dim_5, ...]), reconstructing
    #    spatial k-space to image space BEFORE complex conjugation so spatial
    #    coordinates are not inverted.
    ds_type = 'fid_refscan' if is_ref_ds else ds.type
    data, dim_tags = _reshape_to_nifti_mrs(
        raw, ds_type, getattr(ds, 'dim_type', None), suffix,
        method=method, acqp=acqp, reco=reco, visu_pars=visu_pars,
        source_path=source_path, ds=ds,
    )

    # 3. Apply complex conjugation for the NIfTI-MRS Levitt frequency convention.
    #    Verified empirically against ParaVision 2dseq spectra (r = +1.0000).
    data = np.conj(data)

    return data.astype(np.complex64), dim_tags, ds


def _unlocalized_geometry() -> tuple[np.ndarray, list[float]]:
    """NIfTI-MRS v0.9 default geometry (10 m = 10000 mm voxel) for unlocalised/unknown scans."""
    return (
        np.diag([UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, 1.0]),
        [UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM, UNLOCALIZED_VOXEL_MM],
    )


def _mrsi_affine_lps(
    spatial_shape,
    method,
    visu_pars,
    reco=None,
    acqp=None,
    subj_position: str | None = None,
) -> tuple[np.ndarray, list[float], bool]:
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
                slice_dist = (
                    _positive_float(get_value(visu_pars, 'VisuCoreSlicePacksSliceDist'))
                    if nz > 1 else None
                )
                thick = (
                    slice_dist
                    or _positive_float(get_value(visu_pars, 'VisuCoreFrameThickness'))
                    or _positive_float(get_value(method, 'PVM_SliceThick'))
                    or 1.0
                )
                dz = float(thick)
            aff = np.eye(4)
            aff[:3, :3] = np.column_stack([R[:, 0] * dx, R[:, 1] * dy, R[:, 2] * dz])
            aff[:3, 3] = origin
            return aff, [dx, dy, dz], True

    # Fallback: method PVM_SPackArr* (ParaVision subject frame on all PV versions)
    # or acqp ACQ_GradientMatrix / ACQ_grad_matrix (magnet frame on PV360, PV subject
    # frame on PV5.1–PV7), honoring RECO_transposition and right-handed completion.
    fov = get_value(method, 'PVM_Fov')
    if fov is None:
        acq_fov = get_value(acqp, 'ACQ_fov')
        if acq_fov is not None:
            fov = np.asarray(acq_fov, dtype=float) * 10.0  # cm -> mm

    grad = get_value(method, 'PVM_SPackArrGradOrient')
    from_acqp_grad = False
    if grad is None:
        grad = get_value(acqp, 'ACQ_GradientMatrix')
        if grad is None:
            grad = get_value(acqp, 'ACQ_grad_matrix')
        from_acqp_grad = grad is not None

    if fov is not None and grad is not None:
        fov_arr = np.atleast_1d(np.asarray(fov, dtype=float)).reshape(-1)
        G = np.asarray(grad, dtype=float).reshape(-1, 3, 3)[0]
        if from_acqp_grad and _is_pv360(acqp):
            pos_str = str(
                subj_position
                or get_value(visu_pars, 'VisuSubjectPosition')
                or get_value(acqp, 'ACQ_patient_pos')
                or ''
            )
            m_pos = _M_POS.get(pos_str)
            P = (VISU_DICOM_PV_MATRIX @ m_pos) if m_pos is not None else VISU_DICOM_PV_MATRIX
        else:
            P = VISU_DICOM_PV_MATRIX

        read, phase, normal = (P @ G.T).T
        fov_x = float(fov_arr[0]) if fov_arr.size >= 1 else 1.0
        fov_y = float(fov_arr[1]) if fov_arr.size >= 2 else fov_x
        fov_z = (
            float(fov_arr[2])
            if fov_arr.size >= 3 and nz > 1
            else (_positive_float(get_value(method, 'PVM_SliceThick')) or 1.0) * max(nz, 1)
        )

        # In-plane image axes run against gradient directions (FILE_FORMAT.md §12).
        c0 = -read
        c1 = -phase
        c2 = np.cross(c0, c1)
        cols = [c0, c1, c2]
        fovs = [fov_x, fov_y, fov_z]

        spatial_ndim = 3 if (fov_arr.size >= 3 and nz > 1) else 2
        pair = _acq_spatial_transposition_pair(reco, spatial_ndim, acqp=acqp, visu_pars=visu_pars)
        if pair is not None:
            sa, sb = pair
            cols[sa], cols[sb] = cols[sb], cols[sa]
            fovs[sa], fovs[sb] = fovs[sb], fovs[sa]
            if spatial_ndim == 2:
                cols[2] = np.cross(cols[0], cols[1])
            elif np.linalg.det(np.column_stack(cols)) < 0:
                cols[2] = -cols[2]

        dx = fovs[0] / max(nx, 1)
        dy = fovs[1] / max(ny, 1)
        dz = (
            fovs[2] / max(nz, 1)
            if nz > 1
            else (_positive_float(get_value(method, 'PVM_SliceThick')) or 1.0)
        )

        off_keys = (
            ('PVM_SPackArrReadOffset', 'ACQ_read_offset'),
            ('PVM_SPackArrPhase1Offset', 'ACQ_phase1_offset'),
            ('PVM_SPackArrSliceOffset', 'ACQ_slice_offset'),
        )
        offs = []
        for mkey, akey in off_keys:
            val = _first_scalar(get_value(method, mkey))
            if val is None:
                val = _first_scalar(get_value(acqp, akey))
            offs.append(float(val or 0.0))

        centre = P @ (G.T @ np.asarray(offs, dtype=float))
        origin = centre + read * (fov_x / 2.0) + phase * (fov_y / 2.0)
        if nz > 1 and fov_arr.size >= 3:
            origin = origin - normal * (fov_z / 2.0)

        aff = np.eye(4)
        aff[:3, :3] = np.column_stack([cols[0] * dx, cols[1] * dy, cols[2] * dz])
        aff[:3, 3] = origin
        return aff, [dx, dy, dz], True

    aff, vox = _unlocalized_geometry()
    return aff, vox, False


def _unpack_voxel_geo_cub(cub) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Extract ``(R_cub (3x3), pos_cub (3,), ext_cub (3,))`` from ``PVM_VoxelGeoCub``."""
    if cub is None:
        return None
    try:
        c0 = cub
        if (
            isinstance(c0, (list, tuple))
            and len(c0) > 0
            and isinstance(c0[0], (list, tuple))
            and len(c0[0]) >= 2
            and isinstance(c0[0][0], (list, tuple))
        ):
            c0 = c0[0]
        R_cub = np.asarray(c0[0][0], dtype=float).reshape(3, 3)
        cub_pos = np.asarray(c0[0][1], dtype=float).reshape(3)
        cub_ext = np.asarray(c0[1], dtype=float).reshape(3)
        return R_cub, cub_pos, cub_ext
    except (TypeError, ValueError, IndexError):
        return None


def _svs_affine_lps(
    method,
    visu_pars,
    acqp=None,
    subj_position: str | None = None,
) -> tuple[np.ndarray, list[float], bool]:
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

    # Second choice: PVM_VoxelGeoCub (magnet coordinates, exact across PV6/PV7/PV360
    # via DICOM_LPS = VISU_DICOM_PV_MATRIX @ M_pos @ cub_pos).
    pos_str = str(
        subj_position
        or get_value(visu_pars, 'VisuSubjectPosition')
        or get_value(acqp, 'ACQ_patient_pos')
        or ''
    )
    m_pos = _M_POS.get(pos_str)
    unpacked = _unpack_voxel_geo_cub(get_value(method, 'PVM_VoxelGeoCub'))
    vsize = get_value(method, 'PVM_VoxArrSize')
    vsize_list = (
        [float(x) for x in np.asarray(vsize, dtype=float).reshape(-1, 3)[0]]
        if vsize is not None else None
    )

    if unpacked is not None and m_pos is not None:
        R_cub, cub_pos, cub_ext = unpacked
        sizes = vsize_list if (vsize_list is not None and all(s > 0 for s in vsize_list)) else [float(x) for x in cub_ext]
        if all(s > 0 for s in sizes):
            center = VISU_DICOM_PV_MATRIX @ (m_pos @ cub_pos)
            R = VISU_DICOM_PV_MATRIX @ (m_pos @ R_cub.T)
            if np.linalg.det(R) < 0:
                R[:, 2] = -R[:, 2]
            aff = np.eye(4)
            aff[:3, :3] = R @ np.diag(sizes)
            aff[:3, 3] = center
            return aff, sizes, True

    # Fallback (PV5.1 without PVM_VoxelGeoCub, or when M_pos is unknown):
    # PVM_VoxArrPosition is in ParaVision subject coordinates on PV5.1/PV6
    # (center_lps = VISU_DICOM_PV_MATRIX @ vpos) and in rotated local RPS
    # coordinates on PV7/PV360 (center_lps = VISU_DICOM_PV_MATRIX @ (G.T @ vpos)).
    if vsize_list is not None and all(s > 0 for s in vsize_list):
        vpos = get_value(method, 'PVM_VoxArrPosition')
        vgrad = get_value(method, 'PVM_VoxArrGradOrient')
        if vgrad is not None:
            G = np.asarray(vgrad, dtype=float).reshape(-1, 3, 3)[0]
            R = VISU_DICOM_PV_MATRIX @ G.T
            if np.linalg.det(R) < 0:
                R[:, 2] = -R[:, 2]
        else:
            G = np.eye(3)
            R = np.eye(3)
        if vpos is not None:
            vpos_vec = np.asarray(vpos, dtype=float).reshape(-1, 3)[0]
            if _is_pv7_or_360(acqp):
                center = VISU_DICOM_PV_MATRIX @ (G.T @ vpos_vec)
            else:
                center = VISU_DICOM_PV_MATRIX @ vpos_vec
        else:
            center = np.zeros(3)
        aff = np.eye(4)
        aff[:3, :3] = R @ np.diag(vsize_list)
        aff[:3, 3] = center
        return aff, vsize_list, True

    aff, vox = _unlocalized_geometry()
    return aff, vox, False


def _mrs_affine_with_known(
    suffix: str,
    spatial_shape: tuple[int, int, int],
    method=None,
    acqp=None,
    visu_pars=None,
    *,
    reco=None,
    subj_type: str | None = None,
    subj_position: str | None = None,
    actual_pose: str | None = None,
) -> tuple[np.ndarray, list[float], bool]:
    """Compute ``(affine_ras, voxel_size_mm, has_geometry)`` for an MRS scan."""
    decl_pos = (
        subj_position
        or get_value(visu_pars, 'VisuSubjectPosition')
        or get_value(acqp, 'ACQ_patient_pos')
    )
    if suffix == 'mrsi':
        aff_lps, vox, known = _mrsi_affine_lps(
            spatial_shape, method, visu_pars, reco=reco, acqp=acqp, subj_position=decl_pos,
        )
    elif suffix == 'unloc':
        aff_lps, vox = _unlocalized_geometry()
        known = False
    else:
        # svs or mrsref (which shares the parent scan's voxel geometry)
        aff_lps, vox, known = _svs_affine_lps(
            method, visu_pars, acqp=acqp, subj_position=decl_pos,
        )

    if not known:
        return aff_lps, vox, False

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
    reco=None,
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
        reco=reco,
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


def _echo_time_s(method=None, acqp=None, visu_pars=None, acqus=None) -> float | None:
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
    for params in (acqp, acqus):
        de_us = _positive_float(get_value(params, 'DE'))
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
    acqus=None,
    is_ref: bool = False,
    source_name: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build synchronized ``(bids_sidecar, nifti_mrs_extension)`` dictionaries.

    Guarantees that ``ResonantNucleus`` and ``SpectrometerFrequency`` are
    identical between the NIfTI-MRS extension and BIDS JSON sidecar
    (``MRS_NIFTI_CONSISTENCY``), and ``MatrixSize == dim[1:4]`` for MRSI
    (``MRS_MATRIX_SIZE``).
    """
    nuc = nucleus_label(method, acqp, visu_pars, acqus=acqus)
    freq_mhz = _transmitter_freq_mhz(method, acqp, visu_pars, acqus=acqus)
    sw_hz = _spectral_width_hz(method, acqp, visu_pars, acqus=acqus)
    te_s = _echo_time_s(method, acqp, visu_pars, acqus=acqus)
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

    # Hardware & institution metadata (aligned with reference.COMMON_META_REF).
    manufacturer = (
        get_value(visu_pars, 'VisuManufacturer')
        or get_value(acqp, 'ORIGIN')
        or get_value(acqus, 'ORIGIN')
        or 'Bruker BioSpin MRI GmbH'
    )
    sidecar['Manufacturer'] = str(manufacturer)
    ext['Manufacturer'] = str(manufacturer)

    for key, cands in (
        ('ManufacturersModelName', ((visu_pars, 'VisuStation'), (acqp, 'ACQ_station'), (acqp, 'INSTRUM'), (acqus, 'INSTRUM'))),
        ('DeviceSerialNumber', ((visu_pars, 'VisuSystemOrderNumber'), (acqp, 'ACQ_system_order_number'))),
        ('StationName', ((visu_pars, 'VisuStation'), (acqp, 'ACQ_station'), (acqp, 'INSTRUM'), (acqus, 'INSTRUM'))),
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
            na = (
                _first_scalar(get_value(method, 'PVM_NAverages'))
                or _first_scalar(get_value(acqp, 'NA'))
                or _first_scalar(get_value(acqus, 'NS'))
            )
            nr = (
                _first_scalar(get_value(method, 'PVM_NRepetitions'))
                or _first_scalar(get_value(acqp, 'NR'))
                or 1
            )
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

    # Chemical shift reference (transmitter ppm, synchronized with NIfTI-MRS
    # SpecFreqChemShift) and offset (0 Hz center ppm). PVM_SpecOffsetppm is the
    # receiver offset *relative* to the basic working frequency (typically 0.0)
    # and must NOT be written alone as BIDS ChemicalShiftOffset, which is the
    # absolute chemical shift at 0 Hz.
    cs_ref_raw = _first_scalar(get_value(visu_pars, 'VisuMrsChemicalShiftReference'))
    work_ppm_raw = _first_scalar(get_value(method, 'PVM_FrqWorkPpm'))
    cs_ref_val: float | None = None
    if cs_ref_raw is not None:
        try:
            cs_ref_val = float(cs_ref_raw)
            sidecar['ChemicalShiftReference'] = cs_ref_val
            ext['SpecFreqChemShift'] = cs_ref_val
        except (TypeError, ValueError):
            cs_ref_val = None
    carrier_ppm: float | None = cs_ref_val
    if carrier_ppm is None and work_ppm_raw is not None:
        try:
            w_ppm = float(work_ppm_raw)
            if np.isfinite(w_ppm):
                carrier_ppm = w_ppm
                sidecar['ChemicalShiftReference'] = carrier_ppm
                ext['SpecFreqChemShift'] = carrier_ppm
        except (TypeError, ValueError):
            pass
    if carrier_ppm is not None:
        spec_off_raw = _first_scalar(get_value(method, 'PVM_SpecOffsetppm'))
        spec_off = 0.0
        if spec_off_raw is not None:
            try:
                spec_off = float(spec_off_raw)
            except (TypeError, ValueError):
                spec_off = 0.0
        sidecar['ChemicalShiftOffset'] = carrier_ppm + spec_off

    # MRSI-specific recommended fields.
    # VolumeAffineMatrix is intentionally omitted: BIDS 1.11.2 defines it for an
    # *additional* VOI box beyond the primary grid affine, not the MRSI grid itself.
    if suffix == 'mrsi':
        nx, ny, nz = int(data_shape[0]), int(data_shape[1]), int(data_shape[2])
        sidecar['MatrixSize'] = [nx, ny, nz]
        sidecar['MRAcquisitionType'] = '3D' if nz > 1 else '2D'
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
    acqus = ds.parameters.get('acqus') or ds.parameters.get('acqu')
    reco = reco or ds.parameters.get('reco')
    if suffix is None:
        suffix = classify_mrs(method, acqp, visu_pars, is_ref=is_ref)

    affine, vox, has_geometry = _mrs_affine_with_known(
        suffix,
        (data.shape[0], data.shape[1], data.shape[2]),
        method=method,
        acqp=acqp,
        visu_pars=visu_pars,
        reco=reco,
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
        acqus=acqus,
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
