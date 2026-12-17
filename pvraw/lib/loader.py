import enum
import os
import pathlib
import re
import warnings

import numpy as np

from ..api.helper.base import image_shape
from . import derived, tabular
from .errors import InvalidApproach, InvalidValueInField, UnexpectedError
from .reference import COMMON_META_REF, ERROR_MESSAGES
from .subject_orient import SUBJECT_POSE, SUBJECT_TYPES, normalize_subject_type
from .utils import encdir_code_converter, get_value, is_all_element_same, meta_get_value

np.set_printoptions(formatter={'float_kind':'{:f}'.format})


@enum.unique
class DataType(enum.Enum):
    PVDATASET = 1
    NIFTI1 = 2


# Magnet (x, y, z) -> DICOM patient LPS (R->L, A->P, F->H) rotation matrix
# P = VISU_DICOM_PV_MATRIX @ M_pos (FILE_FORMAT.md Section 12, 8-position table).
# Used when PVM_DwDirectScale == 'Yes' puts PVM_DwGradVec in magnet coordinates.
_MAGNET_TO_DICOM_LPS = {
    'Head_Supine': np.array([[ 1.0,  0.0,  0.0], [ 0.0, -1.0,  0.0], [ 0.0,  0.0, -1.0]]),
    'Head_Prone':  np.array([[-1.0,  0.0,  0.0], [ 0.0,  1.0,  0.0], [ 0.0,  0.0, -1.0]]),
    'Head_Left':   np.array([[ 0.0, -1.0,  0.0], [-1.0,  0.0,  0.0], [ 0.0,  0.0, -1.0]]),
    'Head_Right':  np.array([[ 0.0,  1.0,  0.0], [ 1.0,  0.0,  0.0], [ 0.0,  0.0, -1.0]]),
    'Foot_Supine': np.array([[-1.0,  0.0,  0.0], [ 0.0, -1.0,  0.0], [ 0.0,  0.0,  1.0]]),
    'Foot_Prone':  np.array([[ 1.0,  0.0,  0.0], [ 0.0,  1.0,  0.0], [ 0.0,  0.0,  1.0]]),
    'Foot_Left':   np.array([[ 0.0, -1.0,  0.0], [ 1.0,  0.0,  0.0], [ 0.0,  0.0,  1.0]]),
    'Foot_Right':  np.array([[ 0.0,  1.0,  0.0], [-1.0,  0.0,  0.0], [ 0.0,  0.0,  1.0]]),
}
for _side in SUBJECT_POSE['side']:
    _MAGNET_TO_DICOM_LPS[f'Tail_{_side}'] = _MAGNET_TO_DICOM_LPS[f'Foot_{_side}']
del _side


def _bids_fieldmap_units(raw_units):
    """Map a Bruker ``VisuCoreDataUnits`` value to a valid BIDS fieldmap unit.

    BIDS requires fieldmap ``Units`` to be one of ``Hz``, ``rad/s`` or ``T``.
    Returns the matching canonical unit, or ``None`` when no safe mapping exists.
    """
    if isinstance(raw_units, (list, tuple, np.ndarray)):
        raw_units = raw_units[0] if len(raw_units) else None
    if raw_units is None:
        return None
    token = str(raw_units).strip().strip('[]').lower()
    mapping = {'hz': 'Hz', 'rad/s': 'rad/s', 'rad/sec': 'rad/s', 'rads': 'rad/s', 't': 'T'}
    return mapping.get(token)


def _as_json_value(value):
    """Plain Python types for a BIDS sidecar.

    Parameters read back as numpy scalars and arrays, which ``json.dump``
    cannot serialise.
    """
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {k: _as_json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_as_json_value(v) for v in value]
    return value


def _demote_schema_invalid(json_obj, filename):
    """Move values that violate the BIDS schema onto a non-BIDS ``<key>Raw`` key.

    The reference validator feeds every *present* field to a JSON Schema validator,
    so writing a value we can already prove invalid earns a
    ``JSON_SCHEMA_VALIDATION_ERROR`` -- an error, not a warning. Dropping it outright
    would instead lose a real Bruker measurement. Keeping it under a name that is
    honestly not BIDS costs neither: the reading stays in the sidecar, and the
    warning names the field whose mapping needs fixing.

    Values are checked as they will be written, i.e. after every override
    ``save_json`` applies, so what is validated is what lands on disk.
    """
    from . import bids

    checked = {}
    for key, value in json_obj.items():
        problem = bids.value_problem(key, value)
        if problem is None:
            checked[key] = value
            continue
        warnings.warn(f"{filename}.json: '{key}' is not valid BIDS ({problem}); "
                      f"kept as '{key}Raw' so the value is not lost. "
                      f"Its mapping in lib/reference.py needs correcting.")
        checked[f'{key}Raw'] = _as_json_value(value)
    return checked


def load(path):
    """Open a PvDataset -- a study directory, an exported scan, or an archive."""
    from pvraw.app.tonifti import StudyToNifti
    return StudyToNifti(pathlib.Path(path))


_STUDY_DIR_NUMBERS = re.compile(r'_(\d+)_(\d+)$')


def session_and_study_number(name):
    """``(session number, study number)`` from a study directory name, or None.

    ParaVision 6 and later name a study ``<$Date>_<$Time>_<$AnimalID>_<session>_<study>``
    (or Animal ID first, per the "Study Directory Pattern" option) and write the
    session number nowhere else -- not in ``subject``, not in ``visu_pars``
    (``dsetserver.util.NeedFulThings.buildStudyPath``; FILE_FORMAT.md section 1.1,
    ADR 0003). The Animal ID may itself hold underscores, so the two numbers are
    read from the right. PV5 names carry no such suffix.
    """
    found = _STUDY_DIR_NUMBERS.search(name or '')
    return (int(found.group(1)), int(found.group(2))) if found else None


class BrukerLoader:
    """ The front-end handler for Bruker PvDataset

    Reading -- directory and archive traversal, JCAMP-DX parsing and binary
    assembly -- is delegated to `brukerapi` (ADR 0002). What this class adds is
    orientation, NIfTI headers and BIDS metadata.

    Attributes:
        num_scans (int): The number of scan objects on the loaded dataset.
        num_recos (int): The number of reco objects on the loaded dataset.
        is_pvdataset (bool): Return True if imported path is PvDataset, else False

    Methods:
        - get method for data object
        get_dataobj(scan_id, reco_id)
            return the image array, one named axis per Frame Group (numpy.array)
        get_niftiobj(scan_id, reco_id)
            return nibabel's NifTi1Image object

        - get method for parameter objects
        get_acqp(scan_id)
            return acqp parameter object
        get_method(scan_id)
            return method parameter object
        get_visu_pars(scan_id, reco_id)
            return visu_pars parameter object

        - get method for image parameters
        get_affine(scan_id, reco_id)
            return affine transform matrix
        get_bdata(scan_id)
            return bvals, bvecs
        get_scan_time(visu_pars=None)
            return dictionary contains the datetime object for session initiate time
            if visu_pars parameter object is given, it will contains scan start time

        - method to generate files
        save_nifti(scan_id, reco_id, filename, dir='./', ext='nii.gz')
            generate NifTi1 file
        save_bdata(scan_id, filename, dir='./')
            generate FSL's Bdata files for DTI image processing
        save_json(scan_id, reco_id, filename, dir='./')
            generate JSON with given filename for BIDS MRI parameters

        - method to print meta information
        print_bids(scan_id, reco_id, fobj=None)
            print out BIDS MRI parameters defined at reference.py
            if fileobject is given, it will be written in file instead of stdout
        info(fobj=None)
            print out the PvDataset major parameters
            if fileobject is given, it will be written in file instead of stdout

        - method to override header
        override_subjtype(subjtype)
            override subject type (e.g. Biped)
        override_position(position_string)
            state the position the subject was actually in (e.g. Foot_Supine);
            without it Head_Prone is assumed
    """
    def __init__(self, path):
        """ class method to initiate object.
        Args:
            path (str): Path of PvDataset.
        """
        self._path = path
        self._study = load(path)
        self._override_position = None
        self._override_type = None

        # A dataset is loadable as long as scans were found. The study-level
        # `subject` file is optional: individually exported scans (e.g. PV360
        # standalone scans) have no subject but their reconstructions are still
        # readable. Subject-derived fields are None in that case.
        self._is_pvdataset = self.num_scans > 0

    @property
    def pvobj(self):
        """The `brukerapi` folder this dataset reads through."""
        return self._study.pvobj

    @property
    def study(self):
        """The StudyToNifti this loader delegates image assembly to."""
        return self._study

    @property
    def path(self):
        """The dataset's name, as recorded in a BIDS datasheet's ``RawData``."""
        if pathlib.Path(str(self._path)).is_dir():
            return os.path.basename(os.path.normpath(str(self._path)))
        return self._study.pvobj.path.name   # the study directory inside an archive

    def _scan_bridge(self, scan_id, reco_id=None):
        """The ScanToNifti for one scan.

        Every image/affine request funnels through here so a single affine and
        header implementation (AffineAnalyzer + the tonifti Header) serves the
        loader/CLI path, the BIDS conversion, and the app.tonifti API."""
        return self._study.get_scan(scan_id, reco_id)

    @property
    def num_scans(self):
        return len(self._study.avail)

    @property
    def num_recos(self):
        return sum(len(r) for r in self.avail_reco_id.values())

    @property
    def is_pvdataset(self):
        return self._is_pvdataset

    @property
    def avail_scan_id(self):
        """Available ``scan_id``s, ascending."""
        return self._study.avail

    @property
    def avail_reco_id(self):
        """``{scan_id: [reco_id, ...]}`` for every scan holding a reconstruction."""
        return self._study.avail_reco_id

    # subject-level fields; None when the export carries no `subject` file
    @property
    def subject(self):
        """The study's ``subject`` parameter file."""
        return self._study.subject

    def _subject_value(self, key, default=None):
        return get_value(self.subject, key, default)

    @property
    def user_account(self):
        """``##OWNER``: the login that wrote the study (also ``ACQ_operator``)."""
        return self._subject_value('OWNER')

    @property
    def operator(self):
        """The operator entered at study registration: PV360's
        ``SUBJECT_study_operator``, ``SUBJECT_referral`` before it. Not the
        login -- Bruker's own PV360 data has ``nmrsu`` writing for ``jkl``."""
        return (self._subject_value('SUBJECT_study_operator')
                or self._subject_value('SUBJECT_referral'))

    @property
    def subject_name(self):
        """``SUBJECT_name_string``: the subject's name, in DICOM patient-name
        format on PV360 (``family^given^middle^prefix^suffix``)."""
        return self._subject_value('SUBJECT_name_string')

    @property
    def subj_id(self):
        return self._subject_value('SUBJECT_id')

    @property
    def study_id(self):
        return self._subject_value('SUBJECT_study_name')

    @property
    def session_id(self):
        """ParaVision's session number: the visit, which BIDS calls ``ses-``.

        Read from the study directory name, the only place ParaVision writes it
        (ADR 0003). A name without the ``_<session>_<study>`` suffix -- PV5, or
        a renamed directory -- falls back to ``SUBJECT_study_nr``: PV5 has no
        sessions, and there a study is one visit.
        """
        numbers = session_and_study_number(self.path)
        return numbers[0] if numbers else self.study_nr

    @property
    def study_nr(self):
        """``SUBJECT_study_nr``: the study's number inside its session (under a
        project, its study-template slot). Not a session."""
        return self._subject_value('SUBJECT_study_nr')

    @property
    def subj_entry(self):
        """``Head`` or ``Foot``, the vocabulary of ``SUBJECT_POSE`` and
        ``--position``. PV360 records entry and position in one parameter
        (``Head_Prone``); PV5.1/PV6 spell the entry ``SUBJ_ENTRY_HeadFirst``."""
        position = self._subject_value('SUBJECT_study_instrument_position')
        if position is not None:
            return str(position).split('_')[0]
        entry = self._subject_value('SUBJECT_entry')
        if entry is None:
            return None
        entry = str(entry).split('_')[-1]
        return {'HeadFirst': 'Head', 'FeetFirst': 'Foot'}.get(entry, entry)

    @property
    def subj_pose(self):
        position = self._subject_value('SUBJECT_study_instrument_position')
        if position is not None:
            return str(position).split('_')[-1]
        pose = self._subject_value('SUBJECT_position')
        return str(pose).split('_')[-1] if pose is not None else None

    @property
    def subj_sex(self):
        return (self._subject_value('SUBJECT_sex')
                or self._subject_value('SUBJECT_gender')
                or self._subject_value('SUBJECT_sex_animal')
                or self._subject_value('SUBJECT_sex_human'))

    @property
    def subj_type(self):
        return self._subject_value('SUBJECT_type')

    @property
    def subj_weight(self):
        return self._subject_value('SUBJECT_weight') or self._subject_value('SUBJECT_study_weight')

    @property
    def subj_dob(self):
        return self._subject_value('SUBJECT_dbirth')

    def override_subjtype(self, subjtype):
        """ override subject type
        Arge:
            subtype(str): subject type that supported by PV
        """
        err_msg = f'Unknown subject type [{subjtype}]'
        subjtype = normalize_subject_type(subjtype)
        if subjtype not in SUBJECT_TYPES:
            raise InvalidValueInField(err_msg)
        self._override_type = subjtype

    def override_position(self, position_string):
        """State the position the subject was actually in.

        The recorded ``VisuSubjectPosition`` is what ParaVision was told, and
        the frame it writes its geometry in; pvraw does not trust it and
        assumes ``Head_Prone`` (prone, head first). Pass the real position
        here when that assumption is wrong (ADR 0001, as amended 2026-08-21).

        Args:
            position_string: ``<BodyPart>_<Side>`` as ParaVision spells it,
                e.g. ``Foot_Supine``.
        """
        err_msg = f'Unknown position string [{position_string}]'
        parts = position_string.split('_')
        if (len(parts) != 2 or parts[0] not in SUBJECT_POSE['part']
                or parts[1] not in SUBJECT_POSE['side']):
            raise InvalidValueInField(err_msg)
        self._override_position = position_string

    def close(self):
        if self._study is not None:
            self._study.close()
            self._study = None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False

    def get_affine(self, scan_id, reco_id):
        # Delegate to the single affine implementation (AffineAnalyzer via the
        # app.tonifti bridge). The type override rides through as an explicit
        # arg (None reads VisuSubjectType per scan); the position override is
        # the position the animal was actually in (None assumes Head_Prone) --
        # the declared VisuSubjectPosition is always read per scan and rotated
        # away from (ADR 0001, as amended 2026-08-21).
        return self._scan_bridge(scan_id, reco_id).get_affine(
            reco_id=reco_id,
            subj_type=self._override_type,
            subj_position=self._override_position)

    def get_dataobj(self, scan_id, reco_id, scale_mode='apply'):
        """ Return the image array with one named axis per Frame Group
        Args:
            scan_id: scan id
            reco_id: reco id
            scale_mode: 'apply' bakes the intensity slope/offset into the
                values, 'header'/'none' return them as stored.
        Returns:
            dataobj
        """
        return self._scan_bridge(scan_id, reco_id).get_dataobj(
            reco_id=reco_id, scale_mode=scale_mode)

    def get_axis_labels(self, scan_id, reco_id):
        """One name per axis of the image array (``echo``, ``slice``, ...)."""
        return self._scan_bridge(scan_id, reco_id).get_data_dict(reco_id)['axis_labels']

    @property
    def get_visu_pars(self):
        return self._get_visu_pars

    def get_method(self, scan_id):
        """The scan's ``method`` file, or None when the export has none."""
        try:
            return self._parameters(scan_id).get('method')
        except KeyError:
            return self._study.get_scan(scan_id).get_param_file('method')

    def get_acqp(self, scan_id):
        """The scan's ``acqp`` file, or None when the export has none."""
        try:
            return self._parameters(scan_id).get('acqp')
        except KeyError:
            return self._study.get_scan(scan_id).get_param_file('acqp')

    def _parameters(self, scan_id, reco_id=None):
        scanobj = self._study.get_scan(scan_id)
        return scanobj.get_dataset(reco_id).parameters

    def _load_pdata_params(self, scan_id, reco_id=None):
        """Load ``(visu_pars, reco)`` for ``scan_id`` / ``reco_id``, even without ``2dseq``.

        When the requested reconstruction carries a ``2dseq``, reuse the cached
        `brukerapi` dataset. Otherwise (e.g. a PV360 MRS scan with only
        ``pdata/<n>/fid_proc.64`` + ``visu_pars`` + ``reco``), read the JCAMP-DX
        files directly from ``pdata/<n>`` via ``brukerapi.jcampdx.JCAMPDX``.

        When ``reco_id`` is explicitly provided and that reconstruction does not
        exist, returns ``(None, None)`` rather than silently returning another
        reconstruction's parameters.
        """
        avail = self.avail_reco_id.get(scan_id) or []
        if avail and (reco_id is None or reco_id in avail):
            use_rid = reco_id if reco_id in avail else avail[0]
            try:
                ds_2d = self._study.get_scan(scan_id).get_dataset(use_rid)
                return ds_2d.parameters.get('visu_pars'), ds_2d.parameters.get('reco')
            except Exception:
                ds_2d = None

        from brukerapi.jcampdx import JCAMPDX

        scanobj = self._study.get_scan(scan_id)
        base_path = scanobj.pvobj.path
        if isinstance(base_path, str):
            base_path = pathlib.Path(base_path)
        pdata_root = base_path / 'pdata'
        candidates = []
        if reco_id is not None:
            candidates.append(pdata_root / str(int(reco_id)))
        elif pdata_root.exists() and pdata_root.is_dir():
            numbered = sorted(
                (int(p.name), p) for p in pdata_root.iterdir()
                if p.is_dir() and p.name.isdigit()
            )
            candidates = [pdir for _, pdir in numbered]

        for pdir in candidates:
            if not (pdir.exists() and pdir.is_dir()):
                continue
            vp_path = pdir / 'visu_pars'
            rc_path = pdir / 'reco'
            visu_pars = None
            reco = None
            if vp_path.exists() and vp_path.is_file():
                try:
                    visu_pars = JCAMPDX(vp_path)
                except Exception:
                    visu_pars = None
            if rc_path.exists() and rc_path.is_file():
                try:
                    reco = JCAMPDX(rc_path)
                except Exception:
                    reco = None
            if visu_pars is not None or reco is not None:
                return visu_pars, reco

        if reco_id is None and avail:
            try:
                ds_2d = self._study.get_scan(scan_id).get_dataset(avail[0])
                return ds_2d.parameters.get('visu_pars'), ds_2d.parameters.get('reco')
            except Exception:
                return None, None
        return None, None

    def is_mrs(self, scan_id, reco_id=None):
        """True when ``scan_id`` is an MR spectroscopy scan."""
        from . import mrs

        method = self.get_method(scan_id)
        acqp = self.get_acqp(scan_id)
        visu_pars, _ = self._load_pdata_params(scan_id, reco_id=reco_id)
        return mrs.is_mrs_scan(method=method, acqp=acqp, visu_pars=visu_pars)

    def get_mrs_sources(self, scan_id, reco_id=None):
        """Locate the loadable primary and reference MRS sources for ``scan_id``."""
        from . import mrs

        scanobj = self._study.get_scan(scan_id)
        return mrs.find_mrs_sources(scanobj.pvobj.path, reco_id=reco_id)

    def get_mrs_nifti(self, scan_id, reco_id=None, *, suffix=None, is_ref=False,
                      remove_group_delay=True):
        """Build a NIfTI-MRS ``Nifti2Image`` and BIDS sidecar dict for ``scan_id``."""
        from . import mrs

        sources = self.get_mrs_sources(scan_id, reco_id=reco_id)
        source_path = sources['reference'] if is_ref else sources['primary']
        if source_path is None:
            kind = 'reference MRS' if is_ref else 'MRS'
            raise FileNotFoundError(
                f'No loadable {kind} dataset found for ScanID:[{scan_id}] RecoID:[{reco_id}].')

        rid = sources['reco_id'] or reco_id
        visu_pars, reco = self._load_pdata_params(scan_id, reco_id=rid)

        scan_method = None
        scan_acqp = None
        try:
            scan_method = self.get_method(scan_id)
        except Exception:
            scan_method = None
        try:
            scan_acqp = self.get_acqp(scan_id)
        except Exception:
            scan_acqp = None

        return mrs.build_nifti_mrs(
            source_path,
            suffix=suffix,
            method=scan_method,
            acqp=scan_acqp,
            reco=reco,
            visu_pars=visu_pars,
            subj_type=self._override_type,
            subj_position=None,
            actual_pose=self._override_position,
            is_ref=is_ref,
            remove_group_delay=remove_group_delay,
        )

    def save_mrs(self, scan_id, filename, dir='./', reco_id=None, *, suffix=None,
                 is_ref=False, remove_group_delay=True, extra_sidecar=None):
        """Write a NIfTI-MRS ``.nii.gz`` and synchronized BIDS ``.json`` sidecar."""
        import json

        img, sidecar = self.get_mrs_nifti(
            scan_id, reco_id=reco_id, suffix=suffix, is_ref=is_ref,
            remove_group_delay=remove_group_delay,
        )
        if extra_sidecar:
            sidecar.update(extra_sidecar)
        sidecar = {k: v for k, v in sidecar.items() if v is not None}
        sidecar = _demote_schema_invalid(sidecar, filename)

        nii_path = os.path.join(dir, f'{filename}.nii.gz')
        json_path = os.path.join(dir, f'{filename}.json')
        img.to_filename(nii_path)
        with open(json_path, 'w') as f:
            json.dump(sidecar, f, indent=4)
        return nii_path, json_path

    def get_frame_groups(self, scan_id, reco_id):
        """``(name, size)`` for each Frame Group of a reconstruction."""
        from pvraw.api.helper import frame_groups
        return frame_groups(self._study.get_scan(scan_id).get_dataset(reco_id))

    def is_multi_echo(self, scan_id, reco_id):
        """Number of echoes when the reconstruction is genuinely multi-echo, else False.

        A field map stores its two echoes as one derived image and is handled
        separately, so it is not multi-echo here. Checks the Bruker method name
        (``Method`` / ``ACQ_method``) when present, falling back to the protocol
        name only when the method name is absent so free-text protocol names
        cannot disable echo splitting on real multi-echo scans.
        """
        visu_pars = self._get_visu_pars(scan_id, reco_id)
        acqp = self.get_acqp(scan_id)
        method = self.get_method(scan_id)
        method_name = str(get_value(method, 'Method')
                          or get_value(acqp, 'ACQ_method')
                          or '').strip()
        if method_name:
            if re.search(r'fieldmap|b0map', method_name, re.IGNORECASE):
                return False
        else:
            protocol = str(get_value(visu_pars, 'VisuAcquisitionProtocol')
                           or get_value(acqp, 'ACQ_protocol_name')
                           or '')
            if re.search(r'fieldmap|b0map', protocol, re.IGNORECASE):
                return False
        for name, size in self.get_frame_groups(scan_id, reco_id):
            if name == 'echo':
                # a single echo in an FG_ECHO group is not multi-echo data
                return size if size > 1 else False
        return False

    # methods to dump data into file object
    ## - NifTi1
    def get_niftiobj(self, scan_id, reco_id, crop=None, scale_mode='header'):
        """Return a nibabel Nifti1Image (or a list) for a scan.

        Delegates to the app.tonifti API so this loader/CLI path, the BIDS
        conversion, and the app.tonifti API share one image-assembly
        implementation and cannot diverge. ``scale_mode`` is 'header' (the
        default: intensity slope/offset in scl_slope/scl_inter), 'apply' (baked
        into the data) or 'none' (no rescaling at all). Subject-type/position
        overrides ride through to the affine.
        """
        niiobj = self._scan_bridge(scan_id, reco_id).get_nifti1image(
            reco_id=reco_id, scale_mode=scale_mode,
            subj_type=self._override_type, subj_position=self._override_position)
        if crop is not None:
            from nibabel import Nifti1Image
            sl = slice(crop[0], crop[1])
            objs = niiobj if isinstance(niiobj, list) else [niiobj]
            cropped = []
            for o in objs:
                if o.ndim < 4:
                    raise InvalidApproach(
                        f'Cannot crop volumes on a {o.ndim}D image (shape={o.shape}); '
                        'Start/End cropping requires a 4D volume axis.')
                cropped.append(Nifti1Image(np.asarray(o.dataobj)[..., sl], o.affine, o.header))
            niiobj = cropped if isinstance(niiobj, list) else cropped[0]
        return niiobj

    @property
    def save_as(self):
        return self.save_nifti

    def save_nifti(self, scan_id, reco_id, filename, dir='./', ext='nii.gz',
                crop=None, scale_mode='header'):
        niiobj = self.get_niftiobj(scan_id, reco_id, crop=crop, scale_mode=scale_mode)
        written = []
        if isinstance(niiobj, list):
            for i, nii in enumerate(niiobj):
                stem = f'{filename}-{str(i+1).zfill(2)}'
                output_path = os.path.join(dir, f'{stem}.{ext}')
                nii.to_filename(output_path)
                written.append((stem, nii))
        else:
            output_path = os.path.join(dir, f'{filename}.{ext}')
            niiobj.to_filename(output_path)
            written.append((filename, niiobj))
        return written

    # - FSL bval, bvec, and bmat
    @staticmethod
    def _reorient_bvecs(bvecs, affine):
        """Project world/patient-frame gradient vectors ``(3, N)`` into voxel axes.

        The affine maps voxel -> patient/world (``world = R @ diag(zooms) @ voxel + t``),
        so a patient-frame direction ``g`` is ``R.T @ g`` in voxel axes, where
        ``R`` is the normalized direction-cosine matrix of ``affine``.
        """
        rot = np.asarray(affine, dtype=float)[:3, :3]
        norms = np.linalg.norm(rot, axis=0)
        norms[norms == 0] = 1.0
        rot = rot / norms
        return rot.T @ bvecs

    @staticmethod
    def _bvecs_from_bmatrix(bmats, ref_vecs=None):
        """Extract unit principal eigenvectors ``(3, N)`` from voxel-frame B-matrices.

        ``bmats`` has shape ``(N, 3, 3)`` in voxel coordinates. Zero-diffusion
        volumes (zero reference gradient or negligible eigenvalue) emit ``[0, 0, 0]``.
        Eigenvector sign is aligned with ``ref_vecs`` ``(3, N)`` when supplied.
        """
        bmats = np.asarray(bmats, dtype=float).reshape(-1, 3, 3)
        n = bmats.shape[0]
        bvecs = np.zeros((3, n), dtype=float)
        for i in range(n):
            if ref_vecs is not None and i < ref_vecs.shape[1] \
                    and np.linalg.norm(ref_vecs[:, i]) < 1e-6:
                continue
            sym = 0.5 * (bmats[i] + bmats[i].T)
            evals, evecs = np.linalg.eigh(sym)
            if evals[-1] < 1e-6:
                continue
            vec = evecs[:, -1]
            if ref_vecs is not None and i < ref_vecs.shape[1] \
                    and float(np.dot(vec, ref_vecs[:, i])) < 0:
                vec = -vec
            bvecs[:, i] = vec
        return bvecs

    @staticmethod
    def _apply_fsl_handedness(bvecs, final_affine):
        """Apply the FSL/BIDS radiological handedness convention to voxel bvecs.

        FSL/BIDS interprets ``.bvec`` in radiological voxel order: when the
        written NIfTI affine has positive determinant (neurological storage,
        e.g. RAS/LPI), negate the first component (``bvecs[0] *= -1``).
        """
        bvecs = np.array(bvecs, dtype=float, copy=True)
        if np.linalg.det(np.asarray(final_affine, dtype=float)[:3, :3]) > 0:
            bvecs[0, :] = -bvecs[0, :]
        return bvecs

    @staticmethod
    def _transposition_matrix(t0, ndim=2):
        """3x3 axis-permutation matrix for Bruker ``RECO_transposition`` /
        ``VisuCoreTransposition`` code ``t0`` (FILE_FORMAT.md 6.9, 7.2).

        - ``0``: identity
        - ``0 < t0 < ndim``: swap 0-based axes ``t0 - 1`` and ``t0``
        - ``t0 == ndim``: swap 0-based axes ``0`` and ``ndim - 1``
        """
        perm = np.eye(3, dtype=float)
        if t0 <= 0 or ndim < 2:
            return perm
        if t0 < ndim:
            a, b = t0 - 1, t0
        elif t0 == ndim:
            a, b = 0, ndim - 1
        else:
            return perm
        if a < 3 and b < 3 and a != b:
            perm[[a, b]] = perm[[b, a]]
        return perm

    @staticmethod
    def _magnet_to_dicom_lps(position):
        """3x3 rotation mapping magnet ``(x, y, z)`` into DICOM LPS patient frame."""
        key = str(position) if position is not None else ''
        if key in _MAGNET_TO_DICOM_LPS:
            return _MAGNET_TO_DICOM_LPS[key]
        warnings.warn(
            f'Unknown or absent subject position {position!r} for PVM_DwDirectScale=Yes; '
            "falling back to 'Head_Supine' magnet-to-LPS rotation (b-vectors may be wrong).",
            UserWarning,
        )
        return _MAGNET_TO_DICOM_LPS['Head_Supine']

    def get_bdata(self, scan_id, reco_id=None, *, voxel_frame=False, pack_idx=0):
        """Return ``(bvals, bvecs)`` for a diffusion scan.

        With ``voxel_frame=False`` (legacy default), returns the raw normalized
        method ``(PVM_DwEffBval, PVM_DwGradVec)``. With ``voxel_frame=True``,
        derives voxel-frame FSL/BIDS ``.bvec`` for slice package ``pack_idx``
        from the DICOM-LPS diffusion B-matrix (``VisuAcqDiffusionBMatrix`` /
        ``PVM_DwBMatPat``) projected through ``brukerapi``'s per-package LPS
        affine (invariant to subject pose and quadruped frame), falling back to
        ``PVM_DwBMat`` / ``PVM_DwGradVec`` with transposition, slice-order, and
        magnet-to-patient transforms, and applying the FSL radiological x-flip
        when ``det(final_affine[:3, :3]) > 0``.
        """
        method = self.get_method(scan_id)
        if not voxel_frame:
            return self._get_bdata(method)

        raw_bvals = get_value(method, 'PVM_DwEffBval')
        raw_gvecs = get_value(method, 'PVM_DwGradVec')
        if raw_bvals is not None and raw_gvecs is not None:
            bvals, gvecs_raw = self._get_bdata(method)
        else:
            bvals = (
                np.atleast_1d(np.asarray(raw_bvals, dtype=float))
                if raw_bvals is not None else None
            )
            if raw_gvecs is not None:
                arr = np.asarray(raw_gvecs, dtype=float)
                if arr.ndim == 1:
                    arr = arr.reshape(1, -1)
                gvecs_raw = arr.T
                norms = np.atleast_1d(np.linalg.norm(gvecs_raw, 2, axis=0))
                norms[norms < 1e-15] = 1.0
                gvecs_raw = gvecs_raw / np.expand_dims(norms, axis=0)
            else:
                gvecs_raw = None

        rid = reco_id if reco_id is not None else (self.avail_reco_id.get(scan_id) or [1])[0]
        params = self._parameters(scan_id, rid)
        visu_pars = params.get('visu_pars')
        reco = params.get('reco')
        acqp = params.get('acqp')

        # Build the logical (r, p, s) -> voxel transform for sign alignment and
        # PV5.1 fallback. ParaVision image axes run (-read, -phase, +slice)
        # before transposition (FILE_FORMAT.md 12), and disk_reverse_slice_order
        # flips the post-transposition slice axis (axis 2).
        transp = get_value(visu_pars, 'VisuCoreTransposition')
        if transp is None:
            transp = get_value(reco, 'RECO_transposition')
        if transp is not None:
            transp_arr = np.atleast_1d(transp)
            t0 = int(transp_arr[min(pack_idx, len(transp_arr) - 1)])
        else:
            t0 = 0
        ndim = int(get_value(visu_pars, 'VisuCoreDim') or get_value(acqp, 'ACQ_dim') or 2)
        rev = 'reverse' in str(get_value(visu_pars, 'VisuCoreDiskSliceOrder') or '').lower()
        perm = self._transposition_matrix(t0, ndim=ndim)
        flip_z = np.diag([1.0, 1.0, -1.0 if rev else 1.0])
        t_mat = flip_z @ perm @ np.diag([-1.0, -1.0, 1.0])

        aff_bapi = None
        try:
            ds = self._study.get_scan(scan_id).get_dataset(rid)
            aff_bapi = np.asarray(ds.affine_of_package(pack_idx), dtype=float)
        except Exception:
            aff_bapi = None

        direct = str(get_value(method, 'PVM_DwDirectScale') or 'No').lower() == 'yes'
        declared_pos = (
            get_value(visu_pars, 'VisuSubjectPosition')
            or get_value(acqp, 'ACQ_patient_pos')
        )
        ref_vox = None
        if gvecs_raw is not None:
            if direct:
                # PVM_DwGradVec is in physical magnet (x, y, z) coordinates
                # (FILE_FORMAT.md 4.2); map magnet -> DICOM LPS before projecting
                # through brukerapi's voxel -> DICOM LPS affine.
                gvecs_pat = self._magnet_to_dicom_lps(declared_pos) @ gvecs_raw
                ref_vox = self._reorient_bvecs(gvecs_pat, aff_bapi) if aff_bapi is not None else None
            else:
                ref_vox = t_mat @ gvecs_raw

        # Primary (PV6/PV7/PV360): project patient-frame DICOM LPS B-matrix
        # directly into voxel coordinates via brukerapi's LPS rotation R_bapi.
        bpat = get_value(visu_pars, 'VisuAcqDiffusionBMatrix')
        if bpat is None:
            bpat = get_value(method, 'PVM_DwBMatPat')
        bvecs = None
        if bpat is not None:
            try:
                if aff_bapi is None:
                    raise ValueError('brukerapi LPS affine unavailable')
                r_bapi = aff_bapi[:3, :3]
                norms = np.linalg.norm(r_bapi, axis=0)
                norms[norms == 0] = 1.0
                r_bapi = r_bapi / norms
                bpat_arr = np.asarray(bpat, dtype=float).reshape(-1, 3, 3)
                bvox = np.einsum('ij,njk,kl->nil', r_bapi.T, bpat_arr, r_bapi)
                bvecs = self._bvecs_from_bmatrix(bvox, ref_vecs=ref_vox)
                if bvals is None:
                    bvals = np.trace(bpat_arr, axis1=1, axis2=2)
            except Exception as exc:
                warnings.warn(f'Could not project patient B-matrix ({exc}); falling back.',
                              UserWarning)

        # PV5.1 fallback: PVM_DwBMat is in logical (read, phase, slice) axes.
        if bvecs is None:
            bmat = get_value(method, 'PVM_DwBMat')
            if bmat is not None:
                bmat_arr = np.asarray(bmat, dtype=float).reshape(-1, 3, 3)
                bvox = np.einsum('ij,njk,lk->nil', t_mat, bmat_arr, t_mat)
                bvecs = self._bvecs_from_bmatrix(bvox, ref_vecs=ref_vox)
                if bvals is None:
                    bvals = np.trace(bmat_arr, axis1=1, axis2=2)

        # Minimal fallback when only PVM_DwGradVec is available.
        if bvecs is None:
            bvecs = ref_vox if ref_vox is not None else gvecs_raw

        # Apply FSL radiological handedness based on the written NIfTI affine.
        try:
            final_affine = self.get_affine(scan_id, rid)
            if isinstance(final_affine, list):
                final_affine = final_affine[min(pack_idx, len(final_affine) - 1)]
            bvecs = self._apply_fsl_handedness(bvecs, final_affine)
        except Exception as exc:
            warnings.warn('Could not determine NIfTI handedness for b-vectors '
                          f'({exc}); skipping FSL x-flip.', UserWarning)
        return bvals, bvecs

    def save_bdata(self, scan_id, filename, dir='./', reco_id=1, num_volumes=None, crop=None,
                   pack_idx=0):
        bvals, bvecs = self.get_bdata(scan_id, reco_id=reco_id, voxel_frame=True,
                                      pack_idx=pack_idx)
        # A multi-cycle/repetition DWI keeps every repeat as a separate volume, so
        # the image holds an integer multiple of the per-direction gradient count
        # with the diffusion block repeated per cycle (FG_CYCLE is the outer frame
        # group). Tile to the full acquired sequence BEFORE slicing ``crop`` so
        # crop indices match the NIfTI volume axis (BIDS VOLUME_COUNT_MISMATCH).
        if len(bvals):
            total_volumes = None
            if crop is not None:
                try:
                    fgs = self.get_frame_groups(scan_id, reco_id)
                except Exception:
                    fgs = ()
                vol_prod = 1
                for name, size in fgs:
                    if name not in ('slice', 'echo'):
                        vol_prod *= int(size)
                if vol_prod > len(bvals):
                    total_volumes = vol_prod
                if total_volumes is None:
                    try:
                        nr = (
                            get_value(self.get_method(scan_id), 'PVM_NRepetitions')
                            or get_value(self.get_acqp(scan_id), 'NR')
                        )
                    except Exception:
                        nr = None
                    if nr is not None and int(nr) > 1:
                        total_volumes = len(bvals) * int(nr)
            elif num_volumes:
                total_volumes = num_volumes

            if total_volumes and total_volumes > len(bvals) \
                    and total_volumes % len(bvals) == 0:
                reps = total_volumes // len(bvals)
                bvals = np.tile(bvals, reps)
                bvecs = np.tile(bvecs, reps)

        if crop is not None:
            sl = slice(crop[0], crop[1])
            bvals = bvals[sl]
            bvecs = bvecs[:, sl]
        output_path = os.path.join(dir, filename)

        with open(f'{output_path}.bval', 'w') as bval_fobj:
            bval_fobj.write(' '.join(bvals.astype('str')) + '\n')

        with open(f'{output_path}.bvec', 'w') as bvec_fobj:
            bvec_fobj.writelines(' '.join(row.astype('str')) + '\n' for row in bvecs)

    # BIDS JSON
    def _parse_json(self, scan_id, reco_id, metadata=None):
        from pvraw.api.analyzer.scaninfo import inherit_visu_params

        parameters = self._parameters(scan_id, reco_id)
        acqp = parameters.get('acqp')
        method = parameters.get('method')
        visu_pars = parameters.get('visu_pars')
        # Inherit shared acquisition/equipment/coil Visu parameters onto derived
        # recos (e.g. ISA/DTI maps) even if ScanInfoAnalyzer has not run yet.
        recos = self.avail_reco_id.get(scan_id, [])
        if visu_pars is not None and recos and reco_id is not None and reco_id != recos[0]:
            import contextlib

            with contextlib.suppress(Exception):
                primary_vp = self._parameters(scan_id, recos[0]).get('visu_pars')
                visu_pars = inherit_visu_params(visu_pars, primary_vp)
        # Listed last so acqp/method/visu_pars keep priority. `reco`, `configscan`,
        # `imnd`, and `d3proc` are optional parameter files (including legacy PV2/3).
        reco = parameters.get('reco')
        configscan = parameters.get('configscan')
        imnd = parameters.get('imnd')
        d3proc = parameters.get('d3proc')

        json_obj = {}
        # Resolves the phase-encode AXIS. It is emitted as `PhaseEncodingAxis`, a
        # non-BIDS key, because BIDS `PhaseEncodingDirection` has no unsigned value:
        # a bare 'j' asserts positive polarity. See the note in lib/reference.py.
        encdir_dic = {0: 'i', 1: 'j', 2: 'k'}

        if metadata is None:
            metadata = COMMON_META_REF.copy()
        for k, v in metadata.items():
            val = meta_get_value(v, acqp, method, visu_pars, reco, configscan, imnd, d3proc)
            if k == 'PhaseEncodingAxis' and val is not None:
                # Convert the encoding direction meta data into BIDS format
                # (SliceEncodingDirection is resolved directly to 'k'/None by its
                # mapping and needs no code-to-axis conversion.)
                if isinstance(val, (int, np.integer)):
                    val = encdir_dic[int(val)]
                elif isinstance(val, (list, np.ndarray)):
                    val = list(val)
                    if is_all_element_same(val):
                        # A uniform per-slice direction: reduce to the single
                        # value and convert it like the scalar case below, so a
                        # PV5.1 string code ('col_dir'/'row_dir') becomes a BIDS
                        # axis instead of reaching the sidecar verbatim.
                        v = val[0]
                        if isinstance(v, (int, np.integer)):
                            val = encdir_dic[int(v)]
                        else:
                            encdirs = encdir_code_converter(str(v))
                            val = (encdir_dic[encdirs.index('phase_enc')]
                                   if 'phase_enc' in encdirs else None)
                    else:
                        # handling condition of multiple phase encoding direction
                        updated_val = []
                        for v in val:
                            if isinstance(v, (int, np.integer)):
                                # in PV 6 if each slice package has distinct phase encoding direction
                                updated_val.append(encdir_dic[int(v)])
                            else:
                                # in PV 5.1, element wise code conversion
                                encdirs = encdir_code_converter(str(v))
                                if 'phase_enc' in encdirs:
                                    pe_idx = encdirs.index('phase_enc')
                                    updated_val.append(encdir_dic[pe_idx])
                                else:
                                    updated_val.append(None)
                        val = updated_val
                elif isinstance(val, str):
                    # in PV 5.1, single value code conversion
                    encdirs = encdir_code_converter(val)
                    if 'phase_enc' in encdirs:
                        pe_idx = encdirs.index('phase_enc')
                        val = encdir_dic[pe_idx]
                    else:
                        val = None
                else:
                    raise UnexpectedError('Unexpected phase encoding direction in PV5.1.')
            json_obj[k] = _as_json_value(val)
        return json_obj

    def save_json(self, scan_id, reco_id, filename, dir='./', metadata=None, condition=None,
                  task_name=None, intended_for=None, num_slices=None, repetition_time=None,
                  extra=None):
        json_obj = self._parse_json(scan_id, reco_id, metadata)

        # Fields the caller computed because a per-parameter mapping cannot see what
        # they need -- the method name, the frame-group layout, the written volume
        # count. The ASL block is the whole reason this exists.
        if extra:
            json_obj.update(extra)

        # For func, RepetitionTime is the wall-clock time between volumes, which the
        # converter computes as ScanTime/num_volumes (matching the NIfTI pixdim[4]).
        # This exceeds the sequence VisuAcqRepetitionTime for multi-shot/averaged
        # EPI; anat/dwi keep the sequence TR (they pass repetition_time=None).
        if repetition_time is not None:
            json_obj['RepetitionTime'] = repetition_time

        # SliceTiming must have exactly one entry per reconstructed slice. The
        # mapping derives its length from Bruker NSLICES, which can disagree with
        # the written volume (cropping, slice-pack stacking, single-slice edge
        # cases); when the caller knows the true slice count, drop a mismatched
        # array rather than ship a wrong-length (and thus misleading) SliceTiming.
        if json_obj.get('SliceTiming') is not None and num_slices is not None:
            st = json_obj['SliceTiming']
            st = st if isinstance(st, list) else [st]
            if len(st) == num_slices:
                json_obj['SliceTiming'] = st
            else:
                del json_obj['SliceTiming']
        if condition is not None:
            code, idx = condition
            if code == 'me':    # multi-echo
                if 'EchoTime' in json_obj:
                    te = json_obj['EchoTime']
                    if isinstance(te, list):
                        json_obj['EchoTime'] = te[idx]
                    elif isinstance(te, (int, float)):
                        # Uniform-TE multi-echo collapsed to a scalar by EchoTime
                        # reference mapping; preserve the single scalar TE.
                        json_obj['EchoTime'] = te
                    else:
                        raise InvalidApproach('SingleTE data')
            elif code == 'fm':
                visu_pars = self._get_visu_pars(scan_id, reco_id)
                units = _bids_fieldmap_units(get_value(visu_pars, 'VisuCoreDataUnits'))
                if units is not None:
                    json_obj['Units'] = units
                else:
                    warnings.warn("Could not map Bruker 'VisuCoreDataUnits' to a valid BIDS "
                                  f"fieldmap unit (Hz, rad/s, T); 'Units' omitted from {filename}.json. "
                                  "Set it manually for a valid fieldmap.")
                # IntendedFor (BIDS recommended): subject-relative paths to the target
                # images, set by the converter. Glob patterns are not valid BIDS.
                if intended_for:
                    json_obj['IntendedFor'] = list(intended_for)
            else:
                raise InvalidApproach('Invalid datatype code for json creation')

        # TaskName is REQUIRED for func and must equal the task- entity label.
        if task_name is not None:
            json_obj['TaskName'] = task_name

        # SoftwareVersions is a string in the BIDS schema, but Bruker version
        # fields like <6.0> parse to a float; coerce a present value to str so it
        # validates (a None value is omitted just below).
        if json_obj.get('SoftwareVersions') is not None:
            json_obj['SoftwareVersions'] = str(json_obj['SoftwareVersions'])

        # Omit unmapped fields entirely rather than writing placeholder strings;
        # BIDS sidecars should only contain known values.
        json_obj = {k: v for k, v in json_obj.items() if v is not None}

        # RepetitionTime is mutually exclusive with VolumeTiming, here default with RepetitionTime.
        # https://bids-specification.readthedocs.io/en/latest/04-modality-specific-files/01-magnetic-resonance-imaging-data.html#required-fields
        # To use VolumeTiming, remove the RepetitionTime item in .json file generated from bids_helper.

        if ('RepetitionTime' in json_obj) and ('VolumeTiming' in json_obj) \
                and isinstance(json_obj['RepetitionTime'], (int, float)):
            del json_obj['VolumeTiming']
            msg = "Both 'RepetitionTime' and 'VolumeTiming' exist in your .json file, removed 'VolumeTiming' to make it valid for BIDS.\
            \n To use VolumeTiming, remove the RepetitionTime item but keep VolumeTiming from the .json file generated from bids_helper."
            warnings.warn(msg)

        # Last, so what is validated is exactly what gets written.
        json_obj = _demote_schema_invalid(json_obj, filename)

        with open(os.path.join(dir, f'{filename}.json'), 'w') as f:
            import json
            json.dump(json_obj, f, indent=4)

    def get_scan_time(self, visu_pars=None):
        """Session date and start time, plus the scan end time when given a reco.

        The study date is read in whichever form ParaVision wrote it (see
        ``tabular.parse_datetime``), falling back to ``VisuStudyDate`` /
        ``VisuAcqDate`` (and ``ACQ_time`` / ``ACQ_abs_time``) when the study
        directory has no root ``subject`` file. The end time is
        ``VisuCreationDate`` on PV6 and later; PV5.1 writes that equal to the
        acquisition start, so there it is ``VisuAcqDate`` plus
        ``VisuAcqScanTime``. PV5.1 is told by its date form
        (``HH:MM:SS D Mon YYYY`` -- no ``T``), as `brukerapi` does.
        """
        import datetime as dt
        raw = self._subject_value('SUBJECT_date') or self._subject_value('SUBJECT_study_date')
        stamp = tabular.parse_datetime(raw)
        if stamp is None and visu_pars is not None:
            raw = get_value(visu_pars, 'VisuStudyDate') or get_value(visu_pars, 'VisuAcqDate')
            stamp = tabular.parse_datetime(raw)
        if stamp is None:
            seen_scans = set()
            for scan_id, recos in (self.avail_reco_id or {}).items():
                seen_scans.add(scan_id)
                try:
                    vp = self._get_visu_pars(scan_id, recos[0])
                except Exception:
                    vp = None
                cand = (
                    get_value(vp, 'VisuStudyDate') or get_value(vp, 'VisuAcqDate')
                    if vp is not None else None
                )
                if cand is None:
                    try:
                        acqp = self.get_acqp(scan_id)
                    except Exception:
                        acqp = None
                    cand = (
                        get_value(acqp, 'ACQ_time') or get_value(acqp, 'ACQ_abs_time')
                        if acqp is not None else None
                    )
                stamp = tabular.parse_datetime(cand)
                if stamp is not None:
                    raw = cand
                    break
            if stamp is None and self._study is not None:
                for scan_id in getattr(self._study, 'avail', ()):
                    if scan_id in seen_scans:
                        continue
                    try:
                        acqp = self.get_acqp(scan_id)
                    except Exception:
                        acqp = None
                    cand = (
                        get_value(acqp, 'ACQ_time') or get_value(acqp, 'ACQ_abs_time')
                        if acqp is not None else None
                    )
                    stamp = tabular.parse_datetime(cand)
                    if stamp is not None:
                        raw = cand
                        break
        if stamp is None:
            raise InvalidValueInField(ERROR_MESSAGES['NotIntegrated'])
        result = {'date': stamp.date(), 'start_time': stamp.time()}
        if visu_pars is not None:
            if isinstance(raw, str) and 'T' not in raw:
                start = tabular.parse_datetime(get_value(visu_pars, 'VisuAcqDate'))
                scan_ms = get_value(visu_pars, 'VisuAcqScanTime')
                if start is not None and scan_ms is not None:
                    end = start + dt.timedelta(milliseconds=float(scan_ms))
                    result['scan_time'] = end.time()
            else:
                created = get_value(visu_pars, 'VisuCreationDate')
                if isinstance(created, (list, tuple, np.ndarray)):
                    created = created[0] if len(created) else None
                end = tabular.parse_datetime(created)
                if end is not None:
                    result['scan_time'] = end.time()
        return result

    # printing functions / help documents
    def print_bids(self, scan_id, reco_id, fobj=None, metadata=None):
        if fobj is None:
            import sys
            fobj = sys.stdout
        json_obj = self._parse_json(scan_id, reco_id, metadata)
        for k, val in json_obj.items():
            n_tap = int(5 - int(len(k) / 8))
            if len(k) % 8 >= 7:
                n_tap -= 1
            tap = ''.join(['\t'] * n_tap)
            print(f'{k}:{tap}{val}', file=fobj)

    def info_dict(self):
        """The study summary as one JSON-serialisable dict.

        The single source of truth for ``info()`` and ``pvraw info --json``::

            {'study': {...},
             'scans': [{'scan_id': N, ..., 'recos': [{'reco_id': N, ...}]}]}

        Scans stay in acquisition order with their ids as explicit integer
        fields. A scan or reconstruction that could not be read is kept as an
        entry carrying only its id and an ``error`` message -- for a QC
        consumer an unreadable scan is a finding, not something to omit.
        """
        spine = self._study.info
        return _as_json_value({
            'study': self._study_block(dict(spine['header'] or {})),
            'scans': [self._scan_block(scan_id, header)
                      for scan_id, header in spine['scans'].items()]})

    def _study_block(self, header):
        """The recipe's study header, normalised for machine consumers.

        ``sw_version`` becomes ``pv_version`` (brukerapi's normalisation from
        the first readable reconstruction, falling back to the subject-file
        TITLE); ``institution`` and ``station`` come from the same
        reconstruction, the only place ParaVision writes them; the dates turn
        ISO 8601; sex is replaced by its normalised spelling and
        ``weight_kg``/``age_years`` are derived (``lib.tabular``) where the raw
        values allow it. The raw ``weight`` stays -- it keeps ParaVision's unset
        sentinel visible to QC.
        """
        sw_version = header.pop('sw_version', None)
        facts = self._first_reco_facts()
        header['pv_version'] = facts.get('pv_version') or sw_version
        header['institution'] = facts.get('institution')
        header['station'] = facts.get('station')
        # Identity prefers brukerapi's per-reconstruction properties -- one id
        # vocabulary with its report() (issue #94) -- and the subject-file
        # reads in _STUDY_RECIPE stay as the fallback for a study with no
        # readable reconstruction. `subject_name` stays a subject-file read:
        # upstream has no property for it.
        for key in ('subject_id', 'study_name', 'study_nr'):
            header[key] = facts.get(key) or header.get(key)
        # PV360 records the position in one parameter; older versions split it
        # over entry/position, which subj_entry/subj_pose resolve to the same
        # ``Head_Prone`` vocabulary.
        position = self._subject_value('SUBJECT_study_instrument_position')
        if position is None and self.subj_entry and self.subj_pose:
            position = f'{self.subj_entry}_{self.subj_pose}'
        header['position'] = position
        header['session'] = self.session_id
        stamp = facts.get('date') or tabular.parse_datetime(header.get('date'))
        if stamp:
            # Wall-clock, naive, whole seconds: brukerapi's date is offset-aware
            # with microseconds on PV6+, the subject file's is naive -- same
            # reasoning as tabular.parse_datetime, and one stable format.
            header['date'] = stamp.replace(microsecond=0, tzinfo=None).isoformat()
        born = tabular.parse_date(header.get('dob'))
        if born:
            header['dob'] = born.isoformat()
        header['sex'] = tabular.sex(self.subject) or header.get('sex')
        header['weight_kg'] = tabular.weight_kg(self.subject)
        header['age_years'] = tabular.age_years(self.subject)
        return header

    def _first_reco_facts(self):
        """Study-wide facts ParaVision writes per reconstruction, from the first
        readable one: `brukerapi`'s ParaVision version and identity properties
        -- ``subj_id``, ``study_id``, ``study_nr``, ``date``, which 2dseq reads
        from ``VisuSubjectId``/``VisuStudyId``/``VisuStudyNumber``/
        ``VisuStudyDate`` since 0.4.6 (isi-nmr/brukerapi-python#219/#220) --
        plus ``VisuInstitution`` and ``VisuStation``. Empty when no
        reconstruction reads; a property brukerapi could not fill (``''`` is
        its absent value) is left out."""
        for scan_id, recos in self.avail_reco_id.items():
            try:
                dataset = self._study.get_scan(scan_id).get_dataset(recos[0])
                visu_pars = self._get_visu_pars(scan_id, recos[0])
                version = self._pv_version(dataset, visu_pars)
            except Exception:
                version = None
            if version is not None:
                acqp = dataset.parameters.get('acqp')
                facts = {'pv_version': version,
                         'institution': get_value(visu_pars, 'VisuInstitution') or get_value(acqp, 'ACQ_institution'),
                         'station': get_value(visu_pars, 'VisuStation') or get_value(acqp, 'INSTRUM'),
                         'subject_id': dataset.get('subj_id'),
                         'study_name': dataset.get('study_id'),
                         'study_nr': dataset.get('study_nr'),
                         'date': dataset.get('date')}
                return {k: v for k, v in facts.items() if v not in (None, '')}
        return {}

    def _scan_block(self, scan_id, header):
        entry = {'scan_id': scan_id,
                 **{k: v for k, v in header.items() if k != 'recos'}}
        if 'error' in header:
            entry['recos'] = []
            return entry
        entry['diffusion'] = self._diffusion_summary(scan_id)
        entry['recos'] = [self._reco_block(scan_id, reco_id, reco_header)
                          for reco_id, reco_header in (header.get('recos') or {}).items()]
        return entry

    def _diffusion_summary(self, scan_id):
        """``{'num_bvals', 'num_directions'}``, or None without diffusion parameters."""
        method = self.get_method(scan_id)
        bvals = get_value(method, 'PVM_DwEffBval')
        bvecs = get_value(method, 'PVM_DwGradVec')
        if bvals is None and bvecs is None:
            return None
        return {'num_bvals': int(np.size(bvals)) if bvals is not None else 0,
                'num_directions': len(bvecs) if bvecs is not None else 0}

    def _reco_block(self, scan_id, reco_id, header):
        if 'error' in header:
            return {'reco_id': reco_id, 'error': header['error']}
        entry = {'reco_id': reco_id, **header}
        # The recipe dicts are cached on the Study; never append into them.
        entry['warns'] = list(header.get('warns') or [])
        try:
            self._enrich_reco(entry, scan_id, reco_id)
        except Exception as error:
            entry['warns'].append(
                f'Could not derive the assembled-image fields ({error}).')
        return entry

    def _enrich_reco(self, entry, scan_id, reco_id):
        """The fields derived from the assembled image rather than the recipe."""
        from . import bids  # deferred: importing bids loads the BIDS schema

        dataset = self._study.get_scan(scan_id).get_dataset(reco_id)
        visu_pars = self._get_visu_pars(scan_id, reco_id)
        groups = self.get_frame_groups(scan_id, reco_id)
        _, dim_class = self._get_dim_info(visu_pars, dataset=dataset)
        entry['dim_class'] = dim_class
        spatial = dim_class == 'spatial_only'
        entry['shape'] = image_shape(dataset) if spatial else None
        volumes = [size for name, size in groups
                   if not re.search('slice', name, re.IGNORECASE)]
        entry['num_volumes'] = int(np.prod(volumes or [1]))
        scan_time = entry.get('scan_time_ms')
        entry['temporal_resolution_ms'] = (scan_time / entry['num_volumes']
                                           if scan_time else None)
        entry['frame_groups'] = [[name, int(size)] for name, size in groups]
        entry['derived'] = derived.is_derived(groups)
        entry['bids'] = bids.predict_conversion(
            self.get_method(scan_id), visu_pars, groups, acqp=self.get_acqp(scan_id))

    def info(self, io_handler=None):
        """Print the study summary -- the text rendering of ``info_dict``.

        Args:
            io_handler: IO handler where to print out
        """
        if io_handler is None:
            import sys
            io_handler = sys.stdout

        if not self._is_pvdataset:
            io_handler.write(f"'{self.path}' is not a valid PvDataset "
                             "(no subject file or no scans found).\n")
            return

        print('\n'.join(self._render_info(self.info_dict())), file=io_handler)

    @staticmethod
    def _pv_version(dataset, visu_pars):
        """The ParaVision version, as `brukerapi` normalises it.

        ``VisuCreatorVersion`` is not always a bare version -- PV5.1 writes
        ``5.1;5.1``. The direct read stays as the fallback for a dataset whose
        properties did not resolve.
        """
        version = dataset.get('pv_version')
        return str(version) if version is not None else get_value(visu_pars, 'VisuCreatorVersion')

    @classmethod
    def _render_info(cls, info):
        """``info_dict``'s content as the lines ``info`` prints."""
        study = info['study']
        title = f"Paravision {study.get('pv_version')}"
        lines = [title, '-' * len(title)]
        weight_kg = study.get('weight_kg')
        age = study.get('age_years')
        # The UIDs and modalities are in the JSON only: one-line noise to a reader.
        rows = [('User Account', study.get('user_account')),
                ('Operator', study.get('operator')),
                ('Institution', study.get('institution')),
                ('Station', study.get('station')),
                ('Date', study.get('date')),
                ('Subject ID', study.get('subject_id')),
                ('Subject Name', study.get('subject_name')),
                ('Session ID', study.get('session')),
                ('Study Name', study.get('study_name')),
                ('Study Nr', study.get('study_nr')),
                ('Purpose', study.get('purpose')),
                ('Study Comment', study.get('study_comment')),
                ('Remarks', study.get('remarks')),
                ('Date of Birth', study.get('dob')),
                ('Sex', study.get('sex')),
                ('Age', f'{age} years' if age is not None else None),
                ('Weight', f'{weight_kg} kg' if weight_kg is not None
                           else study.get('weight')),
                ('Subject Type', study.get('subject_type')),
                ('Position', study.get('position')),
                ('ATS', study.get('use_ats')),
                ('Animal Bed', study.get('animal_bed'))]
        lines.extend(f'{label + ":":<15}{value}' for label, value in rows
                     if value is not None)
        lines.append('\n[ScanID]  Sequence::Protocol::ScanName')
        for scan in info['scans']:
            lines.extend(cls._render_scan(scan))
        lines.append('')
        return lines

    @classmethod
    def _render_scan(cls, scan):
        sid = str(scan['scan_id']).zfill(3)
        if 'error' in scan:
            return [f'[{sid}]  ERROR: {scan["error"]}']
        lines = [(f'[{sid}]  {scan.get("sequence")}::{scan.get("protocol")}'
                  f'::{scan.get("scan_name")}'),
                 '      [ TR: {} ms, TE: {} ms, pixelBW: {} Hz, FlipAngle: {} degree ]'
                 .format(cls._fmt_num(scan.get('tr_ms')), cls._fmt_num(scan.get('te_ms')),
                         cls._fmt_num(scan.get('pixel_bandwidth_hz')),
                         cls._fmt_num(scan.get('flip_angle_deg')))]
        extras = [(label, scan.get(key)) for label, key in
                  (('acquired', 'acq_date'), ('nucleus', 'nucleus'),
                   ('NA', 'num_averages'), ('NR', 'num_repetitions'),
                   ('TI', 'ti_ms'), ('ETL', 'echo_train_length'))]
        extras = [f'{label}: {cls._fmt_num(value)}{" ms" if label == "TI" else ""}'
                  for label, value in extras if value is not None]
        if extras:
            lines.append('      [ ' + ', '.join(extras) + ' ]')
        for reco in scan.get('recos') or []:
            lines.extend(cls._render_reco(reco))
        return lines

    @classmethod
    def _render_reco(cls, reco):
        rid = str(reco['reco_id']).zfill(2)
        if 'error' in reco:
            return [f'    [{rid}] ERROR: {reco["error"]}']
        if reco.get('dim_class') != 'spatial_only':
            return [f'    [{rid}] dim: {reco.get("dim")}, {reco.get("dim_class")}']
        shape = ' x '.join(map(str, reco.get('shape') or []))
        fov = ' x '.join(map(str, reco.get('fov_mm') or []))
        resol = list(reco.get('resolution_mm') or [])
        if len(resol) == 2 and reco.get('slice_distances_mm'):
            resol = resol + [reco['slice_distances_mm'][0]]
        s_resol = ' x '.join(f'{r:.3f}' for r in resol)
        t_resol = reco.get('temporal_resolution_ms')
        t_resol = f'{t_resol:.3f}' if t_resol is not None else ''
        lines = [(f'    [{rid}] dim: {reco.get("dim")}D, matrix_size: {shape}, '
                  f'fov_size: {fov} (unit:mm)'),
                 (f'         spatial_resol: {s_resol} (unit:mm), '
                  f'temporal_resol: {t_resol} (unit:ms)')]
        tags = []
        if reco.get('derived'):
            tags.append('derived')
        if reco.get('bids'):
            tags.append('bids: ' + '/'.join(
                filter(None, [reco['bids'].get('datatype'), reco['bids'].get('suffix')])))
        if tags:
            lines.append('         ' + ', '.join(tags))
        lines.extend(f'         warning: {warn}' for warn in reco.get('warns') or [])
        return lines

    @staticmethod
    def _fmt_num(value):
        """Numbers as ``info`` prints them: 2 decimals, lists comma-joined."""
        if value is None:
            return ''
        if isinstance(value, (list, tuple)):
            return ','.join(BrukerLoader._fmt_num(v) for v in value)
        if isinstance(value, float):
            return f'{value:.2f}'
        return str(value)

    # DTI
    @staticmethod
    def _get_bdata(method):
        """Extract, format, and return diffusion bval and bvec."""
        from pvraw.api.helper.diffusion import extract_bdata
        return extract_bdata(method)

    @staticmethod
    def _get_dim_info(visu_pars, dataset=None):
        """Check whether the frame contains only spatial dimensions."""
        if visu_pars is not None:
            dim = int(get_value(visu_pars, 'VisuCoreDim'))
            dim_desc = [str(d) for d in np.atleast_1d(get_value(visu_pars, 'VisuCoreDimDesc'))]
        elif dataset is not None:
            acqp = dataset.parameters.get('acqp')
            imnd = dataset.parameters.get('imnd')
            dim = int(get_value(acqp, 'ACQ_dim') or get_value(imnd, 'IMND_dim')
                      or len(dataset.shape_block) or 2)
            acq_desc = get_value(acqp, 'ACQ_dim_desc')
            if acq_desc is not None:
                dim_desc = [str(d).lower() for d in np.atleast_1d(acq_desc)]
            else:
                dim_desc = [str(d).lower() for d in dataset.dim_type
                            if str(d).lower() != 'frame' and not str(d).upper().startswith('FG_')]
        else:
            return 0, 'contain_other'

        if not all(x == 'spatial' for x in dim_desc):
            if 'spectroscopic' in dim_desc:
                return dim, 'contain_spectroscopic'  # spectroscopic data
            elif 'temporal' in dim_desc:
                return dim, 'contain_temporal'  # unexpected data
            else:
                return dim, 'contain_other'  # other non-image content
        else:
            return dim, 'spatial_only'

    def _get_slice_info(self, scan_id, reco_id):
        """Slice packages of a reconstruction: counts and distances per pack."""
        return self._study.get_scan(scan_id).get_scaninfo(reco_id).slicepack

    def _get_visu_pars(self, scan_id, reco_id):
        self._inspect_ids(scan_id, reco_id)
        return self._study.get_scan(scan_id).get_visu_pars(reco_id)

    def _inspect_ids(self, scan_id, reco_id):
        avail = self.avail_reco_id
        if scan_id not in avail:
            print('[Error] Invalid Scan ID.\n'
                  f'  - Your input: {scan_id}\n'
                  f'  - Available Scan IDs: {list(avail.keys())}')
            raise ValueError
        if reco_id not in avail[scan_id]:
            print('[Error] Invalid Reco ID.\n'
                  f'  - Your input: {reco_id}\n'
                  f'  - Available Reco IDs: {avail[scan_id]}')
            raise ValueError
