"""Schema-driven BIDS path construction and sidecar value checking.

This module replaces the hand-rolled filename/entity-ordering logic that used to
live in ``pvraw.scripts.pvraw``.  Filenames are assembled from the authoritative
BIDS schema (``bidsschematools``, the schema engine that ships with PyBIDS) so that
entity ordering, allowed suffixes per datatype, and label validity always track the
specification rather than a frozen copy of it.

Why ``bidsschematools`` instead of ``pybids.layout.writing.build_path``: PyBIDS'
bundled ``default_path_patterns`` lag the schema (e.g. they reject the valid
``_magnitude`` fieldmap suffix, only allowing ``magnitude1``/``magnitude2``).  The
schema is the source of truth used by the reference ``bids-validator``.
"""
import re

from bidsschematools import schema as _bst_schema
from jsonschema import Draft202012Validator, FormatChecker

from . import asl, derived
from .errors import InvalidApproach
from .utils import get_value

_SCHEMA = _bst_schema.load_schema()

#: BIDS version of the loaded schema.  The single source for the ``BIDSVersion`` we
#: write and for the schema tag we validate against, so a dataset can never claim one
#: version while being checked against another.  Bumping ``bidsschematools`` in
#: ``uv.lock`` is what moves this -- there is no literal to forget.
BIDS_VERSION = _SCHEMA.bids_version

#: BIDS entity *long* names in canonical filename order (e.g. ``acquisition``).
ENTITY_ORDER = list(_SCHEMA.rules.entities)

#: Map of long entity name -> short key used in filenames (e.g. ``acquisition`` -> ``acq``).
ENTITY_KEY = {name: ent.name for name, ent in _SCHEMA.objects.entities.items()}

#: Datasheet column name -> BIDS long entity name.
COLUMN_TO_ENTITY = {
    'task': 'task',
    'acq': 'acquisition',
    'ce': 'ceagent',
    'rec': 'reconstruction',
    'dir': 'direction',
    'run': 'run',
    'inv': 'inversion',
    'flip': 'flip',
    'mt': 'mtransfer',
    'part': 'part',
    'echo': 'echo',
    'nuc': 'nucleus',
    'voi': 'volume',
}

#: Datatypes pvraw emits into the validated BIDS tree.
DATATYPES = ('anat', 'func', 'dwi', 'fmap', 'perf', 'mrs')

_LABEL_RE = re.compile(r'^[0-9a-zA-Z]+$')


def suffixes_for(datatype):
    """Return the set of valid BIDS suffixes for a raw ``datatype``."""
    out = set()
    group = _SCHEMA.rules.files.raw.get(datatype, {})
    for rule in group.values():
        out.update(rule.get('suffixes', []))
    return out


def default_suffix(datatype, method):
    """Best-guess BIDS suffix for a scan when the datasheet leaves ``modality`` blank.

    Returns ``None`` when no valid BIDS suffix can be inferred; the caller is then
    responsible for routing the scan out of the validated tree (e.g. ``.bidsignore``)
    rather than emitting an invalid suffix derived from the Bruker method string.
    """
    if datatype == 'func':
        return 'bold'
    if datatype == 'dwi':
        return 'dwi'
    if datatype == 'perf':
        return 'asl'
    if datatype == 'anat':
        if re.search('mge', method, re.IGNORECASE):
            return 'MEGRE'
        if re.search('flash', method, re.IGNORECASE):
            return 'FLASH'
        if re.search('rare', method, re.IGNORECASE):
            return 'T2w'
        if re.search('msme', method, re.IGNORECASE):
            return 'MESE'
    return None


def entity_allowed(datatype, suffix, entity_long_name):
    """True when BIDS allows ``entity_long_name`` on ``(datatype, suffix)``."""
    group = _SCHEMA.rules.files.raw.get(datatype, {})
    return any(
        suffix in rule.get('suffixes', []) and entity_long_name in rule.get('entities', {})
        for rule in group.values()
    )


def complex_parts(visu_pars, frame_groups):
    """Return ordered BIDS ``part-`` labels for a complex or non-magnitude reco.

    * For ``FG_COMPLEX`` (real+imag packed in one reco), returns e.g.
      ``['real', 'imag']`` in the axis order declared by ``VisuCoreFrameType`` /
      ``VisuFGElemId``.
    * For a single non-magnitude reconstruction (``PHASE_IMAGE``, ``REAL_IMAGE``,
      ``IMAGINARY_IMAGE``), returns ``['phase']`` / ``['real']`` / ``['imag']``.
    * For standard ``MAGNITUDE_IMAGE`` (or absent), returns ``[]``.
    """
    ft_map = {
        'MAGNITUDE_IMAGE': 'mag',
        'PHASE_IMAGE': 'phase',
        'REAL_IMAGE': 'real',
        'IMAGINARY_IMAGE': 'imag',
    }
    id_map = {
        'COMPLEX_REAL': 'real',
        'COMPLEX_IMAG': 'imag',
        'COMPLEX_MAG': 'mag',
        'COMPLEX_PHASE': 'phase',
    }
    has_complex = any(name == 'complex' and size > 1 for name, size in (frame_groups or ()))
    raw_ft = get_value(visu_pars, 'VisuCoreFrameType')
    if has_complex:
        if raw_ft is not None and not isinstance(raw_ft, str):
            mapped = [ft_map.get(str(x).strip().upper()) for x in raw_ft]
            if len(mapped) >= 2 and all(mapped):
                return mapped
        raw_ids = get_value(visu_pars, 'VisuFGElemId')
        if raw_ids is not None and not isinstance(raw_ids, str):
            mapped = [id_map.get(str(x).strip().upper()) for x in raw_ids]
            if len(mapped) >= 2 and all(mapped):
                return mapped
        return ['real', 'imag']
    if isinstance(raw_ft, str):
        label = ft_map.get(raw_ft.strip().upper())
        if label and label != 'mag':
            return [label]
    return []


def is_non_mri_modality(visu_pars):
    """True when ``VisuInstanceModality`` declares a non-MRI modality (e.g. PT, CT)."""
    mod = get_value(visu_pars, 'VisuInstanceModality')
    if mod is None:
        return False
    token = str(mod).strip().upper()
    return bool(token) and token != 'MR'


def validate_suffix(datatype, suffix):
    """Raise ``InvalidApproach`` unless ``suffix`` is valid for ``datatype``."""
    if datatype not in DATATYPES:
        raise InvalidApproach(
            f"'{datatype}' is not a BIDS datatype handled by pvraw {DATATYPES}.")
    valid = suffixes_for(datatype)
    if suffix not in valid:
        raise InvalidApproach(
            f"'{suffix}' is not a valid BIDS suffix for datatype '{datatype}'. "
            f"Valid suffixes: {sorted(valid)}.")
    return True


def build_stem(entities, suffix):
    """Assemble a BIDS filename stem (no extension) in canonical entity order.

    ``entities`` maps long entity names (e.g. ``subject``, ``acquisition``) to values;
    ``None``/empty values are skipped.  Ordering follows the BIDS schema, which fixes
    the long-standing bug where ``dir`` was emitted before ``rec``.
    """
    parts = []
    for name in ENTITY_ORDER:
        val = entities.get(name)
        if val is None or val == '':
            continue
        parts.append(f'{ENTITY_KEY[name]}-{val}')
    parts.append(suffix)
    return '_'.join(parts)


def build_prefix(entities, datatype):
    """Return ``(relative_dir, prefix)`` excluding ``run``/``echo``/suffix.

    pvraw appends ``_run-XX``, ``_echo-X`` and the suffix downstream (run indices are
    resolved only after conflict detection, echoes only while splitting multi-echo
    volumes).  This returns everything up to but not including those, in canonical
    schema order, so the later appends land in the spec-correct positions.
    """
    trimmed = {k: v for k, v in entities.items() if k not in ('run', 'echo')}
    subject = trimmed.get('subject')
    session = trimmed.get('session')
    if not subject:
        raise InvalidApproach('A subject label is required to build a BIDS path.')

    parts = []
    for name in ENTITY_ORDER:
        if name in ('run', 'echo'):
            continue
        val = trimmed.get(name)
        if val is None or val == '':
            continue
        parts.append(f'{ENTITY_KEY[name]}-{val}')

    rel_parts = [f'sub-{subject}']
    if session:
        rel_parts.append(f'ses-{session}')
    rel_parts.append(datatype)
    return '/'.join(rel_parts), '_'.join(parts)


def build_path(entities, datatype, suffix, validate=True):
    """Return ``(relative_dir, stem)`` for a scan.

    ``relative_dir`` is the datatype directory relative to the dataset root
    (``sub-XX[/ses-YY]/<datatype>``); ``stem`` is the filename without extension.
    """
    if validate:
        validate_suffix(datatype, suffix)
    subject = entities.get('subject')
    session = entities.get('session')
    if not subject:
        raise InvalidApproach('A subject label is required to build a BIDS path.')

    rel_parts = [f'sub-{subject}']
    if session:
        rel_parts.append(f'ses-{session}')
    rel_parts.append(datatype)
    rel_dir = '/'.join(rel_parts)
    return rel_dir, build_stem(entities, suffix)


def is_valid_label(value):
    """True when ``value`` is a valid BIDS entity label/index (alphanumeric only)."""
    return bool(_LABEL_RE.match(str(value)))


# --------------------------------------------------------------------------- #
# Conversion prediction
#
# What a scan would become in BIDS, decided from its parameters alone. The
# same rules prefill the `bids_helper` datasheet (scripts/pvraw.py adds its
# datasheet-editing warnings on top of them).
# --------------------------------------------------------------------------- #

def datatype_of_method(method_name):
    """The BIDS datatype a Bruker method name maps to, else ``'etc'``.

    'epi' is checked against 'dti' first: a DtiEpi method is diffusion,
    not a functional run.
    """
    name = str(method_name)
    if re.search('epi', name, re.IGNORECASE) and not re.search('dti', name, re.IGNORECASE):
        return 'func'
    if re.search('dti', name, re.IGNORECASE):
        return 'dwi'
    if re.search('flash|rare|mge', name, re.IGNORECASE):
        return 'anat'
    if re.search('fieldmap', name, re.IGNORECASE):
        return 'fmap'
    if re.search('msme', name, re.IGNORECASE):
        return 'anat'
    return 'etc'


def fieldmap_plan(visu_pars, frame_groups, has_hz_sibling=False):
    """Return ``[(suffix, start, end), ...]`` rows for a Bruker FieldMap reco.

    Bruker FieldMap reconstructions come in four layouts across PV5.1-PV360:
    1. PV5.1 dual-frame ``['Hz', 'a.u.']`` (2 volumes: B0 map + magnitude) ->
       ``[('fieldmap', None, None), ('magnitude', None, None)]`` (selected by
       volume index from the split list, without cropping Z).
    2. PV6/PV7/PV360 single 3D B0 map (``VisuCoreDataUnits = 'Hz'/'rad/s'/'T'``) ->
       ``[('fieldmap', None, None)]``.
    3. Phase reco (``VisuCoreFrameType == 'PHASE_IMAGE'``): omitted (``[]``)
       when the same scan also carries a direct Hz ``fieldmap`` reco
       (``has_hz_sibling=True``) so BIDS Case 3 (``fieldmap`` + ``magnitude``)
       is not mixed with Case 1/2 phase rows; otherwise 2 echoes ->
       ``[('phase1', None, None), ('phase2', None, None)]`` and single volume
       -> ``[('phasediff', None, None)]``.
    4. Separate magnitude reco (``VisuCoreDataUnits = None/'a.u.'``):
       when the same scan also carries a Hz ``fieldmap`` reco
       (``has_hz_sibling=True``), emit ``[('magnitude', None, None)]`` to
       satisfy BIDS Case 3 (``FIELDMAP_WITHOUT_MAGNITUDE_FILE``); otherwise 2
       echoes -> ``[('magnitude1', None, None), ('magnitude2', None, None)]``
       and single volume -> ``[('magnitude', None, None)]``.
    """
    from .loader import _bids_fieldmap_units

    raw_units = get_value(visu_pars, 'VisuCoreDataUnits')
    units_seq = (list(raw_units)
                 if isinstance(raw_units, (list, tuple)) or hasattr(raw_units, '__array__')
                 else ([raw_units] if raw_units is not None else []))
    n_echo = next((int(size) for name, size in (frame_groups or ()) if name == 'echo'), 1)

    if len(units_seq) >= 2 and _bids_fieldmap_units(units_seq[0]) is not None \
            and _bids_fieldmap_units(units_seq[1]) is None:
        return [('fieldmap', None, None), ('magnitude', None, None)]
    if units_seq and _bids_fieldmap_units(units_seq[0]) is not None:
        return [('fieldmap', None, None)]

    raw_ft = get_value(visu_pars, 'VisuCoreFrameType')
    ft_seq = (
        [str(x).strip().upper() for x in raw_ft]
        if (isinstance(raw_ft, (list, tuple)) or hasattr(raw_ft, '__array__'))
        else ([str(raw_ft).strip().upper()] if raw_ft is not None else [])
    )
    if ft_seq and all(ft == 'PHASE_IMAGE' for ft in ft_seq):
        if has_hz_sibling:
            return []
        if n_echo == 2:
            return [('phase1', None, None), ('phase2', None, None)]
        return [('phasediff', None, None)]

    if has_hz_sibling:
        return [('magnitude', None, None)]
    if n_echo == 2:
        return [('magnitude1', None, None), ('magnitude2', None, None)]
    return [('magnitude', None, None)]


def is_localizer_protocol(visu_pars, acqp=None):
    """True when the acquisition protocol names a localizer/tripilot scan."""
    protocol = (get_value(visu_pars, 'VisuAcquisitionProtocol')
                or get_value(acqp, 'ACQ_protocol_name')
                or get_value(acqp, 'ACQ_scan_name'))
    return bool(protocol and re.search('tripilot|localizer', str(protocol), re.IGNORECASE))


def predict_conversion(method, visu_pars, frame_groups, acqp=None):
    """Predicted BIDS ``{'datatype', 'suffix'}`` for one reconstruction, or None.

    `method` is the scan's method file (falling back to ``acqp.ACQ_method`` on
    legacy PV2/3 scans without a PVM ``method`` file) and `frame_groups` the
    ``(name, size)`` list from ``api.helper.frame_groups``. None means pvraw
    would not convert this reconstruction into the validated tree without the
    user's say -- a localizer, a derived stack with no single BIDS suffix, a
    single-volume EPI, or a method the rules do not recognise. No heuristic
    goes beyond the datasheet-prefill rules on purpose.

    A field map predicts ``{'datatype': 'fmap', 'suffix': None}`` when one
    reconstruction splits into multiple suffixes (e.g. PV5.1 fieldmap+magnitude
    or 2-echo magnitude1+magnitude2), or the single suffix when unambiguous.
    """
    if is_non_mri_modality(visu_pars):
        return None
    method_name = get_value(method, 'Method') or get_value(acqp, 'ACQ_method')
    if method_name is None or is_localizer_protocol(visu_pars, acqp=acqp):
        return None
    from . import mrs

    if mrs.is_mrs_scan(method=method, acqp=acqp, visu_pars=visu_pars):
        return {'datatype': 'mrs', 'suffix': mrs.classify_mrs(method, acqp, visu_pars)}
    method_name = str(method_name)
    if derived.is_derived(frame_groups):
        found = derived.isa_map(visu_pars, method=method)
        if found:
            return {'datatype': 'anat', 'suffix': found[1]}
        if derived.dti_maps(visu_pars):
            return {'datatype': 'dwi', 'suffix': None}
        return None
    if derived.is_derived_registered(visu_pars):
        return None
    if asl.is_paired_asl(method_name, method, visu_pars):
        return {'datatype': 'perf', 'suffix': 'asl'}
    if asl.labeling_type(method_name):
        # Single-mode FAIR (SELECTIVE/NONSELECTIVE) lacks control/label pairs.
        return None
    datatype = datatype_of_method(method_name)
    if datatype == 'func':
        try:
            repetitions = int(get_value(method, 'PVM_NRepetitions')
                              or get_value(acqp, 'NR') or 1)
        except Exception:
            repetitions = 1
        # A BOLD time-series needs more than one volume (BIDS BOLD_NOT_4D).
        return {'datatype': 'func', 'suffix': 'bold'} if repetitions > 1 else None
    if datatype == 'dwi':
        return {'datatype': 'dwi', 'suffix': 'dwi'}
    if datatype == 'fmap':
        return {'datatype': 'fmap', 'suffix': None}
    if datatype == 'anat':
        if re.search('rarevtr', method_name, re.IGNORECASE):
            # Variable-TR RAREVTR stacks vary TR across FG_MOVIE; only single-TR
            # acquisitions map to a standard anatomical suffix.
            multi_tr = any(name == 'movie' and size > 1 for name, size in frame_groups)
            if multi_tr:
                return None
            multi_echo = any(name == 'echo' and size > 1 for name, size in frame_groups)
            return {'datatype': 'anat', 'suffix': 'MESE' if multi_echo else 'T2w'}
        if re.search('mge', method_name, re.IGNORECASE):
            multi_echo = any(name == 'echo' and size > 1 for name, size in frame_groups)
            return {'datatype': 'anat', 'suffix': 'MEGRE' if multi_echo else 'T2starw'}
        if re.search('msme', method_name, re.IGNORECASE):
            # Only a genuinely multi-echo reconstruction is a MESE; a
            # single-echo MSME is a plain T2-weighted image.
            multi_echo = any(name == 'echo' and size > 1 for name, size in frame_groups)
            return {'datatype': 'anat', 'suffix': 'MESE' if multi_echo else 'T2w'}
        return {'datatype': 'anat', 'suffix': default_suffix('anat', method_name)}
    return None


# --------------------------------------------------------------------------- #
# Fieldmap pairing
# --------------------------------------------------------------------------- #

#: Suffixes whose images are distorted by B0 inhomogeneity, so a fieldmap can
#: correct them. Anatomical scans are not in the list: they are not EPI readouts,
#: and naming one here would claim a correction nobody applies.
CORRECTABLE_SUFFIXES = ('bold', 'sbref', 'dwi', 'asl')

#: Fieldmap suffixes. `epi` is both -- a reversed-PE spin-echo IS the fieldmap --
#: so it is listed here and deliberately not above.
FIELDMAP_SUFFIXES = ('fieldmap', 'phasediff', 'phase1', 'phase2', 'epi')


def suffix_of(filename):
    """The BIDS suffix of a filename, or None."""
    stem = str(filename).split('/')[-1].split('.')[0]
    return stem.rsplit('_', 1)[-1] if '_' in stem else None


def _fmap_group_prefix(filename):
    """Entity prefix shared by companion ``phase1``/``phase2`` files of one source."""
    prefix = str(filename).rsplit('_', 1)[0]
    return re.sub(r'_chunk-[0-9a-zA-Z]+', '', prefix)


def pair_fieldmap_groups(rows):
    """Map each logical fieldmap group onto the images it plausibly corrects.

    Returns ``[(fieldmaps, targets), ...]`` where each ``fieldmaps`` list holds
    every fieldmap file belonging to one measurement (for example
    ``['..._phase1.nii.gz', '..._phase2.nii.gz']`` from a 2-echo phase
    reconstruction, or ``['..._fieldmap.nii.gz']`` for a direct B0 map) so
    callers assign one shared ``B0FieldIdentifier`` and the same targets.

    When a direct ``_fieldmap`` shares an ``acq_time`` with ``_phase1``,
    ``_phase2``, or ``_phasediff`` files from the same acquisition, the direct
    ``_fieldmap`` takes priority for subsequent targets and the redundant phase
    files stay unlinked.
    """
    if any(r.get('b0group') for r in rows):
        return _pair_groups_by_label(rows)
    return _pair_groups_by_time(rows)


def pair_fieldmaps(rows):
    """Map each fieldmap onto the images it plausibly corrects.

    ``rows`` are ``{'filename', 'acq_time'}`` dicts for one subject/session, i.e.
    what ``_scans.tsv`` already collects.

    The rule is: a fieldmap corrects the correctable images acquired AFTER it and
    before the next fieldmap. Claiming every image in the session instead is wrong
    the moment a session has two fieldmaps, which is the normal case -- and on the
    PV6 corpus study it would wrongly claim three dwi runs acquired an hour BEFORE
    the fieldmap was measured. Companion ``phase1``/``phase2`` files from the same
    source form one logical fieldmap group and receive the same targets.

    This is inference about intent, not something Bruker records. Nothing in the
    file says which images a fieldmap was meant for, so callers must let the user
    override it.

    A row carrying a ``b0group`` label overrides all of that: rows sharing a label
    are paired with each other and acquisition order is not consulted. That is the
    datasheet's say, and it wins because the operator knows what the fieldmap was
    for and the clock does not.

    Returns ``{fieldmap filename: [target filename, ...]}``, fieldmaps with no
    targets included, so a caller can report them.
    """
    pairs = {}
    for fieldmaps, targets in pair_fieldmap_groups(rows):
        for fieldmap in fieldmaps:
            pairs[fieldmap] = list(targets)
    return pairs


def _pair_groups_by_label(rows):
    groups = []
    for label in sorted({r.get('b0group') for r in rows if r.get('b0group')}):
        bucket = [r for r in rows if r.get('b0group') == label]
        maps = sorted(
            r['filename'] for r in bucket
            if suffix_of(r['filename']) in FIELDMAP_SUFFIXES
        )
        targets = [r['filename'] for r in bucket
                   if suffix_of(r['filename']) in CORRECTABLE_SUFFIXES]
        if maps:
            groups.append((maps, targets))
    return groups


def _pair_groups_by_time(rows):
    ordered = sorted((r for r in rows if r.get('acq_time')),
                     key=lambda r: (r['acq_time'], r['filename']))
    groups = []
    current = None
    current_phase_prefix = None

    idx = 0
    n = len(ordered)
    while idx < n:
        acq_time = ordered[idx]['acq_time']
        batch = []
        while idx < n and ordered[idx]['acq_time'] == acq_time:
            batch.append(ordered[idx])
            idx += 1

        fmap_rows = [r for r in batch if suffix_of(r['filename']) in FIELDMAP_SUFFIXES]
        target_rows = [r for r in batch if suffix_of(r['filename']) in CORRECTABLE_SUFFIXES]

        if fmap_rows:
            direct = [r['filename'] for r in fmap_rows if suffix_of(r['filename']) == 'fieldmap']
            phase_by_prefix = {}
            phasediff = []
            other = []
            for r in fmap_rows:
                fname = r['filename']
                sfx = suffix_of(fname)
                if sfx == 'fieldmap':
                    continue
                if sfx in ('phase1', 'phase2'):
                    phase_by_prefix.setdefault(_fmap_group_prefix(fname), []).append(fname)
                elif sfx == 'phasediff':
                    phasediff.append(fname)
                else:
                    other.append(fname)

            if direct:
                # Give direct Hz _fieldmap priority over redundant phase/phasediff
                # files from the same acquisition timestamp.
                for fname in direct:
                    current = ([fname], [])
                    current_phase_prefix = None
                    groups.append(current)
                for _, fnames in sorted(phase_by_prefix.items()):
                    groups.append((sorted(fnames), []))
                for fname in phasediff:
                    groups.append(([fname], []))
                for fname in other:
                    current = ([fname], [])
                    current_phase_prefix = None
                    groups.append(current)
            else:
                for prefix, fnames in sorted(phase_by_prefix.items()):
                    if (current is not None
                            and current_phase_prefix == prefix
                            and not current[1]):
                        current[0].extend(fnames)
                        current[0].sort()
                    else:
                        current = (sorted(fnames), [])
                        current_phase_prefix = prefix
                        groups.append(current)
                for fname in phasediff + other:
                    current = ([fname], [])
                    current_phase_prefix = None
                    groups.append(current)

        for r in target_rows:
            if current is not None:
                current[1].append(r['filename'])

    return groups


# --------------------------------------------------------------------------- #
# Sidecar value checking
#
# Which fields a sidecar must carry is decided by ``rules/sidecars``, whose
# selectors are a small expression language that ``bidsschematools`` can parse but
# not evaluate -- only the reference validator has an evaluator. So field
# *inventory* stays the validator's job, and what is checked here is field
# *values*, which needs no selectors: every ``objects/metadata`` entry is already
# valid JSON Schema, and the reference validator feeds it to Ajv verbatim.
# --------------------------------------------------------------------------- #

def _build_format_checker():
    """A ``FormatChecker`` carrying the schema's own ``format`` patterns.

    ``objects/formats`` entries are plain regexes that metadata definitions refer to
    by name (``Units`` is ``format: unit``, ``IntendedFor`` is
    ``format: participant_relative``). jsonschema ignores a format it does not know,
    so without registering these every ``format`` constraint would silently pass.
    """
    checker = FormatChecker()
    for name in _SCHEMA.objects.formats:
        pattern = _SCHEMA.objects.formats[name].get('pattern')
        if not pattern:
            continue
        matcher = re.compile(f'^(?:{pattern})$')
        # A format applies to strings only; anything else is the `type` rule's business.
        checker.checks(name)(
            lambda value, _m=matcher: not isinstance(value, str) or bool(_m.match(value)))
    return checker


_FORMAT_CHECKER = _build_format_checker()


def value_problem(field, value):
    """The first BIDS schema violation of ``value`` for ``field``, else ``None``.

    Also ``None`` for a name the schema does not define. A sidecar may legitimately
    carry non-BIDS keys, and deciding about those belongs to whoever put them there
    (see the deliberate ones marked in ``lib/reference.py``) -- not to a check whose
    only source of truth is the schema.
    """
    definition = _SCHEMA.objects.metadata.get(field)
    if definition is None:
        return None
    errors = sorted(
        Draft202012Validator(definition, format_checker=_FORMAT_CHECKER).iter_errors(value),
        key=str)
    return errors[0].message if errors else None
