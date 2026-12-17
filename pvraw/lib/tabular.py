"""BIDS modality-agnostic tables: participants, scans and sessions.

Pure functions over parameter objects rather than over a loader, so a row can be
built -- and tested -- without a dataset on disk. The CLI collects rows while it
converts and writes the files at the end.

Absent values are written as ``n/a``, the BIDS convention, rather than omitted:
a column that disappears when one subject lacks a value would make the table
ragged across subjects.
"""
import csv
import datetime as dt
import os
import re

import numpy as np

from .subject_orient import uses_quadruped_frame
from .utils import get_value

#: participants.tsv columns, in order.
PARTICIPANT_COLUMNS = ('participant_id', 'species', 'age', 'sex', 'weight')

#: What participants.json says about each of them. `weight` is not a BIDS-defined
#: column, so describing it is not optional politeness -- an undescribed
#: non-standard column is a validator warning.
PARTICIPANT_DESCRIPTIONS = {
    'species': {'Description': 'Binomial species name. Not recorded by ParaVision: '
                               'SUBJECT_type states a body plan (Biped/Quadruped/'
                               'Phantom), never a taxonomy. Fill this in yourself.'},
    'age': {'Description': 'Age of the subject at acquisition, derived from '
                           'SUBJECT_dbirth and the study date.',
            'Units': 'year'},
    'sex': {'Description': 'Phenotypical sex, from SUBJECT_sex_animal / '
                           'SUBJECT_sex_human / SUBJECT_gender.',
            'Levels': {'male': 'male', 'female': 'female'}},
    'weight': {'Description': 'Subject weight, from SUBJECT_weight. ParaVision uses '
                              '0.001 as its unset sentinel, which is read as absent.',
               'Units': 'kg'},
}

NA = 'n/a'

#: ParaVision's unset sentinel for SUBJECT_weight. A real 1 g subject is not a
#: thing this scanner images, so treating it as absent is safe.
_UNSET_WEIGHT_KG = 0.001

_SEX = {'male': 'male', 'm': 'male', 'female': 'female', 'f': 'female'}

_DAY_MONTH_YEAR = re.compile(r'^\s*(\d{1,2})\s+([A-Za-z]{3})\s+(\d{4})\s*$')
_ENGLISH_MONTHS = {
    'jan': 1, 'feb': 2, 'mar': 3, 'apr': 4, 'may': 5, 'jun': 6,
    'jul': 7, 'aug': 8, 'sep': 9, 'oct': 10, 'nov': 11, 'dec': 12,
}


def parse_datetime(value):
    """A Bruker date/time as a naive ``datetime``, or None.

    Delegates timestamp parsing to locale-independent
    ``brukerapi.utils.parse_pvtime`` (ADR 0002), which handles PV5.1
    ``HH:MM:SS D Mon YYYY`` strings, ISO ``YYYY-MM-DDThh:mm:ss[,fff][±HHMM]``
    strings, PV360 ``pvtime_t`` structs ``(seconds, milliseconds, tzMinutes)``,
    and legacy Unix-epoch integers.

    Naive whole-second ``datetime``: string and ``pvtime_t`` struct timestamps
    preserve scanner wall-clock time (their zone is stripped rather than
    guessed), while legacy integer ``ACQ_abs_time`` Unix timestamps are in UTC.
    """
    if value is None or isinstance(value, bool):
        return None
    from brukerapi.utils import parse_pvtime

    try:
        stamp = parse_pvtime(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return stamp.replace(microsecond=0, tzinfo=None)


def parse_date(value):
    """A bare ``D Mon YYYY`` date, or None. Locale-independent; used for SUBJECT_dbirth."""
    if value is None:
        return None
    match = _DAY_MONTH_YEAR.match(str(value))
    if not match:
        return None
    day, month_name, year = match.groups()
    month = _ENGLISH_MONTHS.get(month_name.lower())
    if month is None:
        return None
    try:
        return dt.date(int(year), month, int(day))
    except ValueError:
        return None


def acq_time(visu_pars, acqp=None):
    """A scan's acquisition time as a BIDS ``datetime``, or None.

    ``VisuAcqDate`` is when the acquisition started, which is what BIDS asks for --
    not ``VisuCreationDate`` (when the reconstruction was written) and not
    ``get_scan_time``'s ``scan_time``, which adds the duration and so is the end.
    On legacy PV2/3 datasets without ``visu_pars``, falls back to ``ACQ_time``
    or ``ACQ_abs_time``.

    String and ``pvtime_t`` struct timestamps carry scanner wall-clock time and
    are emitted without a timezone suffix; a legacy integer ``ACQ_abs_time``
    Unix epoch is in UTC and is emitted with the BIDS ``Z`` suffix so it is
    never confused with local scanner wall-clock time.
    """
    raw = get_value(visu_pars, 'VisuAcqDate')
    if raw is None and acqp is not None:
        raw = get_value(acqp, 'ACQ_time')
        if raw is None:
            raw = get_value(acqp, 'ACQ_abs_time')
    stamp = parse_datetime(raw)
    if stamp is None:
        return None
    is_utc_epoch = isinstance(raw, (int, np.integer)) and not isinstance(raw, bool)
    suffix = 'Z' if is_utc_epoch else ''
    return stamp.strftime('%Y-%m-%dT%H:%M:%S') + suffix


def session_date(subject):
    """The study date/time as a BIDS ``datetime``, or None."""
    stamp = parse_datetime(get_value(subject, 'SUBJECT_date')
                           or get_value(subject, 'SUBJECT_study_date'))
    return stamp.strftime('%Y-%m-%dT%H:%M:%S') if stamp else None


def sex(subject):
    """Phenotypical sex as BIDS spells it, or None.

    ParaVision states it three different ways depending on version and subject
    type, and its 'UNDEFINED'/'UNKNOWN' are absence rather than a third value.
    """
    for key in ('SUBJECT_sex_animal', 'SUBJECT_sex_human', 'SUBJECT_gender', 'SUBJECT_sex'):
        value = get_value(subject, key)
        if value is not None:
            resolved = _SEX.get(str(value).strip().lower())
            if resolved:
                return resolved
    return None


def weight_kg(subject):
    """Subject weight in kg, or None. PV360 renames the parameter."""
    for key in ('SUBJECT_weight', 'SUBJECT_study_weight'):
        value = get_value(subject, key)
        if isinstance(value, (int, float)) and value > _UNSET_WEIGHT_KG:
            return float(value)
    return None


def age_years(subject):
    """Age at acquisition in years, or None.

    Derived, never read: ParaVision records a date of birth, and BIDS has no column
    for one. Emitting the birth date would be both non-conforming and careless --
    the age is the fact worth keeping, the birth date is only its source.
    """
    born = parse_date(get_value(subject, 'SUBJECT_dbirth'))
    scanned = parse_datetime(get_value(subject, 'SUBJECT_date')
                             or get_value(subject, 'SUBJECT_study_date'))
    if born is None or scanned is None:
        return None
    days = (scanned.date() - born).days
    return round(days / 365.25, 3) if days >= 0 else None


def is_non_human(visu_pars):
    """True when the subject is not in the primate frame, i.e. cannot be human.

    Worth knowing because BIDS assumes ``homo sapiens`` when `species` is absent,
    which is the wrong default for nearly everything this converter is pointed at.

    The subject frame is where that information lives -- ParaVision's coordinate
    system is chosen per specimen (PV6.0.1 manual S1.3.6: Rodent for quadrupeds,
    Primate for bipeds, Material for phantoms) -- so the taxon falls out of the
    orientation the scan was acquired in.

    Read per scan from ``VisuSubjectType`` and resolved by ``uses_quadruped_frame``,
    the same rule the affine uses, rather than from the study ``subject`` file.
    That distinction is not pedantic: PV5.1 cannot express a subject type and
    writes ``SUBJECT_type=Human`` for every study regardless of specimen, so
    trusting it would report human for the rodent data that makes up most of PV5.1.
    ``uses_quadruped_frame`` already treats an absent type as rodent, a rule
    validated against paired PV5.1/PV6 acquisitions of one phantom.

    A True answer is definite -- a quadruped is not homo sapiens. A False answer
    only narrows it to a primate, so it still yields no binomial name.
    """
    return uses_quadruped_frame(get_value(visu_pars, 'VisuSubjectType'))


def participant_row(subject, participant_id):
    """One participants.tsv row.

    `species` is always ``n/a``: no Bruker parameter carries a binomial name, and
    SUBJECT_type is a body plan. It is written rather than omitted on purpose --
    BIDS reads an *absent* species column as ``homo sapiens``, so leaving it out
    would make every animal dataset silently claim to be human. ``n/a`` at least
    says "not stated"; the caller warns as well.
    """
    return {
        'participant_id': participant_id,
        'species': NA,
        'age': age_years(subject),
        'sex': sex(subject),
        'weight': weight_kg(subject),
    }


def merge_participants(path, rows):
    """`rows` merged into any participants.tsv already at `path`, new rows winning.

    participants.tsv is the one table that spans conversions: every other table lives
    inside a subject directory, so re-converting a subject rewrites only its own.
    Converting a second study into an existing dataset must therefore ADD to this
    file, not replace it -- overwriting leaves a `sub-` directory with no row, which
    is a PARTICIPANT_ID_MISMATCH error rather than a warning.

    Keyed on participant_id so re-converting the same subject updates its row in
    place rather than duplicating it.
    """
    merged = {}
    if os.path.exists(path):
        with open(path, newline='') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            for row in reader:
                key = row.get('participant_id')
                if key:
                    merged[key] = {k: (None if v == NA else v) for k, v in row.items()}
    for row in rows:
        merged[row['participant_id']] = row
    write_tsv(path, PARTICIPANT_COLUMNS, list(merged.values()))


def write_tsv(path, columns, rows):
    """Write a BIDS TSV: tab separated, ``n/a`` for absence, newline terminated."""
    def cell(row, column):
        value = row.get(column)
        return NA if value is None else str(value)

    with open(path, 'w', newline='') as handle:
        handle.write('\t'.join(columns) + '\n')
        handle.writelines(
            '\t'.join(cell(row, c) for c in columns) + '\n' for row in rows)
