"""Derived reconstructions: ParaVision's computed parametric maps and tensor stacks.

A derived reconstruction is not an image, it is a *stack* of them. An ISA fit writes
five volumes -- the fitted signal, the relaxation time, and three quality maps -- and
a DTI reconstruction writes twenty-two. Converting either one whole produces a file
whose fourth dimension means something different in every index, which is why they
used to be dropped instead.

What is machine-readable, and consistent across PV5.1 and PV6:

* ``VisuFGOrderDesc`` names the model, e.g. ``'T2 relaxation: y=A+C*exp(-t/T2)'``
* ``VisuFGElemComment`` names every element, e.g. ``'T2 relaxation time'``

So the map can be found by name rather than by position, and the rest of the stack
kept as what it is -- fit diagnostics with no raw BIDS suffix.
"""
import numpy as np

from .utils import get_value

#: Frame groups ParaVision uses for a computed reconstruction rather than an
#: acquired one. ``isa`` is a parameter fit, ``dti`` a tensor reconstruction.
DERIVED_FRAME_GROUPS = ('isa', 'dti')

#: Element comment (lowercased) -> the raw BIDS anat suffix it becomes, and the
#: factor taking Bruker's units to the ones the suffix requires.
#:
#: BIDS is explicit that ``T1map`` and ``T2map`` are "In seconds (s)", while
#: ParaVision fits in milliseconds -- verified on the corpus, where the T1 map peaks
#: at 6600 and the T2 map at 1329. Writing the raw element would be off by 1000.
ISA_MAPS = {
    't1 relaxation time': ('T1map', 1e-3),
    't2 relaxation time': ('T2map', 1e-3),
}

#: BIDS 1.11.2 raw ``dwi/ScannerDerivatives`` suffixes extracted from Bruker
#: ``FG_DTI`` reconstructions.
#:
#: Verified against BIDS 1.11.2 schema definitions and real ParaVision DTI stacks:
#:   * ``DTI_FA`` -> ``FA`` (fractional anisotropy, unitless)
#:   * ``DTI_TRACE`` -> ``ADC`` (Bruker stores Mean Diffusivity (Dxx+Dyy+Dzz)/3
#:     in mm^2/s, which is the Apparent Diffusion Coefficient)
#:   * ``DTI_A0`` -> ``S0map`` (fitted b=0 intensity in arbitrary units)
#:   * ``DTI_TWI`` -> ``trace`` (BIDS defines ``trace`` as the trace-weighted DWI
#:     intensity image, not the diffusivity tensor trace)
DTI_ID_MAPS = {
    'DTI_FA': 'FA',
    'DTI_TRACE': 'ADC',
    'DTI_A0': 'S0map',
    'DTI_TWI': 'trace',
}
DTI_COMMENT_MAPS = {
    'fractional anisotropy': 'FA',
    'trace': 'ADC',
    'tensor trace': 'ADC',
    'intensity': 'S0map',
    'trace weighted image': 'trace',
}
DTI_SUFFIXES = frozenset({'FA', 'ADC', 'S0map', 'trace', 'colFA', 'expADC'})


def _group_dep_span(visu_pars, group_id, param_name):
    """Return ``((vals_start, count), claimed)`` for ``param_name`` owned by ``group_id``.

    Reads ``VisuFGOrderDesc`` and ``VisuGroupDepVals`` per FILE_FORMAT.md §7.4 so
    frame groups sharing ``VisuFGElemId`` or ``VisuFGElemComment`` slice only
    their own ``[valsStart : valsStart + len]`` range.
    """
    desc = get_value(visu_pars, 'VisuFGOrderDesc')
    dep_vals = get_value(visu_pars, 'VisuGroupDepVals')
    if desc is None or dep_vals is None or len(desc) == 0 or len(dep_vals) == 0:
        return None, False
    rows = desc if isinstance(desc[0], (list, tuple, np.ndarray)) else [desc]
    dep_rows = dep_vals if isinstance(dep_vals[0], (list, tuple, np.ndarray)) else [dep_vals]
    claimed = any(len(entry) >= 1 and str(entry[0]) == param_name for entry in dep_rows)
    for r in rows:
        if str(r[1]) != group_id:
            continue
        if len(r) < 5:
            return None, claimed
        n_elem = int(r[0])
        dep_start, dep_cnt = int(r[3]), int(r[4])
        for entry in dep_rows[dep_start:min(dep_start + dep_cnt, len(dep_rows))]:
            if len(entry) >= 2 and str(entry[0]) == param_name:
                return (int(entry[1]), n_elem), True
        return None, claimed
    return None, claimed


def element_comments(visu_pars, group_id=None):
    """The per-element labels of a frame group, as a list of strings."""
    comments = get_value(visu_pars, 'VisuFGElemComment')
    if comments is None:
        return []
    items = [comments] if isinstance(comments, str) else [str(c) for c in comments]
    if group_id is not None:
        span, claimed = _group_dep_span(visu_pars, group_id, 'VisuFGElemComment')
        if span is not None:
            start, count = span
            return items[start:start + count]
        if claimed:
            return []
    return items


def element_ids(visu_pars, group_id=None):
    """The per-element IDs (``VisuFGElemId``) of a frame group, as a list of strings."""
    ids = get_value(visu_pars, 'VisuFGElemId')
    if ids is None:
        return []
    items = [ids] if isinstance(ids, str) else [str(i) for i in ids]
    if group_id is not None:
        span, claimed = _group_dep_span(visu_pars, group_id, 'VisuFGElemId')
        if span is not None:
            start, count = span
            return items[start:start + count]
        if claimed:
            return []
    return items


def is_derived(frame_groups):
    """True when a reconstruction was computed by ParaVision rather than acquired.

    ``frame_groups`` is the ``(name, size)`` sequence from ``get_frame_groups``.
    """
    return any(name in DERIVED_FRAME_GROUPS for name, _ in frame_groups)


def is_derived_registered(visu_pars):
    """True for secondary registered/reformatted recos (e.g. PV360 OrthoReformating)."""
    return str(get_value(visu_pars, 'VisuSeriesTypeId') or '').strip().upper() == 'DERIVED_REGISTERED'


def _dti_is_single_volume(visu_pars):
    """True when ``FG_DTI`` is the only non-slice frame group."""
    desc = get_value(visu_pars, 'VisuFGOrderDesc')
    if desc is None:
        return True
    rows = desc if isinstance(desc[0], (list, tuple)) else [desc]
    extra = [str(r[1]) for r in rows if str(r[1]) not in ('FG_DTI', 'FG_SLICE')]
    return not extra


def dti_maps(visu_pars):
    """``[(index, bids_suffix), ...]`` for BIDS 1.11.2 ``dwi/ScannerDerivatives``
    inside a ParaVision ``FG_DTI`` reconstruction stack.

    Returns ``[]`` when this is not a single-volume-per-map ``FG_DTI`` stack or
    carries no recognised DTI derivative elements.
    """
    if visu_pars is None or not _dti_is_single_volume(visu_pars):
        return []
    found = []
    seen = set()
    ids = element_ids(visu_pars, group_id='FG_DTI')
    if ids:
        for idx, eid in enumerate(ids):
            suffix = DTI_ID_MAPS.get(eid.strip())
            if suffix and suffix not in seen:
                found.append((idx, suffix))
                seen.add(suffix)
        if found:
            return found
    for idx, comment in enumerate(element_comments(visu_pars, group_id='FG_DTI')):
        suffix = DTI_COMMENT_MAPS.get(comment.strip().lower())
        if suffix and suffix not in seen:
            found.append((idx, suffix))
            seen.add(suffix)
    return found


def _is_gradient_echo_t2(visu_pars, method=None):
    """True when a T2 relaxation ISA fit comes from a gradient-echo sequence (T2*)."""
    echo_type = str(get_value(visu_pars, 'VisuAcqEchoSequenceType') or '')
    if 'gradient' in echo_type.lower():
        return True
    method_name = str(get_value(method, 'Method') or '')
    if any(tok in method_name.upper() for tok in ('MGE', 'T2S', 'FLASH')):
        return True
    seq_name = str(get_value(visu_pars, 'VisuAcqSequenceName') or '')
    return any(tok in seq_name.upper() for tok in ('MGE', 'T2S', 'FLASH'))


def isa_map(visu_pars, method=None):
    """``(index, suffix, scale)`` for the parametric map inside an ISA stack.

    ``None`` when this is not an ISA fit, or is one whose fitted quantity has no
    raw BIDS suffix. Gradient-echo T2 relaxation fits (e.g. MGE) emit
    ``T2starmap`` rather than ``T2map``. The index is into the last dimension of
    the converted image: the ISA frame group is the only non-slice frame axis,
    and the converter moves slice to axis 2, so element *k* is ``dataobj[..., k]``.

    Found by label rather than by position on purpose -- the position happens to be
    stable across the corpus, but the label is what actually states the meaning.
    """
    if not _map_is_a_single_volume(visu_pars):
        return None
    for index, comment in enumerate(element_comments(visu_pars, group_id='FG_ISA')):
        entry = ISA_MAPS.get(comment.strip().lower())
        if entry:
            suffix, scale = entry
            if suffix == 'T2map' and _is_gradient_echo_t2(visu_pars, method=method):
                suffix = 'T2starmap'
            return index, suffix, scale
    return None


def _map_is_a_single_volume(visu_pars):
    """True when the ISA axis is the only thing making volumes.

    A fit can be repeated along another axis -- PV5.1 scan 31 is FG_ISA x FG_ECHO,
    five maps over five echoes -- and then there is no single T1map to extract.
    BIDS has no echo- entity for a parametric map (`echo not in rule
    rules.files.raw.anat.parametric`), and picking one echo silently would discard
    the rest, so the whole stack goes to derivatives instead.

    A slice axis does not count: the converter moves it to k, so it makes voxels
    rather than volumes.
    """
    desc = get_value(visu_pars, 'VisuFGOrderDesc')
    if desc is None:
        return True
    rows = desc if isinstance(desc[0], (list, tuple)) else [desc]
    extra = [str(r[1]) for r in rows if str(r[1]) not in ('FG_ISA', 'FG_SLICE')]
    return not extra
