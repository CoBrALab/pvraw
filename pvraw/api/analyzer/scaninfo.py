"""Scan information analysis module.

Turns the parameter files of one reconstruction into the derived values the
geometry, NIfTI-header and BIDS layers consume. The parameter files themselves
come from a `brukerapi` ``Dataset`` (ADR 0002); what is computed here is
pvraw's own.
"""

from __future__ import annotations

from copy import copy
from typing import TYPE_CHECKING

from pvraw.api import helper
from pvraw.lib.utils import get_value

from .base import BaseAnalyzer

if TYPE_CHECKING:
    from brukerapi.dataset import Dataset


#: Shared Visu parameters copied from a scan's primary reconstruction onto
#: derived reconstructions (ISA/DTI/ADC maps) that omit them. Covers acquisition
#: metadata (``VisuAcq*``), coil metadata (``VisuCoil*``), and scanner/institution
#: identity, while leaving geometry/frame-group parameters (``VisuCore*``,
#: ``VisuFG*``) strictly to the derived reconstruction itself.
_INHERITABLE_VISU_PREFIXES = ('VisuAcq', 'VisuCoil')
_INHERITABLE_VISU_KEYS = frozenset({
    'VisuManufacturer',
    'VisuStation',
    'VisuSystemOrderNumber',
    'VisuInstitution',
    'VisuMagneticFieldStrength',
    'VisuAcquisitionProtocol',
})
#: Frame-group-dependent VisuAcq* arrays tied to the primary reconstruction's
#: frame layout (FILE_FORMAT.md §§7.4, 7.9) that must never be copied onto a
#: derived reconstruction (ISA/DTI/ADC map) with its own frame structure.
_NON_INHERITABLE_VISU_KEYS = frozenset({
    'VisuAcqFrameTime',
    'VisuAcqFrameReferenceTime',
    'VisuAcqFrameNumbers',
    'VisuAcqDiffusionBMatrix',
    'VisuAcqDiffusionGradOrient',
})


def _frame_group_dep_keys(visu_pars) -> set[str]:
    """Parameter names declared frame-group dependent in ``VisuGroupDepVals``."""
    if visu_pars is None or 'VisuGroupDepVals' not in visu_pars:
        return set()
    param = visu_pars.get_parameter('VisuGroupDepVals')
    if hasattr(param, 'nested') or hasattr(param, 'value'):
        dep_vals = get_value(visu_pars, 'VisuGroupDepVals')
    else:
        dep_vals = param
    if not isinstance(dep_vals, (list, tuple)) or not dep_vals:
        return set()
    rows = [dep_vals] if isinstance(dep_vals[0], str) else dep_vals
    keys = set()
    for row in rows:
        if isinstance(row, (list, tuple)) and row and isinstance(row[0], str):
            keys.add(row[0].strip('<>'))
    return keys


def _clone_visu_pars(visu_pars):
    """Shallow-copy a JCAMPDX (with an independent params dict) or dict stub."""
    if isinstance(visu_pars, dict):
        return type(visu_pars)(visu_pars)
    cloned = copy(visu_pars)
    if hasattr(visu_pars, 'params') and isinstance(visu_pars.params, dict):
        cloned.params = dict(visu_pars.params)
    return cloned


def inherit_visu_params(visu_pars, primary_visu_pars, *, in_place: bool = False):
    """Copy shared acquisition/equipment/coil Visu parameters onto a derived reco.

    Skips parameters that are explicitly frame-group dependent on the primary
    reconstruction (listed in ``VisuGroupDepVals`` or known per-frame arrays in
    ``_NON_INHERITABLE_VISU_KEYS``). Defaults to ``in_place=False`` so cached
    ``Dataset.parameters['visu_pars']`` is never mutated; callers must use the
    returned object.
    """
    if visu_pars is None or primary_visu_pars is None or primary_visu_pars is visu_pars:
        return visu_pars
    excluded = _NON_INHERITABLE_VISU_KEYS | _frame_group_dep_keys(primary_visu_pars)
    keys_to_copy = [
        key for key in primary_visu_pars
        if key not in visu_pars
        and key not in excluded
        and (key.startswith(_INHERITABLE_VISU_PREFIXES) or key in _INHERITABLE_VISU_KEYS)
    ]
    if not keys_to_copy:
        return visu_pars
    target = visu_pars if in_place else _clone_visu_pars(visu_pars)
    for key in keys_to_copy:
        target.set_parameter(key, primary_visu_pars.get_parameter(key))
    return target


class ScanInfoAnalyzer(BaseAnalyzer):
    """Parses one reconstruction's parameters into human-readable information.

    Args:
        dataset: The `brukerapi` Dataset for the reconstruction, carrying its
            ``visu_pars`` plus the scan's ``acqp`` and ``method``.
        primary_visu_pars: The scan's first reconstruction's ``visu_pars``,
            which a derived reconstruction inherits acquisition parameters from.
            None when this *is* the first reconstruction.
        debug (bool): Stop after the parameter files are bound, before the
            derived values are computed.

    Attributes:
        acqp, method, visu_pars: The parameter files, as `brukerapi` JCAMPDX
            objects (``get_value(key, default)`` reads them).
        dataset: The Dataset the values were derived from.
    """
    def __init__(self, dataset: Dataset, primary_visu_pars=None, debug: bool = False):
        self._primary_visu_pars = primary_visu_pars
        self._set_pars(dataset)
        if not debug:
            self.info_protocol = helper.Protocol(self).get_info()
            if self.visu_pars or self.reco or self.d3proc:
                self._parse_info()

    def _set_pars(self, dataset: Dataset):
        """Bind the parameter files of `dataset` for the helpers to read."""
        self.dataset = dataset
        parameters = dataset.parameters if dataset is not None else {}
        for name in ('acqp', 'method', 'visu_pars', 'reco', 'd3proc', 'imnd'):
            setattr(self, name, parameters.get(name))
        self._inherit_acq_params()

    def _inherit_acq_params(self):
        """Complete a derived reconstruction's parameters with shared Visu metadata."""
        self.visu_pars = inherit_visu_params(self.visu_pars, self._primary_visu_pars)

    def _parse_info(self):
        """Derive the values the geometry, header and BIDS layers consume."""
        self.info_dataarray = helper.DataArray(self).get_info()
        self.info_seqparams = helper.SeqParams(self).get_info()
        self.info_image = helper.Image(self).get_info()
        self.info_slicepack = helper.SlicePack(self).get_info()
        self.info_cycle = helper.Cycle(self).get_info()
        self.info_diffusion = helper.Diffusion(self).get_info()
        if self.info_image['dim'] > 1:
            self.info_orientation = helper.Orientation(self).get_info()

    def __dir__(self):
        """The informational properties this analyzer derived."""
        return [attr for attr in self.__dict__ if 'info_' in attr]

    def get(self, key):
        """One informational property by name, or None if it was not derived."""
        return getattr(self, key) if key in self.__dir__() else None
