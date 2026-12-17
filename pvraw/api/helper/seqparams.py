from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib import tabular
from pvraw.lib.utils import get_value

from .base import BaseHelper

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


def _first_present(*values):
    """Return the first value that is not None (safe for numpy arrays)."""
    for value in values:
        if value is not None:
            return value
    return None


class SeqParams(BaseHelper):
    """Per-scan acquisition parameters: timing, flip angle, sequence identity.

    The ``VisuAcq*`` values are read from ``visu_pars`` rather than the raw
    ``acqp``/``method`` equivalents because ParaVision normalises them there
    (and a derived reconstruction inherits them from the primary one, see
    ``ScanInfoAnalyzer._inherit_acq_params``). ``ACQ_scan_name`` has no Visu
    counterpart and comes from ``acqp``.

    Units are ParaVision's own and fixed: times in ms, bandwidth in Hz,
    flip angle in degrees.

    Dependencies:
        visu_pars
        acqp
    """
    def __init__(self, analobj: ScanInfoAnalyzer):
        super().__init__()
        visu_pars = analobj.visu_pars
        acqp = analobj.acqp
        imnd = getattr(analobj, 'imnd', None)

        self.repetition_time = _first_present(
            get_value(visu_pars, 'VisuAcqRepetitionTime'),
            get_value(acqp, 'ACQ_repetition_time'),
        )
        self.echo_time = _first_present(
            get_value(visu_pars, 'VisuAcqEchoTime'),
            get_value(acqp, 'ACQ_echo_time'),
            get_value(imnd, 'IMND_echo_time'),
        )
        self.inversion_time = get_value(visu_pars, 'VisuAcqInversionTime')
        if self.inversion_time is None:
            acq_ti = get_value(acqp, 'ACQ_inversion_time')
            if acq_ti is not None and not isinstance(acq_ti, bool):
                try:
                    ti_arr = np.atleast_1d(np.asarray(acq_ti, dtype=float))
                except (TypeError, ValueError):
                    ti_arr = None
                if ti_arr is not None and ti_arr.size and np.any(ti_arr > 0):
                    self.inversion_time = acq_ti
        self.flip_angle = _first_present(
            get_value(visu_pars, 'VisuAcqFlipAngle'),
            get_value(acqp, 'ACQ_flip_angle'),
        )
        self.pixel_bandwidth = get_value(visu_pars, 'VisuAcqPixelBandwidth')
        self.num_averages = _first_present(
            get_value(visu_pars, 'VisuAcqNumberOfAverages'),
            get_value(acqp, 'NA'),
        )
        self.echo_train_length = get_value(visu_pars, 'VisuAcqEchoTrainLength')
        self.imaging_frequency = _first_present(
            get_value(visu_pars, 'VisuAcqImagingFrequency'),
            get_value(acqp, 'BF1'),
            get_value(imnd, 'IMND_bf1'),
        )
        self.sequence_name = _first_present(
            get_value(visu_pars, 'VisuAcqSequenceName'),
            get_value(acqp, 'ACQ_method'),
            get_value(imnd, 'IMND_method'),
        )
        # The acquisition start, as BIDS spells a datetime (see tabular.acq_time).
        self.acq_date = tabular.acq_time(visu_pars, acqp=acqp)
        self.scan_name = get_value(acqp, 'ACQ_scan_name')
        # NR has no Visu counterpart: the repetitions become FG_MOVIE/FG_CYCLE frames.
        self.num_repetitions = _first_present(
            get_value(analobj.method, 'PVM_NRepetitions'),
            get_value(acqp, 'NR'),
        )

    def get_info(self):
        return {
            'repetition_time': self.repetition_time,
            'echo_time': self.echo_time,
            'inversion_time': self.inversion_time,
            'flip_angle': self.flip_angle,
            'pixel_bandwidth': self.pixel_bandwidth,
            'num_averages': self.num_averages,
            'num_repetitions': self.num_repetitions,
            'echo_train_length': self.echo_train_length,
            'imaging_frequency': self.imaging_frequency,
            'sequence_name': self.sequence_name,
            'acq_date': self.acq_date,
            'scan_name': self.scan_name,
            'warns': self.warns
        }
