from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib.utils import get_value

from .base import BaseHelper

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


def extract_bdata(method):
    """Extract and normalize raw diffusion ``(bvals, bvecs)`` from ``method``.

    Shared by ``api.helper.Diffusion`` and ``lib.loader.BrukerLoader`` so the
    ``api`` layer never imports ``lib.loader``.
    """
    bvals = np.array(get_value(method, 'PVM_DwEffBval'))
    bvecs = np.array(np.asarray(get_value(method, 'PVM_DwGradVec')).T)
    if np.size(bvals) < 2:
        bvals = np.array([bvals])
    bvecs_axis = 0
    bvecs_l2_norm = np.atleast_1d(np.linalg.norm(bvecs, 2, bvecs_axis))
    bvecs_l2_norm[bvecs_l2_norm < 1e-15] = 1
    bvecs = bvecs / np.expand_dims(bvecs_l2_norm, bvecs_axis)
    return bvals, bvecs


class Diffusion(BaseHelper):
    """Diffusion b-values and gradient directions, read from the scan's ``method``.

    Dependencies:
        method
    """
    def __init__(self, analobj: ScanInfoAnalyzer):
        super().__init__()
        method = analobj.method

        self.bvals = None
        self.bvecs = None
        if method:
            self._set_params(method)
        else:
            self._warn("Failed to fetch 'bvals' and 'bvecs' information because the 'method' file is missing from 'analobj'.")

    def _set_params(self, method):
        if get_value(method, 'PVM_DwEffBval') is None and get_value(method, 'PVM_DwGradVec') is None:
            return
        if get_value(method, 'PVM_DwEffBval') is not None and get_value(method, 'PVM_DwGradVec') is not None:
            self.bvals, self.bvecs = extract_bdata(method)
        else:
            bvals = get_value(method, 'PVM_DwEffBval')
            bvecs = get_value(method, 'PVM_DwGradVec')
            if bvals is not None:
                self.bvals = np.array([bvals]) if np.size(bvals) < 2 else np.array(bvals)
            if bvecs is not None:
                arr = np.asarray(bvecs, dtype=float).T
                norms = np.atleast_1d(np.linalg.norm(arr, 2, axis=0))
                norms[norms < 1e-15] = 1.0
                self.bvecs = arr / np.expand_dims(norms, axis=0)

    def get_info(self):
        return {
            'bvals': self.bvals,
            'bvecs': self.bvecs,
            'warns': self.warns
        }
