from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib.utils import get_value

from .base import BaseHelper

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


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
        from pvraw.lib.loader import BrukerLoader

        if get_value(method, 'PVM_DwEffBval') is not None and get_value(method, 'PVM_DwGradVec') is not None:
            self.bvals, self.bvecs = BrukerLoader._get_bdata(method)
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
