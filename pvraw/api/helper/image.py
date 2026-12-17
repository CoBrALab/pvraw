from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pvraw.lib.utils import get_value

from .base import BaseHelper

if TYPE_CHECKING:
    from ..analyzer import ScanInfoAnalyzer


class Image(BaseHelper):
    """In-plane geometry of a reconstruction: matrix, field of view, resolution.

    Dependencies:
        visu_pars
    """
    def __init__(self, analobj: ScanInfoAnalyzer):
        super().__init__()
        visu_pars = analobj.visu_pars
        if visu_pars is not None:
            self.dim = int(get_value(visu_pars, "VisuCoreDim"))
            # one entry per encoded axis, even for a 1D reconstruction
            self.dim_desc = [str(d) for d in np.atleast_1d(get_value(visu_pars, "VisuCoreDimDesc"))]
            fov = get_value(visu_pars, "VisuCoreExtent")
            shape = get_value(visu_pars, "VisuCoreSize")
        else:
            acqp = getattr(analobj, 'acqp', None)
            reco = getattr(analobj, 'reco', None)
            imnd = getattr(analobj, 'imnd', None)
            dataset = getattr(analobj, 'dataset', None)
            shape_block = tuple(dataset.shape_block) if dataset is not None else ()
            dim = get_value(acqp, 'ACQ_dim') or get_value(imnd, 'IMND_dim') or len(shape_block) or 2
            self.dim = int(dim)
            acq_desc = get_value(acqp, 'ACQ_dim_desc')
            self.dim_desc = ([str(d).lower() for d in np.atleast_1d(acq_desc)]
                             if acq_desc is not None else ['spatial'] * self.dim)
            fov_cm = get_value(reco, 'RECO_fov')
            if fov_cm is None:
                fov_cm = get_value(imnd, 'IMND_fov')
            if fov_cm is None:
                fov_cm = get_value(acqp, 'ACQ_fov')
            fov = (np.asarray(fov_cm, dtype=float) * 10.0) if fov_cm is not None else None
            shape = np.asarray(shape_block, dtype=int) if shape_block else get_value(reco, 'RECO_size')
        self.resolusion = np.divide(fov, shape).tolist() if (fov is not None and shape is not None) else None
        self.field_of_view = fov
        self.shape = shape

        if self.dim > 3:
            self._warn('Image dimension exceeds 3. Ensure that handling of higher dimensions is supported and correctly implemented.')
        def message(x): return f"The axis of the image includes '{x}' dimension, which is not limited to spatial types."
        for d in self.dim_desc:
            if d != 'spatial':
                self._warn(message(d))

    def get_info(self):
        return {
            'dim': self.dim,
            'dim_desc': self.dim_desc,
            'shape': self.shape,
            'resolution': self.resolusion,
            'field_of_view': self.field_of_view,
            'unit': 'mm',
            'warns': self.warns
        }
