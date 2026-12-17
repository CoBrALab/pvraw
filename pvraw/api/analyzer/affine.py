"""Affine Matrix Analyzer Module.

This module focuses on analyzing and processing affine matrices derived from imaging data.
It provides functionalities to calculate, adjust, and standardize affine transformations based
on specific imaging parameters and subject orientations, thereby facilitating accurate spatial
orientation and alignment of imaging data.
"""

from __future__ import annotations

import re
from copy import copy
from typing import TYPE_CHECKING

import numpy as np
from brukerapi.dataset import VISU_DICOM_PV_MATRIX
from brukerapi.exceptions import UnsupportedDatasetType

from pvraw.api import helper
from pvraw.lib.subject_orient import (
    ASSUMED_POSITION,
    SUBJECT_POSE,
    SUBJECT_TYPES,
    get_pose_rotation,
    inspect_subject_info,
    uses_quadruped_frame,
)
from pvraw.lib.utils import get_value

from .base import BaseAnalyzer

if TYPE_CHECKING:
    from ..data.scan import ScanInfo


# Retained as module-level aliases for backwards compatibility; the canonical
# definitions live in pvraw.lib.subject_orient.
SUBJTYPE = SUBJECT_TYPES
SUBJPOSE = SUBJECT_POSE


def _safe_float_array(value):
    """Parse a scalar/array/string-prefixed numeric JCAMP value into a 1D float array."""
    if value is None:
        return None
    if isinstance(value, str):
        match = re.match(r'\s*([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)', value)
        return np.array([float(match.group(1))], dtype=float) if match else None
    try:
        return np.atleast_1d(np.asarray(value, dtype=float)).reshape(-1)
    except (TypeError, ValueError):
        out = []
        for item in np.atleast_1d(value).reshape(-1):
            match = re.match(r'\s*([+-]?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)', str(item))
            if not match:
                return None
            out.append(float(match.group(1)))
        return np.array(out, dtype=float)


def _legacy_slice_order(acqp, method, imnd, count: int):
    """Return a slice acquisition-order permutation of ``0..count-1``, or None.

    Checks ``ACQ_obj_order`` (exact match), ``PVM_ObjOrderList``,
    ``IMND_obj_order``/``IMND_slice_list``, and finally derives the per-slice
    order from ``ACQ_obj_order`` when ``NI`` is an integer multiple of
    ``NSLICES`` (e.g. multi-echo or multi-movie 2D scans).
    """
    expected = list(range(count))

    def _valid_perm(raw):
        if raw is None:
            return None
        try:
            arr = np.atleast_1d(np.asarray(raw, dtype=int)).reshape(-1)
        except (TypeError, ValueError):
            return None
        if arr.size == count and sorted(arr.tolist()) == expected:
            return arr
        return None

    obj_order = get_value(acqp, 'ACQ_obj_order')
    for candidate in (
        obj_order,
        get_value(method, 'PVM_ObjOrderList'),
        get_value(imnd, 'IMND_obj_order'),
        get_value(imnd, 'IMND_slice_list'),
    ):
        perm = _valid_perm(candidate)
        if perm is not None:
            return perm

    if obj_order is not None:
        try:
            arr = np.atleast_1d(np.asarray(obj_order, dtype=int)).reshape(-1)
        except (TypeError, ValueError):
            arr = None
        if arr is not None and arr.size > count and arr.size % count == 0:
            factor = arr.size // count
            for derived in (arr[::factor] // factor, arr[:count]):
                perm = _valid_perm(derived)
                if perm is not None:
                    return perm
    return None


def _pack_transposition(transp_arr: np.ndarray, first: int, nslices: int) -> int:
    """Resolve ``RECO_transposition`` for the package starting at slice ``first``."""
    if transp_arr.size <= 1:
        return int(transp_arr[0]) if transp_arr.size == 1 else 0
    if transp_arr.size == nslices:
        return int(transp_arr[first])
    if nslices > 0 and transp_arr.size % nslices == 0:
        stride = transp_arr.size // nslices
        return int(transp_arr[first * stride])
    return int(transp_arr[min(first, transp_arr.size - 1)])


def _legacy_2dseq_geometry(dataset):
    """TEMPORARY ADR 0002 fallback: derive ``(packages, affines)`` in DICOM LPS
    for legacy PV2.x-3.x 2dseq reconstructions without ``visu_pars``.

    Upstream issue/PR: https://github.com/isi-nmr/brukerapi-python/pull/237
    (``_legacy_2dseq_geometry``). ``brukerapi==0.5.0`` raises
    ``UnsupportedDatasetType`` for ``affine_of_package`` when ``visu_pars`` is
    absent. When a newer ``brukerapi`` containing #237 is installed,
    ``AffineAnalyzer`` and ``SlicePack`` use ``brukerapi``'s properties directly
    and this function is not called.

    Removal condition: delete this function, ``_legacy_2dseq_affines``,
    ``_legacy_slice_order``, ``_pack_transposition``, and the fallback branches
    in ``AffineAnalyzer``/``SlicePack`` once a ``brukerapi`` release carrying
    isi-nmr/brukerapi-python#237 is published and the minimum ``brukerapi``
    floor in ``pyproject.toml`` is raised to it (see ADR 0002 Addendum).

    Follows FILE_FORMAT.md §§5.4, 6.9, 7.10, 12, 13.3 and mirrors ``brukerapi``'s
    ``acquisition_affines`` using ``RECO_fov`` (cm -> mm), ``RECO_size``,
    per-package ``RECO_transposition``, and ``acqp``/``method``/``imnd`` gradient
    matrices and offsets.
    """
    acqp = dataset.parameters.get('acqp')
    method = dataset.parameters.get('method')
    reco = dataset.parameters.get('reco')
    imnd = dataset.parameters.get('imnd')
    d3proc = dataset.parameters.get('d3proc')
    grad = get_value(acqp, 'ACQ_grad_matrix')
    if grad is None:
        raise UnsupportedDatasetType(
            f'legacy image affine for {dataset.path}, which carries no ACQ_grad_matrix,')

    matrices = np.asarray(grad, dtype=float).reshape(-1, 3, 3)
    if matrices.shape[0] > 1:
        order = _legacy_slice_order(acqp, method, imnd, matrices.shape[0])
        if order is not None:
            matrices = matrices[np.argsort(order)]

    dim = int(get_value(acqp, 'ACQ_dim') or get_value(imnd, 'IMND_dim') or len(dataset.shape_block))
    nslices = int(get_value(acqp, 'NSLICES') or get_value(imnd, 'IMND_n_slices') or matrices.shape[0])

    fov_cm = _safe_float_array(get_value(reco, 'RECO_fov'))
    if fov_cm is None:
        fov_cm = _safe_float_array(get_value(imnd, 'IMND_fov'))
    if fov_cm is None:
        fov_cm = _safe_float_array(get_value(acqp, 'ACQ_fov'))
    if fov_cm is None and d3proc is not None:
        pr_sta = _safe_float_array(get_value(d3proc, 'PR_STA'))
        if pr_sta is not None and pr_sta.size >= dim and np.all(pr_sta[:dim] > 0):
            fov_cm = pr_sta[:dim]
    if fov_cm is None or fov_cm.size < 2:
        raise UnsupportedDatasetType(
            f'legacy image affine for {dataset.path}, which carries no FOV,')
    fov = fov_cm * 10.0  # cm -> mm

    size = _safe_float_array(get_value(reco, 'RECO_size'))
    if size is None or size.size < 2:
        size = np.array(dataset.shape_block, dtype=float)
    transp = get_value(reco, 'RECO_transposition')
    transp_arr = (np.atleast_1d(np.asarray(transp, dtype=int)).reshape(-1)
                  if transp is not None else np.array([0], dtype=int))

    read_off = _safe_float_array(get_value(acqp, 'ACQ_read_offset'))
    if read_off is None:
        read_off = _safe_float_array(get_value(imnd, 'IMND_read_offset'))
    phase_off = _safe_float_array(get_value(acqp, 'ACQ_phase1_offset'))
    if phase_off is None:
        phase_off = _safe_float_array(get_value(imnd, 'IMND_phase1_offset'))
    slice_off = _safe_float_array(get_value(acqp, 'ACQ_slice_offset'))
    if slice_off is None:
        slice_off = _safe_float_array(get_value(imnd, 'IMND_slice_offset'))
    offs = [np.zeros(1) if v is None else v for v in (read_off, phase_off, slice_off)]

    sepn = _safe_float_array(get_value(acqp, 'ACQ_slice_sepn'))
    thick_raw = get_value(acqp, 'ACQ_slice_thick')
    if thick_raw is None:
        thick_raw = get_value(imnd, 'IMND_slice_thick')
    thick = _safe_float_array(thick_raw)
    thick_val = float(thick[0]) if (thick is not None and thick[0] > 0) else 1.0

    # Group consecutive slices sharing the same gradient orientation into packages.
    packages = []
    if dim == 3:
        packages = [(0, 1)]
    else:
        start = 0
        for idx in range(1, nslices):
            m_prev = matrices[min(idx - 1, len(matrices) - 1)]
            m_curr = matrices[min(idx, len(matrices) - 1)]
            if not np.allclose(m_prev, m_curr, atol=1e-4):
                packages.append((start, idx - start))
                start = idx
        packages.append((start, nslices - start))

    def _at(arr, idx):
        return arr[min(idx, len(arr) - 1)]

    def _pack_sepn(pack_idx: int, first: int) -> float:
        if sepn is None or sepn.size == 0:
            return thick_val
        if sepn.size == len(packages):
            val = float(sepn[pack_idx])
        elif sepn.size > first:
            val = float(sepn[first])
        else:
            val = float(sepn[0])
        return val if val > 0 else thick_val

    affines = []
    frame = VISU_DICOM_PV_MATRIX
    for pack_idx, (first, count) in enumerate(packages):
        matrix = _at(matrices, first)
        read, phase, normal = (frame @ matrix.T).T
        centre = frame @ (matrix.T @ [_at(v, first) for v in offs])
        cols = [-read * fov[0] / size[0], -phase * fov[1] / size[1]]
        origin = centre + read * fov[0] / 2.0 + phase * fov[1] / 2.0
        if dim == 3:
            step = fov[2] / size[2]
            cols.append(normal * step)
            origin = origin - normal * (fov[2] / 2.0)
        elif count <= 1:
            # Single-slice package: use slice thickness (not inter-slice sepn).
            step = thick_val
            cols.append(normal * step)
        else:
            step = _pack_sepn(pack_idx, first)
            if len(offs[2]) > first + 1 and offs[2][first + 1] != offs[2][first]:
                step = offs[2][first + 1] - offs[2][first]
            cols.append(normal * step)

        t_pack = _pack_transposition(transp_arr, first, nslices)
        if t_pack > 0:
            a, b = (0, dim - 1) if t_pack >= dim else (t_pack - 1, t_pack)
            cols[a], cols[b] = cols[b], cols[a]

        if dim == 2 and count <= 1:
            # Per FILE_FORMAT.md §12, single-slice VisuCoreOrientation[2] is the
            # right-handed completion of the (possibly transposed) in-plane axes.
            n0, n1 = np.linalg.norm(cols[0]), np.linalg.norm(cols[1])
            if n0 > 0 and n1 > 0:
                cols[2] = np.cross(cols[0] / n0, cols[1] / n1) * abs(step)

        aff = np.eye(4)
        aff[:3, :3] = np.column_stack(cols)
        aff[:3, 3] = origin
        affines.append(aff)
    return packages, affines


def _legacy_2dseq_affines(dataset):
    """TEMPORARY ADR 0002 fallback: derive DICOM LPS 4x4 affine(s) for legacy
    PV2.x-3.x 2dseq without ``visu_pars`` pending isi-nmr/brukerapi-python#237.
    """
    _, affines = _legacy_2dseq_geometry(dataset)
    return affines[0] if len(affines) == 1 else affines


class AffineAnalyzer(BaseAnalyzer):
    """Places a reconstruction in the frame of the animal as it actually lay.

    The voxel-to-patient affine comes from `brukerapi`, which derives it from
    ``VisuCorePosition``/``VisuCoreOrientation`` per FILE_FORMAT.md 7.2 (ADR
    0002, amended). ParaVision writes those in the DICOM frame of the position
    it was *told* (``VisuSubjectPosition``), so that affine is anatomical for
    the declared position only. What this class adds (ADR 0001, as amended
    2026-08-21) is the rotation from the declared position to the actual one
    -- pvraw assumes ``Head_Prone`` unless ``--position`` says otherwise,
    because ParaVision's default ``Head_Supine`` is routinely left on prone
    rodents -- and the quadruped axis convention. Both can be overridden per
    scan (``--position``, ``--subjecttype``). See ``lib/subject_orient.py``.

    Args:
        infoobj (ScanInfo): Analysed scan properties; supplies the declared
            subject type and position.
        dataset: The `brukerapi` Dataset for the reconstruction.

    Attributes:
        affine: The patient-frame affine, or one per slice package.
        subj_type (str): ``VisuSubjectType`` (e.g., Biped, Quadruped).
        subj_position (str): ``VisuSubjectPosition`` -- the declared position.
    """
    def __init__(self, infoobj: ScanInfo, dataset):
        infoobj = copy(infoobj)
        packs = infoobj.slicepack['num_slice_packs']
        try:
            if packs > 1:
                # More than one package means more than one geometry, so each gets
                # its own affine -- and its own image downstream. Asked for by index
                # rather than through `slice_packages`, which splits the array and
                # so would read the 2dseq just to place it.
                self.affine = [np.asarray(dataset.affine_of_package(i), dtype=float)
                               for i in range(packs)]
            else:
                self.affine = np.asarray(dataset.affine_of_package(0), dtype=float)
        except UnsupportedDatasetType:
            if dataset.parameters.get('visu_pars') is not None:
                raise
            # TEMPORARY ADR 0002 fallback for brukerapi==0.5.0 until
            # isi-nmr/brukerapi-python#237 is released and becomes the floor.
            self.affine = _legacy_2dseq_affines(dataset)

        self.subj_type = infoobj.orientation['subject_type'] if hasattr(infoobj, 'orientation') else None
        self.subj_position = infoobj.orientation['subject_position'] if hasattr(infoobj, 'orientation') else None

    def get_affine(self, subj_type: str | None = None, subj_position: str | None = None):
        """The affine in the frame of the animal as it actually lay.

        Args:
            subj_type: overrides ``VisuSubjectType`` (the quadruped convention).
            subj_position: the position the animal was actually in
                (``Head_Prone``, ``Foot_Supine``, ...). None assumes
                ``ASSUMED_POSITION``. The *declared* position is always the
                scan's own ``VisuSubjectPosition``.
        """
        subj_type = subj_type or self.subj_type
        if isinstance(self.affine, list):
            return [self._correct_orientation(aff, self.subj_position, subj_type, subj_position)
                    for aff in self.affine]
        return self._correct_orientation(self.affine, self.subj_position, subj_type, subj_position)

    @staticmethod
    def _est_rotate_angle(subj_pose):
        """``R(pose)`` as rotate_affine angles: declared-pose frame -> Head_Prone frame.
        """
        rotate_angle = {'rad_x': 0, 'rad_y': 0, 'rad_z': 0}
        try:
            rotate_angle.update(get_pose_rotation(subj_pose))
        except KeyError:
            raise NotImplementedError
        return rotate_angle

    @classmethod
    def _pose_rotation(cls, subj_pose):
        """``R(pose)`` as a 3x3 matrix."""
        return helper.rotate_affine(np.eye(4), **cls._est_rotate_angle(subj_pose))[:3, :3]

    @classmethod
    def _correct_orientation(cls, affine, subj_pose, subj_type, actual_pose=None):
        """Rotate the declared position's frame into the actual position's frame.

        ``subj_pose`` is what ParaVision was told (``VisuSubjectPosition``),
        the frame `brukerapi`'s affine is in; ``actual_pose`` is how the animal
        lay (``--position``), ``ASSUMED_POSITION`` when not given. The rotation
        is ``R(actual).T @ R(declared)`` -- with the default it is
        ``R(declared)``, which undoes the declaration and asserts prone/head
        first. The quadruped convention change follows, as a fixed-frame
        rotation (left-multiplied, never folded into the pose angles).
        """
        cls._inspect_subj_info(subj_pose, subj_type)
        cls._inspect_subj_info(actual_pose, None)
        rot = cls._pose_rotation(actual_pose or ASSUMED_POSITION).T @ cls._pose_rotation(subj_pose)
        mat, vec = helper.to_matvec(affine)
        affine = helper.from_matvec(rot @ mat, rot @ vec)

        # brukerapi's affine is in DICOM LPS (+X=L, +Y=P, +Z=S). Convert to
        # NIfTI RAS (+X=R, +Y=A, +Z=S) via diag(-1, -1, 1) (Rz(pi)).
        lps_to_ras = np.diag([-1.0, -1.0, 1.0])
        mat, vec = helper.to_matvec(affine)
        affine = helper.from_matvec(lps_to_ras @ mat, lps_to_ras @ vec)

        if uses_quadruped_frame(subj_type):
            # Fixed-frame Primate RAS (+X=R, +Y=A/Ventral, +Z=S/Rostral) ->
            # Rodent RAS (+X=R, +Y=Rostral, +Z=Dorsal): Rx(-pi/2).
            # Algebraically Rx(-pi/2) @ diag(-1, -1, 1) == Ry(pi) @ Rx(-pi/2),
            # keeping Quadruped output identical while fixing Biped to RAS.
            affine = helper.rotate_affine(affine, rad_x=-np.pi / 2)
        return affine

    @staticmethod
    def _inspect_subj_info(subj_pose, subj_type):
        """Validate subject type and pose information.
        """
        inspect_subject_info(subj_pose, subj_type)
