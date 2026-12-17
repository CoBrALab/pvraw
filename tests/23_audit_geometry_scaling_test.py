"""Offline unit tests for Group P1 audit fixes (Issues #1-#13).

Covers NIfTI intensity scaling via brukerapi, legacy PV2/3 multi-frame axis
factoring and geometry, SlicePack and Image transposition, d3proc-only recos,
ScanToNifti cache immutability, multi-echo + multi-pack assembly,
scale_mode='none', acqp-less EXPNOs and non-numeric standalone recos,
NIfTI Header non-temporal 4D and slice_code rules, inherit_visu_params
filtering/immutability, and SeqParams array/numpy-int inversion_time.
"""
from __future__ import annotations

from types import SimpleNamespace

import nibabel as nib
import numpy as np
import pytest
from brukerapi.jcampdx import JCAMPDX

from pvraw.api.analyzer.affine import _legacy_2dseq_affines, _legacy_2dseq_geometry
from pvraw.api.analyzer.scaninfo import ScanInfoAnalyzer, inherit_visu_params
from pvraw.api.helper.base import (
    axis_labels,
    frame_groups,
    image_shape,
    legacy_frame_layout,
)
from pvraw.api.helper.image import Image
from pvraw.api.helper.seqparams import SeqParams
from pvraw.api.helper.slicepack import SlicePack
from pvraw.app.tonifti import ScanToNifti, StudyToNifti
from pvraw.app.tonifti.base import BaseMethods, NiftiImageItem
from pvraw.app.tonifti.header import Header
from pvraw.lib.loader import BrukerLoader

# ---------------------------------------------------------------------------
# Lightweight stubs and on-disk Bruker dataset builders
# ---------------------------------------------------------------------------

class _Value:
    def __init__(self, value, val_str=None):
        self.value = value
        self.nested = value
        self.val_str = str(value) if val_str is None else val_str


class _Params(dict):
    """Minimal JCAMPDX stand-in supporting get_value() and inherit_visu_params()."""

    def get_parameter(self, key):
        val = self[key]
        return val if isinstance(val, _Value) else _Value(val)

    def set_parameter(self, key, value):
        self[key] = value


def _write_visu_pars(
    path,
    *,
    size=(4, 4),
    extent=(8.0, 8.0),
    frame_count=1,
    slopes=(1.0,),
    offsets=(0.0,),
    word_type='_16BIT_SGN_INT',
    fg_order=None,
    disk_order='disk_normal_slice_order',
    extra='',
):
    dim = len(size)
    dim_desc = ' '.join(['spatial'] * dim)
    orient_row = '1 0 0 0 1 0 0 0 1'
    pos_lines = ' '.join(f'0 0 {float(i)}' for i in range(frame_count))
    orient_lines = ' '.join(orient_row for _ in range(frame_count))
    slopes_str = ' '.join(str(float(s)) for s in slopes)
    offsets_str = ' '.join(str(float(o)) for o in offsets)

    fg_block = ''
    if fg_order:
        fg_rows = ' '.join(
            f'({cnt}, <{fg_id}>, <desc>, 0, 0)' for cnt, fg_id in fg_order
        )
        fg_block = (
            f'##$VisuFGOrderDescDim={len(fg_order)}\n'
            f'##$VisuFGOrderDesc=( {len(fg_order)} )\n'
            f'{fg_rows}\n'
        )

    text = (
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        '##$VisuVersion=3\n'
        '##$VisuSubjectType=Quadruped\n'
        '##$VisuSubjectPosition=Head_Prone\n'
        f'##$VisuCoreFrameCount={frame_count}\n'
        f'##$VisuCoreDim={dim}\n'
        f'##$VisuCoreSize=( {dim} )\n'
        + ' '.join(str(s) for s in size) + '\n'
        f'##$VisuCoreDimDesc=( {dim} )\n'
        f'{dim_desc}\n'
        f'##$VisuCoreExtent=( {dim} )\n'
        + ' '.join(str(float(e)) for e in extent) + '\n'
        f'##$VisuCoreFrameThickness=( 1 )\n1.0\n'
        f'##$VisuCoreUnits=( {dim}, 65 )\n'
        + ' '.join(['<mm>'] * dim) + '\n'
        f'##$VisuCoreOrientation=( {frame_count}, 9 )\n'
        f'{orient_lines}\n'
        f'##$VisuCorePosition=( {frame_count}, 3 )\n'
        f'{pos_lines}\n'
        f'##$VisuCoreDataSlope=( {len(slopes)} )\n'
        f'{slopes_str}\n'
        f'##$VisuCoreDataOffs=( {len(offsets)} )\n'
        f'{offsets_str}\n'
        f'##$VisuCoreWordType={word_type}\n'
        '##$VisuCoreByteOrder=littleEndian\n'
        f'##$VisuCoreDiskSliceOrder={disk_order}\n'
        f'{fg_block}'
        f'{extra}'
        '##END=\n'
    )
    path.write_text(text, encoding='utf-8')


def _write_minimal_acqp(
    path,
    *,
    dim=2,
    nslices=1,
    ni=1,
    nr=1,
    n_echo=None,
    extra='',
):
    grad_rows = ' '.join('1 0 0 0 1 0 0 0 1' for _ in range(nslices))
    slice_offs = ' '.join(str(float(i * 2.0)) for i in range(nslices))
    echo_line = f'##$ACQ_n_echo_images={n_echo}\n' if n_echo is not None else ''
    text = (
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        f'##$ACQ_dim={dim}\n'
        f'##$ACQ_dim_desc=( {dim} )\n'
        + ' '.join(['Spatial'] * dim) + '\n'
        f'##$NSLICES={nslices}\n'
        f'##$NI={ni}\n'
        f'##$NR={nr}\n'
        f'{echo_line}'
        f'##$ACQ_grad_matrix=( {nslices}, 3, 3 )\n'
        f'{grad_rows}\n'
        f'##$ACQ_read_offset=( {nslices} )\n'
        + ' '.join(['0.0'] * nslices) + '\n'
        f'##$ACQ_phase1_offset=( {nslices} )\n'
        + ' '.join(['0.0'] * nslices) + '\n'
        f'##$ACQ_slice_offset=( {nslices} )\n'
        f'{slice_offs}\n'
        '##$ACQ_slice_sepn=( 1 )\n2.0\n'
        '##$ACQ_slice_thick=1.0\n'
        f'##$ACQ_fov=( {dim} )\n'
        + ' '.join(['2.0'] * dim) + '\n'
        '##$ACQ_scan_time=1000.0\n'
        f'{extra}'
        '##END=\n'
    )
    path.write_text(text, encoding='utf-8')


def _write_minimal_reco(
    path,
    *,
    size=(4, 4),
    fov=(2.0, 2.0),
    slopes=(1.0,),
    offsets=(0.0,),
    transp=(0,),
    image_type='MAGNITUDE_IMAGE',
    word_type='_16BIT_SGN_INT',
):
    dim = len(size)
    text = (
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        f'##$RECO_size=( {dim} )\n'
        + ' '.join(str(s) for s in size) + '\n'
        f'##$RECO_fov=( {dim} )\n'
        + ' '.join(str(float(f)) for f in fov) + '\n'
        f'##$RECO_transposition=( {len(transp)} )\n'
        + ' '.join(str(int(t)) for t in transp) + '\n'
        f'##$RECO_map_slope=( {len(slopes)} )\n'
        + ' '.join(str(float(s)) for s in slopes) + '\n'
        f'##$RECO_map_offset=( {len(offsets)} )\n'
        + ' '.join(str(float(o)) for o in offsets) + '\n'
        f'##$RECO_wordtype={word_type}\n'
        '##$RECO_byte_order=littleEndian\n'
        f'##$RECO_image_type={image_type}\n'
        '##END=\n'
    )
    path.write_text(text, encoding='utf-8')


def _write_minimal_d3proc(path, *, six=4, siy=4, siz=1, im_type='0', pr_sta=(2.0, 2.0)):
    pr_list = list(pr_sta) + [0.0] * max(0, 16 - len(pr_sta))
    text = (
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        f'##$IM_SIX={six}\n'
        f'##$IM_SIY={siy}\n'
        f'##$IM_SIZ={siz}\n'
        f'##$IM_TYPE={im_type}\n'
        '##$DATTYPE=ip_short\n'
        '##$PR_STA=( 16 )\n'
        + ' '.join(str(float(v)) for v in pr_list[:16]) + '\n'
        '##END=\n'
    )
    path.write_text(text, encoding='utf-8')


# ---------------------------------------------------------------------------
# Issue #1: Per-frame scaling delegated to brukerapi before reshape/flip/swap
# ---------------------------------------------------------------------------

def test_issue1_nonuniform_scaling_with_fg_slice_not_axis2_and_disk_reverse(tmp_path):
    """Per-frame slope/offset must be applied before Frame Group reshape,
    disk_reverse_slice_order flip, and _normalize_slice_axis swap."""
    exp_dir = tmp_path / '1'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=4, ni=12, nr=1)

    # 3 ISA maps inner x 4 slices outer = 12 frames, stored in reverse slice order.
    nx, ny, n_isa, n_slice = 3, 4, 3, 4
    n_frames = n_isa * n_slice
    slopes = [float(i + 1) * 0.5 for i in range(n_frames)]
    offsets = [float(i) * 10.0 - 5.0 for i in range(n_frames)]
    _write_visu_pars(
        reco_dir / 'visu_pars',
        size=(nx, ny),
        extent=(3.0, 4.0),
        frame_count=n_frames,
        slopes=slopes,
        offsets=offsets,
        fg_order=[(n_isa, 'FG_ISA'), (n_slice, 'FG_SLICE')],
        disk_order='disk_reverse_slice_order',
    )

    raw_frames = np.arange(1, nx * ny * n_frames + 1, dtype='<i2').reshape(
        (nx, ny, n_frames), order='F'
    )
    (reco_dir / '2dseq').write_bytes(raw_frames.tobytes(order='F'))

    # Reference: scale frame-by-frame in raw disk order, fold into (x, y, isa, slice),
    # flip slice axis for disk_reverse_slice_order, then swap slice into axis 2.
    expected = raw_frames.astype(float).copy()
    for f in range(n_frames):
        expected[..., f] = expected[..., f] * slopes[f] + offsets[f]
    expected = expected.reshape((nx, ny, n_isa, n_slice), order='F')
    expected = np.flip(expected, axis=3)
    expected = np.swapaxes(expected, 2, 3)

    scan = ScanToNifti(exp_dir)
    data_dict = scan.get_data_dict(1, scale_correction=True)
    assert np.allclose(data_dict['data_array'], expected)

    nii = scan.get_nifti1image(1, scale_mode='header')
    assert nii.shape == (nx, ny, n_slice, n_isa)
    assert np.allclose(np.asarray(nii.dataobj), expected)
    assert nii.header.get_slope_inter() == (None, None)
    assert float(nii.header['cal_min']) == pytest.approx(float(expected.min()))
    assert float(nii.header['cal_max']) == pytest.approx(float(expected.max()))


def test_issue1_legacy_nr_and_complex_slope_broadcast(tmp_path):
    """Legacy NI slopes must broadcast across NR > 1 and COMPLEX_IMAGE frames."""
    # Case A: NSLICES=3, NR=2, 3 per-slice slopes/offsets.
    exp_nr = tmp_path / '1'
    reco_nr = exp_nr / 'pdata' / '1'
    reco_nr.mkdir(parents=True)
    _write_minimal_acqp(exp_nr / 'acqp', dim=2, nslices=3, ni=3, nr=2)
    slopes = [2.0, 4.0, 6.0]
    offsets = [1.0, -2.0, 3.0]
    _write_minimal_reco(reco_nr / 'reco', size=(2, 3), slopes=slopes, offsets=offsets)
    _write_minimal_d3proc(reco_nr / 'd3proc', six=2, siy=3, siz=6)
    raw = np.arange(1, 2 * 3 * 6 + 1, dtype='<i2').reshape((2, 3, 6), order='F')
    (reco_nr / '2dseq').write_bytes(raw.tobytes(order='F'))

    nii_nr = ScanToNifti(exp_nr).get_nifti1image(1, scale_mode='header')
    assert nii_nr.shape == (2, 3, 3, 2)
    expected_nr = raw.astype(float).reshape((2, 3, 3, 2), order='F')
    for s in range(3):
        # FILE_FORMAT.md §6.10: RECO_map_slope is 1 / VisuCoreDataSlope.
        expected_nr[:, :, s, :] = expected_nr[:, :, s, :] / slopes[s] + offsets[s]
    assert np.allclose(np.asarray(nii_nr.dataobj), expected_nr)

    # Case B: NSLICES=3, NR=1, COMPLEX_IMAGE (6 frames = 3 real + 3 imag).
    exp_cx = tmp_path / '2'
    reco_cx = exp_cx / 'pdata' / '1'
    reco_cx.mkdir(parents=True)
    _write_minimal_acqp(exp_cx / 'acqp', dim=2, nslices=3, ni=3, nr=1)
    _write_minimal_reco(
        reco_cx / 'reco', size=(2, 3), slopes=slopes, offsets=offsets,
        image_type='COMPLEX_IMAGE',
    )
    _write_minimal_d3proc(reco_cx / 'd3proc', six=2, siy=3, siz=6)
    (reco_cx / '2dseq').write_bytes(raw.tobytes(order='F'))

    with pytest.warns(UserWarning, match='Complex'):
        nii_cx = ScanToNifti(exp_cx).get_nifti1image(1, scale_mode='header')
    assert nii_cx.shape == (2, 3, 3, 2)
    assert np.allclose(np.asarray(nii_cx.dataobj), expected_nr)


def test_issue1_get_nifti1image_reads_2dseq_only_once(tmp_path, monkeypatch):
    """get_nifti1image must inspect cached properties first and read 2dseq once."""
    exp_dir = tmp_path / '1'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=2, ni=2)
    _write_visu_pars(
        reco_dir / 'visu_pars', size=(2, 2), frame_count=2,
        slopes=(1.0, 2.0), offsets=(0.0, 0.0),
        fg_order=[(2, 'FG_SLICE')],
    )
    (reco_dir / '2dseq').write_bytes(np.ones(8, dtype='<i2').tobytes())

    scan = ScanToNifti(exp_dir)
    calls = []
    orig = scan.get_dataset

    def spy(reco_id=None, *, with_data=False, scale=False):
        if with_data:
            calls.append((reco_id, scale))
        return orig(reco_id, with_data=with_data, scale=scale)

    monkeypatch.setattr(scan, 'get_dataset', spy)
    scan.get_nifti1image(1, scale_mode='header')
    assert calls == [(1, True)]


# ---------------------------------------------------------------------------
# Issue #2: Trailing 'frame' axis length > 1 and legacy PV2/3 multi-frame 2D
# ---------------------------------------------------------------------------

def test_issue2_axis_labels_preserves_nontrivial_frame_and_factors_legacy():
    """Trailing 'frame' is stripped only when size == 1; legacy multi-frame
    2D datasets factor into slice/echo/cycle axes."""
    # Visu dataset with unexpected trailing frame > 1 must not drop the axis.
    ds_visu = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'frame'],
        shape_final=(16, 16, 5),
        encoded_dim=2,
        parameters={'visu_pars': _Params({})},
        get=lambda k, d=None: d,
    )
    assert axis_labels(ds_visu) == ['spatial', 'spatial', 'frame']

    # Legacy 3D with size-1 frame placeholder drops trailing 'frame'.
    ds_3d = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'spatial', 'frame'],
        shape_final=(64, 64, 32, 1),
        encoded_dim=3,
        parameters={'visu_pars': None},
        get=lambda k, d=None: d,
    )
    assert axis_labels(ds_3d) == ['spatial', 'spatial', 'spatial']

    # Legacy 2D multi-slice + multi-rep (sample.001/10 layout: 21 slices x 170 NR).
    ds_fmri = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'frame'],
        shape_final=(64, 64, 3570),
        encoded_dim=2,
        parameters={'visu_pars': None, 'acqp': _Params({'NSLICES': 21, 'NR': 170})},
        get=lambda k, d=None: d,
    )
    assert axis_labels(ds_fmri) == ['spatial', 'spatial', 'slice', 'cycle']
    assert frame_groups(ds_fmri) == [('slice', 21), ('cycle', 170)]
    assert image_shape(ds_fmri) == [64, 64, 21, 170]

    # Legacy 2D multi-echo (sample.001/16 layout: 2 echoes inner x 27 slices).
    ds_me = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'frame'],
        shape_final=(256, 512, 54),
        encoded_dim=2,
        parameters={
            'visu_pars': None,
            'acqp': _Params({'NSLICES': 27, 'NR': 1}),
            'imnd': _Params({'IMND_n_echo_images': 2}),
        },
        get=lambda k, d=None: d,
    )
    assert axis_labels(ds_me) == ['spatial', 'spatial', 'echo', 'slice']
    assert image_shape(ds_me) == [256, 512, 27, 2]


def test_issue2_legacy_multiecho_2d_splits_echoes_on_disk(tmp_path):
    """On-disk legacy PV2/3 2D multi-echo 2dseq must assemble to E separate NIfTIs."""
    exp_dir = tmp_path / '16'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=3, ni=6, nr=1, n_echo=2)
    _write_minimal_reco(reco_dir / 'reco', size=(4, 2), fov=(4.0, 2.0))
    _write_minimal_d3proc(reco_dir / 'd3proc', six=4, siy=2, siz=6)
    # 6 frames: (echo=0,slice=0), (echo=1,slice=0), (echo=0,slice=1), ...
    frames = np.zeros((4, 2, 6), dtype='<i2')
    for f in range(6):
        frames[:, :, f] = (f + 1) * 10
    (reco_dir / '2dseq').write_bytes(frames.tobytes(order='F'))

    niis = ScanToNifti(exp_dir).get_nifti1image(1)
    assert isinstance(niis, list) and len(niis) == 2
    assert niis[0].shape == (4, 2, 3)
    assert niis[1].shape == (4, 2, 3)
    # Echo 0 gets frames 0, 2, 4; echo 1 gets frames 1, 3, 5.
    assert [int(niis[0].dataobj[0, 0, s]) for s in range(3)] == [10, 30, 50]
    assert [int(niis[1].dataobj[0, 0, s]) for s in range(3)] == [20, 40, 60]


# ---------------------------------------------------------------------------
# Issue #3: _legacy_2dseq_affines transposition, per-pack spacing, NI > NSLICES
# ---------------------------------------------------------------------------

def test_issue3_legacy_affines_per_pack_transposition():
    """Per-package RECO_transposition must apply per pack, not only RECO_transposition[0]."""
    g0 = np.eye(3)
    g1 = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    grad = np.array([g0, g0, g1, g1])
    ds = SimpleNamespace(
        path='2dseq',
        shape_block=(10, 20),
        parameters={
            'acqp': _Params({
                'ACQ_dim': 2,
                'NSLICES': 4,
                'ACQ_grad_matrix': grad,
                'ACQ_slice_offset': np.array([-1.0, 1.0, -1.0, 1.0]),
                'ACQ_slice_sepn': np.array([2.0, 2.0]),
                'ACQ_slice_thick': 1.0,
            }),
            'reco': _Params({
                'RECO_fov': np.array([1.0, 4.0]),
                'RECO_size': np.array([10, 20]),
                'RECO_transposition': np.array([0, 0, 1, 1]),
            }),
        },
    )
    affs = _legacy_2dseq_affines(ds)
    assert isinstance(affs, list) and len(affs) == 2
    # Pack 0 (t=0): zooms (1.0, 2.0, 2.0); Pack 1 (t=1): cols 0 & 1 swapped -> zooms (2.0, 1.0, 2.0).
    assert np.linalg.norm(affs[0][:3, 0]) == pytest.approx(1.0)
    assert np.linalg.norm(affs[0][:3, 1]) == pytest.approx(2.0)
    assert np.linalg.norm(affs[1][:3, 0]) == pytest.approx(2.0)
    assert np.linalg.norm(affs[1][:3, 1]) == pytest.approx(1.0)


def test_issue3_legacy_affines_single_slice_packs_use_thickness_and_right_handed_normal():
    """Single-slice packages in a multi-pack scan must use ACQ_slice_thick
    (not ACQ_slice_sepn) and right-handed cross(u0, u1) after transposition."""
    g_ax = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    g_sag = np.array([[0.0, 0.0, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
    g_cor = np.array([[0.0, 0.0, -1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])
    ds = SimpleNamespace(
        path='2dseq',
        shape_block=(64, 64),
        parameters={
            'acqp': _Params({
                'ACQ_dim': 2,
                'NSLICES': 3,
                'ACQ_grad_matrix': np.array([g_ax, g_cor, g_sag]),
                'ACQ_obj_order': np.array([0, 2, 1]),
                'ACQ_slice_offset': np.array([0.0, 0.0, 0.0]),
                'ACQ_slice_sepn': np.array([5.0, 2.0, 2.0]),
                'ACQ_slice_thick': 2.0,
            }),
            'reco': _Params({
                'RECO_fov': np.array([6.0, 6.0]),
                'RECO_size': np.array([64, 64]),
                'RECO_transposition': np.array([0, 1, 1]),
            }),
        },
    )
    packages, affs = _legacy_2dseq_geometry(ds)
    assert packages == [(0, 1), (1, 1), (2, 1)]
    for aff in affs:
        assert np.linalg.norm(aff[:3, 2]) == pytest.approx(2.0)
        assert np.linalg.det(aff[:3, :3]) > 0


def test_issue3_legacy_affines_reorders_grad_matrix_when_ni_gt_nslices():
    """When NI > NSLICES, slice order must be derived from PVM_ObjOrderList or
    strided ACQ_obj_order so ACQ_grad_matrix groups into the right packages."""
    g0 = np.eye(3)
    g1 = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    # Acquisition order is interleaved [0, 2, 1, 3]; anatomical slices 0,1 = g0 and 2,3 = g1.
    grad_acq_order = np.array([g0, g1, g0, g1])
    ds = SimpleNamespace(
        path='2dseq',
        shape_block=(16, 16),
        parameters={
            'acqp': _Params({
                'ACQ_dim': 2,
                'NSLICES': 4,
                'NI': 8,
                'ACQ_obj_order': np.array([0, 1, 4, 5, 2, 3, 6, 7]),
                'ACQ_grad_matrix': grad_acq_order,
                'ACQ_slice_offset': np.array([-1.0, 1.0, -1.0, 1.0]),
                'ACQ_slice_sepn': np.array([2.0, 2.0]),
                'ACQ_slice_thick': 1.0,
            }),
            'reco': _Params({
                'RECO_fov': np.array([3.2, 3.2]),
                'RECO_size': np.array([16, 16]),
                'RECO_transposition': np.zeros(8, dtype=int),
            }),
        },
    )
    packages, affs = _legacy_2dseq_geometry(ds)
    assert packages == [(0, 2), (2, 2)]
    assert len(affs) == 2


# ---------------------------------------------------------------------------
# Issue #4: Legacy SlicePack multi-pack grouping and 3D partition step
# ---------------------------------------------------------------------------

def test_issue4_legacy_slicepack_multipack_and_3d_partition_step():
    """Legacy SlicePack derives multi-pack counts from ACQ_grad_matrix and
    uses 3D partition step (fov[2]/size[2]), never slab ACQ_slice_thick."""
    class _LegacyDataset:
        def __init__(self, params, shape_block, n_frames):
            self.path = '2dseq'
            self.parameters = params
            self.shape_block = shape_block
            self._n_frames = n_frames

        def slice_packages_index(self):
            # Matches brukerapi 0.5.0 returning one collapsed pack on legacy data.
            return [(0, self._n_frames)]

        @property
        def slice_distance(self):
            raise RuntimeError('unsupported legacy dataset')

    # Case A: Legacy 2D 3x5 multi-pack.
    g0 = np.eye(3)
    g1 = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    g2 = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    acqp_mp = _Params({
        'ACQ_dim': 2,
        'NSLICES': 15,
        'ACQ_grad_matrix': np.array([g0] * 5 + [g1] * 5 + [g2] * 5),
        'ACQ_slice_offset': np.tile(np.array([-4.0, -2.0, 0.0, 2.0, 4.0]), 3),
        'ACQ_slice_sepn': np.array([2.0, 2.0, 2.0]),
        'ACQ_slice_thick': 1.0,
    })
    reco_mp = _Params({'RECO_fov': np.array([6.0, 6.0]), 'RECO_size': np.array([64, 64])})
    ds_mp = _LegacyDataset({'acqp': acqp_mp, 'reco': reco_mp}, (64, 64), 15)
    sp_mp = SlicePack(SimpleNamespace(dataset=ds_mp, visu_pars=None, method=None, acqp=acqp_mp, reco=reco_mp)).get_info()
    assert sp_mp['num_slice_packs'] == 3
    assert sp_mp['num_slices_each_pack'] == [5, 5, 5]
    assert sp_mp['slice_distances_each_pack'] == pytest.approx([2.0, 2.0, 2.0])

    # Case B: Legacy 3D with slab ACQ_slice_thick=180 mm vs 0.703125 mm partition step.
    acqp_3d = _Params({
        'ACQ_dim': 3,
        'NSLICES': 1,
        'ACQ_grad_matrix': np.eye(3).reshape(1, 3, 3),
        'ACQ_slice_thick': 180.0,
    })
    reco_3d = _Params({
        'RECO_fov': np.array([25.6, 22.0, 18.0]),
        'RECO_size': np.array([256, 256, 256]),
        'RECO_transposition': 1,
    })
    ds_3d = _LegacyDataset({'acqp': acqp_3d, 'reco': reco_3d}, (256, 256, 256), 1)
    sp_3d = SlicePack(SimpleNamespace(dataset=ds_3d, visu_pars=None, method=None, acqp=acqp_3d, reco=reco_3d)).get_info()
    assert sp_3d['slice_distances_each_pack'] == pytest.approx([180.0 / 256.0])


# ---------------------------------------------------------------------------
# Issue #5: Legacy Image applies RECO_transposition to FOV before resolution
# ---------------------------------------------------------------------------

def test_issue5_legacy_image_transposes_fov():
    """Legacy Image must swap RECO_fov axes by RECO_transposition to match shape_block."""
    # 2D (sample.001/16): RECO_fov=[35.84, 16.8], shape_block=(256, 512), t=1.
    anal_2d = SimpleNamespace(
        visu_pars=None,
        acqp=_Params({'ACQ_dim': 2}),
        reco=_Params({
            'RECO_fov': np.array([35.84, 16.8]),
            'RECO_transposition': np.ones(54, dtype=int),
        }),
        dataset=SimpleNamespace(shape_block=(256, 512)),
    )
    info_2d = Image(anal_2d).get_info()
    assert np.allclose(info_2d['field_of_view'], [168.0, 358.4])
    assert info_2d['resolution'] == pytest.approx([0.65625, 0.7])

    # 3D (sample.001/17): RECO_fov=[25.6, 22.0, 18.0], shape_block=(256, 256, 256), t=1.
    anal_3d = SimpleNamespace(
        visu_pars=None,
        acqp=_Params({'ACQ_dim': 3}),
        reco=_Params({
            'RECO_fov': np.array([25.6, 22.0, 18.0]),
            'RECO_transposition': 1,
        }),
        dataset=SimpleNamespace(shape_block=(256, 256, 256)),
    )
    info_3d = Image(anal_3d).get_info()
    assert np.allclose(info_3d['field_of_view'], [220.0, 256.0, 180.0])
    assert info_3d['resolution'] == pytest.approx([220.0 / 256.0, 1.0, 180.0 / 256.0])


# ---------------------------------------------------------------------------
# Issue #6: d3proc-only legacy reconstruction without reco or visu_pars
# ---------------------------------------------------------------------------

def test_issue6_d3proc_only_legacy_reco_defaults_scale(tmp_path):
    """A legacy reco carrying only d3proc + 2dseq (no reco, no visu_pars)
    must default slope=1.0, offset=0.0 instead of raising AttributeError."""
    exp_dir = tmp_path / '11'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=1, ni=1)
    _write_minimal_d3proc(reco_dir / 'd3proc', six=4, siy=4, siz=1, pr_sta=(2.0, 2.0))
    raw = np.arange(16, dtype='<i2').reshape((4, 4), order='F')
    (reco_dir / '2dseq').write_bytes(raw.tobytes(order='F'))

    scan = ScanToNifti(exp_dir)
    assert scan.info.dataarray['slope'] == pytest.approx(1.0)
    assert scan.info.dataarray['offset'] == pytest.approx(0.0)
    nii = scan.get_nifti1image(1)
    assert nii.shape == (4, 4, 1)
    assert np.array_equal(np.asarray(nii.dataobj)[:, :, 0], raw)


# ---------------------------------------------------------------------------
# Issue #7: ScanToNifti secondary-reco calls must not mutate cached self._info
# ---------------------------------------------------------------------------

def test_issue7_scan_to_nifti_does_not_mutate_cached_info(tmp_path):
    """Reading reco 2 via get_data_dict/get_dataobj/get_affine_dict must not
    overwrite ScanToNifti._info or corrupt later default reco 1 NIfTI headers."""
    exp_dir = tmp_path / '2'
    reco1 = exp_dir / 'pdata' / '1'
    reco2 = exp_dir / 'pdata' / '2'
    reco1.mkdir(parents=True)
    reco2.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=2, ni=2)
    _write_visu_pars(
        reco1 / 'visu_pars', size=(4, 4), frame_count=2,
        slopes=(0.25,), offsets=(5.0,), fg_order=[(2, 'FG_SLICE')],
    )
    _write_visu_pars(
        reco2 / 'visu_pars', size=(4, 4), frame_count=4,
        slopes=(1.0, 2.0, 3.0, 4.0), offsets=(0.0, 0.0, 0.0, 0.0),
        fg_order=[(2, 'FG_ISA'), (2, 'FG_SLICE')],
    )
    (reco1 / '2dseq').write_bytes(np.full(32, 100, dtype='<i2').tobytes())
    (reco2 / '2dseq').write_bytes(np.full(64, 10, dtype='<i2').tobytes())

    scan = ScanToNifti(exp_dir)
    baseline = scan.get_nifti1image()
    assert baseline.header.get_slope_inter() == (pytest.approx(0.25), pytest.approx(5.0))
    assert float(baseline.header['cal_max']) == pytest.approx(30.0)

    _ = scan.get_data_dict(reco_id=2)
    _ = scan.get_dataobj(reco_id=2)
    _ = scan.get_affine_dict(reco_id=2)

    after = scan.get_nifti1image()
    assert after.header.get_slope_inter() == (pytest.approx(0.25), pytest.approx(5.0))
    assert float(after.header['cal_max']) == pytest.approx(30.0)
    assert scan.info.dataarray['slope'] == pytest.approx(0.25)


# ---------------------------------------------------------------------------
# Issue #8: Multi-echo + multi-slice-package assembly
# ---------------------------------------------------------------------------

def test_issue8_assemble_multiecho_and_multipack():
    """Reconstructions with both FG_ECHO > 1 and multiple slice packages must
    split both echoes and slice packages instead of pairing affines to echoes."""
    def _stub_scan(counts, dim=2):
        info = SimpleNamespace(
            slicepack={'num_slices_each_pack': counts, 'slice_order_scheme': 'Sequential'},
            cycle={'scan_time': 0.0},
            dataarray={'slope': 1.0, 'offset': 0.0},
            image={'dim': dim},
        )
        return SimpleNamespace(info=info, get_scaninfo=lambda reco_id=None: info)

    aff0 = np.diag([1.0, 1.0, 2.0, 1.0])
    aff1 = np.diag([1.0, 1.0, 3.0, 1.0])
    aff1[:3, 3] = [10.0, 20.0, 30.0]

    # 2D: 2 echoes x 2 packages (2 slices + 3 slices = 5 slices total).
    arr_2d = np.zeros((4, 4, 5, 2), dtype=np.int16)
    for s in range(5):
        for e in range(2):
            arr_2d[:, :, s, e] = e * 100 + s
    niis_2d = BaseMethods._assemble_nifti1image(
        _stub_scan([2, 3], dim=2),
        arr_2d,
        [aff0, aff1],
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'slice', 'echo'],
    )
    assert len(niis_2d) == 4
    assert [n.shape for n in niis_2d] == [(4, 4, 2), (4, 4, 3), (4, 4, 2), (4, 4, 3)]
    assert np.allclose(niis_2d[0].affine, aff0) and np.allclose(niis_2d[1].affine, aff1)
    assert np.allclose(niis_2d[2].affine, aff0) and np.allclose(niis_2d[3].affine, aff1)
    assert [int(niis_2d[0].dataobj[0, 0, s]) for s in range(2)] == [0, 1]
    assert [int(niis_2d[1].dataobj[0, 0, s]) for s in range(3)] == [2, 3, 4]
    assert [int(niis_2d[2].dataobj[0, 0, s]) for s in range(2)] == [100, 101]
    assert [int(niis_2d[3].dataobj[0, 0, s]) for s in range(3)] == [102, 103, 104]

    # 3D: 2 echoes x 2 OrthoReformating packages along trailing 'slice' axis.
    arr_3d = np.zeros((4, 4, 6, 2, 2), dtype=np.int16)
    for e in range(2):
        for p in range(2):
            arr_3d[:, :, :, e, p] = e * 10 + p
    niis_3d = BaseMethods._assemble_nifti1image(
        _stub_scan([1, 1], dim=3),
        arr_3d,
        [aff0, aff1],
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'spatial', 'echo', 'slice'],
    )
    assert len(niis_3d) == 4
    assert all(n.shape == (4, 4, 6) for n in niis_3d)
    assert [int(n.dataobj[0, 0, 0]) for n in niis_3d] == [0, 1, 10, 11]
    assert np.allclose(niis_3d[1].affine, aff1) and np.allclose(niis_3d[3].affine, aff1)

    # Direct _assemble_msme call with E == P must warn, not assign aff1 to echo 1.
    with pytest.warns(UserWarning, match='slice packages'):
        msme = BaseMethods._assemble_msme([np.zeros((4, 4, 2)), np.zeros((4, 4, 2))], [aff0, aff1])
    assert np.allclose(msme[0].affine, aff0)
    assert np.allclose(msme[1].affine, aff0)


# ---------------------------------------------------------------------------
# Issue #9: scale_mode='none' on ScanToNifti and StudyToNifti
# ---------------------------------------------------------------------------

def test_issue9_scale_mode_none_returns_raw_data(tmp_path):
    """scale_mode='none' must leave stored values unscaled in get_dataobj and get_nifti1image."""
    study_dir = tmp_path / 'study'
    exp_dir = study_dir / '1'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    (study_dir / 'subject').write_text(
        '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
        '##$SUBJECT_id=<sub01>\n##END=\n',
        encoding='utf-8',
    )
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=1, ni=1)
    _write_visu_pars(
        reco_dir / 'visu_pars', size=(4, 4), frame_count=1,
        slopes=(0.25,), offsets=(5.0,),
    )
    raw = np.arange(1, 17, dtype='<i2').reshape((4, 4), order='F')
    (reco_dir / '2dseq').write_bytes(raw.tobytes(order='F'))

    scan = ScanToNifti(exp_dir)
    study = StudyToNifti(study_dir)

    arr_scan_none = scan.get_dataobj(1, scale_mode='none')
    arr_study_none = study.get_dataobj(1, 1, scale_mode='none')
    arr_apply = scan.get_dataobj(1, scale_mode='apply')

    assert arr_scan_none.dtype == np.int16
    assert arr_study_none.dtype == np.int16
    assert np.array_equal(arr_scan_none[:, :, 0], raw)
    assert np.array_equal(arr_study_none[:, :, 0], raw)
    assert np.allclose(arr_apply[:, :, 0], raw * 0.25 + 5.0)

    nii_none = scan.get_nifti1image(1, scale_mode='none')
    assert nii_none.dataobj.dtype == np.int16
    assert nii_none.header.get_slope_inter() == (None, None)


# ---------------------------------------------------------------------------
# Issue #10: acqp-less EXPNO with root visu_pars & non-numeric standalone reco
# ---------------------------------------------------------------------------

def test_issue10_acqpless_expno_and_nonnumeric_standalone_reco(tmp_path):
    """_get_reco must require 2dseq so an acqp-less EXPNO carrying root
    visu_pars resolves pdata/1; non-numeric standalone reco directories must
    expose reco_id=1."""
    # Case A: acqp-less EXPNO named '1' carrying root visu_pars + pdata/1/2dseq.
    exp_dir = tmp_path / '1'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_visu_pars(exp_dir / 'visu_pars', size=(4, 4), frame_count=1)
    _write_visu_pars(reco_dir / 'visu_pars', size=(4, 4), frame_count=1)
    (reco_dir / '2dseq').write_bytes(np.ones(16, dtype='<i2').tobytes())

    scan_no_acqp = ScanToNifti(exp_dir)
    assert scan_no_acqp.avail == [1]
    assert scan_no_acqp.get_nifti1image(1).shape == (4, 4, 1)

    # Case B: standalone non-numeric reco directory.
    my_reco = tmp_path / 'my_reco'
    my_reco.mkdir()
    _write_visu_pars(my_reco / 'visu_pars', size=(4, 4), frame_count=1)
    (my_reco / '2dseq').write_bytes(np.ones(16, dtype='<i2').tobytes())

    scan_my_reco = ScanToNifti(my_reco)
    assert scan_my_reco.avail == [1]
    assert scan_my_reco.reco_id == 1
    assert scan_my_reco.get_nifti1image().shape == (4, 4, 1)


# ---------------------------------------------------------------------------
# Issue #11: Header non-temporal 4D, odd-N Reverse_interlaced, disk_reverse
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('axis_name', [
    'isa', 'dti', 'complex', 'coil', 'contrast_map', 'reconstruction',
    'flow', 'orient', 'unknown_custom',
])
def test_issue11_header_non_temporal_4d_omits_time_step(axis_name):
    """Non-temporal 4D stacks must not write fabricated pixdim[4]/slice_duration."""
    info = SimpleNamespace(
        slicepack={'slice_order_scheme': 'Sequential', 'num_slices_each_pack': [5]},
        cycle={'scan_time': 80000.0},
        dataarray={
            'slope': 1.0,
            'offset': 0.0,
            'axis_labels': ['spatial', 'spatial', 'slice', axis_name],
        },
        image={'dim': 2},
    )
    nii = nib.Nifti1Image(np.zeros((8, 8, 5, 4), dtype=np.float32), np.eye(4))
    out = Header(scaninfo=info, nifti1image=nii, scale_mode='apply').get()
    assert out.header.get_xyzt_units() == ('mm', 'unknown')
    assert float(out.header['pixdim'][4]) == pytest.approx(1.0)
    assert float(out.header['slice_duration']) == pytest.approx(0.0)


@pytest.mark.parametrize('scheme, n_slices, is_reverse, expected_code', [
    ('Reverse_interlaced', 5, False, 6),   # odd N -> ALT_DEC2
    ('Reverse_interlaced', 3, False, 6),   # odd N -> ALT_DEC2
    ('Reverse_interlaced', 8, False, 4),   # even N -> ALT_DEC
    ('Sequential',         6, True,  2),   # flipped -> SEQ_DEC
    ('Reverse_sequential', 6, True,  1),   # flipped -> SEQ_INC
    ('Interlaced',         5, True,  4),   # flipped -> ALT_DEC
    ('Interlaced',         6, True,  4),   # flipped -> ALT_DEC
    ('Reverse_interlaced', 8, True,  3),   # even N flipped -> ALT_INC
    ('Reverse_interlaced', 5, True,  5),   # odd N flipped -> ALT_INC2
])
def test_issue11_header_slice_code_odd_n_and_disk_reverse(
    scheme, n_slices, is_reverse, expected_code
):
    """_set_sliceorder must map odd-N Reverse_interlaced to ALT_DEC2 (6) and
    invert slice_code when 2D disk_reverse_slice_order flips the slice axis."""
    info = SimpleNamespace(
        slicepack={
            'slice_order_scheme': scheme,
            'num_slices_each_pack': [n_slices],
            'reverse_slice_order': is_reverse,
        },
        cycle={'scan_time': 0.0},
        dataarray={'slope': 1.0, 'offset': 0.0},
        image={'dim': 2},
    )
    nii = nib.Nifti1Image(np.zeros((4, 4, n_slices), dtype=np.int16), np.eye(4))
    out = Header(scaninfo=info, nifti1image=nii, scale_mode='apply').get()
    assert int(out.header['slice_code']) == expected_code


# ---------------------------------------------------------------------------
# Issue #12: inherit_visu_params filters FG-dependent keys & avoids mutation
# ---------------------------------------------------------------------------

def test_issue12_inherit_visu_params_excludes_fg_dep_and_does_not_mutate_jcamp(tmp_path):
    """Frame-group-dependent VisuAcq* arrays must not be inherited onto derived
    reconstructions, and ScanInfoAnalyzer must not mutate cached JCAMPDX."""
    p1 = tmp_path / 'visu_pars_1'
    p2 = tmp_path / 'visu_pars_2'
    _write_visu_pars(
        p1,
        extra=(
            '##$VisuGroupDepVals=( 2 )\n'
            '(<VisuAcqRepetitionTime>, 0) (<VisuAcqDiffusionBMatrix>, 0)\n'
            '##$VisuAcqRepetitionTime=( 2 )\n1000.0 2000.0\n'
            '##$VisuAcqDiffusionBMatrix=( 2, 9 )\n'
            '0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0\n'
            '##$VisuAcqFrameTime=( 2 )\n0.0 100.0\n'
            '##$VisuAcqGradEncoding=( 2 )\nread_enc phase_enc\n'
            '##$VisuManufacturer=<Bruker BioSpin MRI GmbH>\n'
        ),
    )
    _write_visu_pars(p2)

    vp1 = JCAMPDX(p1)
    vp2 = JCAMPDX(p2)
    keys_before = set(vp2)

    ds = SimpleNamespace(parameters={'visu_pars': vp2})
    anal = ScanInfoAnalyzer(ds, primary_visu_pars=vp1, debug=True)

    # Cached JCAMPDX is completely untouched.
    assert set(vp2) == keys_before
    # Shared scalar metadata is inherited on the analyzer's copy.
    assert 'VisuAcqGradEncoding' in anal.visu_pars
    assert 'VisuManufacturer' in anal.visu_pars
    # Frame-group-dependent keys are excluded.
    assert 'VisuAcqDiffusionBMatrix' not in anal.visu_pars
    assert 'VisuAcqRepetitionTime' not in anal.visu_pars
    assert 'VisuAcqFrameTime' not in anal.visu_pars

    # Direct helper call defaults to in_place=False and never mutates vp2.
    cloned_default = inherit_visu_params(vp2, vp1)
    assert cloned_default is not vp2
    assert set(vp2) == keys_before
    assert 'VisuAcqGradEncoding' in cloned_default
    assert 'VisuAcqDiffusionBMatrix' not in cloned_default

    # Explicit in_place=False helper call also returns a non-mutating clone.
    cloned = inherit_visu_params(vp2, vp1, in_place=False)
    assert cloned is not vp2
    assert set(vp2) == keys_before
    assert 'VisuAcqGradEncoding' in cloned
    assert 'VisuAcqDiffusionBMatrix' not in cloned


# ---------------------------------------------------------------------------
# Issue #13: SeqParams array and numpy-integer ACQ_inversion_time
# ---------------------------------------------------------------------------

def test_issue13_seqparams_array_and_numpy_int_inversion_time():
    """SeqParams must accept multi-TI ndarrays and numpy integer scalars."""
    multi_ti = np.array([100.0, 500.0, 1500.0])
    anal_arr = SimpleNamespace(
        visu_pars=None, method=None, acqp=_Params({'ACQ_inversion_time': multi_ti})
    )
    info_arr = SeqParams(anal_arr).get_info()
    assert np.array_equal(info_arr['inversion_time'], multi_ti)

    anal_npint = SimpleNamespace(
        visu_pars=None, method=None, acqp=_Params({'ACQ_inversion_time': np.int64(450)})
    )
    assert SeqParams(anal_npint).get_info()['inversion_time'] == np.int64(450)

    anal_zero = SimpleNamespace(
        visu_pars=None, method=None, acqp=_Params({'ACQ_inversion_time': np.array([0.0, 0.0])})
    )
    assert SeqParams(anal_zero).get_info()['inversion_time'] is None


# ---------------------------------------------------------------------------
# PR #149 Review Regressions (Threads 1-7)
# ---------------------------------------------------------------------------

def test_review_legacy_movie_outside_slice_and_unexplained_frames_flat(tmp_path):
    """ACQ_n_movie_frames must factor OUTSIDE slice (matching brukerapi#237),
    and unexplained frame counts must remain flat rather than guessing."""
    # Case A: 2 slices x 7 movie frames on disk (Zenodo 4048286 expno 12 layout).
    exp_dir = tmp_path / '12'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(
        exp_dir / 'acqp',
        dim=2, nslices=2, ni=14, nr=1, n_echo=1,
        extra='##$ACQ_n_movie_frames=7\n',
    )
    _write_minimal_reco(reco_dir / 'reco', size=(4, 4), fov=(2.0, 2.0))
    _write_minimal_d3proc(reco_dir / 'd3proc', six=4, siy=4, siz=14)
    # Fortran frame order is slice fastest (2), then movie (7): frame f = s + 2*m.
    raw = np.zeros((4, 4, 14), dtype='<i2')
    for m in range(7):
        for s in range(2):
            raw[:, :, s + 2 * m] = (m + 1) * 100 + s
    (reco_dir / '2dseq').write_bytes(raw.tobytes(order='F'))

    scan = ScanToNifti(exp_dir)
    assert scan.info.dataarray['axis_labels'] == ['spatial', 'spatial', 'slice', 'movie']
    nii = scan.get_nifti1image(1, scale_mode='none')
    assert nii.shape == (4, 4, 2, 7)
    arr = np.asarray(nii.dataobj)
    for m in range(7):
        for s in range(2):
            assert int(arr[0, 0, s, m]) == (m + 1) * 100 + s

    # Case B: NR carries movie + cycles (NSLICES=2, NI=2, NR=12, n_movie=2).
    ds_nr_movie = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'frame'],
        shape_final=(16, 16, 24),
        encoded_dim=2,
        parameters={
            'visu_pars': None,
            'acqp': _Params({'NSLICES': 2, 'NI': 2, 'NR': 12, 'ACQ_n_movie_frames': 2}),
        },
        get=lambda k, d=None: d,
    )
    assert legacy_frame_layout(ds_nr_movie) == [('slice', 2), ('movie', 2), ('cycle', 6)]

    # Case C: Unexplained frame count (e.g. cardiac cine with ACQ_n_movie_frames=1)
    # must stay flat 'frame' instead of mixing slices.
    ds_cine = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'frame'],
        shape_final=(16, 16, 32),
        encoded_dim=2,
        parameters={
            'visu_pars': None,
            'acqp': _Params({'NSLICES': 4, 'NI': 32, 'NR': 1, 'ACQ_n_movie_frames': 1}),
        },
        get=lambda k, d=None: d,
    )
    assert legacy_frame_layout(ds_cine) == [('frame', 32)]

    # Case D: Transparent delegation when brukerapi#237 already expanded dim_type.
    ds_bapi237 = SimpleNamespace(
        dim_type=['spatial', 'spatial', 'FG_SLICE', 'FG_MOVIE'],
        shape_final=(16, 16, 2, 7),
        encoded_dim=2,
        parameters={'visu_pars': None, 'acqp': _Params({'NSLICES': 2, 'ACQ_n_movie_frames': 7})},
        get=lambda k, d=None: d,
    )
    assert legacy_frame_layout(ds_bapi237) is None
    assert axis_labels(ds_bapi237) == ['spatial', 'spatial', 'slice', 'movie']


def test_review_multiecho_multipack_returns_indices_and_split_indices(tmp_path):
    """Multi-echo x multi-package assembly must expose 0-based (echo_index, pack_index)
    pairs via return_indices=True and metadata-only BaseMethods.get_split_indices."""
    def _stub_scan(counts, dim=2):
        info = SimpleNamespace(
            slicepack={
                'num_slice_packs': len(counts),
                'num_slices_each_pack': counts,
                'slice_order_scheme': 'Sequential',
            },
            cycle={'scan_time': 0.0},
            dataarray={'slope': 1.0, 'offset': 0.0},
            image={'dim': dim},
        )
        return SimpleNamespace(info=info, get_scaninfo=lambda reco_id=None: info)

    aff0 = np.diag([1.0, 1.0, 2.0, 1.0])
    aff1 = np.diag([1.0, 1.0, 3.0, 1.0])
    aff1[:3, 3] = [10.0, 20.0, 30.0]

    # 6 echoes x 2 packages (3 + 2 slices) -> 12 NiftiImageItem entries.
    arr = np.zeros((4, 4, 5, 6), dtype=np.int16)
    items = BaseMethods._assemble_nifti1image(
        _stub_scan([3, 2], dim=2),
        arr,
        [aff0, aff1],
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'slice', 'echo'],
        return_indices=True,
    )
    assert len(items) == 12
    assert all(isinstance(it, NiftiImageItem) for it in items)
    assert [(it.echo_index, it.pack_index) for it in items] == [
        (e, p) for e in range(6) for p in range(2)
    ]
    assert [it.image.shape for it in items] == [(4, 4, 3), (4, 4, 2)] * 6

    # Single-echo multi-pack, multi-echo single-pack, and single-image cases.
    mp_items = BaseMethods._assemble_nifti1image(
        _stub_scan([3, 2], dim=2),
        np.zeros((4, 4, 5), dtype=np.int16),
        [aff0, aff1],
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'slice'],
        return_indices=True,
    )
    assert [(it.echo_index, it.pack_index) for it in mp_items] == [(None, 0), (None, 1)]

    me_items = BaseMethods._assemble_nifti1image(
        _stub_scan([5], dim=2),
        arr,
        aff0,
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'slice', 'echo'],
        return_indices=True,
    )
    assert [(it.echo_index, it.pack_index) for it in me_items] == [(e, None) for e in range(6)]

    single_items = BaseMethods._assemble_nifti1image(
        _stub_scan([5], dim=2),
        np.zeros((4, 4, 5), dtype=np.int16),
        aff0,
        scale_mode='apply',
        axis_labels=['spatial', 'spatial', 'slice'],
        return_indices=True,
    )
    assert [(it.echo_index, it.pack_index) for it in single_items] == [(None, None)]

    # End-to-end on-disk 2-echo x 2-package scan: verify get_split_indices matches
    # get_nifti1image(return_indices=True) without reading 2dseq.
    exp_dir = tmp_path / '1'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=5, ni=10, nr=1, n_echo=2)
    orient0 = '1 0 0 0 1 0 0 0 1'
    orient1 = '0 1 0 0 0 1 1 0 0'
    orient_all = ' '.join(([orient0] * 3 + [orient1] * 2) * 2)
    pos_all = ' '.join(
        f'0 0 {float(s)}' if s < 3 else f'{float(s - 3)} 0 0'
        for _ in range(2) for s in range(5)
    )
    vp_text = (
        '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
        '##$VisuVersion=3\n##$VisuSubjectType=Quadruped\n##$VisuSubjectPosition=Head_Prone\n'
        '##$VisuCoreFrameCount=10\n##$VisuCoreDim=2\n##$VisuCoreSize=( 2 )\n4 4\n'
        '##$VisuCoreDimDesc=( 2 )\nspatial spatial\n##$VisuCoreExtent=( 2 )\n8.0 8.0\n'
        '##$VisuCoreFrameThickness=( 1 )\n1.0\n##$VisuCoreUnits=( 2, 65 )\n<mm> <mm>\n'
        f'##$VisuCoreOrientation=( 10, 9 )\n{orient_all}\n'
        f'##$VisuCorePosition=( 10, 3 )\n{pos_all}\n'
        '##$VisuCoreDataSlope=( 1 )\n1.0\n##$VisuCoreDataOffs=( 1 )\n0.0\n'
        '##$VisuCoreWordType=_16BIT_SGN_INT\n##$VisuCoreByteOrder=littleEndian\n'
        '##$VisuCoreDiskSliceOrder=disk_normal_slice_order\n'
        '##$VisuCoreSlicePacksDef=( 2 )\n(0, 3) (3, 2)\n'
        '##$VisuCoreSlicePacksSlices=( 2 )\n(0, 3) (3, 2)\n'
        '##$VisuCoreSlicePacksSliceDist=( 2 )\n1.0 1.0\n'
        '##$VisuFGOrderDescDim=2\n##$VisuFGOrderDesc=( 2 )\n'
        '(5, <FG_SLICE>, <desc>, 0, 0) (2, <FG_ECHO>, <desc>, 0, 0)\n'
        '##END=\n'
    )
    (reco_dir / 'visu_pars').write_text(vp_text, encoding='utf-8')
    (reco_dir / '2dseq').write_bytes(np.zeros(4 * 4 * 10, dtype='<i2').tobytes())

    scan = ScanToNifti(exp_dir)
    split_idx = BaseMethods.get_split_indices(scan, 1)
    assert split_idx == [(0, 0), (0, 1), (1, 0), (1, 1)]
    disk_items = scan.get_nifti1image(1, return_indices=True)
    assert [(it.echo_index, it.pack_index) for it in disk_items] == split_idx
    assert [it.image.shape for it in disk_items] == [(4, 4, 3), (4, 4, 2), (4, 4, 3), (4, 4, 2)]


def test_review_legacy_3d_without_grad_matrix_no_array_or_error(tmp_path):
    """Legacy 3D scan without ACQ_grad_matrix must not raise ValueError on array `or`."""
    class _NoGradDataset:
        path = '2dseq'
        shape_block = (64, 64, 64)

        def __init__(self, params):
            self.parameters = params

        def slice_packages_index(self):
            return [(0, 1)]

        @property
        def slice_distance(self):
            raise RuntimeError('no affine')

    # Array RECO_fov, IMND_fov, ACQ_fov, ACQ_slice_thick, and d3proc IM_SIZ.
    acqp = _Params({
        'ACQ_dim': 3,
        'NSLICES': 1,
        'ACQ_fov': np.array([25.6, 25.6, 25.6]),
        'ACQ_slice_thick': np.array([256.0, 256.0]),
    })
    reco = _Params({
        'RECO_fov': np.array([25.6, 25.6, 25.6]),
        'RECO_size': np.array([64, 64, 64]),
    })
    d3proc = _Params({'IM_SIZ': np.array([64, 64, 64])})
    ds = _NoGradDataset({'acqp': acqp, 'reco': reco, 'd3proc': d3proc})
    sp = SlicePack(SimpleNamespace(
        dataset=ds, visu_pars=None, method=None, acqp=acqp, reco=reco, d3proc=d3proc,
    )).get_info()
    assert sp['slice_distances_each_pack'] == pytest.approx([4.0])

    # Fallback to IMND_fov / ACQ_fov arrays when RECO_fov is absent.
    imnd = _Params({'IMND_fov': np.array([12.8, 12.8, 12.8])})
    ds_imnd = _NoGradDataset({'acqp': acqp, 'imnd': imnd})
    sp_imnd = SlicePack(SimpleNamespace(
        dataset=ds_imnd, visu_pars=None, method=None, acqp=acqp, reco=None, imnd=imnd,
    )).get_info()
    assert sp_imnd['slice_distances_each_pack'] == pytest.approx([2.0])

    # On-disk legacy 3D scan with ACQ_grad_matrix removed.
    exp_dir = tmp_path / '13'
    reco_dir = exp_dir / 'pdata' / '1'
    reco_dir.mkdir(parents=True)
    (exp_dir / 'acqp').write_text(
        '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
        '##$ACQ_dim=3\n##$ACQ_dim_desc=( 3 )\nSpatial Spatial Spatial\n'
        '##$NSLICES=1\n##$NI=1\n##$NR=1\n'
        '##$ACQ_fov=( 3 )\n25.6 25.6 25.6\n##$ACQ_slice_thick=256.0\n##END=\n',
        encoding='utf-8',
    )
    _write_minimal_reco(reco_dir / 'reco', size=(4, 4, 8), fov=(2.0, 2.0, 3.2))
    _write_minimal_d3proc(reco_dir / 'd3proc', six=4, siy=4, siz=8)
    (reco_dir / '2dseq').write_bytes(np.zeros(4 * 4 * 8, dtype='<i2').tobytes())

    info = ScanToNifti(exp_dir).info
    assert info.slicepack['slice_distances_each_pack'] == pytest.approx([4.0])


def test_review_loader_parse_json_does_not_mutate_cached_visu_pars(tmp_path):
    """BrukerLoader._parse_json must inherit shared Visu metadata without mutating
    the cached Dataset.parameters['visu_pars'] on a derived reconstruction."""
    study_dir = tmp_path / 'study'
    exp_dir = study_dir / '2'
    reco1 = exp_dir / 'pdata' / '1'
    reco2 = exp_dir / 'pdata' / '2'
    reco1.mkdir(parents=True)
    reco2.mkdir(parents=True)
    (study_dir / 'subject').write_text(
        '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
        '##$SUBJECT_id=<sub01>\n##END=\n',
        encoding='utf-8',
    )
    _write_minimal_acqp(exp_dir / 'acqp', dim=2, nslices=2, ni=2)
    _write_visu_pars(
        reco1 / 'visu_pars', size=(4, 4), frame_count=2, fg_order=[(2, 'FG_SLICE')],
        extra=(
            '##$VisuGroupDepVals=( 1 )\n(<VisuAcqDiffusionBMatrix>, 0)\n'
            '##$VisuAcqDiffusionBMatrix=( 2, 9 )\n'
            '0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0\n'
            '##$VisuManufacturer=<Bruker BioSpin MRI GmbH>\n'
            '##$VisuAcqGradEncoding=( 2 )\nread_enc phase_enc\n'
        ),
    )
    _write_visu_pars(
        reco2 / 'visu_pars', size=(4, 4), frame_count=2, fg_order=[(2, 'FG_DTI')],
    )
    (reco1 / '2dseq').write_bytes(np.ones(32, dtype='<i2').tobytes())
    (reco2 / '2dseq').write_bytes(np.ones(32, dtype='<i2').tobytes())

    ldr = BrukerLoader(study_dir)
    keys_before = set(ldr.get_visu_pars(2, 2))
    parsed = ldr._parse_json(2, 2)
    assert set(ldr.get_visu_pars(2, 2)) == keys_before
    assert parsed.get('Manufacturer') == 'Bruker BioSpin MRI GmbH'


def test_review_header_temporal_allowlist_and_size1_flow():
    """Temporal 4D stacks with a size-1 flow placeholder keep pixdim[4],
    while non-trivial FG_FLOW stacks omit pixdim[4] and slice_duration."""
    info_cine = SimpleNamespace(
        slicepack={'slice_order_scheme': 'Sequential', 'num_slices_each_pack': [1]},
        cycle={'scan_time': 600000.0},
        dataarray={
            'slope': 1.0,
            'offset': 0.0,
            'axis_labels': ['spatial', 'spatial', 'slice', 'flow', 'movie', 'cycle'],
            'frame_groups': [('flow', 1), ('movie', 5), ('cycle', 10)],
        },
        image={'dim': 2},
    )
    nii_cine = nib.Nifti1Image(np.zeros((4, 4, 1, 50), dtype=np.int16), np.eye(4))
    out_cine = Header(scaninfo=info_cine, nifti1image=nii_cine, scale_mode='apply').get()
    assert out_cine.header.get_xyzt_units() == ('mm', 'sec')
    assert float(out_cine.header['pixdim'][4]) == pytest.approx(12.0)

    info_flow = SimpleNamespace(
        slicepack={'slice_order_scheme': 'Interlaced', 'num_slices_each_pack': [1]},
        cycle={'scan_time': 122880.0},
        dataarray={
            'slope': 1.0,
            'offset': 0.0,
            'axis_labels': ['spatial', 'spatial', 'slice', 'flow'],
            'frame_groups': [('flow', 2)],
        },
        image={'dim': 2},
    )
    nii_flow = nib.Nifti1Image(np.zeros((4, 4, 1, 2), dtype=np.int16), np.eye(4))
    out_flow = Header(scaninfo=info_flow, nifti1image=nii_flow, scale_mode='apply').get()
    assert out_flow.header.get_xyzt_units() == ('mm', 'unknown')
    assert float(out_flow.header['pixdim'][4]) == pytest.approx(1.0)
    assert float(out_flow.header['slice_duration']) == pytest.approx(0.0)


def test_review_multipack_slice_code_from_obj_order_list_and_per_pack_reverse():
    """Multi-package slice_code derives per-package parity from PVM_ObjOrderList
    and applies per-package disk_reverse_slice_order flags independently."""
    order_3x5 = [0, 2, 4, 6, 8, 10, 12, 14, 1, 3, 5, 7, 9, 11, 13]

    def _pack_code(pack_idx, rev_each, order_list=order_3x5):
        info = SimpleNamespace(
            slicepack={
                'num_slice_packs': 3,
                'num_slices_each_pack': [5, 5, 5],
                'slice_order_scheme': 'Interlaced',
                'slice_order_list': order_list,
                'reverse_slice_order': any(rev_each),
                'reverse_slice_order_each_pack': rev_each,
            },
            cycle={'scan_time': 0.0},
            dataarray={'slope': 1.0, 'offset': 0.0},
            image={'dim': 2},
        )
        nii = nib.Nifti1Image(np.zeros((4, 4, 5), dtype=np.int16), np.eye(4))
        return int(Header(scaninfo=info, nifti1image=nii, scale_mode='apply', pack_index=pack_idx).get().header['slice_code'])

    # Normal 3x5 Interlaced: pack 0 = ALT_INC (3), pack 1 = ALT_INC2 (5), pack 2 = ALT_INC (3).
    assert [_pack_code(p, [False, False, False]) for p in range(3)] == [3, 5, 3]
    # Only pack 1 reversed: pack 1 local [1,3,0,2,4] flips to [3,1,4,2,0] = ALT_DEC2 (6).
    assert [_pack_code(p, [False, True, False]) for p in range(3)] == [3, 6, 3]
    # Packs 0 and 2 reversed, pack 1 normal: [ALT_DEC (4), ALT_INC2 (5), ALT_DEC (4)].
    assert [_pack_code(p, [True, False, True]) for p in range(3)] == [4, 5, 4]

    # Multi-package Interlaced without PVM_ObjOrderList writes 0 (unknown) and warns.
    with pytest.warns(UserWarning, match='slice_code'):
        assert _pack_code(1, [False, False, False], order_list=None) == 0

    # SlicePack parses per-package VisuCoreDiskSliceOrder arrays without collapsing to all-True.
    ds = SimpleNamespace(
        slice_distance=[2.0, 2.0],
        slice_packages_index=lambda: [(0, 3), (3, 2)],
    )
    vp = _Params({
        'VisuCoreDiskSliceOrder': np.array([
            'disk_normal_slice_order',
            'disk_reverse_slice_order',
        ]),
    })
    method = _Params({
        'PVM_ObjOrderScheme': 'Interlaced',
        'PVM_ObjOrderList': np.array([0, 2, 4, 1, 3]),
    })
    sp = SlicePack(SimpleNamespace(dataset=ds, visu_pars=vp, method=method)).get_info()
    assert sp['reverse_slice_order_each_pack'] == [False, True]
    assert sp['reverse_slice_order'] is True
    assert sp['slice_order_list'] == [0, 2, 4, 1, 3]


# ---------------------------------------------------------------------------
# Data regression tests against public Zenodo 4048286 (auto-marked `data`)
# ---------------------------------------------------------------------------

def test_review_zenodo_4048286_expno12_without_visu_pars_matches_with_visu_pars(h2_study, tmp_path):
    """Zenodo 4048286 expno 12 (2 slices x 7 movie frames) converted without
    visu_pars must match the visu_pars conversion identically (0 raw voxel diff)."""
    import shutil

    dst = tmp_path / '12'
    shutil.copytree(h2_study / '12', dst)

    nii_with_raw = ScanToNifti(dst).get_nifti1image(1, scale_mode='none')
    nii_with_scaled = ScanToNifti(dst).get_nifti1image(1, scale_mode='apply')

    (dst / 'pdata' / '1' / 'visu_pars').unlink()
    if (dst / 'visu_pars').exists():
        (dst / 'visu_pars').unlink()

    nii_without_raw = ScanToNifti(dst).get_nifti1image(1, scale_mode='none')
    nii_without_scaled = ScanToNifti(dst).get_nifti1image(1, scale_mode='apply')

    assert nii_with_raw.shape == nii_without_raw.shape == (128, 128, 2, 7)
    assert np.array_equal(np.asarray(nii_with_raw.dataobj), np.asarray(nii_without_raw.dataobj))
    assert np.allclose(
        np.asarray(nii_with_scaled.dataobj, dtype=float),
        np.asarray(nii_without_scaled.dataobj, dtype=float),
        rtol=1e-7,
        atol=1e-6,
    )
    assert np.allclose(nii_with_raw.affine, nii_without_raw.affine, atol=1e-12)


def test_review_zenodo_4048286_expno11_flow_omits_pixdim4(h2_study):
    """Zenodo 4048286 expno 11 (FG_FLOW, 2 encodings) must omit pixdim[4] and slice_duration."""
    nii = ScanToNifti(h2_study / '11').get_nifti1image(1)
    assert nii.shape == (512, 512, 1, 2)
    assert nii.header.get_xyzt_units() == ('mm', 'unknown')
    assert float(nii.header['pixdim'][4]) == pytest.approx(1.0)
    assert float(nii.header['slice_duration']) == pytest.approx(0.0)


def test_review_zenodo_4048286_expno1_multipack_slice_codes(h2_study):
    """Zenodo 4048286 expno 1 (3x5 Interlaced) must emit slice_code [3, 5, 3]."""
    items = ScanToNifti(h2_study / '1').get_nifti1image(1, return_indices=True)
    assert [(it.echo_index, it.pack_index) for it in items] == [(None, 0), (None, 1), (None, 2)]
    assert [int(it.image.header['slice_code']) for it in items] == [3, 5, 3]
