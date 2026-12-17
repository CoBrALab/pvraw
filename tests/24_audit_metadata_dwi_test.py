"""Offline unit tests for Group P2 audit fixes (Issues #14-#26).

Covers BIDS metadata mappings in ``pvraw.lib.reference`` and loader/DWI/MRS/
FieldMap/timing fixes in ``pvraw.lib.loader`` without requiring network data.
"""
import datetime as dt
import json
import zipfile
from types import SimpleNamespace

import numpy as np
import pytest

from pvraw.lib.loader import BrukerLoader
from pvraw.lib.reference import COMMON_META_REF, FMRI_META_REF
from pvraw.lib.utils import meta_get_value


class _Params(dict):
    """Minimal JCAMP-DX parameter container stub for offline tests."""

    def get_parameter(self, key):
        val = self[key]
        is_nested = isinstance(val, list) and val and isinstance(val[0], (list, tuple))
        return SimpleNamespace(
            value=val,
            nested=val if is_nested else [val],
            val_str='(' if is_nested else '',
        )


def _resolve(field, *, acqp=None, method=None, visu=None, table=COMMON_META_REF):
    return meta_get_value(table[field], acqp or _Params(), method or _Params(), visu or _Params())


# --------------------------------------------------------------------------- #
# Issue #14: EffectiveEchoSpacing & TotalReadoutTime (multi-shot & combine)
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(('es', 'acc', 'shots', 'combine', 'expected_ees'), [
    (0.7168, 1, 4, 'No', 0.7168 / 1000.0 / 4.0),            # 4-shot PV360 DTI_EPI_seg
    (0.2816, 1, 8, 'No', 0.2816 / 1000.0 / 8.0),            # 8-shot EPI
    (0.6144, 1, 4, 'Yes', 2.0 * 0.6144 / 1000.0 / 4.0),     # 4-shot double-sampled Cyceron_DWI
    (0.48, 2, 2, 'No', 0.48 / 1000.0 / 4.0),                # 2-shot + GRAPPA 2
    (0.5, 2, 4, 'Yes', 2.0 * 0.5 / 1000.0 / 8.0),           # combined PPI + shots + double-sampling
])
def test_effective_echo_spacing_accounts_for_shots_and_double_sampling(
    es, acc, shots, combine, expected_ees,
):
    method = _Params(
        PVM_EpiEchoSpacing=es,
        PVM_EncPpi=np.array([1, acc]),
        NSegments=shots,
        PVM_EpiCombine=combine,
        PVM_Matrix=np.array([128, 96]),
    )
    visu = _Params(
        VisuCoreSize=np.array([128, 96]),
        VisuAcqGradEncoding=np.array(['read_enc', 'phase_enc']),
    )
    ees = _resolve('EffectiveEchoSpacing', method=method, visu=visu)
    trt = _resolve('TotalReadoutTime', method=method, visu=visu)
    assert ees == pytest.approx(expected_ees)
    assert trt == pytest.approx(expected_ees * (96 - 1))


def test_effective_echo_spacing_falls_back_to_pvm_epi_nshots():
    method = _Params(PVM_EpiEchoSpacing=0.6, PVM_EpiNShots=3)
    assert _resolve('EffectiveEchoSpacing', method=method) == pytest.approx(0.6 / 1000.0 / 3.0)


# --------------------------------------------------------------------------- #
# Issue #15: TotalReadoutTime PE size with transposed VisuAcqGradEncoding
# --------------------------------------------------------------------------- #

def test_total_readout_time_uses_pe_size_under_transposition():
    # Transposed non-square EPI (dicomifier/.../Plateforme_R17_06_1_2 scan 11):
    # logical PVM_Matrix = [read=195, phase=112], post-transposition VisuCoreSize = [112, 195].
    method = _Params(
        PVM_EpiEchoSpacing=0.4875,
        NSegments=2,
        PVM_Matrix=np.array([195, 112]),
    )
    visu = _Params(
        VisuCoreSize=np.array([112, 195]),
        VisuAcqGradEncoding=np.array(['phase_enc', 'read_enc']),
    )
    expected_ees = (0.4875 / 1000.0) / 2.0
    assert _resolve('TotalReadoutTime', method=method, visu=visu) == pytest.approx(
        expected_ees * (112 - 1),
    )

    # Without VisuCoreSize (e.g. PV5.1 / minimal stubs), must index logical PVM_Matrix[1],
    # never PVM_Matrix[0], even when VisuAcqGradEncoding puts phase_enc at index 0.
    visu_no_size = _Params(VisuAcqGradEncoding=np.array(['phase_enc', 'read_enc']))
    assert _resolve('TotalReadoutTime', method=method, visu=visu_no_size) == pytest.approx(
        expected_ees * (112 - 1),
    )


def test_epi_ees_and_trt_scale_with_phase_axis_interpolation():
    # When reconstruction interpolates/zero-fills the phase axis (PVM_Matrix[1]=96 ->
    # VisuCoreSize[PE]=192), BIDS EffectiveEchoSpacing scales by 96/192 = 0.5 and
    # TotalReadoutTime = EES_recon * (192 - 1) = 0.00025 * 191 = 0.04775 s.
    method = _Params(
        PVM_EpiEchoSpacing=0.5,
        PVM_Matrix=np.array([128, 96]),
    )
    visu = _Params(
        VisuCoreSize=np.array([128, 192]),
        VisuAcqGradEncoding=np.array(['read_enc', 'phase_enc']),
    )
    assert _resolve('EffectiveEchoSpacing', method=method, visu=visu) == pytest.approx(0.00025)
    assert _resolve('TotalReadoutTime', method=method, visu=visu) == pytest.approx(0.04775)

    # Transposed + interpolated: phase_enc at image axis 0 -> VisuCoreSize[0] = 192.
    visu_transp = _Params(
        VisuCoreSize=np.array([192, 128]),
        VisuAcqGradEncoding=np.array(['phase_enc', 'read_enc']),
    )
    assert _resolve('EffectiveEchoSpacing', method=method, visu=visu_transp) == pytest.approx(0.00025)
    assert _resolve('TotalReadoutTime', method=method, visu=visu_transp) == pytest.approx(0.04775)


# --------------------------------------------------------------------------- #
# Issue #16: DWI save_bdata tiles multi-cycle repetitions before crop
# --------------------------------------------------------------------------- #

def test_save_bdata_tiles_before_cropping(tmp_path):
    loader = object.__new__(BrukerLoader)
    base_bvals = np.array([0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 3500.0, 4000.0])
    base_bvecs = np.vstack([
        np.arange(9, dtype=float),
        np.zeros(9, dtype=float),
        np.ones(9, dtype=float),
    ])
    loader.get_bdata = lambda scan_id, reco_id=1, voxel_frame=True, pack_idx=0: (
        base_bvals.copy(),
        base_bvecs.copy(),
    )
    loader.get_frame_groups = lambda scan_id, reco_id: [
        ('slice', 5), ('diffusion', 9), ('cycle', 3),
    ]

    # crop=[9, 27] -> cycles 2 and 3 (18 volumes)
    loader.save_bdata(3, 'crop_tail', dir=str(tmp_path), reco_id=1, num_volumes=18, crop=[9, 27])
    bvals_tail = np.loadtxt(tmp_path / 'crop_tail.bval')
    bvecs_tail = np.loadtxt(tmp_path / 'crop_tail.bvec')
    assert bvals_tail.shape == (18,)
    assert bvecs_tail.shape == (3, 18)
    assert np.allclose(bvals_tail, np.tile(base_bvals, 2))

    # crop=[0, 12] -> cycle 1 + first 3 of cycle 2 (12 volumes)
    loader.save_bdata(3, 'crop_head', dir=str(tmp_path), reco_id=1, num_volumes=12, crop=[0, 12])
    bvals_head = np.loadtxt(tmp_path / 'crop_head.bval')
    bvecs_head = np.loadtxt(tmp_path / 'crop_head.bvec')
    assert bvals_head.shape == (12,)
    assert bvecs_head.shape == (3, 12)
    assert np.allclose(bvals_head, np.concatenate([base_bvals, base_bvals[:3]]))


def test_save_bdata_tiles_via_nr_fallback_before_crop(tmp_path):
    loader = object.__new__(BrukerLoader)
    base_bvals = np.array([0.0, 1000.0, 2000.0])
    base_bvecs = np.eye(3, dtype=float)
    loader.get_bdata = lambda scan_id, reco_id=1, voxel_frame=True, pack_idx=0: (
        base_bvals.copy(),
        base_bvecs.copy(),
    )
    loader.get_frame_groups = lambda scan_id, reco_id: []
    loader.get_method = lambda scan_id: _Params(PVM_NRepetitions=4)
    loader.get_acqp = lambda scan_id: _Params()

    loader.save_bdata(1, 'nr_crop', dir=str(tmp_path), reco_id=1, num_volumes=5, crop=[5, 10])
    bvals = np.loadtxt(tmp_path / 'nr_crop.bval')
    assert bvals.shape == (5,)
    assert np.allclose(bvals, [2000.0, 0.0, 1000.0, 2000.0, 0.0])


def test_save_bdata_excludes_echo_group_from_tiling_multiplier(tmp_path):
    # Multi-echo splits echoes into separate NIfTI files rather than stacking on axis 3,
    # so ('echo', 2) must not cause bvals/bvecs to tile 2x before cropping.
    loader = object.__new__(BrukerLoader)
    base_bvals = np.array([0.0, 500.0, 1000.0, 1500.0])
    base_bvecs = np.array([
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    loader.get_bdata = lambda scan_id, reco_id=1, voxel_frame=True, pack_idx=0: (
        base_bvals.copy(),
        base_bvecs.copy(),
    )
    loader.get_frame_groups = lambda scan_id, reco_id: [
        ('slice', 5), ('echo', 2), ('diffusion', 4),
    ]
    loader.get_method = lambda scan_id: _Params(PVM_NRepetitions=1)
    loader.get_acqp = lambda scan_id: _Params(NR=1)

    loader.save_bdata(1, 'me_crop', dir=str(tmp_path), reco_id=1, num_volumes=3, crop=[1, 4])
    bvals = np.loadtxt(tmp_path / 'me_crop.bval')
    assert bvals.shape == (3,)
    assert np.allclose(bvals, [500.0, 1000.0, 1500.0])


# --------------------------------------------------------------------------- #
# Issue #17: DWI get_bdata(voxel_frame=True) fallbacks
# --------------------------------------------------------------------------- #

def _make_bdata_loader(method, visu_pars, reco, acqp, aff_bapi, final_affine):
    loader = object.__new__(BrukerLoader)
    loader.get_method = lambda scan_id: method
    loader._parameters = lambda scan_id, rid=None: {
        'method': method,
        'visu_pars': visu_pars,
        'reco': reco,
        'acqp': acqp,
    }
    ds = SimpleNamespace(affine_of_package=lambda idx=0: aff_bapi)
    scan = SimpleNamespace(get_dataset=lambda rid=1: ds)
    loader._study = SimpleNamespace(
        avail=[1],
        avail_reco_id={1: [1]},
        get_scan=lambda scan_id: scan,
    )
    loader.get_affine = lambda scan_id, rid=1: final_affine
    return loader


@pytest.mark.parametrize(('pose', 'p_diag'), [
    ('Head_Prone', (-1.0, 1.0, -1.0)),
    ('Head_Supine', (1.0, -1.0, -1.0)),
    ('Foot_Prone', (1.0, 1.0, 1.0)),
    ('Foot_Supine', (-1.0, -1.0, 1.0)),
])
def test_get_bdata_direct_scale_applies_magnet_to_dicom_lps(pose, p_diag):
    # PVM_DwDirectScale='Yes': PVM_DwGradVec is in physical magnet (x, y, z).
    # With identity LPS affine (det=+1 -> FSL x-flip) and negative-det final affine
    # (no FSL x-flip), voxel vector must equal R_bapi.T @ P_pose @ g_mag.
    g_mag = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    method = _Params(
        PVM_DwEffBval=np.array([1000.0, 1000.0, 1000.0]),
        PVM_DwGradVec=g_mag,
        PVM_DwDirectScale='Yes',
    )
    visu = _Params(VisuSubjectPosition=pose, VisuCoreDim=2)
    aff_bapi = np.eye(4)
    final_neg_det = np.diag([-1.0, 1.0, 1.0, 1.0])  # radiological -> no FSL flip
    loader = _make_bdata_loader(method, visu, _Params(), _Params(), aff_bapi, final_neg_det)

    _, bvecs = loader.get_bdata(1, reco_id=1, voxel_frame=True)
    expected = np.diag(p_diag) @ g_mag.T
    assert np.allclose(bvecs, expected)


def test_get_bdata_direct_scale_warns_on_unknown_or_absent_position():
    g_mag = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    method = _Params(
        PVM_DwEffBval=np.array([1000.0, 1000.0, 1000.0]),
        PVM_DwGradVec=g_mag,
        PVM_DwDirectScale='Yes',
    )
    final_neg_det = np.diag([-1.0, 1.0, 1.0, 1.0])

    # Absent position -> warns and falls back to Head_Supine
    loader_absent = _make_bdata_loader(
        method, _Params(VisuCoreDim=2), _Params(), _Params(), np.eye(4), final_neg_det,
    )
    with pytest.warns(UserWarning, match='Head_Supine'):
        _, bvecs = loader_absent.get_bdata(1, reco_id=1, voxel_frame=True)
    assert np.allclose(bvecs, np.diag([1.0, -1.0, -1.0]) @ g_mag.T)

    # Unknown position -> warns and falls back to Head_Supine
    loader_unknown = _make_bdata_loader(
        method,
        _Params(VisuSubjectPosition='Unknown_Pose', VisuCoreDim=2),
        _Params(),
        _Params(),
        np.eye(4),
        final_neg_det,
    )
    with pytest.warns(UserWarning, match='Unknown_Pose'):
        _, bvecs_unk = loader_unknown.get_bdata(1, reco_id=1, voxel_frame=True)
    assert np.allclose(bvecs_unk, np.diag([1.0, -1.0, -1.0]) @ g_mag.T)


@pytest.mark.parametrize(('ndim', 't0', 'expected_swap'), [
    (2, 1, (0, 1)),
    (2, 2, (0, 1)),
    (3, 1, (0, 1)),
    (3, 2, (1, 2)),
    (3, 3, (0, 2)),
])
def test_get_bdata_transposition_codes_2_and_3(ndim, t0, expected_swap):
    # Logical (r, p, s) -> (-r, -p, +s) then swap axes expected_swap.
    g_log = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    method = _Params(
        PVM_DwEffBval=np.array([1000.0, 1000.0, 1000.0]),
        PVM_DwGradVec=g_log,
        PVM_DwDirectScale='No',
    )
    visu = _Params(VisuCoreDim=ndim, VisuCoreTransposition=np.array([t0]))
    final_neg_det = np.diag([-1.0, 1.0, 1.0, 1.0])
    loader = _make_bdata_loader(method, visu, _Params(), _Params(), np.eye(4), final_neg_det)

    _, bvecs = loader.get_bdata(1, reco_id=1, voxel_frame=True)
    perm = np.eye(3)
    a, b = expected_swap
    perm[[a, b]] = perm[[b, a]]
    expected = perm @ np.diag([-1.0, -1.0, 1.0]) @ g_log.T
    assert np.allclose(bvecs, expected)


def test_get_bdata_without_grad_vec_uses_bmatrix():
    # Missing PVM_DwGradVec must not crash when VisuAcqDiffusionBMatrix is present.
    v_pat = np.array([0.0, 1.0, 0.0])
    bpat = np.array([np.zeros((3, 3)), 1000.0 * np.outer(v_pat, v_pat)])
    method = _Params(PVM_DwEffBval=np.array([0.0, 1000.0]))
    visu = _Params(VisuAcqDiffusionBMatrix=bpat, VisuCoreDim=2)
    final_neg_det = np.diag([-1.0, 1.0, 1.0, 1.0])
    loader = _make_bdata_loader(method, visu, _Params(), _Params(), np.eye(4), final_neg_det)

    bvals, bvecs = loader.get_bdata(1, reco_id=1, voxel_frame=True)
    assert np.allclose(bvals, [0.0, 1000.0])
    assert np.allclose(bvecs[:, 0], [0.0, 0.0, 0.0])
    assert abs(float(np.dot(bvecs[:, 1], v_pat))) == pytest.approx(1.0)


# --------------------------------------------------------------------------- #
# Issue #18: X-nucleus SpoilingGradientMoment & disabled spoilers
# --------------------------------------------------------------------------- #

def test_spoiling_gradient_moment_uses_active_nucleus_gamma():
    # Real 19F scan: zenodo/operando_thermocell/.../Figure 2e/.../23
    method = _Params(
        PVM_Nucleus1='19F',
        PVM_GradCalConst=58422.78,
        RepetitionSpoiler=[['Yes', 4.0, 0.75, 4.56443]],
    )
    moment = _resolve('SpoilingGradientMoment', method=method)
    assert moment == pytest.approx(0.04990319, rel=1e-5)
    # Closed-loop check against declared 4.0 cycles across 2 mm slice thickness
    assert 40077.6 * moment * 0.002 == pytest.approx(4.0, rel=1e-4)

    # 13C scan: gamma = 10.7084 MHz/T (~3.98x smaller than 1H)
    method_13c = _Params(
        PVM_Nucleus1='13C',
        PVM_GradCalConst=10708.4,
        ReadSpoiler=[['Yes', 2.0, 1.0, 10.0]],
    )
    assert _resolve('SpoilingGradientMoment', method=method_13c) == pytest.approx(0.1)


def test_spoiling_skips_disabled_but_keeps_manual_nonzero():
    # Disabled spoiler (hp13c_csi_pv7/13): ampl == 0 -> omit both fields
    disabled = _Params(ReadSpoiler=[['No', 0, 1.0, 0.0]], PVM_GradCalConst=28437.5)
    assert _resolve('SpoilingGradientDuration', method=disabled) is None
    assert _resolve('SpoilingGradientMoment', method=disabled) is None

    # Manual non-zero spoiler (PV360_StdData/T1_FLASH): automatic=='No' but ampl=15% -> keep
    manual = _Params(
        ReadSpoiler=[['No', 0.6, 2.7889599, 15.0]],
        PVM_GradCalConst=28437.5,
        PVM_Nucleus1='1H',
    )
    assert _resolve('SpoilingGradientDuration', method=manual) == pytest.approx(0.0027889599)
    assert _resolve('SpoilingGradientMoment', method=manual) > 0.0


# --------------------------------------------------------------------------- #
# Issue #19: MTOffsetFrequency PVM_SatTransFL & unit_ppm conversion
# --------------------------------------------------------------------------- #

def test_mt_offset_frequency_prefers_fl_and_converts_ppm():
    # Both present with unit_ppm -> prefer PVM_SatTransFL (already Hz)
    m_both = _Params(
        PVM_SatTransOnOff='On',
        PVM_SatTransFL=1500.0,
        PVM_SatTransFreqValues=3.75,
        PVM_SatTransFreqUnit='unit_ppm',
    )
    assert _resolve('MTOffsetFrequency', method=m_both) == pytest.approx(1500.0)

    # Only PVM_SatTransFreqValues in unit_ppm -> convert via BF1 (MHz * ppm = Hz)
    m_ppm = _Params(
        PVM_SatTransOnOff='On',
        PVM_SatTransFreqValues=3.5,
        PVM_SatTransFreqUnit='unit_ppm',
    )
    assert _resolve('MTOffsetFrequency', acqp=_Params(BF1=400.0), method=m_ppm) == pytest.approx(1400.0)

    # unit_ppm without Larmor frequency -> omit rather than emitting ppm as Hz
    assert _resolve('MTOffsetFrequency', method=m_ppm) is None

    # Multi-offset CEST array -> omit
    m_cest = _Params(
        PVM_SatTransOnOff='On',
        PVM_SatTransFL=np.array([-1500.0, 0.0, 1500.0]),
        PVM_SatTransFreqValues=np.array([-3.75, 0.0, 3.75]),
        PVM_SatTransFreqUnit='unit_ppm',
    )
    assert _resolve('MTOffsetFrequency', acqp=_Params(BF1=400.0), method=m_cest) is None

    # Zero offset or PVM_MagTransOffset with separate CEST multi-offset list -> omit (PR #144)
    assert _resolve('MTOffsetFrequency', method=_Params(
        PVM_SatTransOnOff='On', PVM_SatTransFL=0.0,
    )) is None
    assert _resolve('MTOffsetFrequency', method=_Params(
        PVM_MagTransOnOff='On', PVM_MagTransOffset=1500.0,
        MT_Offsets_NoM0=np.array([-1500.0, 1500.0]),
    )) is None


# --------------------------------------------------------------------------- #
# Issue #20: Uniform-array EchoTime collapses to scalar + save_json me guard
# --------------------------------------------------------------------------- #

def test_uniform_array_echo_time_collapses_to_scalar():
    visu_uniform = _Params(VisuAcqEchoTime=np.array([4.5, 4.5, 4.5, 4.5, 4.5]))
    te = _resolve('EchoTime', visu=visu_uniform)
    assert isinstance(te, float)
    assert te == pytest.approx(0.0045)

    visu_multi = _Params(VisuAcqEchoTime=np.array([4.5, 9.0, 13.5]))
    te_multi = _resolve('EchoTime', visu=visu_multi)
    assert isinstance(te_multi, list)
    assert te_multi == pytest.approx([0.0045, 0.009, 0.0135])


def test_save_json_multi_echo_condition_handles_uniform_scalar_te(tmp_path):
    loader = object.__new__(BrukerLoader)
    loader._parse_json = lambda scan_id, reco_id, metadata=None: {'EchoTime': 0.0045}

    loader.save_json(1, 1, 'sub-01_echo-1_T2starw', dir=str(tmp_path), condition=['me', 0])
    out = json.loads((tmp_path / 'sub-01_echo-1_T2starw.json').read_text())
    assert out['EchoTime'] == pytest.approx(0.0045)


# --------------------------------------------------------------------------- #
# Issue #21: DwellTime precedence (PVM_SpecSWH / active ACQ_jobs > PVM_EffSWh)
# --------------------------------------------------------------------------- #

def test_dwell_time_prefers_spec_swh_and_skips_inactive_acq_jobs():
    # Spectroscopy scan with leftover imaging PVM_EffSWh=50000 and real PVM_SpecSWH
    method = _Params(PVM_EffSWh=50000.0, PVM_SpecSWH=4385.964912280701)
    acqp = _Params(SW_h=0)
    assert _resolve('DwellTime', acqp=acqp, method=method) == pytest.approx(1.0 / 4385.964912280701)

    # Inactive ACQ_jobs[0] (scanSize == 0, dummy swh == 100) must be skipped
    acqp_inactive = _Params(
        SW_h=65789.4736842105,
        ACQ_jobs=[[0, 1, 0, 1, 64, 100.0, 0, 0]],
    )
    assert _resolve('DwellTime', acqp=acqp_inactive) == pytest.approx(1.0 / 65789.4736842105)

    # Active second job selected when job 0 is inactive
    acqp_job1 = _Params(
        SW_h=0,
        ACQ_jobs=[
            [0, 1, 0, 1, 64, 100.0, 0, 0],
            [4096, 1, 0, 1, 101, 5000.0, 1, 1, 'job1'],
        ],
    )
    assert _resolve('DwellTime', acqp=acqp_job1) == pytest.approx(1.0 / 5000.0)


# --------------------------------------------------------------------------- #
# Issue #22: SliceTiming 2D reverse slice order & PVM_ObjOrderList
# --------------------------------------------------------------------------- #

def test_slicetiming_uses_pvm_obj_order_list_when_ni_gt_nslices():
    acqp = _Params(NSLICES=5, ACQ_obj_order=np.arange(55))   # multi-echo: NI=55 != 5
    method = _Params(PVM_ObjOrderList=np.array([0, 2, 4, 1, 3]))
    visu = _Params(VisuAcqRepetitionTime=1000.0, VisuCoreDim=2)
    st = _resolve('SliceTiming', acqp=acqp, method=method, visu=visu)
    assert st == pytest.approx([0.0, 0.6, 0.2, 0.8, 0.4])


def test_slicetiming_reverses_for_2d_disk_reverse_slice_order():
    acqp = _Params(NSLICES=4, ACQ_obj_order=np.array([0, 2, 1, 3]))
    visu_rev = _Params(
        VisuAcqRepetitionTime=1000.0,
        VisuCoreDim=2,
        VisuCoreDiskSliceOrder='disk_reverse_slice_order',
    )
    st_rev = _resolve('SliceTiming', acqp=acqp, visu=visu_rev)
    # Unreversed is [0.0, 0.5, 0.25, 0.75]; reversed slice axis puts slice 3 at k=0.
    assert st_rev == pytest.approx([0.75, 0.25, 0.5, 0.0])


def test_slicetiming_omitted_for_sequential_slice_methods():
    # FISP (Zenodo 4048253 expno 13): NS=6, TR=5 ms, TE=2.5 ms -> TR/NS=0.83 ms <= TE
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=6, NI=12, NA=1, NR=1, ACQ_obj_order=np.arange(12)),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 4, 1, 3, 5]),
            PVM_EncMatrix=np.array([256, 255]),
            PVM_NAverages=4,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=5.0,
            VisuAcqEchoTime=2.5,
            VisuAcqScanTime=64533.25,
            VisuCoreDim=2,
        ),
    ) is None

    # FISP (Zenodo 4522220 expno 18): NS=2, TR=5 ms, TE=2.5 ms -> TR/NS == TE (2.5 ms)
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=2, NI=2, NA=1, NR=5, ACQ_obj_order=np.array([0, 1])),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 1]),
            PVM_EncMatrix=np.array([128, 128]),
            PVM_RareFactor=32,
            PVM_NAverages=1,
            PVM_NRepetitions=5,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=5.0,
            VisuAcqEchoTime=2.5,
            VisuAcqScanTime=8233.8,
            VisuCoreDim=2,
        ),
    ) is None

    # B1Map (Zenodo 4522220 expno 6): NS=5, TR=11.83 ms, TE=[4.0, 7.21] ms -> TR/NS=2.37 <= 7.21
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=5, NI=10, NA=4, NR=1, ACQ_obj_order=np.arange(10)),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 4, 1, 3]),
            PVM_EncMatrix=np.array([128, 128]),
            PVM_RareFactor=16,
            PVM_NAverages=4,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=11.8294,
            VisuAcqEchoTime=np.array([4.0, 7.2124]),
            VisuAcqScanTime=32000.0,
            VisuCoreDim=2,
        ),
    ) is None

    # Sequential FLASH (AngioMode=Yes, Zenodo 4048253 expno 4): TR/NS=33.3 ms > TE=4 ms,
    # but ScanTime = NS * TR * lines * NA = 307200 ms (extra factor of NS=3).
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=3, NI=3, NA=4, NR=1, ACQ_obj_order=np.array([0, 1, 2])),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 1, 2]),
            PVM_EncMatrix=np.array([256, 256]),
            PVM_NAverages=4,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=100.0,
            VisuAcqEchoTime=4.0,
            VisuAcqScanTime=307200.0,
            VisuCoreDim=2,
        ),
    ) is None

    # Sequential UTE (pv5 0.2H2 expno 21): TR/NS=7.5 ms > TE=0.32 ms,
    # but ScanTime = NS * TR * NPro * NA = 192960 ms (extra factor of NS=4).
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=4, NI=4, NA=4, NR=1, ACQ_obj_order=np.array([0, 2, 1, 3])),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 1, 3]),
            NPro=402,
            PVM_NAverages=4,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=30.0,
            VisuAcqEchoTime=0.32,
            VisuAcqScanTime=192960.0,
            VisuCoreDim=2,
        ),
    ) is None

    # Sequential Look-Locker T1_EPI (Zenodo 4522220 expno 39): TR/NS=500 ms > TE=19.2 ms,
    # but ScanTime = NS * TR = 18000 ms (extra factor of NS=6).
    assert _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=6, NI=48, NA=1, NR=1, ACQ_obj_order=np.arange(48)),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 4, 1, 3, 5]),
            PVM_EpiEchoSpacing=0.48,
            NSegments=1,
            PVM_NAverages=1,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=3000.0,
            VisuAcqEchoTime=19.168,
            VisuAcqScanTime=18000.0,
            VisuCoreDim=2,
        ),
    ) is None

    # Positive controls: genuine interleaved multi-echo MSME and DtiStandard still emit.
    msme = _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=5, NI=55, NA=1, NR=1, ACQ_obj_order=np.arange(55)),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 4, 1, 3]),
            PVM_EncMatrix=np.array([256, 192]),
            PVM_NAverages=1,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=2200.0,
            VisuAcqEchoTime=np.linspace(8.0, 88.0, 11),
            VisuAcqScanTime=422400.0,
            VisuCoreDim=2,
        ),
    )
    assert msme == pytest.approx([0.0, 1.32, 0.44, 1.76, 0.88])

    dti = _resolve(
        'SliceTiming',
        acqp=_Params(NSLICES=6, NI=114, NA=1, NR=1, ACQ_obj_order=np.arange(114)),
        method=_Params(
            PVM_ObjOrderList=np.array([0, 2, 4, 1, 3, 5]),
            PVM_EncMatrix=np.array([200, 75]),
            PVM_DwNDiffExp=19,
            PVM_NAverages=1,
            PVM_NRepetitions=1,
        ),
        visu=_Params(
            VisuAcqRepetitionTime=2500.0,
            VisuAcqEchoTime=21.55,
            VisuAcqScanTime=3562500.0,
            VisuCoreDim=2,
        ),
    )
    assert len(dti) == 6
    assert dti[0] == pytest.approx(0.0)


# --------------------------------------------------------------------------- #
# Issue #23: BrukerLoader.get_scan_time without root subject file
# --------------------------------------------------------------------------- #

def test_get_scan_time_falls_back_to_visu_dates_without_subject():
    loader = object.__new__(BrukerLoader)
    loader._study = SimpleNamespace(subject=None, avail=[1], avail_reco_id={1: [1]})
    vp = _Params(
        VisuStudyDate='2024-07-25T09:02:12,259+0200',
        VisuAcqDate='2024-07-25T09:15:09,381+0200',
        VisuCreationDate='2024-07-25T09:18:04,238+0200',
    )
    loader._get_visu_pars = lambda sid, rid: vp

    # With visu_pars passed
    res = loader.get_scan_time(vp)
    assert res['date'] == dt.date(2024, 7, 25)
    assert res['start_time'] == dt.time(9, 2, 12)
    assert res['scan_time'] == dt.time(9, 18, 4)

    # Without visu_pars passed -> probes first available scan
    res_no_vp = loader.get_scan_time()
    assert res_no_vp['date'] == dt.date(2024, 7, 25)
    assert res_no_vp['start_time'] == dt.time(9, 2, 12)


# --------------------------------------------------------------------------- #
# Issue #24: _load_pdata_params / get_mrs_nifti without 2dseq
# --------------------------------------------------------------------------- #

def test_load_pdata_params_reads_visu_and_reco_without_2dseq(tmp_path):
    scan_dir = tmp_path / '7'
    pdata1 = scan_dir / 'pdata' / '1'
    pdata1.mkdir(parents=True)
    (pdata1 / 'visu_pars').write_text(
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        '##$VisuCoilReceiveName=( 65 )\n'
        '<RF ARR 400 1H>\n'
        '##$VisuMrsChemicalShiftReference=4.65\n'
        '##END=\n',
    )
    (pdata1 / 'reco').write_text(
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        '##$RECO_transposition=( 1 )\n'
        '1\n'
        '##END=\n',
    )

    loader = object.__new__(BrukerLoader)
    scan = SimpleNamespace(pvobj=SimpleNamespace(path=scan_dir))
    loader._study = SimpleNamespace(avail=[7], avail_reco_id={}, get_scan=lambda sid: scan)

    vp, rc = loader._load_pdata_params(7, reco_id=1)
    assert vp is not None
    assert rc is not None
    assert vp['VisuCoilReceiveName'].value == 'RF ARR 400 1H'
    assert float(vp['VisuMrsChemicalShiftReference'].value) == pytest.approx(4.65)
    assert int(np.atleast_1d(rc['RECO_transposition'].value)[0]) == 1

    # Explicit non-existent reco_id must return (None, None), not pdata/1
    vp_missing, rc_missing = loader._load_pdata_params(7, reco_id=99)
    assert vp_missing is None
    assert rc_missing is None

    # Even when avail_reco_id contains reco 1, an explicit missing reco_id returns (None, None)
    loader_with_avail = object.__new__(BrukerLoader)
    loader_with_avail._study = SimpleNamespace(
        avail=[7], avail_reco_id={7: [1]}, get_scan=lambda sid: scan,
    )
    assert loader_with_avail._load_pdata_params(7, reco_id=99) == (None, None)

    # reco_id=None still discovers pdata/1
    vp_auto, rc_auto = loader._load_pdata_params(7, reco_id=None)
    assert vp_auto is not None
    assert rc_auto is not None


def test_load_pdata_params_works_on_zipfile_path_archive(tmp_path):
    # .zip / .PvDatasets archives expose scanobj.pvobj.path as a zipfile.Path,
    # which raises TypeError if wrapped in pathlib.Path(...).
    archive = tmp_path / 'study.PvDatasets'
    with zipfile.ZipFile(archive, 'w') as zf:
        zf.writestr(
            'study/7/pdata/1/visu_pars',
            '##TITLE=Parameter List\n'
            '##JCAMPDX=4.24\n'
            '##DATATYPE=Parameter Values\n'
            '##$VisuCoilReceiveName=( 65 )\n'
            '<RF CP ARCHIVE>\n'
            '##$VisuMrsChemicalShiftReference=4.7\n'
            '##END=\n',
        )
        zf.writestr(
            'study/7/pdata/1/reco',
            '##TITLE=Parameter List\n'
            '##JCAMPDX=4.24\n'
            '##DATATYPE=Parameter Values\n'
            '##$RECO_transposition=( 1 )\n'
            '2\n'
            '##END=\n',
        )

    with zipfile.ZipFile(archive, 'r') as zf:
        scan_zpath = zipfile.Path(zf, at='study/7/')
        loader = object.__new__(BrukerLoader)
        scan = SimpleNamespace(pvobj=SimpleNamespace(path=scan_zpath))
        loader._study = SimpleNamespace(avail=[7], avail_reco_id={}, get_scan=lambda sid: scan)

        vp, rc = loader._load_pdata_params(7, reco_id=1)
        assert vp is not None
        assert rc is not None
        assert vp['VisuCoilReceiveName'].value == 'RF CP ARCHIVE'
        assert float(vp['VisuMrsChemicalShiftReference'].value) == pytest.approx(4.7)
        assert int(np.atleast_1d(rc['RECO_transposition'].value)[0]) == 2


# --------------------------------------------------------------------------- #
# Issue #25: BrukerLoader.is_multi_echo recognizes FieldMap / B0Map*
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(('method_name', 'protocol', 'expected'), [
    ('Bruker:FieldMap', 'B0Map-ADJ_B0MAP', False),
    ('Bruker:FieldMap', 'ssFIDEPI', False),
    ('Bruker:MGE', 'MGE_B0map', 6),          # free-text protocol must not mask real ME MGE
    ('Bruker:FLASH', 'B0Map', 6),            # method present and non-FieldMap -> keep ME
    ('', 'B0Map', False),                    # fallback to protocol only when method absent
    ('', 'FieldMap', False),
    ('Bruker:MGE', 'T2star_map_MGE', 6),
])
def test_is_multi_echo_excludes_fieldmap_and_b0map_variants(method_name, protocol, expected):
    loader = object.__new__(BrukerLoader)
    loader._get_visu_pars = lambda sid, rid: _Params(VisuAcquisitionProtocol=protocol)
    loader.get_acqp = lambda sid: _Params(ACQ_protocol_name=protocol, ACQ_method=method_name)
    loader.get_method = lambda sid: _Params(Method=method_name)
    loader.get_frame_groups = lambda sid, rid: [('echo', 6)]
    assert loader.is_multi_echo(1, 1) == expected


# --------------------------------------------------------------------------- #
# Issue #26: Equipment/PPI/sex fallbacks & segmented-EPI PVM_DummyScans
# --------------------------------------------------------------------------- #

def test_equipment_and_ppi_fallbacks():
    acqp = _Params(ACQ_station='BioSpec 70/16', ACQ_system_order_number='10068072')
    assert _resolve('StationName', acqp=acqp) == 'BioSpec 70/16'
    assert _resolve('ManufacturersModelName', acqp=acqp) == 'BioSpec 70/16'
    assert _resolve('DeviceSerialNumber', acqp=acqp) == '10068072'

    # PV5.1 PVM_EncPpiAccel1 fallback for ParallelAcquisitionTechnique
    assert _resolve('ParallelAcquisitionTechnique', method=_Params(PVM_EncPpiAccel1=2)) == 'GRAPPA'
    assert _resolve('ParallelAcquisitionTechnique', method=_Params(PVM_EncPpiAccel1=1)) is None


def test_subj_sex_reads_animal_and_human_keys():
    loader_animal = object.__new__(BrukerLoader)
    loader_animal._study = SimpleNamespace(subject=_Params(SUBJECT_sex_animal='FEMALE'))
    assert loader_animal.subj_sex == 'FEMALE'

    loader_human = object.__new__(BrukerLoader)
    loader_human._study = SimpleNamespace(subject=_Params(SUBJECT_sex_human='Male'))
    assert loader_human.subj_sex == 'Male'


def test_dummy_scans_accounts_for_segmented_epi_nsegments():
    # Single-shot, 1 average: unchanged
    assert _resolve('NumberOfVolumesDiscardedByScanner', method=_Params(PVM_DummyScans=4),
                    table=FMRI_META_REF) == 4
    # 4-shot EPI with 8 dummy TRs -> exactly 2 discarded volumes
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    method=_Params(PVM_DummyScans=8, NSegments=4),
                    table=FMRI_META_REF) == 2
    # 4-shot EPI with 10 dummy TRs (2.5 volumes, non-integral) -> omitted
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    method=_Params(PVM_DummyScans=10, NSegments=4),
                    table=FMRI_META_REF) is None
    # Single-shot EPI with 2 averages and 10 dummy TRs (Zenodo 13688071 FC0002 expno 20) -> 5
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    method=_Params(PVM_DummyScans=10, NSegments=1, PVM_NAverages=2),
                    table=FMRI_META_REF) == 5
    # 2-shot EPI with 4 averages and 16 dummy TRs -> 2 volumes
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    method=_Params(PVM_DummyScans=16, NSegments=2, PVM_NAverages=4),
                    table=FMRI_META_REF) == 2
    # 2-shot EPI with 8 averages and 8 dummy TRs (0.5 volumes, non-integral) -> omitted
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    method=_Params(PVM_DummyScans=8, NSegments=2, PVM_NAverages=8),
                    table=FMRI_META_REF) is None
    # PV5.1 fallback: NDummyScans + acqp NA
    assert _resolve('NumberOfVolumesDiscardedByScanner',
                    acqp=_Params(NA=3),
                    method=_Params(NDummyScans=6),
                    table=FMRI_META_REF) == 2
