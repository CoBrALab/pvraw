"""Regression tests for BIDS 1.11.2, brukerapi 0.5.0, geometry, and metadata fixes."""

import json
import zipfile
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

from pvraw.api.analyzer.affine import AffineAnalyzer, _safe_float_array
from pvraw.api.data.study import _archive_root
from pvraw.api.helper.base import normalized_axes
from pvraw.app.tonifti.header import Header
from pvraw.lib import asl, bids, derived, reference, tabular
from pvraw.lib.loader import BrukerLoader
from pvraw.lib.utils import _excel_col, get_bids_ref_obj, meta_get_value
from pvraw.scripts.pvraw import writeFieldmapLinks


class _Params(dict):
    def get_parameter(self, key):
        val = self[key]
        return type('_Val', (), {'value': val, 'val_str': str(val), 'nested': val})()


# --------------------------------------------------------------------------- #
# Biped LPS -> RAS orientation fix
# --------------------------------------------------------------------------- #

def test_biped_affine_converts_dicom_lps_to_nifti_ras():
    """Biped (primate/human) affines must convert DICOM LPS -> NIfTI RAS."""
    aff_lps = np.array([
        [1.0, 0.0, 0.0, 10.0],
        [0.0, 1.0, 0.0, 20.0],
        [0.0, 0.0, 1.0, 30.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    ras = AffineAnalyzer._correct_orientation(aff_lps, 'Head_Prone', 'Biped')
    expected = np.diag([-1.0, -1.0, 1.0, 1.0]) @ aff_lps
    assert np.allclose(ras, expected, atol=1e-6)


# --------------------------------------------------------------------------- #
# BIDS 1.11.2 metadata, X-nuclei B0, MT pulses, DwellTime, SliceTiming, tabular
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(('nuc', 'freq_mhz', 'expected_t'), [
    ('1H', 400.322, 400.322 / 42.5774785),
    ('2H', 99.76086, 99.76086 / 6.5359013),
    ('13C', 75.5036, 75.5036 / 10.7084),
    ('31P', 161.97, 161.97 / 17.25144),
    ('19F', 376.5, 376.5 / 40.07757),
])
def test_magnetic_field_strength_x_nuclei(nuc, freq_mhz, expected_t):
    val = meta_get_value(
        reference.COMMON_META_REF['MagneticFieldStrength'],
        _Params({'VisuAcqImagedNucleus': nuc, 'VisuAcqImagingFrequency': freq_mhz}),
        _Params({}), _Params({}),
    )
    assert val == pytest.approx(expected_t, rel=1e-4)


def test_magnetic_field_strength_prefers_pv360_direct_field():
    val = meta_get_value(
        reference.COMMON_META_REF['MagneticFieldStrength'],
        _Params({'VisuMagneticFieldStrength': 9.4, 'VisuAcqImagingFrequency': 100.0}),
        _Params({}), _Params({}),
    )
    assert val == pytest.approx(9.4)


def test_table_position_unmapped_and_big_small_delta():
    assert 'TablePosition' not in reference.COMMON_META_REF
    assert 'TablePosition' in reference.NO_BRUKER_SOURCE

    big_d = meta_get_value(
        reference.COMMON_META_REF['BigDelta'], _Params({}),
        _Params({'PVM_DwGradSep': 12.5}), _Params({}),
    )
    small_d = meta_get_value(
        reference.COMMON_META_REF['SmallDelta'], _Params({}),
        _Params({'PVM_DwGradDur': 4.0}), _Params({}),
    )
    assert big_d == pytest.approx(0.0125)
    assert small_d == pytest.approx(0.004)


def test_dwell_time_guards_zero_sw_h_and_uses_acq_jobs():
    # PV360 sets SW_h = 0 and stores bandwidth in ACQ_jobs[0][5]
    dt = meta_get_value(
        reference.COMMON_META_REF['DwellTime'], _Params({}),
        _Params({}), _Params({'SW_h': 0, 'ACQ_jobs': [[128, 1, 0, 1, 10, 50000.0, 1, 1]]}),
    )
    assert dt == pytest.approx(1.0 / 50000.0)


def test_uniform_array_tr_and_ti_collapse_to_scalar():
    tr = meta_get_value(
        reference.COMMON_META_REF['RepetitionTime'],
        _Params({'VisuAcqRepetitionTime': np.array([2500.0, 2500.0])}),
        _Params({}), _Params({}),
    )
    assert tr == pytest.approx(2.5)
    tr_var = meta_get_value(
        reference.COMMON_META_REF['RepetitionTime'],
        _Params({'VisuAcqRepetitionTime': np.array([500.0, 2500.0])}),
        _Params({}), _Params({}),
    )
    assert tr_var is None

    ti = meta_get_value(
        reference.COMMON_META_REF['InversionTime'],
        _Params({'VisuAcqInversionTime': np.array([800.0, 800.0])}),
        _Params({}), _Params({}),
    )
    assert ti == pytest.approx(0.8)


def test_slicetiming_omitted_for_multiband_and_pack_delay():
    base_v = _Params({'VisuAcqRepetitionTime': 1000.0})
    base_a = _Params({'NSLICES': 4, 'ACQ_obj_order': np.array([0, 2, 1, 3])})
    st_ok = meta_get_value(
        reference.COMMON_META_REF['SliceTiming'], base_v,
        _Params({'PVM_MbEncAccelFactor': 1, 'PackDel': 0.001}), base_a,
    )
    assert st_ok is not None and len(st_ok) == 4

    st_mb = meta_get_value(
        reference.COMMON_META_REF['SliceTiming'], base_v,
        _Params({'PVM_MbEncAccelFactor': 2}), base_a,
    )
    assert st_mb is None

    st_del = meta_get_value(
        reference.COMMON_META_REF['SliceTiming'], base_v,
        _Params({'PackDel': 50.0}), base_a,
    )
    assert st_del is None


def test_mt_pulse_fields_gated_on_mt_state():
    off_m = _Params({
        'PVM_MagTransOnOff': 'Off',
        'PVM_MagTransOffset': 1500.0,
        'PVM_MagTransPulsNumb': 10,
    })
    on_m = _Params({
        'PVM_MagTransOnOff': 'On',
        'PVM_MagTransOffset': 1500.0,
        'PVM_MagTransPulsNumb': 10,
        'PVM_MagTransPulse1': [[5.0, 540.0, 360.0]],
        'PVM_MagTransPulse1Enum': 'gauss',
    })
    assert meta_get_value(reference.COMMON_META_REF['MTOffsetFrequency'], _Params({}), off_m, _Params({})) is None
    assert meta_get_value(reference.COMMON_META_REF['MTOffsetFrequency'], _Params({}), on_m, _Params({})) == 1500.0
    assert meta_get_value(reference.COMMON_META_REF['MTNumberOfPulses'], _Params({}), on_m, _Params({})) == 10
    assert meta_get_value(reference.COMMON_META_REF['MTPulseDuration'], _Params({}), on_m, _Params({})) == pytest.approx(0.005)
    assert meta_get_value(reference.COMMON_META_REF['MTPulseBandwidth'], _Params({}), on_m, _Params({})) == pytest.approx(540.0)
    assert meta_get_value(reference.COMMON_META_REF['MTPulseShape'], _Params({}), on_m, _Params({})) == 'GAUSSIAN'

    # CEST methods: omit scalar MTOffsetFrequency when 0 Hz or when a multi-value
    # offset list is present (even if PVM_MagTransOffset carries a non-zero default).
    cest_zero = _Params({'PVM_MagTransOnOff': 'On', 'PVM_MagTransOffset': 0.0})
    assert meta_get_value(reference.COMMON_META_REF['MTOffsetFrequency'], _Params({}), cest_zero, _Params({})) is None
    cest_ute = _Params({
        'PVM_MagTransOnOff': 'On',
        'PVM_MagTransOffset': 1500.0,
        'Cest_Offsets': np.linspace(-3000.0, 3000.0, 62),
    })
    assert meta_get_value(reference.COMMON_META_REF['MTOffsetFrequency'], _Params({}), cest_ute, _Params({})) is None
    cest_rare = _Params({
        'PVM_MagTransOnOff': 'On',
        'PVM_MagTransOffset': 1500.0,
        'MT_Offsets_NoM0': np.linspace(-5000.0, 5000.0, 101),
        'PVM_ppgFreqList1': np.linspace(-5000.0, 5000.0, 101),
    })
    assert meta_get_value(reference.COMMON_META_REF['MTOffsetFrequency'], _Params({}), cest_rare, _Params({})) is None


def test_age_units_singular_year_and_legacy_acq_time():
    assert tabular.PARTICIPANT_DESCRIPTIONS['age']['Units'] == 'year'
    assert tabular.acq_time(None, acqp=_Params({'ACQ_time': '14:15:17 16 Jun 2020'})) == '2020-06-16T14:15:17'
    assert tabular.acq_time(None, acqp=_Params({'ACQ_abs_time': 1592309717})) == '2020-06-16T12:15:17Z'


def test_excel_col_handles_beyond_z():
    assert _excel_col(0) == 'A'
    assert _excel_col(25) == 'Z'
    assert _excel_col(26) == 'AA'
    assert _excel_col(27) == 'AB'


def test_get_bids_ref_obj_without_json_template_merges_modality_tables():
    row_bold = type('_Row', (), {'modality': 'bold'})()
    ref_bold = get_bids_ref_obj(None, row_bold)
    assert 'SliceTiming' in ref_bold
    assert 'AcquisitionDuration' not in ref_bold

    row_fm = type('_Row', (), {'modality': 'fieldmap'})()
    ref_fm = get_bids_ref_obj(None, row_fm)
    assert 'EchoTime1' in ref_fm and 'EchoTime2' in ref_fm


# --------------------------------------------------------------------------- #
# FieldMap, DTI maps, MGE T2starmap, complex parts, PET/CT guard, IntendedFor
# --------------------------------------------------------------------------- #

def test_fieldmap_plan_all_three_layouts():
    # 1. PV5.1 dual-frame ['Hz', 'a.u.']
    assert bids.fieldmap_plan(_Params({'VisuCoreDataUnits': ['Hz', 'a.u.']}), [('echo', 2)]) == [
        ('fieldmap', None, None), ('magnitude', None, None),
    ]
    # 2. PV6+ standalone 3D Hz map
    assert bids.fieldmap_plan(_Params({'VisuCoreDataUnits': 'Hz'}), []) == [('fieldmap', None, None)]
    # 3. Companion 2-echo magnitude with Hz sibling -> singular 'magnitude' (BIDS Case 3)
    assert bids.fieldmap_plan(_Params({}), [('echo', 2)], has_hz_sibling=True) == [('magnitude', None, None)]
    # 4. Dual-echo magnitude without Hz sibling -> magnitude1 + magnitude2
    assert bids.fieldmap_plan(_Params({}), [('echo', 2)], has_hz_sibling=False) == [
        ('magnitude1', None, None), ('magnitude2', None, None),
    ]


def test_dti_maps_mge_t2starmap_and_derived_registered():
    vp_dti = _Params({
        'VisuFGElemId': ['DTI_A0', 'DTI_TRACE', 'DTI_FA', 'DTI_TWI', 'DTI_L1'],
    })
    assert derived.dti_maps(vp_dti) == [(0, 'S0map'), (1, 'ADC'), (2, 'FA'), (3, 'trace')]

    vp_isa = _Params({'VisuFGElemComment': ['fitted', 'T2 relaxation time', 'sd']})
    assert derived.isa_map(vp_isa, method=_Params({'Method': 'Bruker:MGE'})) == (1, 'T2starmap', 1e-3)
    assert derived.isa_map(vp_isa, method=_Params({'Method': 'Bruker:MSME'})) == (1, 'T2map', 1e-3)

    assert derived.is_derived_registered(_Params({'VisuSeriesTypeId': 'DERIVED_REGISTERED'})) is True
    assert derived.is_derived_registered(_Params({'VisuSeriesTypeId': 'DERIVED_PRIMARY'})) is False


def test_complex_parts_and_non_mri_modality_guard():
    assert bids.complex_parts(_Params({'VisuCoreFrameType': ['REAL_IMAGE', 'IMAGINARY_IMAGE']}),
                              [('complex', 2)]) == ['real', 'imag']
    assert bids.complex_parts(_Params({'VisuCoreFrameType': 'PHASE_IMAGE'}), []) == ['phase']
    assert bids.complex_parts(_Params({'VisuCoreFrameType': 'MAGNITUDE_IMAGE'}), []) == []

    assert bids.is_non_mri_modality(_Params({'VisuInstanceModality': 'PT'})) is True
    assert bids.is_non_mri_modality(_Params({'VisuInstanceModality': 'CT'})) is True
    assert bids.is_non_mri_modality(_Params({'VisuInstanceModality': 'MR'})) is False
    assert bids.is_non_mri_modality(_Params({})) is False


def test_intended_for_uses_bids_uris_and_patches_magnitude_sibling(tmp_path):
    fmap_dir = tmp_path / 'sub-01' / 'ses-1' / 'fmap'
    dwi_dir = tmp_path / 'sub-01' / 'ses-1' / 'dwi'
    fmap_dir.mkdir(parents=True)
    dwi_dir.mkdir(parents=True)
    (fmap_dir / 'sub-01_ses-1_fieldmap.json').write_text(json.dumps({'Units': 'Hz'}))
    (fmap_dir / 'sub-01_ses-1_magnitude.json').write_text(json.dumps({'EchoTime': 0.002}))
    (dwi_dir / 'sub-01_ses-1_dwi.json').write_text(json.dumps({'EchoTime': 0.03}))

    scan_rows = {
        ('sub-01', 'ses-1'): [
            {'filename': 'fmap/sub-01_ses-1_fieldmap.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_ses-1_magnitude.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'dwi/sub-01_ses-1_dwi.nii.gz', 'acq_time': '2024-01-01T10:05:00', 'b0group': None},
        ]
    }
    writeFieldmapLinks(str(tmp_path), scan_rows)

    fm_js = json.loads((fmap_dir / 'sub-01_ses-1_fieldmap.json').read_text())
    mag_js = json.loads((fmap_dir / 'sub-01_ses-1_magnitude.json').read_text())
    dwi_js = json.loads((dwi_dir / 'sub-01_ses-1_dwi.json').read_text())
    expected_uri = ['bids::sub-01/ses-1/dwi/sub-01_ses-1_dwi.nii.gz']
    assert fm_js['IntendedFor'] == expected_uri
    assert mag_js['IntendedFor'] == expected_uri
    assert fm_js['B0FieldIdentifier'] == mag_js['B0FieldIdentifier'] == dwi_js['B0FieldSource'] == 'b0map1'


# --------------------------------------------------------------------------- #
# ASL, DWI bvec, 3D header/axes, legacy offsets, archive root
# --------------------------------------------------------------------------- #

def test_asl_interleaved2_pld_and_single_mode_rejection():
    # INTERLEAVED2: inversion axis (2) varies faster than TI axis (3) -> [0.03, 0.03, 0.1, 0.1, 0.2, 0.2]
    vp = _Params({
        'VisuAcqInversionTime': np.array([30.0, 100.0, 200.0]),
        'VisuFGOrderDesc': [[2, 'FG_IRMODE', '', 0, 1], [3, 'FG_MOVIE', '', 1, 1]],
        'VisuFGElemComment': ['Selective Inversion', 'Non-selective Inversion'],
        'VisuGroupDepVals': [['VisuFGElemComment', 0], ['VisuAcqInversionTime', 0]],
    })
    types = ['control', 'label'] * 3
    assert asl.post_labeling_delay(
        'PASL', _Params({'Method': 'Bruker:FAIR_EPI'}), vp, types
    ) == pytest.approx([0.03, 0.03, 0.1, 0.1, 0.2, 0.2])

    # PV7/360 PVM_Casl* parameters
    casl_sc = asl.sidecar_fields(
        'Bruker:CASL_EPI',
        _Params({'PVM_CaslLabelTime': 2500.0, 'PVM_CaslPostLabelTime': 300.0}),
        _Params({}), ['control', 'label', 'control', 'label'],
    )
    assert casl_sc['LabelingDuration'] == pytest.approx(2.5)
    assert casl_sc['PostLabelingDelay'] == pytest.approx(0.3)

    # Single-mode FAIR rejected
    assert asl.is_paired_asl('Bruker:FAIR_RARE', _Params({'FairMode': 'SELECTIVE'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:FAIR_RARE', _Params({'FairMode': 'NONSELECTIVE'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:FAIR_RARE', _Params({'FairMode': 'INTERLEAVED'}), _Params({})) is True


def test_dwi_bmatrix_projection_and_fsl_handedness(tmp_path):
    """Exercise BrukerLoader.get_bdata(..., voxel_frame=True) on oblique and
    multi-package stub scans, plus PV5.1 fallback and save_bdata crop-after-tile."""
    theta = np.deg2rad(35.0)
    # Asymmetric oblique rotation so R.T @ B @ R != R @ B @ R.T.
    r_pack0 = np.array([
        [np.cos(theta), -np.sin(theta), 0.0],
        [np.sin(theta),  np.cos(theta), 0.0],
        [0.0,            0.0,           1.0],
    ])
    # Second package with a different (coronal) orientation.
    r_pack1 = np.array([
        [1.0,  0.0, 0.0],
        [0.0,  0.0, 1.0],
        [0.0, -1.0, 0.0],
    ])
    aff_pack0 = np.eye(4)
    aff_pack0[:3, :3] = r_pack0 @ np.diag([0.5, 0.5, 1.0])
    aff_pack1 = np.eye(4)
    aff_pack1[:3, :3] = r_pack1 @ np.diag([0.5, 0.5, 1.0])

    # Known patient-frame diffusion gradient along [0, 1, 0] in DICOM LPS.
    v_pat = np.array([0.0, 1.0, 0.0])
    b_val = 1000.0
    b_pat = np.array([np.zeros((3, 3)), b_val * np.outer(v_pat, v_pat)])
    # Expected voxel-frame direction is R.T @ v_pat (before FSL x-flip).
    expected_vox0 = r_pack0.T @ v_pat  # [sin(35), cos(35), 0]
    expected_vox1 = r_pack1.T @ v_pat  # [0, 0, 1]

    method = _Params({
        'PVM_DwEffBval': np.array([0.0, b_val]),
        'PVM_DwGradVec': np.array([[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
    })
    visu_pars = _Params({
        'VisuAcqDiffusionBMatrix': b_pat,
        'VisuCoreTransposition': np.array([0, 0]),
    })

    class _DsStub:
        def affine_of_package(self, idx):
            return [aff_pack0, aff_pack1][idx]

    class _ScanStub:
        def get_dataset(self, rid):
            return _DsStub()

    class _StudyStub:
        def get_scan(self, sid):
            return _ScanStub()

    ldr = BrukerLoader.__new__(BrukerLoader)
    ldr._study = _StudyStub()
    ldr.get_method = lambda sid: method
    ldr._parameters = lambda sid, rid=None: {'visu_pars': visu_pars, 'reco': _Params({})}
    # det(aff_pack0[:3, :3]) > 0 -> FSL negates x; det(aff_pack1_neg) < 0 -> no flip.
    aff_pack1_neg = aff_pack1.copy()
    aff_pack1_neg[:3, 0] *= -1.0
    ldr.get_affine = lambda sid, rid=None: [aff_pack0, aff_pack1_neg]

    bvals0, bvecs0 = ldr.get_bdata(1, 1, voxel_frame=True, pack_idx=0)
    bvals1, bvecs1 = ldr.get_bdata(1, 1, voxel_frame=True, pack_idx=1)

    assert np.allclose(bvals0, [0.0, b_val])
    assert np.allclose(bvals1, [0.0, b_val])
    assert np.allclose(bvecs0[:, 0], [0.0, 0.0, 0.0])
    # Pack 0 has positive det -> x component negated relative to R_pack0.T @ v_pat.
    expected_fsl0 = expected_vox0.copy()
    expected_fsl0[0] *= -1.0
    # Verify exact axis alignment (R @ B @ R.T would put +sin(35) instead of -sin(35) before flip).
    assert abs(float(np.dot(bvecs0[:, 1], expected_fsl0))) == pytest.approx(1.0, abs=1e-6)
    # Pack 1 uses coronal geometry and must differ from pack 0.
    assert abs(float(np.dot(bvecs1[:, 1], expected_vox1))) == pytest.approx(1.0, abs=1e-6)
    assert abs(float(np.dot(bvecs0[:, 1], bvecs1[:, 1]))) < 0.5

    # Exercise PV5.1 PVM_DwBMat fallback with transposition and reverse slice order.
    bmat_logical = np.array([
        np.zeros((3, 3)),
        b_val * np.outer([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    ])
    method_pv5 = _Params({
        'PVM_DwEffBval': np.array([0.0, b_val]),
        'PVM_DwGradVec': np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        'PVM_DwBMat': bmat_logical,
    })
    visu_pv5 = _Params({
        'VisuCoreTransposition': np.array([1]),
        'VisuCoreDiskSliceOrder': 'disk_reverse_slice_order',
    })
    ldr.get_method = lambda sid: method_pv5
    ldr._parameters = lambda sid, rid=None: {'visu_pars': visu_pv5, 'reco': _Params({})}
    ldr.get_affine = lambda sid, rid=None: np.diag([-1.0, 1.0, 1.0, 1.0])
    _, bvecs_pv5 = ldr.get_bdata(1, 1, voxel_frame=True)
    # Transposition swaps logical read (0) onto voxel axis 1; negative det -> no x-flip.
    assert np.allclose(np.abs(bvecs_pv5[:, 1]), [0.0, 1.0, 0.0], atol=1e-6)

    # Exercise save_bdata crop-after-tile: 9 directions x 3 cycles = 27 volumes.
    n_dir = 9
    method_mc = _Params({
        'PVM_DwEffBval': np.arange(n_dir, dtype=float) * 100.0,
        'PVM_DwGradVec': np.tile([1.0, 0.0, 0.0], (n_dir, 1)),
        'PVM_NRepetitions': 3,
    })
    ldr.get_method = lambda sid: method_mc
    ldr._parameters = lambda sid, rid=None: {'visu_pars': _Params({}), 'reco': _Params({})}
    ldr.get_frame_groups = lambda sid, rid: [('slice', 5), ('diffusion', n_dir), ('cycle', 3)]

    ldr.save_bdata(1, 'crop_hi', dir=str(tmp_path), reco_id=1, crop=(9, 27))
    bvals_hi = np.loadtxt(tmp_path / 'crop_hi.bval')
    bvecs_hi = np.loadtxt(tmp_path / 'crop_hi.bvec')
    assert bvals_hi.shape == (18,)
    assert bvecs_hi.shape == (3, 18)

    ldr.save_bdata(1, 'crop_lo', dir=str(tmp_path), reco_id=1, crop=(0, 12))
    bvals_lo = np.loadtxt(tmp_path / 'crop_lo.bval')
    bvecs_lo = np.loadtxt(tmp_path / 'crop_lo.bvec')
    assert bvals_lo.shape == (12,)
    assert bvecs_lo.shape == (3, 12)


def test_diffusion_helper_has_no_loader_import():
    """api.helper.diffusion must not import pvraw.lib.loader."""
    import ast
    import inspect

    from pvraw.api.helper import diffusion

    tree = ast.parse(inspect.getsource(diffusion))
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            assert 'loader' not in node.module
        elif isinstance(node, ast.Import):
            assert all('loader' not in alias.name for alias in node.names)
    bvals, bvecs = diffusion.extract_bdata(_Params({
        'PVM_DwEffBval': [0.0, 1000.0],
        'PVM_DwGradVec': [[0.0, 0.0, 0.0], [3.0, 4.0, 0.0]],
    }))
    assert np.allclose(bvals, [0.0, 1000.0])
    assert np.allclose(bvecs[:, 1], [0.6, 0.8, 0.0])


def test_3d_multipack_axes_and_header_guards():
    # 3D OrthoReformating (3 spatial + 1 FG_SLICE) keeps 3 spatial axes intact.
    assert normalized_axes(['spatial', 'spatial', 'spatial', 'slice'], (16, 16, 16, 3)) == (
        ['spatial', 'spatial', 'spatial', 'slice'], [16, 16, 16, 3]
    )

    # 3D NIfTI header must NOT write slice_code or slice_duration.
    nii = nib.Nifti1Image(np.zeros((8, 8, 8), dtype=np.float32), np.eye(4))
    info = type('_Info', (), {
        'image': {'dim': 3, 'data_type': np.float32},
        'slicepack': {'slice_order_scheme': 'Interlaced', 'num_slices_each_pack': [8]},
        'cycle': {'num_cycles': 1, 'time_step': None, 'scan_time': 1000.0},
    })()
    hdr = Header(info, nii)
    assert int(hdr.nifti1image.header['slice_code']) == 0
    assert float(hdr.nifti1image.header['slice_duration']) == 0.0


def test_legacy_corrupted_jcamp_offset_and_flat_archive(tmp_path):
    assert np.allclose(_safe_float_array('0.000ACQ_patient_pos'), [0.0])

    # Flat root-level archive with __MACOSX junk must open cleanly and close handle.
    zpath = tmp_path / 'flat.zip'
    with zipfile.ZipFile(zpath, 'w') as zf:
        zf.writestr('__MACOSX/._subject', b'junk')
        zf.writestr('subject', '##TITLE=test\n##END=\n')
        zf.writestr('1/acqp', '##TITLE=test\n##END=\n')
    zf, root = _archive_root(zpath)
    try:
        assert (root / 'subject').is_file()
    finally:
        zf.close()


def test_archive_all_digit_date_wrapper_folder(tmp_path):
    """An archive whose wrapper directory is all digits (e.g. a date like 20160718/)
    must descend into the wrapper rather than treating 20160718 as a scan ID."""
    from pvraw import BrukerLoader

    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    # 1. Full study wrapped in an all-digit date directory with `subject`.
    z_study = tmp_path / 'date_study.zip'
    with zipfile.ZipFile(z_study, 'w') as zf:
        zf.writestr('20160718/subject', jcamp + '##$SUBJECT_id=( 60 )\n<s1>\n##END=\n')
        zf.writestr('20160718/1/acqp', jcamp + '##$ACQ_dim=2\n##END=\n')
        zf.writestr('20160718/1/pdata/1/visu_pars', jcamp + '##$VisuCoreDim=2\n##END=\n')
        zf.writestr('20160718/1/pdata/1/2dseq', b'\x00' * 16)
    with BrukerLoader(str(z_study)) as ldr:
        assert ldr.avail_reco_id == {1: [1]}

    # 2. Partial export (no `subject`) wrapped in an all-digit date directory.
    z_partial = tmp_path / 'date_partial.zip'
    with zipfile.ZipFile(z_partial, 'w') as zf:
        zf.writestr('20160718/1/acqp', jcamp + '##$ACQ_dim=2\n##END=\n')
        zf.writestr('20160718/1/pdata/1/visu_pars', jcamp + '##$VisuCoreDim=2\n##END=\n')
        zf.writestr('20160718/1/pdata/1/2dseq', b'\x00' * 16)
    with BrukerLoader(str(z_partial)) as ldr:
        assert ldr.avail_reco_id == {1: [1]}

    # 3. Direct numbered scan folder at archive root (contains acqp/pdata directly).
    z_flat = tmp_path / 'flat_scan.zip'
    with zipfile.ZipFile(z_flat, 'w') as zf:
        zf.writestr('5/acqp', jcamp + '##$ACQ_dim=2\n##END=\n')
        zf.writestr('5/pdata/1/visu_pars', jcamp + '##$VisuCoreDim=2\n##END=\n')
        zf.writestr('5/pdata/1/2dseq', b'\x00' * 16)
    with BrukerLoader(str(z_flat)) as ldr:
        assert ldr.avail_reco_id == {5: [1]}


def test_legacy_pv2_3d_end_to_end_conversion(tmp_path):
    """A legacy PV2/3 3D reconstruction without visu_pars converts end-to-end."""
    from pvraw import BrukerLoader

    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    study = tmp_path / 'legacy_study'
    scan_dir = study / '1'
    pdata = scan_dir / 'pdata' / '1'
    pdata.mkdir(parents=True)
    (study / 'subject').write_text(
        jcamp
        + '##$SUBJECT_id=( 60 )\n<leg1>\n'
        + '##$SUBJECT_entry=HeadFirst\n'
        + '##$SUBJECT_position=Prone\n'
        + '##END=\n'
    )
    (scan_dir / 'acqp').write_text(
        jcamp
        + '##$ACQ_dim=3\n'
        + '##$ACQ_dim_desc=( 3 )\nSpatial Spatial Spatial\n'
        + '##$NSLICES=1\n'
        + '##$NI=1\n'
        + '##$NR=1\n'
        + '##$ACQ_fov=( 3 )\n1.6 1.6 0.8\n'
        + '##$ACQ_grad_matrix=( 1, 3, 3 )\n1 0 0 0 1 0 0 0 1\n'
        + '##$ACQ_read_offset=( 1 )\n0\n'
        + '##$ACQ_phase1_offset=( 1 )\n0\n'
        + '##$ACQ_slice_offset=( 1 )\n0\n'
        + '##$ACQ_slice_thick=8\n'
        + '##$ACQ_patient_pos=Head_Prone\n'
        + '##END=\n'
    )
    (pdata / 'reco').write_text(
        jcamp
        + '##$RECO_size=( 3 )\n8 8 4\n'
        + '##$RECO_fov=( 3 )\n1.6 1.6 0.8\n'
        + '##$RECO_wordtype=_16BIT_SGN_INT\n'
        + '##$RECO_byte_order=littleEndian\n'
        + '##$RECO_transposition=( 1 )\n0\n'
        + '##$RECO_map_slope=( 1 )\n1\n'
        + '##$RECO_map_offset=( 1 )\n0\n'
        + '##END=\n'
    )
    (pdata / 'd3proc').write_text(
        jcamp
        + '##$DATTYPE=ip_short\n'
        + '##$IM_SIX=8\n'
        + '##$IM_SIY=8\n'
        + '##$IM_SIZ=4\n'
        + '##$IM_SIT=1\n'
        + '##END=\n'
    )
    vol = np.arange(8 * 8 * 4, dtype='<i2')
    (pdata / '2dseq').write_bytes(vol.tobytes())

    ldr = BrukerLoader(str(study))
    assert ldr.avail_reco_id == {1: [1]}
    nii = ldr.get_niftiobj(1, 1)
    assert nii.shape == (8, 8, 4)
    assert np.allclose(nii.header.get_zooms()[:3], (2.0, 2.0, 2.0))
    assert np.asarray(nii.dataobj).sum() == vol.sum()


def test_inherit_visu_params_preserves_cache_and_skips_per_frame_keys():
    """inherit_visu_params must not mutate the cached visu_pars or copy per-frame arrays."""
    from pvraw.api.analyzer.scaninfo import inherit_visu_params

    class _JcampStub(dict):
        def get_parameter(self, key):
            val = self[key]
            return type('_P', (), {'value': val, 'val_str': str(val), 'nested': val})()

        def set_parameter(self, key, param):
            self[key] = param.value

    primary = _JcampStub({
        'VisuManufacturer': 'Bruker',
        'VisuAcqSequenceName': 'DtiEpi',
        'VisuAcqDiffusionBMatrix': np.zeros((30, 3, 3)),
        'VisuAcqCustomPerFrame': [1, 2, 3],
        'VisuGroupDepVals': [['VisuAcqCustomPerFrame', 0]],
    })
    derived = _JcampStub({'VisuCoreDim': 2})
    original_keys = set(derived.keys())

    merged = inherit_visu_params(derived, primary)
    assert set(derived.keys()) == original_keys
    assert merged is not derived
    assert merged['VisuManufacturer'] == 'Bruker'
    assert merged['VisuAcqSequenceName'] == 'DtiEpi'
    assert 'VisuAcqDiffusionBMatrix' not in merged
    assert 'VisuAcqCustomPerFrame' not in merged


def test_scan_get_param_file_warns_on_corrupt_file(tmp_path):
    """Corrupt method/acqp must warn with path and error instead of returning None silently."""
    from pvraw.api.data.scan import Scan

    scan_dir = tmp_path / '1'
    scan_dir.mkdir()
    bad_method = scan_dir / 'method'
    bad_method.write_bytes(b'\xff\xfe\x00invalid\x80jcamp')

    scan = Scan.__new__(Scan)
    scan.pvobj = type('_Pv', (), {'path': scan_dir})()
    with pytest.warns(UserWarning, match=r'method'):
        assert scan.get_param_file('method') is None


def test_derived_map_scaling_values_match_brukerapi(tmp_path):
    """2D multi-slice FG_DTI maps with per-frame slopes must match brukerapi scale=True."""
    from types import SimpleNamespace

    from brukerapi.dataset import Dataset

    from pvraw.lib.utils import build_bids_json

    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    study = tmp_path / 'dti_map_study'
    pdata = study / '2' / 'pdata' / '2'
    pdata.mkdir(parents=True)
    (study / 'subject').write_text(
        jcamp + '##$SUBJECT_id=( 60 )\n<s1>\n##$SUBJECT_entry=HeadFirst\n'
        '##$SUBJECT_position=Prone\n##END=\n'
    )
    (study / '2' / 'acqp').write_text(jcamp + '##$ACQ_dim=2\n##$NSLICES=3\n##END=\n')
    (study / '2' / 'method').write_text(jcamp + '##$Method=<Bruker:DtiEpi>\n##END=\n')

    # 4x4 images, FG_DTI (2 maps: FA, ADC) fastest, FG_SLICE (3 slices) outer -> 6 frames.
    # Give each frame a distinct slope so applying slopes after slice-axis swap fails loudly.
    slopes = [0.001, 0.0001, 0.002, 0.0002, 0.003, 0.0003]
    offsets = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    (pdata / 'visu_pars').write_text(
        jcamp
        + '##$VisuCoreDim=2\n'
        + '##$VisuCoreDimDesc=( 2 )\nspatial spatial\n'
        + '##$VisuCoreSize=( 2 )\n4 4\n'
        + '##$VisuCoreExtent=( 2 )\n8 8\n'
        + '##$VisuCoreFrameThickness=( 1 )\n1\n'
        + '##$VisuCoreFrameCount=6\n'
        + '##$VisuCoreWordType=_16BIT_SGN_INT\n'
        + '##$VisuCoreByteOrder=littleEndian\n'
        + '##$VisuCoreDiskSliceOrder=disk_normal_slice_order\n'
        + '##$VisuCoreOrientation=( 3, 9 )\n'
        + '1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1 1 0 0 0 1 0 0 0 1\n'
        + '##$VisuCorePosition=( 3, 3 )\n0 0 0 0 0 1 0 0 2\n'
        + '##$VisuCoreDataSlope=( 6 )\n' + ' '.join(str(s) for s in slopes) + '\n'
        + '##$VisuCoreDataOffs=( 6 )\n' + ' '.join(str(o) for o in offsets) + '\n'
        + '##$VisuSubjectType=Quadruped\n'
        + '##$VisuSubjectPosition=Head_Prone\n'
        + '##$VisuFGOrderDescDim=2\n'
        + '##$VisuFGOrderDesc=( 2 )\n'
        + '(2, <FG_DTI>, <>, 0, 1) (3, <FG_SLICE>, <>, 0, 0)\n'
        + '##$VisuFGElemId=( 2 )\n<DTI_FA> <DTI_TRACE>\n'
        + '##$VisuGroupDepVals=( 1 )\n(<VisuFGElemId>, 0)\n'
        + '##END=\n'
    )
    # Build raw 2dseq with distinct per-frame integer fill: frame f has value (f + 1) * 100.
    frames = [np.full((4, 4), (f + 1) * 100, dtype='<i2') for f in range(6)]
    raw_arr = np.stack(frames, axis=-1)
    (pdata / '2dseq').write_bytes(raw_arr.tobytes(order='F'))

    ds_ref = Dataset(pdata / '2dseq', scale=True)
    # ds_ref.data has shape (4, 4, 2, 3): (x, y, FG_DTI, FG_SLICE)
    ldr = BrukerLoader(str(study))
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    for map_idx, modality in ((0, 'FA'), (1, 'ADC')):
        row = SimpleNamespace(
            ScanID=2, RecoID=2, DataType='dwi', modality=modality,
            task=None, Start=None, End=None, part=None, Dir=str(out_dir),
        )
        written = build_bids_json(
            ldr, row, 'sub-01', None, scale_mode='header',
            entities={'subject': '01'},
        )
        assert len(written) == 1
        img = nib.load(written[0])
        # Expected: ds_ref.data[:, :, map_idx, :] has shape (4, 4, 3).
        assert np.allclose(img.get_fdata(), ds_ref.data[:, :, map_idx, :], rtol=1e-5, atol=1e-7)


def test_derived_map_crop_rejection_multipack_chunks_and_fmap_legacy_crop(tmp_path):
    """Map rows must reject Start/End, emit chunk-NN per slice pack, and fmap rows
    must ignore legacy Start/End with a warning."""
    from types import SimpleNamespace

    from pvraw.lib.errors import InvalidApproach
    from pvraw.lib.utils import build_bids_json

    out_dir = tmp_path / 'bids_out'
    out_dir.mkdir()

    # Build a 3-package stub loader with 2 maps (FA at 0, ADC at 1).
    packs = [
        nib.Nifti1Image(np.full((4, 4, 2, 2), float(p + 1), dtype=np.float32), np.eye(4))
        for p in range(3)
    ]
    vp_dti = _Params({'VisuFGElemId': ['DTI_FA', 'DTI_TRACE']})
    saved_jsons = []

    class _StubLoader:
        def get_axis_labels(self, sid, rid):
            return ['spatial', 'spatial', 'slice', 'dti']

        def is_multi_echo(self, sid, rid):
            return False

        def get_visu_pars(self, sid, rid):
            return vp_dti

        def get_method(self, sid):
            return _Params({'Method': 'Bruker:DtiEpi'})

        def get_niftiobj(self, sid, rid, crop=None, scale_mode='header'):
            return packs

        def save_json(self, sid, rid, fname, dir='./', **kwargs):
            saved_jsons.append(fname)

    # 1. Start/End on a DTI map row raises InvalidApproach instead of picking wrong map.
    row_bad = SimpleNamespace(
        ScanID=2, RecoID=2, DataType='dwi', modality='FA',
        task=None, Start=1, End=2, part=None, Dir=str(out_dir),
    )
    with pytest.raises(InvalidApproach, match='Start/End'):
        build_bids_json(_StubLoader(), row_bad, 'sub-01', None, entities={'subject': '01'})

    # 2. Multi-package FA writes chunk-01, chunk-02, chunk-03 with matching values & JSONs.
    row_mp = SimpleNamespace(
        ScanID=2, RecoID=2, DataType='dwi', modality='FA',
        task=None, Start=None, End=None, part=None, Dir=str(out_dir),
    )
    written = build_bids_json(_StubLoader(), row_mp, 'sub-01', None, entities={'subject': '01'})
    assert [Path(p).name for p in written] == [
        'sub-01_chunk-01_FA.nii.gz',
        'sub-01_chunk-02_FA.nii.gz',
        'sub-01_chunk-03_FA.nii.gz',
    ]
    assert saved_jsons == ['sub-01_chunk-01_FA', 'sub-01_chunk-02_FA', 'sub-01_chunk-03_FA']
    for i, path in enumerate(written):
        assert np.allclose(nib.load(path).get_fdata(), float(i + 1))

    # 3. Legacy Start/End on a fieldmap row warns and still converts cleanly.
    fm_niis = [
        nib.Nifti1Image(np.ones((4, 4, 2), dtype=np.float32), np.eye(4)),
        nib.Nifti1Image(np.full((4, 4, 2), 2.0, dtype=np.float32), np.eye(4)),
    ]

    class _FmStub(_StubLoader):
        def get_visu_pars(self, sid, rid):
            return _Params({'VisuCoreDataUnits': ['Hz', 'a.u.']})

        def get_niftiobj(self, sid, rid, crop=None, scale_mode='header'):
            assert crop is None
            return fm_niis

        def get_acqp(self, sid):
            return _Params({})

    row_fm = SimpleNamespace(
        ScanID=6, RecoID=1, DataType='fmap', modality='fieldmap',
        task=None, Start=0, End=1, part=None, Dir=str(out_dir),
    )
    with pytest.warns(UserWarning, match='ignoring Start/End'):
        fm_written = build_bids_json(_FmStub(), row_fm, 'sub-01', None, entities={'subject': '01'})
    assert len(fm_written) == 1
    assert Path(fm_written[0]).name == 'sub-01_fieldmap.nii.gz'


def test_run_assignments_consistent_per_source_and_fmap_companions():
    """Rows from one (ScanID, RecoID) source and companion fieldmap/magnitude pairs
    must receive matching run- labels."""
    import pandas as pd

    from pvraw.scripts.pvraw import resolveRunAssignments

    # Case 1: MRIReco 2D_FLASH -- reco 5 is real, reco 6 is FG_COMPLEX (real + imag).
    df_complex = pd.DataFrame([
        {'ScanID': 1, 'RecoID': 5, 'FileName': 'sub-01_part-real', 'Dir': '/d/anat',
         'Entities': {'subject': '01', 'part': 'real'}, 'modality': 'FLASH', 'run': None},
        {'ScanID': 1, 'RecoID': 6, 'FileName': 'sub-01_part-real', 'Dir': '/d/anat',
         'Entities': {'subject': '01', 'part': 'real'}, 'modality': 'FLASH', 'run': None},
        {'ScanID': 1, 'RecoID': 6, 'FileName': 'sub-01_part-imag', 'Dir': '/d/anat',
         'Entities': {'subject': '01', 'part': 'imag'}, 'modality': 'FLASH', 'run': None},
    ])
    runs = resolveRunAssignments(df_complex)
    assert runs == {0: '01', 1: '02', 2: '02'}

    # Case 2: One Hz fieldmap reco and two magnitude recos -> fieldmap gets run-01 to pair.
    df_fmap = pd.DataFrame([
        {'ScanID': 10, 'RecoID': 1, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'fieldmap', 'run': None},
        {'ScanID': 10, 'RecoID': 2, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude', 'run': None},
        {'ScanID': 11, 'RecoID': 2, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude', 'run': None},
    ])
    fmap_runs = resolveRunAssignments(df_fmap)
    assert fmap_runs == {0: '01', 1: '01', 2: '02'}

    # Case 3: Non-colliding part-mag + part-phase stays un-runned.
    df_pair = pd.DataFrame([
        {'ScanID': 2, 'RecoID': 1, 'FileName': 'sub-01_part-mag', 'Dir': '/d/anat',
         'Entities': {'subject': '01', 'part': 'mag'}, 'modality': 'FLASH', 'run': None},
        {'ScanID': 2, 'RecoID': 2, 'FileName': 'sub-01_part-phase', 'Dir': '/d/anat',
         'Entities': {'subject': '01', 'part': 'phase'}, 'modality': 'FLASH', 'run': None},
    ])
    assert resolveRunAssignments(df_pair) == {0: None, 1: None}


def test_failed_bids_convert_row_removes_partial_files(tmp_path, monkeypatch):
    """A failing bids_convert row (e.g. non-DWI labelled dwi failing in save_bdata)
    must delete its partial .nii.gz before releasing the output claim."""
    import sys

    from pvraw.scripts import pvraw as pvraw_cli

    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    study = tmp_path / 'raw' / 'study1'
    pdata = study / '1' / 'pdata' / '1'
    pdata.mkdir(parents=True)
    (study / 'subject').write_text(
        jcamp + '##$SUBJECT_id=( 60 )\n<s1>\n##$SUBJECT_entry=HeadFirst\n'
        '##$SUBJECT_position=Prone\n##END=\n'
    )
    (study / '1' / 'acqp').write_text(jcamp + '##$ACQ_dim=2\n##$NSLICES=1\n##END=\n')
    (study / '1' / 'method').write_text(jcamp + '##$Method=<Bruker:EPI>\n##END=\n')
    (pdata / 'visu_pars').write_text(
        jcamp
        + '##$VisuCoreDim=2\n##$VisuCoreDimDesc=( 2 )\nspatial spatial\n'
        + '##$VisuCoreSize=( 2 )\n4 4\n##$VisuCoreExtent=( 2 )\n8 8\n'
        + '##$VisuCoreFrameThickness=( 1 )\n1\n##$VisuCoreFrameCount=1\n'
        + '##$VisuCoreWordType=_16BIT_SGN_INT\n##$VisuCoreByteOrder=littleEndian\n'
        + '##$VisuCoreOrientation=( 1, 9 )\n1 0 0 0 1 0 0 0 1\n'
        + '##$VisuCorePosition=( 1, 3 )\n0 0 0\n'
        + '##$VisuCoreDataSlope=( 1 )\n1\n##$VisuCoreDataOffs=( 1 )\n0\n'
        + '##$VisuSubjectType=Quadruped\n##$VisuSubjectPosition=Head_Prone\n##END=\n'
    )
    (pdata / '2dseq').write_bytes(np.zeros((4, 4), dtype='<i2').tobytes())

    sheet = tmp_path / 'sheet.csv'
    sheet.write_text(
        'RawData,SubjID,SessID,ScanID,RecoID,DataType,task,acq,ce,rec,dir,run,inv,flip,mt,part,modality,b0group,Start,End\n'
        'study1,01,01,1,1,dwi,,,,,,,,,,,dwi,,,\n'
    )
    out_bids = tmp_path / 'bids'
    monkeypatch.setattr(
        sys, 'argv',
        ['pvraw', 'bids_convert', str(tmp_path / 'raw'), str(sheet), '-o', str(out_bids)],
    )
    pvraw_cli.main()
    dwi_dir = out_bids / 'sub-01' / 'ses-01' / 'dwi'
    assert not list(dwi_dir.glob('*_dwi.nii.gz'))
