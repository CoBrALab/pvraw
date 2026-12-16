"""Regression tests for BIDS 1.11.2, brukerapi 0.5.0, legacy PV2/3, and metadata fixes."""

import zipfile

import nibabel as nib
import numpy as np
import pytest

from pvraw.api.analyzer.affine import AffineAnalyzer, _safe_float_array
from pvraw.api.data.study import _archive_root
from pvraw.api.helper.base import normalized_axes
from pvraw.app.tonifti.header import Header
from pvraw.lib import reference, tabular
from pvraw.lib.loader import BrukerLoader
from pvraw.lib.utils import _excel_col, get_bids_ref_obj, meta_get_value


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


def test_dwi_bmatrix_projection_and_fsl_handedness():
    theta = np.deg2rad(35.0)
    R_bapi = np.array([
        [np.cos(theta), -np.sin(theta), 0.0],
        [np.sin(theta),  np.cos(theta), 0.0],
        [0.0,            0.0,           1.0],
    ])
    v_vox = np.array([0.0, 1.0, 0.0])
    v_pat = R_bapi @ v_vox
    b_val = 1000.0
    B_pat = b_val * np.outer(v_pat, v_pat)
    B_vox = R_bapi.T @ B_pat @ R_bapi

    bvecs = BrukerLoader._bvecs_from_bmatrix(np.array([np.zeros((3, 3)), B_vox]))
    assert np.allclose(bvecs[:, 0], [0.0, 0.0, 0.0])
    assert abs(float(np.dot(bvecs[:, 1], v_vox))) == pytest.approx(1.0, abs=1e-6)

    v_in = np.array([[0.6], [0.8], [0.0]])
    assert np.allclose(BrukerLoader._apply_fsl_handedness(v_in, np.eye(4)), [[-0.6], [0.8], [0.0]])
    assert np.allclose(
        BrukerLoader._apply_fsl_handedness(v_in, np.diag([-1.0, 1.0, 1.0, 1.0])),
        [[0.6], [0.8], [0.0]],
    )


def test_3d_multipack_axes_and_header_guards():
    assert normalized_axes(['spatial', 'spatial', 'spatial', 'slice'], (16, 16, 16, 3)) == (
        ['spatial', 'spatial', 'spatial', 'slice'], [16, 16, 16, 3]
    )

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
