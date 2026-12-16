"""Regression tests for BIDS 1.11.2, brukerapi 0.5.0, legacy PV2/3, and metadata fixes."""

import zipfile

import numpy as np
import pytest

from pvraw.api.analyzer.affine import _safe_float_array
from pvraw.api.data.study import _archive_root
from pvraw.lib import reference, tabular
from pvraw.lib.utils import _excel_col, get_bids_ref_obj, meta_get_value


class _Params(dict):
    def get_parameter(self, key):
        val = self[key]
        return type('_Val', (), {'value': val, 'val_str': str(val), 'nested': val})()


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


def test_table_position_and_big_small_delta():
    tp = meta_get_value(
        reference.COMMON_META_REF['TablePosition'],
        _Params({'VisuCoreModalityOffset': np.array([0.0, 0.0, -45.2])}),
        _Params({}), _Params({}),
    )
    assert tp == pytest.approx([0.0, 0.0, -45.2])

    tp_zero = meta_get_value(
        reference.COMMON_META_REF['TablePosition'],
        _Params({'VisuCoreModalityOffset': np.array([0.0, 0.0, 0.0])}),
        _Params({}), _Params({}),
    )
    assert tp_zero is None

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


def test_age_units_singular_year_and_legacy_acq_time():
    assert tabular.PARTICIPANT_DESCRIPTIONS['age']['Units'] == 'year'
    assert tabular.acq_time(None, acqp=_Params({'ACQ_time': '14:15:17 16 Jun 2020'})) == '2020-06-16T14:15:17'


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
