"""Offline regression tests for Phase-2 Group P3 audit fixes (Issues #27-#38).

Covers BIDS pipeline, ASL, FieldMap, derived ISA/DTI, complex splitting,
``utils.py``, and CLI subcommands (``tonii``, ``tonii_all``, ``bids_helper``,
``bids_convert``) without requiring network or corpus downloads.
"""
import csv
import sys
from pathlib import Path
from types import SimpleNamespace

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from pvraw.app.tonifti.base import BaseMethods
from pvraw.lib import asl, bids, derived, utils
from pvraw.lib.errors import InvalidApproach, InvalidValueInField
from pvraw.scripts import pvraw as cli


class _Params(dict):
    """Minimal JCAMPDX stub speaking ``get_value``'s protocol."""

    def get_parameter(self, key):
        val = self[key]
        is_struct = isinstance(val, list) and val and isinstance(val[0], (list, tuple))
        val_str = f'({val})' if is_struct else str(val)
        return SimpleNamespace(value=val, nested=val, val_str=val_str)


# --------------------------------------------------------------------------- #
# Issue #27: save_meta_files must not write .bval/.bvec for derived FG_DTI
# --------------------------------------------------------------------------- #

def test_save_meta_files_skips_bdata_for_derived_fg_dti():
    bdata_calls = []
    json_calls = []

    class _Study:
        def __init__(self, fg, series_type='ACQ_BRUKER_PVM'):
            self._fg = fg
            self._st = series_type

        def get_method(self, scan_id):
            return _Params({'Method': 'Bruker:DtiEpi'})

        def get_frame_groups(self, scan_id, reco_id):
            return self._fg

        def get_visu_pars(self, scan_id, reco_id):
            return _Params({'VisuSeriesTypeId': self._st})

        def save_bdata(self, scan_id, stem, **kwargs):
            bdata_calls.append((scan_id, stem, kwargs))

        def save_json(self, scan_id, reco_id, stem, **kwargs):
            json_calls.append((scan_id, reco_id, stem))

    nii_dwi = nib.Nifti1Image(np.zeros((8, 8, 5, 9), dtype=np.float32), np.eye(4))
    nii_dti = nib.Nifti1Image(np.zeros((8, 8, 5, 22), dtype=np.float32), np.eye(4))

    # Acquired DWI reco (FG_DIFFUSION): writes .bval/.bvec AND .json.
    acq = _Study([('slice', 5), ('diffusion', 9)])
    utils.save_meta_files(acq, SimpleNamespace(), 2, 1, 'acq', written=[('acq', nii_dwi)])
    assert len(bdata_calls) == 1
    assert bdata_calls[0] == (2, 'acq', {'reco_id': 1, 'num_volumes': 9})
    assert json_calls == [(2, 1, 'acq')]

    # Derived FG_DTI reco (pdata/2): must NOT write .bval/.bvec, still writes .json.
    bdata_calls.clear()
    json_calls.clear()
    drv = _Study([('dti', 22), ('slice', 5)], series_type='DERIVED_DTI')
    utils.save_meta_files(drv, SimpleNamespace(), 2, 2, 'dti', written=[('dti', nii_dti)])
    assert bdata_calls == []
    assert json_calls == [(2, 2, 'dti')]

    # Fallback: VisuSeriesTypeId == DERIVED_DTI when get_frame_groups is absent.
    class _NoFGStudy:
        def get_method(self, scan_id):
            return _Params({'Method': 'Bruker:DtiEpi'})

        def get_visu_pars(self, scan_id, reco_id):
            return _Params({'VisuSeriesTypeId': 'DERIVED_DTI'})

        def save_bdata(self, scan_id, stem, **kwargs):
            bdata_calls.append((scan_id, stem))

        def save_json(self, scan_id, reco_id, stem, **kwargs):
            json_calls.append((scan_id, reco_id, stem))

    json_calls.clear()
    utils.save_meta_files(_NoFGStudy(), SimpleNamespace(), 2, 2, 'dti2', written=[('dti2', nii_dti)])
    assert bdata_calls == []
    assert json_calls == [(2, 2, 'dti2')]


# --------------------------------------------------------------------------- #
# Issue #28: FAIR ASL RepetitionTimePreparation supports variable-TR arrays
# --------------------------------------------------------------------------- #

def test_asl_repetition_time_preparation_variable_tr_arrays():
    # INTERLEAVED2 (matches dicomifier/30): 6 volumes, variable TR array in ms.
    vp_i2 = _Params({
        'VisuFGOrderDesc': [[2, 'FG_IRMODE', 'Inversion Mode', 0, 1],
                            [3, 'FG_MOVIE', 'Inversion', 1, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0], ['VisuAcqInversionTime', 0]],
        'VisuFGElemComment': ['Selective Inversion', 'Non-selective Inversion'],
        'VisuAcqInversionTime': np.array([14.8, 300.0, 1000.0]),
        'VisuAcqRepetitionTime': np.array([5085.26, 5085.26, 5370.46, 5370.46, 6070.46, 6070.46]),
    })
    method = _Params({'Method': 'Bruker:FAIR_RARE', 'PVM_RepetitionTime': 10500.0})
    types = asl.volume_types(vp_i2)
    assert types == ['control', 'label'] * 3

    fields = asl.sidecar_fields('Bruker:FAIR_RARE', method, vp_i2, types)
    assert fields['RepetitionTimePreparation'] == pytest.approx(
        [5.08526, 5.08526, 5.37046, 5.37046, 6.07046, 6.07046]
    )
    assert len(fields['RepetitionTimePreparation']) == len(types)

    # Uniform array collapses to scalar.
    vp_unif = _Params({
        'VisuFGOrderDesc': vp_i2['VisuFGOrderDesc'],
        'VisuGroupDepVals': vp_i2['VisuGroupDepVals'],
        'VisuFGElemComment': vp_i2['VisuFGElemComment'],
        'VisuAcqRepetitionTime': np.array([4000.0] * 6),
    })
    assert asl.repetition_time_preparation(method, vp_unif, types) == pytest.approx(4.0)

    # VisuGroupDepVals binding VisuAcqRepetitionTime to FG_MOVIE with valsStart > 0.
    vp_dep = _Params({
        'VisuFGOrderDesc': [[2, 'FG_IRMODE', 'Inversion Mode', 0, 1],
                            [3, 'FG_MOVIE', 'Inversion', 1, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0], ['VisuAcqRepetitionTime', 2]],
        'VisuFGElemComment': ['Selective Inversion', 'Non-selective Inversion'],
        'VisuAcqRepetitionTime': np.array([999.0, 999.0, 4000.0, 5000.0, 6000.0]),
    })
    assert asl.repetition_time_preparation(method, vp_dep, types) == pytest.approx(
        [4.0, 4.0, 5.0, 5.0, 6.0, 6.0]
    )

    # Multi-slice per-frame TR array (VisuCoreFrameCount = 3 slices x 6 vols = 18).
    per_vol_tr = np.array([4000.0, 4000.0, 5000.0, 5000.0, 6000.0, 6000.0])
    per_frame_tr = np.repeat(per_vol_tr, 3)  # FG_SLICE=3 varies fastest in F-order
    vp_ms = _Params({
        'VisuFGOrderDesc': [[3, 'FG_SLICE', None, 0, 0],
                            [2, 'FG_IRMODE', 'Inversion Mode', 0, 1],
                            [3, 'FG_MOVIE', 'Inversion', 1, 0]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0]],
        'VisuFGElemComment': ['Selective Inversion', 'Non-selective Inversion'],
        'VisuAcqRepetitionTime': per_frame_tr,
    })
    assert asl.repetition_time_preparation(method, vp_ms, types) == pytest.approx(
        [4.0, 4.0, 5.0, 5.0, 6.0, 6.0]
    )


# --------------------------------------------------------------------------- #
# Issue #29: Four ASL defects
# --------------------------------------------------------------------------- #

def test_is_paired_asl_rejects_single_mode_casl_and_unpaired_axes():
    # (a) Single-mode CASL via CASL_ExpType / PVM_CaslExpType.
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({'CASL_ExpType': 'Label'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({'CASL_ExpType': 'Control'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({'PVM_CaslExpType': 'Label_Only'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({'PVM_CaslExpType': 'ControlOnly'}), _Params({})) is False
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({'CASL_ExpType': 'Label_Control'}), _Params({})) is True

    # Even without CASL_ExpType, labelling_axis lacking either control or label is rejected.
    vp_label_only = _Params({
        'VisuFGOrderDesc': [[5, 'FG_SLICE', None, 0, 0], [4, 'FG_MOVIE', 'CASL', 0, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0]],
        'VisuFGElemComment': ['Label', 'Label', 'Label', 'Label'],
    })
    assert asl.is_paired_asl('Bruker:CASL_EPI', _Params({}), vp_label_only) is False

    vp_ctrl_only = _Params({
        'VisuFGOrderDesc': [[2, 'FG_IRMODE', 'Inversion Mode', 0, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0]],
        'VisuFGElemComment': ['Selective Inversion', 'Selective Inversion'],
    })
    assert asl.is_paired_asl('Bruker:FAIR_RARE', _Params({}), vp_ctrl_only) is False

    # Paired CASL (both label and control present) passes.
    vp_paired = _Params({
        'VisuFGOrderDesc': [[5, 'FG_SLICE', None, 0, 0], [4, 'FG_MOVIE', 'CASL', 0, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0]],
        'VisuFGElemComment': ['Label', 'Control', 'Control', 'Control'],
    })
    assert asl.is_paired_asl(
        'Bruker:CASL_EPI', _Params({'CASL_ExpType': 'Label_Control'}), vp_paired
    ) is True


def test_asl_elements_respect_visu_group_dep_vals_start():
    # (c) FG_SLICE owns VisuFGElemComment[0:3], FG_IRMODE starts at valsStart=3.
    vp = _Params({
        'VisuFGOrderDesc': [
            [3, 'FG_SLICE', None, 0, 1],
            [2, 'FG_IRMODE', 'Inversion Mode', 1, 1],
            [2, 'FG_CYCLE', 'reps', 2, 1],
        ],
        'VisuGroupDepVals': [
            ['VisuFGElemComment', 0],
            ['VisuFGElemComment', 3],
            ['VisuFGElemComment', 5],
        ],
        'VisuFGElemComment': [
            'slice 1', 'slice 2', 'slice 3',
            'Selective Inversion', 'Non-selective Inversion',
            'R 1', 'R 2',
        ],
    })
    assert asl.labelling_axis(vp) == (0, ['control', 'label'])
    assert asl.volume_types(vp) == ['control', 'label', 'control', 'label']


def test_write_asl_context_slices_with_crop(tmp_path):
    # (d) Cropping [1, 5] on a 6-volume FAIR scan must slice aslcontext.tsv,
    # PostLabelingDelay, and RepetitionTimePreparation together.
    vp = _Params({
        'VisuFGOrderDesc': [[2, 'FG_IRMODE', 'Inversion Mode', 0, 1],
                            [3, 'FG_MOVIE', 'Inversion', 1, 1]],
        'VisuGroupDepVals': [['VisuFGElemComment', 0], ['VisuAcqInversionTime', 0]],
        'VisuFGElemComment': ['Selective Inversion', 'Non-selective Inversion'],
        'VisuAcqInversionTime': np.array([100.0, 200.0, 300.0]),
        'VisuAcqRepetitionTime': np.array([4000.0, 4000.0, 5000.0, 5000.0, 6000.0, 6000.0]),
    })
    method = _Params({'Method': 'Bruker:FAIR_RARE', 'PVM_RepetitionTime': 10000.0})
    dset = SimpleNamespace(
        get_visu_pars=lambda s, r: vp,
        get_method=lambda s: method,
    )
    row = SimpleNamespace(ScanID=1, RecoID=1, Dir=str(tmp_path))
    nii_cropped = nib.Nifti1Image(np.zeros((4, 4, 1, 4), dtype=np.float32), np.eye(4))

    extra = utils._write_asl_context(dset, row, 'sub-01_asl', nii_cropped, crop=[1, 5])

    with open(tmp_path / 'sub-01_aslcontext.tsv') as f:
        rows = [r['volume_type'] for r in csv.DictReader(f, delimiter='\t')]
    # Full volume_types is ['control','label','control','label','control','label']; [1:5] -> L, C, L, C.
    assert rows == ['label', 'control', 'label', 'control']
    assert extra['TotalAcquiredPairs'] == 2
    assert extra['PostLabelingDelay'] == pytest.approx([0.1, 0.2, 0.2, 0.3])
    assert extra['RepetitionTimePreparation'] == pytest.approx([4.0, 5.0, 5.0, 6.0])

    # Unequal crop [1, 4] (2 labels, 1 control) keeps TotalAcquiredPairs=1 (min)
    # so BIDS 1.11.2 stays error-free (TotalAcquiredPairs is REQUIRED; omission
    # is SIDECAR_KEY_REQUIRED error vs warning on unequal counts).
    nii_unequal = nib.Nifti1Image(np.zeros((4, 4, 1, 3), dtype=np.float32), np.eye(4))
    extra2 = utils._write_asl_context(dset, row, 'sub-01_run-02_asl', nii_unequal, crop=[1, 4])
    assert extra2['TotalAcquiredPairs'] == 1
    assert extra2['PostLabelingDelay'] == pytest.approx([0.1, 0.2, 0.2])
    assert extra2['RepetitionTimePreparation'] == pytest.approx([4.0, 5.0, 5.0])


# --------------------------------------------------------------------------- #
# Issue #30: PV5.1 encdir_code_converter handles row_col_dir and no_phase_dir
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize('code', ['row_col_dir', 'row_col_slice_dir', 'no_phase_dir'])
def test_encdir_code_converter_handles_csi_and_svs_codes(code):
    res = utils.encdir_code_converter(code)
    assert res == []
    assert 'phase_enc' not in res


def test_encdir_code_converter_keeps_valid_and_rejects_unknown():
    assert utils.encdir_code_converter('col_dir') == ['read_enc', 'phase_enc']
    assert utils.encdir_code_converter('row_dir') == ['phase_enc', 'read_enc']
    assert utils.encdir_code_converter('col_slice_dir') == ['read_enc', 'phase_enc', 'slice_enc']
    assert utils.encdir_code_converter('row_slice_dir') == ['phase_enc', 'read_enc', 'slice_enc']
    with pytest.raises(InvalidValueInField):
        utils.encdir_code_converter('bogus_dir')


# --------------------------------------------------------------------------- #
# Issue #31: func_volume_tr divides ScanTime by UNCROPPED volume count
# --------------------------------------------------------------------------- #

def test_func_volume_tr_uses_uncropped_volume_count():
    vp = _Params({'VisuAcqScanTime': 500000.0})  # 500 s for 500 volumes -> 1.0 s TR
    dset = SimpleNamespace(
        get_visu_pars=lambda s, r: vp,
        get_frame_groups=lambda s, r: [('slice', 10), ('cycle', 500)],
        is_multi_echo=lambda s, r: False,
    )
    row_cropped = SimpleNamespace(DataType='func', ScanID=1, RecoID=1, Start=10, End=50)
    # Even when caller passes cropped nii.shape[3] == 40, true TR is 500s / 500 = 1.0 s.
    assert utils.func_volume_tr(dset, row_cropped, 40) == pytest.approx(1.0)

    # Multi-echo func scan: exclude 'echo' from uncropped volume count.
    dset_me = SimpleNamespace(
        get_visu_pars=lambda s, r: _Params({'VisuAcqScanTime': 200000.0}),
        get_frame_groups=lambda s, r: [('slice', 10), ('echo', 3), ('cycle', 100)],
        is_multi_echo=lambda s, r: 3,
    )
    assert utils.func_volume_tr(dset_me, row_cropped, 40) == pytest.approx(2.0)

    # Multi-group (e.g. diffusion=9 x cycle=3 = 27 vols, ScanTime=216000 ms -> 8.0 s).
    dset_mg = SimpleNamespace(
        get_visu_pars=lambda s, r: _Params({'VisuAcqScanTime': 216000.0}),
        get_frame_groups=lambda s, r: [('slice', 5), ('diffusion', 9), ('cycle', 3)],
        is_multi_echo=lambda s, r: False,
    )
    assert utils.func_volume_tr(dset_mg, SimpleNamespace(DataType='func', ScanID=3, RecoID=1, Start=0, End=10), 10) == pytest.approx(8.0)


# --------------------------------------------------------------------------- #
# Issue #32: get_value returns default on empty <> value
# --------------------------------------------------------------------------- #

def test_get_value_returns_default_for_empty_string_parameter():
    params = _Params({
        'SUBJECT_remarks': '',
        'SUBJECT_id': '01',
        'ZeroInt': 0,
        'ZeroFloat': 0.0,
        'FlagFalse': False,
        'Arr': np.array([1.0, 2.0]),
    })
    assert utils.get_value(params, 'SUBJECT_remarks') is None
    assert utils.get_value(params, 'SUBJECT_remarks', 'FALLBACK') == 'FALLBACK'
    assert utils.get_value(params, 'SUBJECT_remarks', 42) == 42
    assert utils.get_value(params, 'SUBJECT_missing', 'FALLBACK') == 'FALLBACK'
    # Falsy non-empty values must NOT be replaced by default.
    assert utils.get_value(params, 'ZeroInt', 99) == 0
    assert utils.get_value(params, 'ZeroFloat', 99.0) == 0.0
    assert utils.get_value(params, 'FlagFalse', True) is False
    assert np.array_equal(utils.get_value(params, 'Arr', 'FALLBACK'), np.array([1.0, 2.0]))


# --------------------------------------------------------------------------- #
# Issue #33: Complex splitting supports mag/phase, crop, and scale_correction
# --------------------------------------------------------------------------- #

def test_extract_complex_part_supports_mag_phase_crop_and_p1_scale_correction(monkeypatch):
    # Array shape (2, 2, 1, 4, 2): [x, y, slice, cycle=4, complex=2 (mag, phase)].
    raw_arr = np.arange(2 * 2 * 1 * 4 * 2, dtype=np.float32).reshape(2, 2, 1, 4, 2)
    scaled_arr = raw_arr * 10.0 + 5.0
    scale_calls = []

    # Simulate P1's BaseMethods.get_data_dict(scanobj, reco_id=None, scale_correction=False).
    def fake_get_data_dict(scanobj, reco_id=None, scale_correction=False):
        scale_calls.append((reco_id, scale_correction))
        return {
            'data_array': scaled_arr if scale_correction else raw_arr,
            'data_slope': np.array([10.0, 10.0]),  # per-frame slope
            'data_offset': np.array([5.0, 5.0]),
            'axis_labels': ['spatial', 'spatial', 'slice', 'cycle', 'complex'],
        }

    def forbid_apply_scale(*args, **kwargs):
        raise AssertionError('_apply_scale must not be called when get_data_dict supports scale_correction')

    def fake_assemble(scanobj, dataobj, affine, scale_mode, axis_labels=None, reco_id=None):
        return nib.Nifti1Image(dataobj, affine)

    monkeypatch.setattr(BaseMethods, 'get_data_dict', staticmethod(fake_get_data_dict))
    monkeypatch.setattr(BaseMethods, '_apply_scale', staticmethod(forbid_apply_scale))
    monkeypatch.setattr(BaseMethods, '_assemble_nifti1image', staticmethod(fake_assemble))

    vp = _Params({'VisuCoreFrameType': ['MAGNITUDE_IMAGE', 'PHASE_IMAGE']})
    scanobj = SimpleNamespace(
        get_dataset=lambda r, with_data=False: SimpleNamespace(
            slope=np.array([10.0, 20.0]),  # distinct per-frame slopes trigger baking
            offset=np.array([5.0, 5.0]),
        )
    )
    dset = SimpleNamespace(
        get_visu_pars=lambda s, r: vp,
        get_frame_groups=lambda s, r: [('cycle', 4), ('complex', 2)],
        _scan_bridge=lambda s, r: scanobj,
        get_affine=lambda s, r: np.eye(4),
    )

    # Extract 'phase' (index 1) with crop=[1, 3] under scale_mode='header'
    # (non-uniform per-frame slope triggers a single call with scale_correction=True).
    nii_phase = utils._extract_complex_part_nifti(dset, 1, 2, 'phase', crop=[1, 3], scale_mode='header')
    assert nii_phase.shape == (2, 2, 1, 2)
    assert np.allclose(np.asarray(nii_phase.dataobj), scaled_arr[:, :, :, 1:3, 1])
    assert scale_calls == [(2, True)]

    # Extract 'mag' (index 0) with scale_mode='apply' -> single call with scale_correction=True.
    scale_calls.clear()
    nii_mag = utils._extract_complex_part_nifti(dset, 1, 2, 'mag', crop=[0, 2], scale_mode='apply')
    assert nii_mag.shape == (2, 2, 1, 2)
    assert np.allclose(np.asarray(nii_mag.dataobj), scaled_arr[:, :, :, 0:2, 0])
    assert scale_calls == [(2, True)]

    # Cropping a 3D complex part raises InvalidApproach.
    def fake_get_3d(scanobj, reco_id=None, scale_correction=False):
        return {
            'data_array': np.zeros((2, 2, 1, 2), dtype=np.float32),
            'data_slope': 1.0,
            'data_offset': 0.0,
            'axis_labels': ['spatial', 'spatial', 'slice', 'complex'],
        }

    monkeypatch.setattr(BaseMethods, 'get_data_dict', staticmethod(fake_get_3d))
    with pytest.raises(InvalidApproach, match='4D volume axis'):
        utils._extract_complex_part_nifti(dset, 1, 2, 'mag', crop=[0, 1], scale_mode='none')


def test_extract_complex_part_crop_and_squeeze_preserve_header_slope_inter_on_disk(monkeypatch, tmp_path):
    """Round-trip disk check: cropping a complex part or squeezing a size-1 4th
    axis must keep scalar scl_slope/scl_inter under scale_mode='header'."""
    raw_arr = np.arange(1, 2 * 2 * 1 * 4 * 2 + 1, dtype=np.int16).reshape(2, 2, 1, 4, 2)

    def fake_get_data_dict(scanobj, reco_id=None, scale_correction=False):
        return {
            'data_array': raw_arr,
            'data_slope': 0.5,
            'data_offset': 1.0,
            'axis_labels': ['spatial', 'spatial', 'slice', 'cycle', 'complex'],
        }

    def fake_assemble(scanobj, dataobj, affine, scale_mode, axis_labels=None, reco_id=None):
        img = nib.Nifti1Image(dataobj, affine)
        img.header.set_data_dtype(dataobj.dtype)
        if scale_mode == 'header':
            img.header.set_slope_inter(0.5, 1.0)
        return img

    monkeypatch.setattr(BaseMethods, 'get_data_dict', staticmethod(fake_get_data_dict))
    monkeypatch.setattr(BaseMethods, '_assemble_nifti1image', staticmethod(fake_assemble))

    vp = _Params({'VisuCoreFrameType': ['REAL_IMAGE', 'IMAGINARY_IMAGE']})
    scanobj = SimpleNamespace(
        get_dataset=lambda r, with_data=False: SimpleNamespace(slope=0.5, offset=1.0)
    )
    dset = SimpleNamespace(
        get_visu_pars=lambda s, r: vp,
        get_frame_groups=lambda s, r: [('cycle', 4), ('complex', 2)],
        _scan_bridge=lambda s, r: scanobj,
        get_affine=lambda s, r: np.eye(4),
    )

    cropped = utils._extract_complex_part_nifti(dset, 1, 2, 'imag', crop=[1, 3], scale_mode='header')
    assert cropped.header.get_slope_inter() == pytest.approx((0.5, 1.0))
    out_path = tmp_path / 'cropped_imag.nii.gz'
    cropped.to_filename(str(out_path))
    reloaded = nib.load(str(out_path))
    expected_scaled = raw_arr[:, :, :, 1:3, 1].astype(np.float64) * 0.5 + 1.0
    assert reloaded.shape == (2, 2, 1, 2)
    assert np.allclose(reloaded.get_fdata(), expected_scaled)
    assert reloaded.dataobj.slope == pytest.approx(0.5)
    assert reloaded.dataobj.inter == pytest.approx(1.0)

    # Also verify single-volume 4D squeeze in build_bids_json preserves scl_slope/scl_inter.
    fm_raw = np.array([[[[10], [20]], [[30], [40]]]], dtype=np.int16)  # shape (1, 2, 2, 1)
    fm_img = nib.Nifti1Image(fm_raw, np.eye(4))
    fm_img.header.set_data_dtype(np.int16)
    fm_img.header.set_slope_inter(0.5, 1.0)
    dset_fm = SimpleNamespace(
        get_axis_labels=lambda s, r: ['spatial', 'spatial', 'slice', 'cycle'],
        is_multi_echo=lambda s, r: False,
        get_niftiobj=lambda s, r, crop=None, scale_mode='header': fm_img,
        get_visu_pars=lambda s, r: _Params({'VisuCoreDataUnits': 'Hz'}),
        save_json=lambda *args, **kwargs: None,
    )
    row = SimpleNamespace(
        ScanID=1, RecoID=1, DataType='fmap', modality='fieldmap',
        task=None, Start=None, End=None, Dir=str(tmp_path),
    )
    written = utils.build_bids_json(dset_fm, row, 'sub-01', None, entities={'subject': '01'})
    reloaded_fm = nib.load(written[0])
    assert reloaded_fm.shape == (1, 2, 2)
    assert np.allclose(reloaded_fm.get_fdata(), fm_raw[..., 0].astype(np.float64) * 0.5 + 1.0)
    assert reloaded_fm.dataobj.slope == pytest.approx(0.5)
    assert reloaded_fm.dataobj.inter == pytest.approx(1.0)


def test_build_bids_json_routes_mag_and_phase_complex_split_with_crop(monkeypatch, tmp_path):
    captured = []

    def fake_extract(dset, scan_id, reco_id, part_label, crop=None, scale_mode='header'):
        captured.append((part_label, crop, scale_mode))
        return nib.Nifti1Image(np.zeros((2, 2, 1, 2), dtype=np.float32), np.eye(4))

    monkeypatch.setattr(utils, '_extract_complex_part_nifti', fake_extract)

    saved_json = []
    dset = SimpleNamespace(
        get_axis_labels=lambda s, r: ['spatial', 'spatial', 'slice', 'cycle', 'complex'],
        is_multi_echo=lambda s, r: False,
        get_frame_groups=lambda s, r: [('cycle', 4), ('complex', 2)],
        get_visu_pars=lambda s, r: _Params({}),
        save_json=lambda *args, **kwargs: saved_json.append((args, kwargs)),
    )
    for part_label in ('mag', 'phase'):
        row = SimpleNamespace(
            ScanID=1, RecoID=2, DataType='anat', modality='FLASH',
            task=None, Start=1, End=3, part=part_label, Dir=str(tmp_path),
        )
        written = utils.build_bids_json(
            dset, row, 'sub-01', None, entities={'subject': '01', 'part': part_label}
        )
        assert written == [str(tmp_path / f'sub-01_part-{part_label}_FLASH.nii.gz')]
    assert captured == [('mag', [1, 3], 'header'), ('phase', [1, 3], 'header')]


# --------------------------------------------------------------------------- #
# Issue #34: derived.dti_maps() and derived.isa_map() respect valsStart
# --------------------------------------------------------------------------- #

def test_derived_dti_and_isa_slice_by_visu_group_dep_vals_start():
    # FG_SLICE owns VisuFGElemComment[0:3]; FG_DTI owns [3:7] (mirrors Cyceron_DWI/3/pdata/2).
    vp_dti_comment = _Params({
        'VisuFGOrderDesc': [
            [3, 'FG_SLICE', None, 0, 1],
            [4, 'FG_DTI', 'DTI', 1, 1],
        ],
        'VisuGroupDepVals': [
            ['VisuFGElemComment', 0],
            ['VisuFGElemComment', 3],
        ],
        'VisuFGElemComment': [
            'R 1', 'R 2', 'R 3',
            'Fractional Anisotropy', 'Trace', 'Intensity', 'Trace Weighted Image',
        ],
    })
    assert derived.dti_maps(vp_dti_comment) == [(0, 'FA'), (1, 'ADC'), (2, 'S0map'), (3, 'trace')]

    # Non-zero valsStart on VisuFGElemId.
    vp_dti_id = _Params({
        'VisuFGOrderDesc': [
            [2, 'FG_SLICE', None, 0, 1],
            [4, 'FG_DTI', 'DTI', 1, 1],
        ],
        'VisuGroupDepVals': [
            ['VisuFGElemId', 0],
            ['VisuFGElemId', 2],
        ],
        'VisuFGElemId': [
            'SLICE_0', 'SLICE_1',
            'DTI_A0', 'DTI_TRACE', 'DTI_FA', 'DTI_TWI',
        ],
    })
    assert derived.dti_maps(vp_dti_id) == [(0, 'S0map'), (1, 'ADC'), (2, 'FA'), (3, 'trace')]

    # FG_SLICE owns VisuFGElemComment[0:5]; FG_ISA owns [5:10].
    vp_isa = _Params({
        'VisuFGOrderDesc': [
            [5, 'FG_SLICE', None, 0, 1],
            [5, 'FG_ISA', 'T2 relaxation', 1, 1],
        ],
        'VisuGroupDepVals': [
            ['VisuFGElemComment', 0],
            ['VisuFGElemComment', 5],
        ],
        'VisuFGElemComment': [
            's0', 's1', 's2', 's3', 's4',
            'signal intensity', 'std dev', 'T2 relaxation time', 'sd t2', 'fit',
        ],
    })
    assert derived.isa_map(vp_isa, method=_Params({'Method': 'Bruker:MSME'})) == (2, 'T2map', 1e-3)

    # If FG_SLICE owns VisuFGElemComment and FG_ISA does not declare it, do not borrow FG_SLICE's.
    vp_unclaimed = _Params({
        'VisuFGOrderDesc': [
            [3, 'FG_SLICE', None, 0, 1],
            [3, 'FG_ISA', 'fit', 1, 0],
        ],
        'VisuGroupDepVals': [['VisuFGElemComment', 0]],
        'VisuFGElemComment': ['T2 relaxation time', 's1', 's2'],
    })
    assert derived.isa_map(vp_unclaimed) is None


# --------------------------------------------------------------------------- #
# Issue #35: bids.fieldmap_plan classifies PHASE_IMAGE as phase1/phase2/phasediff
# --------------------------------------------------------------------------- #

def test_fieldmap_plan_handles_phase_image_and_build_bids_json_splits_echoes(tmp_path):
    # Scalar PHASE_IMAGE with 2 echoes -> phase1 + phase2 when no Hz sibling exists;
    # omitted ([]) when the same scan already carries a direct Hz fieldmap.
    assert bids.fieldmap_plan(
        _Params({'VisuCoreFrameType': 'PHASE_IMAGE'}), [('echo', 2)], has_hz_sibling=False
    ) == [('phase1', None, None), ('phase2', None, None)]
    assert bids.fieldmap_plan(
        _Params({'VisuCoreFrameType': 'PHASE_IMAGE'}), [('echo', 2)], has_hz_sibling=True
    ) == []
    assert bids.fieldmap_plan(
        _Params({'VisuCoreFrameType': 'PHASE_IMAGE'}), [], has_hz_sibling=True
    ) == []

    # Array PHASE_IMAGE with 2 echoes -> phase1 + phase2.
    assert bids.fieldmap_plan(
        _Params({'VisuCoreFrameType': ['PHASE_IMAGE', 'PHASE_IMAGE']}), [('echo', 2)]
    ) == [('phase1', None, None), ('phase2', None, None)]

    # Single-volume PHASE_IMAGE -> phasediff.
    assert bids.fieldmap_plan(
        _Params({'VisuCoreFrameType': 'PHASE_IMAGE'}), []
    ) == [('phasediff', None, None)]

    # Hz fieldmap still wins over frame type.
    assert bids.fieldmap_plan(
        _Params({'VisuCoreDataUnits': 'Hz', 'VisuCoreFrameType': 'MAGNITUDE_IMAGE'}), []
    ) == [('fieldmap', None, None)]

    # Downstream build_bids_json picks echo 0 for phase1 and echo 1 for phase2 without chunking.
    e0 = nib.Nifti1Image(np.full((2, 2, 2), 1.0, dtype=np.float32), np.eye(4))
    e1 = nib.Nifti1Image(np.full((2, 2, 2), 2.0, dtype=np.float32), np.eye(4))
    json_calls = []
    dset = SimpleNamespace(
        get_axis_labels=lambda s, r: ['spatial', 'spatial', 'slice', 'echo'],
        is_multi_echo=lambda s, r: False,
        get_niftiobj=lambda s, r, crop=None, scale_mode='header': [e0, e1],
        get_visu_pars=lambda s, r: _Params({'VisuCoreFrameType': 'PHASE_IMAGE'}),
        save_json=lambda *args, **kwargs: json_calls.append(kwargs.get('condition')),
    )
    for mod, expected_val, expected_cond in (('phase1', 1.0, ['me', 0]), ('phase2', 2.0, ['me', 1])):
        row = SimpleNamespace(
            ScanID=1, RecoID=2, DataType='fmap', modality=mod,
            task=None, Start=None, End=None, Dir=str(tmp_path),
        )
        written = utils.build_bids_json(dset, row, 'sub-01', None, entities={'subject': '01'})
        assert written == [str(tmp_path / f'sub-01_{mod}.nii.gz')]
        img = nib.load(written[0])
        assert np.allclose(img.get_fdata(), expected_val)
        assert json_calls[-1] == expected_cond


def test_write_fieldmap_links_groups_phase1_phase2_and_prioritizes_hz_fieldmap(tmp_path):
    """phase1 + phase2 from the same source share one B0FieldIdentifier and identical
    IntendedFor targets; when a direct Hz _fieldmap shares the same timestamp, it keeps
    the target rather than losing it to phase2."""
    import json

    # Case 1: 2-echo PHASE_IMAGE reco (phase1 + phase2 + magnitude1 + magnitude2) -> ASL
    root1 = tmp_path / 'case1'
    fmap1 = root1 / 'sub-01' / 'fmap'
    perf1 = root1 / 'sub-01' / 'perf'
    fmap1.mkdir(parents=True)
    perf1.mkdir(parents=True)
    for stem in ('sub-01_phase1', 'sub-01_phase2', 'sub-01_magnitude1', 'sub-01_magnitude2'):
        (fmap1 / f'{stem}.json').write_text(json.dumps({'EchoTime': 0.005}))
    (perf1 / 'sub-01_asl.json').write_text(json.dumps({'ArterialSpinLabelingType': 'PASL'}))

    scan_rows_1 = {
        ('sub-01', None): [
            {'filename': 'fmap/sub-01_phase1.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_phase2.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_magnitude1.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_magnitude2.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'perf/sub-01_asl.nii.gz', 'acq_time': '2024-01-01T10:05:00', 'b0group': None},
        ]
    }
    cli.writeFieldmapLinks(str(root1), scan_rows_1)

    expected_uri = ['bids::sub-01/perf/sub-01_asl.nii.gz']
    for stem in ('sub-01_phase1', 'sub-01_phase2', 'sub-01_magnitude1', 'sub-01_magnitude2'):
        js = json.loads((fmap1 / f'{stem}.json').read_text())
        assert js['B0FieldIdentifier'] == 'b0map1'
        assert js['IntendedFor'] == expected_uri
    asl_js = json.loads((perf1 / 'sub-01_asl.json').read_text())
    assert asl_js['B0FieldSource'] == 'b0map1'

    # Case 2: same scan has direct Hz _fieldmap + _magnitude AND _phase1/_phase2 -> ASL
    root2 = tmp_path / 'case2'
    fmap2 = root2 / 'sub-01' / 'fmap'
    perf2 = root2 / 'sub-01' / 'perf'
    fmap2.mkdir(parents=True)
    perf2.mkdir(parents=True)
    for stem in ('sub-01_fieldmap', 'sub-01_magnitude', 'sub-01_phase1', 'sub-01_phase2'):
        (fmap2 / f'{stem}.json').write_text(json.dumps({}))
    (perf2 / 'sub-01_asl.json').write_text(json.dumps({}))

    scan_rows_2 = {
        ('sub-01', None): [
            {'filename': 'fmap/sub-01_fieldmap.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_magnitude.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_phase1.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_phase2.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'perf/sub-01_asl.nii.gz', 'acq_time': '2024-01-01T10:05:00', 'b0group': None},
        ]
    }
    with pytest.warns(UserWarning, match='phase1.*phase2.*no image follows'):
        cli.writeFieldmapLinks(str(root2), scan_rows_2)

    fm_js = json.loads((fmap2 / 'sub-01_fieldmap.json').read_text())
    mag_js = json.loads((fmap2 / 'sub-01_magnitude.json').read_text())
    p1_js = json.loads((fmap2 / 'sub-01_phase1.json').read_text())
    p2_js = json.loads((fmap2 / 'sub-01_phase2.json').read_text())
    asl2_js = json.loads((perf2 / 'sub-01_asl.json').read_text())
    assert fm_js['B0FieldIdentifier'] == mag_js['B0FieldIdentifier'] == asl2_js['B0FieldSource'] == 'b0map1'
    assert fm_js['IntendedFor'] == mag_js['IntendedFor'] == expected_uri
    assert 'B0FieldIdentifier' not in p1_js and 'IntendedFor' not in p1_js
    assert 'B0FieldIdentifier' not in p2_js and 'IntendedFor' not in p2_js

    # Case 3: two separate phase1/phase2 fieldmaps in one session -> b0map1 and b0map2
    root3 = tmp_path / 'case3'
    fmap3 = root3 / 'sub-01' / 'fmap'
    func3 = root3 / 'sub-01' / 'func'
    fmap3.mkdir(parents=True)
    func3.mkdir(parents=True)
    for stem in ('sub-01_run-01_phase1', 'sub-01_run-01_phase2',
                 'sub-01_run-02_phase1', 'sub-01_run-02_phase2'):
        (fmap3 / f'{stem}.json').write_text(json.dumps({}))
    for stem in ('sub-01_task-a_bold', 'sub-01_task-b_bold'):
        (func3 / f'{stem}.json').write_text(json.dumps({}))
    scan_rows_3 = {
        ('sub-01', None): [
            {'filename': 'fmap/sub-01_run-01_phase1.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_run-01_phase2.nii.gz', 'acq_time': '2024-01-01T10:00:00', 'b0group': None},
            {'filename': 'func/sub-01_task-a_bold.nii.gz', 'acq_time': '2024-01-01T10:05:00', 'b0group': None},
            {'filename': 'fmap/sub-01_run-02_phase1.nii.gz', 'acq_time': '2024-01-01T11:00:00', 'b0group': None},
            {'filename': 'fmap/sub-01_run-02_phase2.nii.gz', 'acq_time': '2024-01-01T11:00:00', 'b0group': None},
            {'filename': 'func/sub-01_task-b_bold.nii.gz', 'acq_time': '2024-01-01T11:05:00', 'b0group': None},
        ]
    }
    cli.writeFieldmapLinks(str(root3), scan_rows_3)
    for run, bid, task in (('01', 'b0map1', 'a'), ('02', 'b0map2', 'b')):
        for sfx in ('phase1', 'phase2'):
            js = json.loads((fmap3 / f'sub-01_run-{run}_{sfx}.json').read_text())
            assert js['B0FieldIdentifier'] == bid
            assert js['IntendedFor'] == [f'bids::sub-01/func/sub-01_task-{task}_bold.nii.gz']
        b_js = json.loads((func3 / f'sub-01_task-{task}_bold.json').read_text())
        assert b_js['B0FieldSource'] == bid


def test_bids_helper_routes_phase_reco_to_etc_when_hz_sibling_present(monkeypatch, tmp_path):
    """A FieldMap scan with Hz map + magnitude + PHASE_IMAGE writes fieldmap/magnitude
    to fmap/ and routes the redundant PHASE_IMAGE reco to etc (sourcedata/)."""
    parent = tmp_path / 'parent'
    (parent / 'fm_study').mkdir(parents=True)

    recos_vp = {
        1: _Params({'VisuCoreDataUnits': 'Hz', 'VisuAcquisitionProtocol': 'FieldMap'}),
        2: _Params({'VisuCoreFrameType': 'MAGNITUDE_IMAGE', 'VisuAcquisitionProtocol': 'FieldMap'}),
        3: _Params({'VisuCoreFrameType': 'PHASE_IMAGE', 'VisuAcquisitionProtocol': 'FieldMap'}),
    }
    recos_fg = {1: [], 2: [('echo', 2)], 3: [('echo', 2)]}

    class _FakeFieldmapStudy:
        def __init__(self, path):
            self.path = 'fm_study'
            self.is_pvdataset = True
            self.subject = _Params({})
            self.subj_id = '01'
            self.study_id = '1'
            self.session_id = '1'
            self.avail_scan_id = [4]
            self.avail_reco_id = {4: [1, 2, 3]}
            self.study = SimpleNamespace(
                get_scan=lambda sid: SimpleNamespace(get_dataset=lambda rid: object())
            )

        def is_mrs(self, scan_id):
            return False

        def get_method(self, scan_id):
            return _Params({'Method': 'Bruker:FieldMap'})

        def get_acqp(self, scan_id):
            return _Params({})

        def get_visu_pars(self, scan_id, reco_id):
            return recos_vp[reco_id]

        def get_frame_groups(self, scan_id, reco_id):
            return recos_fg[reco_id]

        def _get_dim_info(self, vp, dataset=None):
            return (3, 'spatial_only')

    monkeypatch.setattr(cli, 'BrukerLoader', _FakeFieldmapStudy)
    out_csv = tmp_path / 'fm_sheet.csv'
    monkeypatch.setattr(sys, 'argv', ['pvraw', 'bids_helper', str(parent), str(out_csv)])
    with pytest.warns(UserWarning, match='direct Hz B0 map'):
        cli.main()

    df = pd.read_csv(out_csv)
    by_reco = {int(r.RecoID): (r.DataType, None if pd.isna(r.modality) else r.modality)
               for _, r in df.iterrows()}
    assert by_reco == {1: ('fmap', 'fieldmap'), 2: ('fmap', 'magnitude'), 3: ('etc', None)}


def test_resolve_run_assignments_pairs_phase_and_magnitude_companions():
    """Case 1 phase1/phase2 and magnitude1/magnitude2 companions from the same scan share run-."""
    df_fmap = pd.DataFrame([
        {'ScanID': 5, 'RecoID': 1, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude1', 'run': None},
        {'ScanID': 5, 'RecoID': 1, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude2', 'run': None},
        {'ScanID': 5, 'RecoID': 2, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'phase1', 'run': None},
        {'ScanID': 5, 'RecoID': 2, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'phase2', 'run': None},
        {'ScanID': 9, 'RecoID': 1, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude1', 'run': None},
        {'ScanID': 9, 'RecoID': 1, 'FileName': 'sub-01', 'Dir': '/d/fmap',
         'Entities': {'subject': '01'}, 'modality': 'magnitude2', 'run': None},
    ])
    assert cli.resolveRunAssignments(df_fmap) == {
        0: '01', 1: '01', 2: '01', 3: '01', 4: '02', 5: '02',
    }


def test_multi_echo_multi_pack_split_indices_in_build_bids_json_and_save_meta_files(
    monkeypatch, tmp_path
):
    """When BaseMethods.get_split_indices reports echoes x packages, build_bids_json
    writes echo-E_chunk-PP and save_meta_files passes the true echo index (not flat index)."""
    # 3 echoes x 2 slice packages = 6 images in row-major (echo, pack) order.
    indices = [(e, p) for e in range(3) for p in range(2)]
    niis = [
        nib.Nifti1Image(np.zeros((2, 2, 3 if p == 0 else 2), dtype=np.float32), np.eye(4))
        for _, p in indices
    ]
    monkeypatch.setattr(
        BaseMethods,
        'get_split_indices',
        staticmethod(lambda scanobj, reco_id=None: list(indices)),
        raising=False,
    )

    json_calls = []
    dset = SimpleNamespace(
        get_axis_labels=lambda s, r: ['spatial', 'spatial', 'slice', 'echo'],
        is_multi_echo=lambda s, r: True,
        get_niftiobj=lambda s, r, crop=None, scale_mode='header': list(niis),
        _scan_bridge=lambda s, r: object(),
        get_method=lambda s: _Params({'Method': 'Bruker:MGE'}),
        get_visu_pars=lambda s, r: _Params({}),
        get_frame_groups=lambda s, r: [('slice', 5), ('echo', 3)],
        save_json=lambda sid, rid, stem, **kw: json_calls.append((stem, kw.get('condition'), kw.get('num_slices'))),
    )

    row = SimpleNamespace(
        ScanID=1, RecoID=1, DataType='anat', modality='MEGRE',
        task=None, Start=None, End=None, Dir=str(tmp_path),
    )
    written = utils.build_bids_json(dset, row, 'sub-01', None, entities={'subject': '01'})
    assert [Path(p).name for p in written] == [
        'sub-01_echo-1_chunk-01_MEGRE.nii.gz',
        'sub-01_echo-1_chunk-02_MEGRE.nii.gz',
        'sub-01_echo-2_chunk-01_MEGRE.nii.gz',
        'sub-01_echo-2_chunk-02_MEGRE.nii.gz',
        'sub-01_echo-3_chunk-01_MEGRE.nii.gz',
        'sub-01_echo-3_chunk-02_MEGRE.nii.gz',
    ]
    assert json_calls == [
        ('sub-01_echo-1_chunk-01_MEGRE', ['me', 0], 3),
        ('sub-01_echo-1_chunk-02_MEGRE', ['me', 0], 2),
        ('sub-01_echo-2_chunk-01_MEGRE', ['me', 1], 3),
        ('sub-01_echo-2_chunk-02_MEGRE', ['me', 1], 2),
        ('sub-01_echo-3_chunk-01_MEGRE', ['me', 2], 3),
        ('sub-01_echo-3_chunk-02_MEGRE', ['me', 2], 2),
    ]

    # Also verify save_meta_files uses the true echo index across all 6 tonii files.
    json_calls.clear()
    written_entries = [(f'scan-{i + 1:02d}', nii) for i, nii in enumerate(niis)]
    utils.save_meta_files(dset, SimpleNamespace(), 1, 1, 'scan', written=written_entries)
    assert json_calls == [
        ('scan-01', ['me', 0], 3),
        ('scan-02', ['me', 0], 2),
        ('scan-03', ['me', 1], 3),
        ('scan-04', ['me', 1], 2),
        ('scan-05', ['me', 2], 3),
        ('scan-06', ['me', 2], 2),
    ]


# --------------------------------------------------------------------------- #
# Issue #36: CLI bids_convert strips .0 on float inv/flip before bids_validation
# --------------------------------------------------------------------------- #

def test_complete_fields_strips_float_dot_zero_on_inv_and_flip_before_validation(tmp_path):
    # Sparse numeric CSV columns parse in pandas as float64 (1.0, 2.0, NaN).
    csv_path = tmp_path / 'sheet.csv'
    csv_path.write_text(
        'RawData,SubjID,SessID,ScanID,RecoID,DataType,modality,inv,flip\n'
        'studyA,01,,1,1,anat,MP2RAGE,1,1\n'
        'studyA,01,,2,1,anat,T2w,,\n'
    )
    df = pd.read_csv(csv_path, dtype={'SubjID': str, 'SessID': str, 'run': str})
    assert df['inv'].dtype.kind == 'f'
    assert df['flip'].dtype.kind == 'f'

    filtered = df.copy()
    filtered['FileName'] = pd.Series([None] * len(filtered), dtype=object)
    filtered['Dir'] = pd.Series([None] * len(filtered), dtype=object)
    filtered['Entities'] = pd.Series([None] * len(filtered), dtype=object)

    out = cli.completeFieldsCreateFolders(df, filtered, None, False, str(tmp_path / 'out'), 'sub-01')
    assert out.loc[0, 'Entities']['inversion'] == '1'
    assert out.loc[0, 'Entities']['flip'] == '1'
    assert out.loc[0, 'FileName'] == 'sub-01_flip-1_inv-1'
    assert 'inversion' not in out.loc[1, 'Entities']

    # Non-integer float (e.g. 1.5) must still fail validation.
    df_bad = df.copy()
    df_bad.loc[0, 'inv'] = 1.5
    filtered_bad = df_bad.copy()
    filtered_bad['FileName'] = pd.Series([None] * len(filtered_bad), dtype=object)
    filtered_bad['Dir'] = pd.Series([None] * len(filtered_bad), dtype=object)
    filtered_bad['Entities'] = pd.Series([None] * len(filtered_bad), dtype=object)
    with pytest.raises(InvalidValueInField, match='Special characters'):
        cli.completeFieldsCreateFolders(
            df_bad, filtered_bad, None, False, str(tmp_path / 'out2'), 'sub-01'
        )


# --------------------------------------------------------------------------- #
# Issue #37: PET/CT guard runs before method is None skip in bids_helper
# --------------------------------------------------------------------------- #

def test_bids_helper_pet_ct_guard_runs_before_method_is_none_skip(monkeypatch, tmp_path):
    study_dir = tmp_path / 'parent' / 'pet_study'
    study_dir.mkdir(parents=True)

    class _FakeLoader:
        def __init__(self, path):
            self.path = 'pet_study'
            self.is_pvdataset = True
            self.subject = _Params({})
            self.subj_id = '01'
            self.study_id = '1'
            self.session_id = '1'
            self.avail_scan_id = [1, 2]
            self.avail_reco_id = {1: [1], 2: [1]}
            self.study = SimpleNamespace(
                get_scan=lambda sid: SimpleNamespace(get_dataset=lambda rid: object())
            )

        def is_mrs(self, scan_id):
            return False

        def get_method(self, scan_id):
            return None  # Neither scan has an MRI method file

        def get_acqp(self, scan_id):
            return _Params({})

        def get_visu_pars(self, scan_id, reco_id):
            if scan_id == 1:
                return _Params({'VisuInstanceModality': 'PT', 'VisuCoreDimDesc': ['spatial', 'spatial']})
            return _Params({'VisuInstanceModality': 'MR', 'VisuCoreDimDesc': ['spatial', 'spatial']})

        def _get_dim_info(self, vp, dataset=None):
            return (2, 'spatial_only')

        def get_frame_groups(self, scan_id, reco_id):
            return []

    monkeypatch.setattr(cli, 'BrukerLoader', _FakeLoader)
    out_csv = tmp_path / 'sheet.csv'
    monkeypatch.setattr(sys, 'argv', ['pvraw', 'bids_helper', str(tmp_path / 'parent'), str(out_csv)])

    with pytest.warns(UserWarning) as record:
        cli.main()

    messages = [str(w.message) for w in record]
    assert any("VisuInstanceModality='PT'" in m and 'deferred' in m for m in messages)
    assert any('ScanID:[2] has no method file; skipping.' in m for m in messages)

    df = pd.read_csv(out_csv)
    assert list(df['ScanID']) == [1]
    assert list(df['DataType']) == ['etc']


# --------------------------------------------------------------------------- #
# Issue #38: CLI tonii -r MRS, tonii_all MRS, bids_helper MRS without 2dseq
# --------------------------------------------------------------------------- #

def test_tonii_passes_reco_id_to_get_mrs_sources(monkeypatch, tmp_path):
    source_calls = []
    save_calls = []

    class _FakeMrsStudy:
        def __init__(self, path):
            self.is_pvdataset = True
            self.subj_id = '01'
            self.study_id = '1'
            self.avail_scan_id = [7]
            self.avail_reco_id = {7: [1, 2]}
            self.study = SimpleNamespace(
                get_scan=lambda sid: SimpleNamespace(pvobj=SimpleNamespace(path=tmp_path))
            )

        def get_acqp(self, scan_id):
            return _Params({'ACQ_scan_name': 'PRESS'})

        def is_mrs(self, scan_id):
            return True

        def get_mrs_sources(self, scan_id, reco_id=None):
            source_calls.append((scan_id, reco_id))
            return {
                'primary': tmp_path / f'fid_proc_{reco_id}',
                'reference': None,
                'reco_id': reco_id or 1,
                'source_type': 'fid_proc',
            }

        def save_mrs(self, scan_id, fname, reco_id=None, is_ref=False, **kwargs):
            save_calls.append((scan_id, fname, reco_id, is_ref))

    monkeypatch.setattr(cli, 'BrukerLoader', _FakeMrsStudy)
    monkeypatch.setattr(
        sys, 'argv',
        ['pvraw', 'tonii', str(tmp_path), '-s', '7', '-r', '2', '-o', str(tmp_path / 'out')],
    )
    cli.main()

    assert source_calls == [(7, 2)]
    assert save_calls == [(7, f'{tmp_path / "out"}-07-2-PRESS', 2, False)]


def test_tonii_all_converts_mrs_scans_including_without_2dseq(monkeypatch, tmp_path):
    parent = tmp_path / 'studies'
    (parent / 'study1').mkdir(parents=True)
    save_mrs_calls = []

    class _FakeStudy:
        def __init__(self, path):
            is_root = str(path) == str(parent)
            self.is_pvdataset = not is_root
            self.subj_id = '01'
            self.session_id = '1'
            self.avail_scan_id = [7] if not is_root else []
            self.avail_reco_id = {}  # No 2dseq at all!
            self.study = SimpleNamespace(
                get_scan=lambda sid: SimpleNamespace(pvobj=SimpleNamespace(path=parent / 'study1'))
            )

        def is_mrs(self, scan_id):
            return True

        def get_mrs_sources(self, scan_id, reco_id=None):
            return {
                'primary': parent / 'study1' / '7' / 'fid',
                'reference': parent / 'study1' / '7' / 'fid.refscan',
                'reco_id': 1,
                'source_type': 'fid',
            }

        def save_mrs(self, scan_id, fname, dir='./', reco_id=None, is_ref=False, **kwargs):
            save_mrs_calls.append((scan_id, fname, dir, reco_id, is_ref))

    monkeypatch.setattr(cli, 'BrukerLoader', _FakeStudy)
    out_dir = tmp_path / 'out'
    monkeypatch.setattr(sys, 'argv', ['pvraw', 'tonii_all', str(parent), '-o', str(out_dir)])
    cli.main()

    expected_dir = str(out_dir / 'sub-01' / 'ses-1' / 'mrs')
    assert save_mrs_calls == [
        (7, 'sub-01_ses-1_07_reco-01', expected_dir, 1, False),
        (7, 'sub-01_ses-1_07_reco-01_mrsref', expected_dir, 1, True),
    ]


def test_bids_helper_reads_mrs_visu_pars_without_2dseq(monkeypatch, tmp_path):
    # Create a real on-disk pdata/1/visu_pars WITHOUT 2dseq so JCAMPDX reads it directly.
    study_dir = tmp_path / 'parent' / 'mrs_study'
    pdata1 = study_dir / '7' / 'pdata' / '1'
    pdata1.mkdir(parents=True)
    (pdata1 / 'visu_pars').write_text(
        '##TITLE=Parameter List\n'
        '##JCAMPDX=4.24\n'
        '##DATATYPE=Parameter Values\n'
        '##$VisuVersion=4\n'
        '##$VisuMrsAcquisitionType=SINGLE_VOXEL\n'
        '##$VisuMrsLocalization=PRESS\n'
        '##$VisuMrsResonantNuclei=( 1, 8 )\n'
        '<13C>\n'
        '##END=\n'
    )

    class _FakeMrsNo2dseq:
        def __init__(self, path):
            self.path = 'mrs_study'
            self.is_pvdataset = True
            self.subject = _Params({})
            self.subj_id = '01'
            self.study_id = '1'
            self.session_id = '1'
            self.avail_scan_id = [7]
            self.avail_reco_id = {}  # No 2dseq -> avail_reco_id is empty
            self.study = SimpleNamespace(
                get_scan=lambda sid: SimpleNamespace(pvobj=SimpleNamespace(path=study_dir / str(sid)))
            )

        def is_mrs(self, scan_id):
            return True

        def get_method(self, scan_id):
            # Generic method name with no nucleus -> classification and nuc MUST come from visu_pars!
            return _Params({'Method': 'User:CustomMrs'})

        def get_acqp(self, scan_id):
            return _Params({'ACQ_dim_desc': ['Spectroscopic']})

        def get_mrs_sources(self, scan_id, reco_id=None):
            return {
                'primary': pdata1 / 'fid_proc.64',
                'reference': None,
                'reco_id': 1,
                'source_type': 'fid_proc',
            }

    monkeypatch.setattr(cli, 'BrukerLoader', _FakeMrsNo2dseq)
    out_csv = tmp_path / 'mrs_sheet.csv'
    monkeypatch.setattr(sys, 'argv', ['pvraw', 'bids_helper', str(tmp_path / 'parent'), str(out_csv)])
    cli.main()

    df = pd.read_csv(out_csv)
    assert len(df) == 1
    assert df.loc[0, 'DataType'] == 'mrs'
    assert df.loc[0, 'modality'] == 'svs'
    assert df.loc[0, 'nuc'] == '13C'
    assert int(df.loc[0, 'RecoID']) == 1


def test_mrs_pdata_visu_pars_helpers_work_on_zip_archive(tmp_path):
    """Archive safety: ``scanobj.pvobj.path`` is a ``zipfile.Path`` inside .zip/.PvDatasets."""
    import zipfile

    from pvraw import BrukerLoader

    zpath = tmp_path / 'mrs_archive.zip'
    with zipfile.ZipFile(zpath, 'w') as zf:
        zf.writestr('study/7/acqp', '##TITLE=test\n##JCAMPDX=4.24\n##$ACQ_dim_desc=( 1 )\nSpectroscopic\n##END=\n')
        zf.writestr('study/7/method', '##TITLE=test\n##JCAMPDX=4.24\n##$Method=<User:CustomMrs>\n##END=\n')
        zf.writestr(
            'study/7/pdata/1/visu_pars',
            '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
            '##$VisuVersion=4\n##$VisuMrsAcquisitionType=SINGLE_VOXEL\n'
            '##$VisuMrsResonantNuclei=( 1, 8 )\n<13C>\n##END=\n',
        )
    loader = BrukerLoader(str(zpath))
    try:
        assert loader.avail_reco_id == {}
        assert cli._pdata_reco_ids(loader, 7) == [1]
        vp = cli._read_visu_pars_any(loader, 7, 1)
        assert vp is not None
        assert utils.get_value(vp, 'VisuMrsAcquisitionType') == 'SINGLE_VOXEL'
    finally:
        loader.close()

