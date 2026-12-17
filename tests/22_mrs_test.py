"""BIDS-MRS and NIfTI-MRS unit and integration tests (issue #102)."""

import json
import subprocess

import nibabel as nib
import numpy as np
import pytest

from pvraw.lib import bids, mrs


class _Params(dict):
    """Minimal parameter-file fake speaking ``get_value``'s protocol."""

    def get_parameter(self, key):
        val = self[key]
        return type('_Val', (), {'value': val, 'val_str': str(val), 'nested': val})()


# --------------------------------------------------------------------------- #
# Detection, classification, and nuclei
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(('method', 'acqp', 'visu', 'expected'), [
    ({'Method': 'Bruker:PRESS'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, True),
    ({'Method': 'Bruker:STEAM'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, True),
    ({'Method': 'Bruker:CSI'}, {'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial']}, {}, True),
    ({'Method': 'Bruker:EPSI'}, {'ACQ_dim_desc': ['Spatial', 'Spectroscopic', 'Spatial']}, {}, True),
    ({'Method': 'User:lucaCSI4'}, {'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial']}, {}, True),
    ({'Method': 'Bruker:NSPECT'}, {}, {'VisuMrsResonantNuclei': '1H'}, True),
    ({'Method': 'Bruker:FLASH'}, {'ACQ_dim_desc': ['Spatial', 'Spatial']}, {}, False),
    ({'Method': 'Bruker:RARE'}, {'ACQ_dim_desc': ['Spatial', 'Spatial']}, {}, False),
    ({'Method': 'Bruker:RfProfile'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, False),
    ({'Method': 'Bruker:B0Profile'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, False),
    # Pulseq imaging scan writes MRS_ACQ_SINGLE_VOXEL + MRS_VLT_NONE with no voxel geometry.
    ({'Method': 'User:bruker_pulseq'},
     {'ACQ_dim_desc': 'Spectroscopic'},
     {'VisuMrsAcquisitionType': 'MRS_ACQ_SINGLE_VOXEL',
      'VisuMrsLocalizationTechnique': 'MRS_VLT_NONE',
      'VisuMrsResonantNuclei': '1H'},
     False),
    # Real dSPECIAL also writes MRS_VLT_NONE, but carries voxel geometry -> must stay MRS.
    ({'Method': 'User:specialjmDWspIRnoXtt', 'PVM_VoxArrSize': [[10.0, 2.5, 4.0]]},
     {'ACQ_dim_desc': 'Spectroscopic'},
     {'VisuMrsAcquisitionType': 'MRS_ACQ_SINGLE_VOXEL',
      'VisuMrsLocalizationTechnique': 'MRS_VLT_NONE',
      'VisuMrsResonantNuclei': '1H'},
     True),
])
def test_is_mrs_scan_detection(method, acqp, visu, expected):
    assert mrs.is_mrs_scan(
        method=_Params(method), acqp=_Params(acqp), visu_pars=_Params(visu)
    ) is expected


@pytest.mark.parametrize(('method', 'acqp', 'visu', 'is_ref', 'expected'), [
    ({'Method': 'Bruker:PRESS'}, {}, {'VisuMrsAcquisitionType': 'MRS_ACQ_SINGLE_VOXEL'}, False, 'svs'),
    ({'Method': 'Bruker:PRESS'}, {}, {}, True, 'mrsref'),
    ({'Method': 'Bruker:STEAM'}, {}, {}, False, 'svs'),
    ({'Method': 'Bruker:CSI'}, {'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial']}, {}, False, 'mrsi'),
    ({'Method': 'Bruker:EPSI'}, {'ACQ_dim_desc': ['Spatial', 'Spectroscopic', 'Spatial']}, {}, False, 'mrsi'),
    ({'Method': 'Bruker:NSPECT'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, False, 'unloc'),
    ({'Method': 'Bruker:SINGLEPULSE'}, {'ACQ_dim_desc': 'Spectroscopic'}, {}, False, 'unloc'),
])
def test_classify_mrs_suffixes(method, acqp, visu, is_ref, expected):
    assert mrs.classify_mrs(
        _Params(method), _Params(acqp), _Params(visu), is_ref=is_ref
    ) == expected


@pytest.mark.parametrize(('params', 'expected'), [
    ({'VisuMrsResonantNuclei': '13C'}, '13C'),
    ({'PVM_Nucleus1': '<2H>'}, '2H'),
    ({'PVM_Nucleus1Enum': '31P'}, '31P'),
    ({'PVM_Nucleus1': '23Na'}, '23NA'),
    ({'PVM_Nucleus1': '129Xe'}, '129XE'),
    ({'PVM_Nucleus1': '7Li'}, '7LI'),
    ({'PVM_Nucleus1': '3He'}, '3HE'),
    ({}, '1H'),
])
def test_nucleus_label_extraction(params, expected):
    m = _Params({k: v for k, v in params.items() if k.startswith('PVM_')})
    vp = _Params({k: v for k, v in params.items() if k.startswith('Visu')})
    assert mrs.nucleus_label(method=m, visu_pars=vp) == expected


def test_mrs_bids_path_and_nuc_entity():
    assert bids.build_path({'subject': '01', 'nucleus': '13C'}, 'mrs', 'mrsi') == (
        'sub-01/mrs', 'sub-01_nuc-13C_mrsi'
    )
    assert bids.build_path({'subject': '01', 'session': '1'}, 'mrs', 'svs') == (
        'sub-01/ses-1/mrs', 'sub-01_ses-1_svs'
    )
    assert bids.build_path({'subject': '01'}, 'mrs', 'mrsref') == (
        'sub-01/mrs', 'sub-01_mrsref'
    )


# --------------------------------------------------------------------------- #
# Digital-filter group delay & metadata consistency
# --------------------------------------------------------------------------- #

def test_group_delay_points_priority():
    assert mrs.group_delay_points(
        method=_Params({'PVM_DigShift': 68}),
        acqp=_Params({'GRPDLY': 67.98, 'ACQ_RxFilterInfo': [[76.08, 0, 8, 19.8, 31]]}),
    ) == pytest.approx(67.98)
    # PV360 sets GRPDLY = -1 and carries the true delay in ACQ_RxFilterInfo[0][0].
    assert mrs.group_delay_points(
        method=_Params({}),
        acqp=_Params({'GRPDLY': -1, 'ACQ_RxFilterInfo': [[76.083, 0, 8, 19.8, 31]]}),
    ) == pytest.approx(76.083)
    assert mrs.group_delay_points(
        method=_Params({'PVM_DigShift': 68}),
        acqp=_Params({'GRPDLY': -1}),
    ) == pytest.approx(68.0)


def test_remove_digital_filter_delay_restores_t0():
    n = 512
    grpdly = 68.0
    t = np.arange(n, dtype=float)
    true_fid = np.exp(-t / 30.0) * np.exp(-1j * 2.0 * np.pi * 0.05 * t)
    # Delay the FID by 68 points (leading zeros, just like Bruker's FIR filter).
    delayed = np.zeros(n, dtype=np.complex128)
    delayed[int(grpdly):] = true_fid[:n - int(grpdly)]

    restored = mrs.remove_digital_filter_delay(delayed, grpdly, axis=0)
    assert restored.shape == delayed.shape
    assert int(np.argmax(np.abs(restored))) == 0
    assert np.allclose(restored[:200], true_fid[:200], atol=1e-2)
    assert np.allclose(restored[n - int(grpdly):], 0.0)


def test_build_mrs_metadata_consistency_svs_steam_and_mrsi():
    # STEAM SVS with mixing time and water suppression
    method = _Params({
        'Method': 'Bruker:STEAM',
        'PVM_Nucleus1': '1H',
        'PVM_EchoTime': 15.0,
        'PVM_RepetitionTime': 2000.0,
        'StTM': 10.0,
        'PVM_SpecSWH': 8012.82,
        'PVM_NAverages': 64,
        'PVM_WsOnOff': 'On',
        'PVM_WsMode': 'VAPOR',
        'PVM_OvsOnOff': 'On',
    })
    acqp = _Params({'SFO1': 400.322, 'ACQ_flip_angle': 90.0})
    vp = _Params({'VisuMrsChemicalShiftReference': 4.7})
    sidecar, ext = mrs.build_mrs_metadata(
        'svs', (1, 1, 1, 2048), [], np.eye(4), [2.0, 2.0, 2.0],
        method=method, acqp=acqp, visu_pars=vp,
    )
    assert sidecar['ResonantNucleus'] == ext['ResonantNucleus'] == ['1H']
    assert sidecar['SpectrometerFrequency'] == ext['SpectrometerFrequency'] == [400.322]
    assert sidecar['EchoTime'] == pytest.approx(0.015)
    assert sidecar['RepetitionTime'] == pytest.approx(2.0)
    assert sidecar['MixingTime'] == pytest.approx(0.010)
    assert sidecar['WaterSuppression'] is True
    assert sidecar['WaterSuppressionTechnique'] == 'VAPOR'
    assert sidecar['OuterVolumeSuppression'] is True
    assert sidecar['NumberOfSpectralPoints'] == 2048
    assert sidecar['NumberOfTransients'] == 64
    assert sidecar['ScanningSequence'] == 'SVS'
    assert sidecar['ChemicalShiftReference'] == pytest.approx(4.7)
    assert ext['SpecFreqChemShift'] == pytest.approx(4.7)

    # Stored repetitions multiply into NumberOfTransients (e.g. SPECIAL NA=1, NR=256 -> 256).
    special_m = _Params({
        'Method': 'User:specialjm_adiabIR',
        'PVM_Nucleus1': '23Na',
        'PVM_NAverages': 1,
        'PVM_NRepetitions': 256,
    })
    sp_sc, sp_ext = mrs.build_mrs_metadata(
        'svs', (1, 1, 1, 4096, 256), ['DIM_DYN'], np.eye(4), [2.8, 2.0, 2.0],
        method=special_m, acqp=acqp, visu_pars=_Params({'VisuMrsChemicalShiftReference': 2.7}),
    )
    assert sp_sc['NumberOfTransients'] == 256
    assert sp_sc['ResonantNucleus'] == sp_ext['ResonantNucleus'] == ['23NA']
    assert sp_sc['ChemicalShiftReference'] == pytest.approx(2.7)
    assert sp_ext['SpecFreqChemShift'] == pytest.approx(2.7)

    # Companion reference scan must force WaterSuppression = False
    ref_sc, ref_ext = mrs.build_mrs_metadata(
        'mrsref', (1, 1, 1, 2048), [], np.eye(4), [2.0, 2.0, 2.0],
        method=method, acqp=acqp, visu_pars=vp, is_ref=True,
    )
    assert ref_sc['WaterSuppression'] is False
    assert ref_ext['WaterSuppressed'] is False

    # EPSI MRSI uses EchoTime (not PVM_EchoTime echo spacing) and SpecBand (not SW_h)
    epsi_m = _Params({
        'Method': 'Bruker:EPSI',
        'PVM_Nucleus1': '1H',
        'PVM_EchoTime': 0.48,
        'EchoTime': 11.54,
        'PVM_RepetitionTime': 1500.0,
        'SpecBand': 8333.333,
        'PVM_DigSw': 200000.0,
    })
    epsi_sc, epsi_ext = mrs.build_mrs_metadata(
        'mrsi', (96, 64, 1, 256), ['DIM_DYN'], np.eye(4), [0.5, 0.5, 2.0],
        method=epsi_m, acqp=acqp,
    )
    assert epsi_sc['EchoTime'] == pytest.approx(0.01154)
    assert epsi_sc['SpectralWidth'] == pytest.approx(8333.333)
    assert epsi_sc['MatrixSize'] == [96, 64, 1]
    assert epsi_sc['EncodingTechnique'] == 'EPSI'
    assert epsi_sc['MRAcquisitionType'] == '2D'
    assert epsi_ext['dim_5'] == 'DIM_DYN'


def test_mrs_affine_svs_visumrs_and_mrsi_visucore():
    vp_svs = _Params({
        'VisuMrsLocalization': [
            [2.0, np.array([1.0, 0.0, 0.0]), np.array([1.0, 2.0, 3.0])],
            [3.0, np.array([0.0, 1.0, 0.0]), np.array([1.0, 2.0, 3.0])],
            [4.0, np.array([0.0, 0.0, 1.0]), np.array([1.0, 2.0, 3.0])],
        ],
        'VisuSubjectType': 'Biped',
        'VisuSubjectPosition': 'Head_Prone',
    })
    aff, vox = mrs.build_mrs_affine('svs', (1, 1, 1), visu_pars=vp_svs)
    assert vox == [2.0, 3.0, 4.0]
    # Biped LPS -> RAS negates X and Y, preserves Z.
    assert np.allclose(aff[:3, 3], [-1.0, -2.0, 3.0])
    assert np.allclose(np.linalg.norm(aff[:3, :3], axis=0), [2.0, 3.0, 4.0])


def test_load_mrs_data_recognizes_expno_fid_refscan_and_pv2tsdata_fallback(monkeypatch, tmp_path):
    """EXPNO fid.refscan (type='fid', subtype='refscan') shapes as 1-D mrsref,
    and pv2tsdata TopSpin ser inherits caller-supplied scan method/acqp."""
    from types import SimpleNamespace

    n = 64
    t = np.arange(n, dtype=float)
    fid = np.exp(-t / 10.0) * np.exp(1j * 0.2 * t)
    method = _Params({
        'Method': 'Bruker:STEAM',
        'PVM_Nucleus1': '1H',
        'PVM_EchoTime': 3.0,
        'PVM_RepetitionTime': 2500.0,
        'PVM_SpecSWH': 4000.0,
        'PVM_RefScanNA': 2,
        'PVM_WsOnOff': 'On',
        'PVM_WsMode': 'VAPOR',
        'PVM_VoxArrSize': np.array([[2.0, 2.0, 2.0]]),
    })
    acqp = _Params({'SFO1': 300.3, 'ACQ_dim_desc': 'Spectroscopic', 'GRPDLY': 0})

    fake_ref = SimpleNamespace(
        type='fid',
        subtype='refscan',
        dim_type=['k_space_encode_step_0'],
        data=fid,
        parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _path: fake_ref)
    ref_img, ref_sc = mrs.build_nifti_mrs(tmp_path / 'fid.refscan', is_ref=True)
    assert ref_img.shape == (1, 1, 1, n)
    assert ref_sc['WaterSuppression'] is False
    assert ref_sc['NumberOfTransients'] == 2
    assert ref_sc['SpectrometerFrequency'] == [300.3]

    fake_ser = SimpleNamespace(
        type='ser',
        subtype='',
        dim_type=['k_space_encode_step_0', 'repetition'],
        data=np.column_stack([fid, fid]),
        parameters={},  # pv2tsdata/1/ser has only acqus, not acqp/method
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _path: fake_ser)
    ser_img, ser_sc = mrs.build_nifti_mrs(tmp_path / 'ser', method=method, acqp=acqp)
    assert ser_img.shape == (1, 1, 1, n, 2)
    assert ser_sc['SpectrometerFrequency'] == [300.3]
    assert ser_sc['SpectralWidth'] == pytest.approx(4000.0)
    assert ser_sc['EchoTime'] == pytest.approx(0.003)
    assert ser_sc['WaterSuppression'] is True


def test_unlocalized_and_unknown_geometry_defaults_to_10m_and_qform_zero(monkeypatch, tmp_path):
    """Unlocalised and unknown-geometry MRS scans use 10000 mm voxels and qform/sform code 0."""
    from types import SimpleNamespace

    for sfx in ('unloc', 'svs', 'mrsi'):
        aff, vox = mrs.build_mrs_affine(sfx, (1, 1, 1), method=_Params({}), visu_pars=_Params({}))
        assert vox == [10000.0, 10000.0, 10000.0]
        assert np.allclose(aff, np.diag([10000.0, 10000.0, 10000.0, 1.0]))

    fid = np.exp(-np.arange(64) / 10.0) * np.exp(1j * 0.1 * np.arange(64))
    acqp = _Params({'SFO1': 300.3, 'ACQ_dim_desc': 'Spectroscopic', 'GRPDLY': 0, 'SW_h': 4000.0, 'NA': 8, 'NR': 3})
    method = _Params({'Method': 'Bruker:NSPECT'})
    fake_unloc = SimpleNamespace(
        type='fid', subtype='', dim_type=['k_space_encode_step_0'],
        data=fid, parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _path: fake_unloc)
    img, sc = mrs.build_nifti_mrs(tmp_path / 'fid')
    assert np.allclose(img.header.get_zooms()[:3], [10000.0, 10000.0, 10000.0])
    assert int(img.header['qform_code']) == 0
    assert int(img.header['sform_code']) == 0
    assert 'AcquisitionVoxelSize' not in sc
    assert sc['NumberOfTransients'] == 24


def test_real_fid_refscan_warns_or_loads_without_mock(tmp_path):
    """Exercise find_mrs_sources against a real fid + fid.refscan on disk (no Dataset mock)."""
    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    scan_dir = tmp_path / '9'
    scan_dir.mkdir()
    (scan_dir / 'acqp').write_text(
        jcamp
        + '##$ACQ_dim=1\n'
        + '##$ACQ_dim_desc=( 1 )\nSpectroscopic\n'
        + '##$ACQ_size=( 1 )\n128\n'
        + '##$NI=1\n'
        + '##$NR=1\n'
        + '##$BYTORDA=little\n'
        + '##$GO_raw_data_format=GO_32BIT_SGN_INT\n'
        + '##$GO_block_size=continuous\n'
        + '##$ACQ_word_size=_32_BIT\n'
        + '##$ACQ_phase_factor=1\n'
        + '##$ACQ_rare_factor=1\n'
        + '##$SW_h=4000\n'
        + '##$SFO1=300.3\n'
        + '##END=\n'
    )
    (scan_dir / 'method').write_text(
        jcamp
        + '##$Method=<Bruker:STEAM>\n'
        + '##$PVM_DigNp=64\n'
        + '##$PVM_SpecSWH=4000\n'
        + '##$PVM_VoxArrSize=( 1, 3 )\n2 2 2\n'
        + '##END=\n'
    )
    raw = np.zeros(128, dtype='<i4').tobytes()
    (scan_dir / 'fid').write_bytes(raw)
    (scan_dir / 'fid.refscan').write_bytes(raw)

    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        src = mrs.find_mrs_sources(scan_dir)
    assert src['primary'] == scan_dir / 'fid'
    if src['reference'] is None:
        # On brukerapi 0.5.0 (before isi-nmr/brukerapi-python#236), user must get a clear warning.
        assert any('fid.refscan' in str(w.message) and '#236' in str(w.message) for w in caught)
    else:
        assert src['reference'] == scan_dir / 'fid.refscan'


def test_bids_helper_warns_when_mrs_scan_has_no_loadable_source(tmp_path, monkeypatch):
    """MRS scans with no loadable binary source must emit a warning in bids_helper."""
    import sys

    from pvraw.scripts import pvraw as pvraw_cli

    jcamp = '##TITLE=Parameter List\n##JCAMPDX=4.24\n##DATATYPE=Parameter Values\n'
    study = tmp_path / 'raw' / 'study1'
    scan4 = study / '4'
    scan4.mkdir(parents=True)
    (study / 'subject').write_text(
        jcamp + '##$SUBJECT_id=( 60 )\n<s1>\n##$SUBJECT_entry=HeadFirst\n'
        '##$SUBJECT_position=Prone\n##END=\n'
    )
    (scan4 / 'acqp').write_text(
        jcamp + '##$ACQ_dim=1\n##$ACQ_dim_desc=( 1 )\nSpectroscopic\n##END=\n'
    )
    (scan4 / 'method').write_text(
        jcamp + '##$Method=<Bruker:PRESS>\n##$PVM_VoxArrSize=( 1, 3 )\n2 2 2\n##END=\n'
    )
    # Write a corrupt fid so _probe_loadable captures a concrete error reason.
    (scan4 / 'fid').write_bytes(b'corrupt')

    out_sheet = tmp_path / 'sheet'
    monkeypatch.setattr(
        sys, 'argv',
        ['pvraw', 'bids_helper', str(tmp_path / 'raw'), str(out_sheet)],
    )
    with pytest.warns(UserWarning, match=r'ScanID:\[4\].*no loadable source.*fid:'):
        pvraw_cli.main()


# --------------------------------------------------------------------------- #
# Data-dependent integration tests (auto-marked ``data`` via fixtures)
# --------------------------------------------------------------------------- #

def test_pv360_press_converts_fid_proc_and_mrsref(pv360_root, tmp_path):
    """PV360 PRESS_1H converts fid_proc.64 + fid_refscan.64 into valid BIDS-MRS."""
    press_dir = pv360_root / 'PRESS_1H'
    if not (press_dir / 'pdata' / '1' / 'fid_proc.64').is_file():
        pytest.skip('PV360 PRESS_1H fid_proc.64 unavailable')

    parent = tmp_path / 'in'
    parent.mkdir()
    (parent / 'PRESS_1H').symlink_to(press_dir.resolve())
    sheet = tmp_path / 'map'
    out = tmp_path / 'out'
    subprocess.check_call(['pvraw', 'bids_helper', str(parent), str(sheet), '-j'])
    subprocess.check_call(['pvraw', 'bids_convert', str(parent),
                           f'{sheet}.csv', '-j', f'{sheet}.json', '--output', str(out)])

    svs = next(out.rglob('mrs/*_svs.nii.gz'))
    ref = next(out.rglob('mrs/*_mrsref.nii.gz'))
    img = nib.load(str(svs))
    assert isinstance(img, nib.Nifti2Image)
    assert img.shape == (1, 1, 1, 2048)
    assert img.get_data_dtype() == np.complex64
    assert bytes(img.header['intent_name']).rstrip(b'\x00') == b'mrs_v0_9'
    assert img.header.extensions and img.header.extensions[0].get_code() == 44

    ext = json.loads(img.header.extensions[0].get_content().decode('utf-8'))
    sc = json.loads(svs.with_name(svs.name.replace('.nii.gz', '.json')).read_text())
    ref_sc = json.loads(ref.with_name(ref.name.replace('.nii.gz', '.json')).read_text())
    assert sc['ResonantNucleus'] == ext['ResonantNucleus'] == ['1H']
    assert sc['SpectrometerFrequency'] == ext['SpectrometerFrequency']
    assert sc['ReferenceSignal'].startswith('bids::') and sc['ReferenceSignal'].endswith('_mrsref.nii.gz')
    assert ref_sc['WaterSuppression'] is False


def test_pv7_mrs_suite_converts_svs_mrsi_epsi_unloc(pv7_study, tmp_path):
    """PV7 LEGO_PHANTOM converts PRESS, STEAM, CSI, EPSI, NSPECT, SINGLEPULSE, CPMG."""
    parent = tmp_path / 'in'
    parent.mkdir()
    (parent / pv7_study.name).symlink_to(pv7_study.resolve())
    sheet = tmp_path / 'map'
    out = tmp_path / 'out'
    subprocess.check_call(['pvraw', 'bids_helper', str(parent), str(sheet), '-j'])
    subprocess.check_call(['pvraw', 'bids_convert', str(parent),
                           f'{sheet}.csv', '-j', f'{sheet}.json', '--output', str(out)])

    mrs_files = sorted(out.rglob('mrs/*.nii.gz'))
    assert len(mrs_files) >= 6
    by_seq = {}
    for p in mrs_files:
        sc = json.loads(p.with_name(p.name.replace('.nii.gz', '.json')).read_text())
        by_seq[sc.get('PulseSequenceType')] = (nib.load(str(p)), sc)

    assert 'RfProfile' not in by_seq
    assert 'PRESS' in by_seq and by_seq['PRESS'][0].shape == (1, 1, 1, 2048, 4)
    assert 'STEAM' in by_seq and by_seq['STEAM'][1]['MixingTime'] == pytest.approx(0.01)
    assert 'CSI' in by_seq and by_seq['CSI'][0].shape == (32, 32, 1, 2048)
    assert 'EPSI' in by_seq and by_seq['EPSI'][0].shape == (96, 64, 1, 256)
    assert by_seq['EPSI'][1]['SpectralWidth'] == pytest.approx(8333.333333, rel=1e-4)
    assert 'NSPECT' in by_seq
