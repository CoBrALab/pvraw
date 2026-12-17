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
# Issue #39: Spatial k-space reconstruction & non-Cartesian/weighted guards
# --------------------------------------------------------------------------- #

def _make_2d_point_kspace(nx: int, ny: int, n_spec: int, x0: int, y0: int) -> np.ndarray:
    """Create Bruker spatial k-space ``(n_spec, nx, ny)`` for a point source at ``(x0, y0)``."""
    t = np.arange(n_spec, dtype=float)
    fid = np.exp(-t / 12.0) * np.exp(1j * 0.15 * t)
    img = np.zeros((n_spec, nx, ny), dtype=np.complex128)
    img[:, x0, y0] = fid
    # Inverse of _spatial_ifft(k) = fftshift(ifft2(ifftshift(k)))
    return np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(img, axes=(1, 2)), axes=(1, 2)), axes=(1, 2))


def test_mrsi_kspace_reconstruction_fid_ser_and_rawdata(monkeypatch, tmp_path):
    """Raw k-space CSI (fid, ser, rawdata) reorders PVM_EncSteps and applies spatial IFFT
    BEFORE conjugation so voxel coordinates are exact, while processed fid/ser are untouched."""
    from types import SimpleNamespace

    nx, ny, n_spec = 8, 6, 32
    x0, y0 = 2, 4  # intentionally asymmetric and non-center
    k_sorted = _make_2d_point_kspace(nx, ny, n_spec, x0, y0)

    # Centric k-space encoding order along both axes
    steps0 = np.array([0, -1, 1, -2, 2, -3, 3, -4])
    steps1 = np.array([0, -1, 1, -2, 2, -3])
    perm0 = np.argsort(np.argsort(steps0))  # maps sorted -> acquired
    perm1 = np.argsort(np.argsort(steps1))
    k_acq = k_sorted[:, perm0, :][:, :, perm1]

    method = _Params({
        'Method': 'Bruker:CSI',
        'PVM_Matrix': np.array([nx, ny]),
        'PVM_EncSteps0': steps0,
        'PVM_EncSteps1': steps1,
        'PVM_SpecSWH': 2000.0,
        'PVM_EchoTime': 10.0,
    })
    acqp = _Params({
        'SFO1': 400.0,
        'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial'],
        'GRPDLY': 0,
    })

    # 1. Raw k-space fid (no sibling rawdata.job0) -> reordered + spatial IFFT
    fid_path = tmp_path / 'pv5_scan' / 'fid'
    fid_path.parent.mkdir()
    fid_path.write_bytes(b'')
    fake_fid = SimpleNamespace(
        type='fid', subtype='',
        dim_type=['k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2'],
        data=k_acq,
        parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_fid)
    img, _ = mrs.build_nifti_mrs(fid_path)
    assert img.shape == (nx, ny, 1, n_spec)
    sp_norm = np.linalg.norm(np.asarray(img.dataobj)[:, :, 0, :], axis=2)
    assert np.unravel_index(int(np.argmax(sp_norm)), sp_norm.shape) == (x0, y0)
    assert sp_norm[x0, y0] > 1e4 * np.median(sp_norm)

    # 2. Processed PV6/PV7 fid WITH sibling rawdata.job0 -> NOT FFT'd again
    proc_dir = tmp_path / 'pv7_scan'
    proc_dir.mkdir()
    (proc_dir / 'fid').write_bytes(b'')
    (proc_dir / 'rawdata.job0').write_bytes(b'')
    img_space = np.zeros((n_spec, nx, ny), dtype=np.complex128)
    img_space[:, x0, y0] = 10.0
    fake_proc_fid = SimpleNamespace(
        type='fid', subtype='',
        dim_type=['k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2'],
        data=img_space,
        parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_proc_fid)
    img2, _ = mrs.build_nifti_mrs(proc_dir / 'fid')
    sp_norm2 = np.linalg.norm(np.asarray(img2.dataobj)[:, :, 0, :], axis=2)
    assert np.unravel_index(int(np.argmax(sp_norm2)), sp_norm2.shape) == (x0, y0)

    # 3. ser with RECO_ft_mode=['NO_FT', 'COMPLEX_FT', 'COMPLEX_FT'] -> spatial IFFT
    reco_k = _Params({'RECO_ft_mode': ['NO_FT', 'COMPLEX_FT', 'COMPLEX_FT']})
    fake_ser_k = SimpleNamespace(
        type='ser', subtype='', dim_type=['sample', 'indirect_1', 'indirect_2'],
        data=k_acq, parameters={'method': method, 'acqp': acqp, 'reco': reco_k},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_ser_k)
    img_sk, _ = mrs.build_nifti_mrs(tmp_path / 'ser')
    sp_sk = np.linalg.norm(np.asarray(img_sk.dataobj)[:, :, 0, :], axis=2)
    assert np.unravel_index(int(np.argmax(sp_sk)), sp_sk.shape) == (x0, y0)

    # 4. ser with RECO_ft_mode=['COMPLEX_FFT', 'NO_FT', 'NO_FT'] -> already image space
    reco_img = _Params({'RECO_ft_mode': ['COMPLEX_FFT', 'NO_FT', 'NO_FT']})
    fake_ser_img = SimpleNamespace(
        type='ser', subtype='', dim_type=['sample', 'indirect_1', 'indirect_2'],
        data=img_space, parameters={'method': method, 'acqp': acqp, 'reco': reco_img},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_ser_img)
    img_si, _ = mrs.build_nifti_mrs(tmp_path / 'ser')
    sp_si = np.linalg.norm(np.asarray(img_si.dataobj)[:, :, 0, :], axis=2)
    assert np.unravel_index(int(np.argmax(sp_si)), sp_si.shape) == (x0, y0)

    # 5. rawdata.job0 with PVM_EncGenSteps0/1 + 2 coils + RECO_transposition=2
    g0_list, g1_list, scans = [], [], []
    # Arbitrary non-linear Cartesian acquisition order
    for iy_idx, ky in enumerate(steps1):
        for ix_idx, kx in enumerate(steps0):
            g0_list.append(int(kx))
            g1_list.append(int(ky))
            scans.append(k_acq[:, ix_idx, iy_idx])
    raw_scans = np.stack(scans, axis=-1)  # (n_spec, nx*ny)
    raw_2ch = np.stack([raw_scans, 2.0 * raw_scans], axis=1)  # (n_spec, 2, nx*ny)
    method_gen = _Params({
        'Method': 'Bruker:CSI',
        'PVM_Matrix': np.array([nx, ny]),
        'PVM_EncGenSteps0': np.array(g0_list),
        'PVM_EncGenSteps1': np.array(g1_list),
        'PVM_SpecSWH': 2000.0,
        'PVM_EchoTime': 10.0,
    })
    reco_t2 = _Params({'RECO_transposition': 2})
    fake_raw = SimpleNamespace(
        type='rawdata', subtype='', dim_type=['sample', 'channel', 'scan'],
        data=raw_2ch, parameters={'method': method_gen, 'acqp': acqp, 'reco': reco_t2},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_raw)
    img_raw, _ = mrs.build_nifti_mrs(tmp_path / 'rawdata.job0')
    # RECO_transposition=2 swaps X and Y -> shape (ny, nx, 1, n_spec, 2), peak at (y0, x0)
    assert img_raw.shape == (ny, nx, 1, n_spec, 2)
    ext_raw = json.loads(img_raw.header.extensions[0].get_content().decode('utf-8'))
    assert ext_raw['dim_5'] == 'DIM_COIL'
    sp_raw = np.linalg.norm(np.asarray(img_raw.dataobj)[:, :, 0, :, 0], axis=2)
    assert np.unravel_index(int(np.argmax(sp_raw)), sp_raw.shape) == (y0, x0)


@pytest.mark.parametrize(('extra_method', 'n_scan', 'match'), [
    ({'PVM_Matrix': np.array([16, 16])}, 427, 'weighted or incomplete'),
    ({'Method': 'User:SpiralCSI', 'PVM_Matrix': np.array([8, 8])}, 64, 'non-Cartesian'),
    ({'SpiralEncOrder_OnOff': 'On', 'PVM_Matrix': np.array([8, 8])}, 64, 'spiral'),
    ({'PVM_EncCS': 'Yes', 'PVM_Matrix': np.array([8, 8])}, 64, 'compressed-sensing'),
    ({'PVM_EncTotalAccel': 2.0, 'PVM_Matrix': np.array([8, 8])}, 64, 'accelerated'),
    ({'PVM_EncGenPpi': 'Yes', 'PVM_Matrix': np.array([8, 8])}, 64, 'parallel-accelerated'),
])
def test_mrsi_rawdata_refuses_weighted_or_non_cartesian(monkeypatch, tmp_path, extra_method, n_scan, match):
    """Weighted, undersampled, or non-Cartesian MRSI rawdata.job0 raises ValueError instead
    of silently writing raw k-space as image-space _mrsi."""
    from types import SimpleNamespace

    m_dict = {'Method': 'Bruker:CSI', 'PVM_SpecSWH': 2000.0, 'PVM_EchoTime': 10.0}
    m_dict.update(extra_method)
    acqp = _Params({'SFO1': 400.0, 'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial'], 'GRPDLY': 0})
    fake_raw = SimpleNamespace(
        type='rawdata', subtype='', dim_type=['sample', 'channel', 'scan'],
        data=np.zeros((16, 1, n_scan), dtype=np.complex128),
        parameters={'method': _Params(m_dict), 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_raw)
    with pytest.raises(ValueError, match=match):
        mrs.build_nifti_mrs(tmp_path / 'rawdata.job0')


def test_mrsi_epsi_bipolar_kspace_reconstruction(monkeypatch, tmp_path):
    """Bipolar multi-shot EPSI reverses odd echoes along kx (from ds.raw) and applies 2D IFFT."""
    from types import SimpleNamespace

    nx, ny, n_echoes, n_shots = 16, 8, 8, 2
    n_spec = n_echoes * n_shots
    x0, y0 = 5, 3
    # Build (nx, ny, n_spec) k-space for point source at (x0, y0)
    k_sp = np.transpose(_make_2d_point_kspace(nx, ny, n_spec, x0, y0), (1, 2, 0))
    # Split n_spec -> (n_shots, n_echoes) in F-order, then flip odd echoes as acquired by bipolar EPSI
    k_4d = k_sp.reshape((nx, ny, n_shots, n_echoes), order='F')
    # On-disk Bruker layout: (nx, n_echoes, n_shots, ny, n_ch=1) with odd echoes reversed along kx
    raw_disk = np.transpose(k_4d, (0, 3, 2, 1)).copy()
    raw_disk[:, 1::2, :, :] = raw_disk[::-1, 1::2, :, :]
    raw_disk = raw_disk[..., np.newaxis]

    method = _Params({
        'Method': 'Bruker:EPSI',
        'PVM_Matrix': np.array([nx, ny]),
        'SpecSize': n_spec,
        'PVM_EpiNShots': n_shots,
        'PVM_EpiNEchoes': n_echoes,
        'PVM_EpiReadEvenGrad': 0.18,
        'PVM_EpiReadOddGrad': -0.18,
        'SpecBand': 8333.33,
        'EchoTime': 11.5,
    })
    acqp = _Params({
        'SFO1': 400.0,
        'ACQ_dim_desc': ['Spatial', 'Spectroscopic', 'Spatial'],
        'ACQ_scan_shift': -136,
        'GRPDLY': 68.0,
    })
    fake_epsi = SimpleNamespace(
        type='fid', subtype='',
        dim_type=['k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2', 'channel'],
        data=np.zeros((nx, ny, n_spec, 1), dtype=np.complex128),  # intentionally corrupted like EPI flip
        raw=raw_disk.reshape(-1, order='F'),
        parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_epsi)
    img, sc = mrs.build_nifti_mrs(tmp_path / 'fid')
    assert img.shape == (nx, ny, 1, n_spec)
    assert sc['EncodingTechnique'] == 'EPSI'
    sp_norm = np.linalg.norm(np.asarray(img.dataobj)[:, :, 0, :], axis=2)
    assert np.unravel_index(int(np.argmax(sp_norm)), sp_norm.shape) == (x0, y0)
    assert sp_norm[x0, y0] > 1e4 * np.median(sp_norm)


# --------------------------------------------------------------------------- #
# Issue #40: SVS _svs_affine_lps (PVM_VoxelGeoCub + PV5.1/PV7-360 fallbacks)
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize('pos_name', ['Head_Prone', 'Head_Supine', 'Foot_Prone'])
def test_svs_affine_voxel_geo_cub_matches_visumrs(pos_name):
    """PVM_VoxelGeoCub transforms magnet coords to exact DICOM LPS via VISU_DICOM_PV_MATRIX @ M_pos."""
    from brukerapi.dataset import VISU_DICOM_PV_MATRIX

    theta = np.deg2rad(20.0)
    R_cub = np.array([
        [1.0, 0.0, 0.0],
        [0.0, np.cos(theta), -np.sin(theta)],
        [0.0, np.sin(theta), np.cos(theta)],
    ])
    cub_pos = np.array([1.5, -2.5, 4.0])
    sizes = [2.0, 3.0, 4.0]
    M_pos = mrs._M_POS[pos_name]

    expected_c = VISU_DICOM_PV_MATRIX @ (M_pos @ cub_pos)
    expected_R = VISU_DICOM_PV_MATRIX @ (M_pos @ R_cub.T)
    if np.linalg.det(expected_R) < 0:
        expected_R[:, 2] = -expected_R[:, 2]

    method = _Params({
        'PVM_VoxArrSize': np.array([sizes]),
        'PVM_VoxelGeoCub': [[[R_cub.ravel(), cub_pos], np.array(sizes), ['+1', '+2', '+3'], 0]],
    })
    acqp = _Params({'ACQ_patient_pos': pos_name, 'ACQ_sw_version': 'PV-360.3.5'})
    aff, vox, known = mrs._svs_affine_lps(method, None, acqp=acqp)
    assert known is True
    assert vox == sizes
    assert np.allclose(aff[:3, 3], expected_c, atol=1e-12)
    assert np.allclose(aff[:3, :3], expected_R @ np.diag(sizes), atol=1e-12)


def test_svs_affine_pv51_and_pv360_voxarr_fallbacks():
    """Without PVM_VoxelGeoCub, PV5.1 uses VISU_DICOM_PV_MATRIX @ vpos and PV7/360 uses G.T @ vpos."""
    G = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    vpos = np.array([2.0, -3.0, 5.0])
    method = _Params({
        'PVM_VoxArrSize': np.array([[2.0, 2.0, 2.0]]),
        'PVM_VoxArrPosition': np.array([vpos]),
        'PVM_VoxArrGradOrient': np.array([G]),
    })
    # PV5.1: ParaVision subject frame -> negate X and Y
    aff5, _, known5 = mrs._svs_affine_lps(method, None, acqp=_Params({'ACQ_sw_version': 'PV 5.1'}))
    assert known5 is True
    assert np.allclose(aff5[:3, 3], [-2.0, 3.0, 5.0])

    # PV360 without PVM_VoxelGeoCub: rotated RPS frame -> VISU_DICOM_PV_MATRIX @ (G.T @ vpos)
    aff360, _, known360 = mrs._svs_affine_lps(method, None, acqp=_Params({'ACQ_sw_version': 'PV-360.1.1'}))
    assert known360 is True
    expected = np.diag([-1.0, -1.0, 1.0]) @ (G.T @ vpos)
    assert np.allclose(aff360[:3, 3], expected)


# --------------------------------------------------------------------------- #
# Issue #41: Digital-filter group delay flags & TopSpin acqus
# --------------------------------------------------------------------------- #

def test_group_delay_compensation_flags_and_topspin_acqus(monkeypatch, tmp_path):
    """Negative ACQ_scan_shift, active negative ACQ_jobs[0].scanShift, explicit
    ACQ_RxFilterInfo[0][0] == 0.0, and TopSpin acqus are all handled accurately."""
    from types import SimpleNamespace

    # 1. Negative ACQ_scan_shift (CPMG / EPSI) -> 0.0 even when GRPDLY > 0
    assert mrs.group_delay_points(
        method=_Params({'PVM_DigShift': 68}),
        acqp=_Params({'ACQ_scan_shift': -136, 'GRPDLY': 67.98}),
    ) == 0.0

    # 2. PV6/PV7 8-field active job with scanShift < 0 (User:lucaCSI4) -> 0.0
    assert mrs.group_delay_points(
        method=_Params({}),
        acqp=_Params({
            'ACQ_scan_shift': 0,
            'GRPDLY': 67.98,
            'ACQ_jobs': [[1400, 1, 0, 168, 203, 3019.32, -1, 168]],
        }),
    ) == 0.0

    # 3. Inactive 8-field job (scanSize=0) must NOT suppress GRPDLY or override SpectralWidth
    inactive_acqp = _Params({
        'GRPDLY': 67.98,
        'ACQ_jobs': [[0, 1, 0, 1, 64, 100.0, -1, 0]],
    })
    assert mrs.group_delay_points(method=_Params({}), acqp=inactive_acqp) == pytest.approx(67.98)
    assert mrs._spectral_width_hz(method=_Params({}), acqp=inactive_acqp) is None

    # 4. PV360 9-field job does not treat [6] (nStoredScans) as scanShift; explicit
    #    ACQ_RxFilterInfo[0][0] == 0.0 MUST return 0.0 without falling back to PVM_DigShift.
    assert mrs.group_delay_points(
        method=_Params({'PVM_DigShift': 76}),
        acqp=_Params({
            'GRPDLY': -1,
            'ACQ_RxFilterInfo': [[0.0, 76.125, 8, 19.5, 31]],
            'ACQ_jobs': [[4096, 1, 0, 64, 101, 5000.0, 64, 1, 'job0']],
        }),
    ) == 0.0

    # 5. Standalone TopSpin acqus (no acqp/method) supplies GRPDLY, SW_h, SFO1, NUC1, DE
    n = 256
    t = np.arange(n, dtype=float)
    true_fid = np.exp(-t / 20.0) * np.exp(-1j * 0.1 * t)
    delayed = np.zeros(n, dtype=np.complex128)
    delayed[40:] = true_fid[:n - 40]
    acqus = _Params({
        'GRPDLY': 40.0,
        'SW_h': 5000.0,
        'SFO1': 400.26,
        'NUC1': '<13C>',
        'DE': 10.0,
        'NS': 16,
    })
    fake_ts = SimpleNamespace(
        type='ser', subtype='', dim_type=['sample', 'indirect_1'],
        data=delayed[:, np.newaxis],
        parameters={'acqus': acqus},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_ts)
    img, sc = mrs.build_nifti_mrs(tmp_path / 'ser')
    assert int(np.argmax(np.abs(np.asarray(img.dataobj)[0, 0, 0, :]))) == 0
    assert sc['SpectralWidth'] == pytest.approx(5000.0)
    assert sc['SpectrometerFrequency'] == [pytest.approx(400.26)]
    assert sc['ResonantNucleus'] == ['13C']
    assert sc['EchoTime'] == pytest.approx(1e-5)
    assert sc['NumberOfTransients'] == 16


# --------------------------------------------------------------------------- #
# Issue #42: MRSI _mrsi_affine_lps fallback (det<0, transposition, PV360 M_pos)
# --------------------------------------------------------------------------- #

def test_mrsi_affine_fallback_det_negative_transposition_and_pv360_mpos():
    """MRSI fallback affine enforces right-handed normal when det(G) < 0, honors
    RECO_transposition (including FOV swap), and applies M_pos for ACQ_GradientMatrix on PV360."""
    # 1. Coronal PV5.1 slice with det(G) = -1 (like mrsi_semilaser_pv51/9)
    G_neg = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    assert np.linalg.det(G_neg) == pytest.approx(-1.0)
    m_neg = _Params({
        'PVM_Fov': np.array([17.6, 17.6]),
        'PVM_SliceThick': 1.0,
        'PVM_SPackArrGradOrient': np.array([G_neg]),
        'PVM_SPackArrReadOffset': -0.1,
        'PVM_SPackArrPhase1Offset': 0.4,
        'PVM_SPackArrSliceOffset': 0.24,
    })
    aff_neg, vox_neg, known_neg = mrs._mrsi_affine_lps((8, 8, 1), m_neg, None)
    assert known_neg is True
    assert np.linalg.det(aff_neg[:3, :3]) > 0
    assert np.allclose(aff_neg[:3, 2], [0.0, 1.0, 0.0])  # right-handed completion
    assert np.allclose(aff_neg[:3, 3], [-8.7, -0.24, 9.2])
    assert vox_neg == pytest.approx([2.2, 2.2, 1.0])

    # 2. RECO_transposition=2 with non-square FOV swaps axes 0 and 1 and their FOVs
    G_cor = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    m_t2 = _Params({
        'PVM_Fov': np.array([24.0, 32.0]),
        'PVM_SliceThick': 2.0,
        'PVM_SPackArrGradOrient': np.array([G_cor]),
    })
    reco_t2 = _Params({'RECO_transposition': 2})
    # After transposition, axis 0 has phase FOV (32/8 = 4.0 mm) and axis 1 has read FOV (24/16 = 1.5 mm)
    aff_t2, vox_t2, known_t2 = mrs._mrsi_affine_lps((8, 16, 1), m_t2, None, reco=reco_t2)
    assert known_t2 is True
    assert vox_t2 == pytest.approx([4.0, 1.5, 2.0])
    assert np.allclose(aff_t2[:3, 0] / 4.0, [1.0, 0.0, 0.0])
    assert np.allclose(aff_t2[:3, 1] / 1.5, [0.0, 0.0, -1.0])
    assert np.allclose(aff_t2[:3, 2] / 2.0, [0.0, 1.0, 0.0])

    # 3. PV360 ACQ_GradientMatrix fallback (when PVM_SPackArrGradOrient absent) applies M_pos
    #    Foot_Prone: P_360 = VISU_DICOM_PV_MATRIX @ M_Foot_Prone = I
    gm_foot = np.array([[0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]])
    m_no_grad = _Params({'PVM_Fov': np.array([24.0, 24.0]), 'PVM_SliceThick': 2.0})
    acqp_360 = _Params({
        'ACQ_sw_version': 'PV-360.1.1',
        'ACQ_patient_pos': 'Foot_Prone',
        'ACQ_GradientMatrix': np.array([gm_foot]),
        'ACQ_read_offset': 0.0,
        'ACQ_phase1_offset': 0.0,
        'ACQ_slice_offset': 0.0,
    })
    aff_360, _, known_360 = mrs._mrsi_affine_lps((16, 16, 1), m_no_grad, None, reco=reco_t2, acqp=acqp_360)
    assert known_360 is True
    assert np.linalg.det(aff_360[:3, :3]) > 0
    assert np.allclose(aff_360[:3, 0] / 1.5, [1.0, 0.0, 0.0])
    assert np.allclose(aff_360[:3, 1] / 1.5, [0.0, 0.0, -1.0])
    assert np.allclose(aff_360[:3, 2] / 2.0, [0.0, 1.0, 0.0])


# --------------------------------------------------------------------------- #
# Issue #43: Multi-slice fid_proc, 3D transposition, non-square ser, metadata
# --------------------------------------------------------------------------- #

def test_reshape_multislice_fid_proc_3d_transposition_and_nonsquare_ser():
    """Reshaping supports multi-slice fid_proc.64, 3D CSI RECO_transposition, and non-square ser."""
    # (a) Multi-slice 2D CSI fid_proc.64: (N_spec, nSlices, Nx, Ny) -> (Nx, Ny, nSlices, N_spec)
    ms = np.arange(16 * 3 * 5 * 4, dtype=np.complex128).reshape((16, 3, 5, 4))
    out_ms, tags_ms = mrs._reshape_to_nifti_mrs(
        ms, 'fid_proc',
        ['k_space_encode_step_0', 'slice', 'k_space_encode_step_1', 'k_space_encode_step_2'],
        'mrsi',
        reco=_Params({'RECO_transposition': 2}),
    )
    # Transposition=2 swaps Nx(5) and Ny(4) while preserving nSlices(3) on axis 2
    assert out_ms.shape == (4, 5, 3, 16)
    assert tags_ms == []

    # Multi-slice 2D CSI with repetitions -> DIM_DYN
    ms_dyn = np.zeros((16, 3, 5, 4, 2), dtype=np.complex128)
    out_msd, tags_msd = mrs._reshape_to_nifti_mrs(
        ms_dyn, 'fid_proc',
        ['k_space_encode_step_0', 'slice', 'k_space_encode_step_1', 'k_space_encode_step_2', 'repetition'],
        'mrsi',
    )
    assert out_msd.shape == (5, 4, 3, 16, 2)
    assert tags_msd == ['DIM_DYN']

    # (b) 3D CSI RECO_transposition (both t=2 and t=3, even without visu_pars)
    csi3d = np.zeros((32, 4, 6, 8), dtype=np.complex128)
    dt3d = ['k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2', 'k_space_encode_step_3']
    out_t2, _ = mrs._reshape_to_nifti_mrs(csi3d, 'fid_proc', dt3d, 'mrsi', reco=_Params({'RECO_transposition': 2}))
    assert out_t2.shape == (6, 4, 8, 32)
    out_t3, _ = mrs._reshape_to_nifti_mrs(csi3d, 'fid_proc', dt3d, 'mrsi', reco=_Params({'RECO_transposition': 3}))
    assert out_t3.shape == (4, 8, 6, 32)

    # (c) Non-square 2D ser MRSI (14 x 12 = 168) with RECO_transposition=2
    ser_ns = np.zeros((64, 14 * 12), dtype=np.complex128)
    out_ser, tags_ser = mrs._reshape_to_nifti_mrs(
        ser_ns, 'ser', ['sample', 'indirect_1'], 'mrsi',
        method=_Params({'PVM_Matrix': np.array([14, 12])}),
        reco=_Params({'RECO_ft_mode': ['COMPLEX_FFT', 'NO_FT', 'NO_FT'], 'RECO_transposition': 2}),
    )
    assert out_ser.shape == (12, 14, 1, 64)
    assert tags_ser == []


def test_mrs_metadata_chemical_shift_serial_and_no_grid_volume_affine():
    """BIDS-MRS metadata omits bogus 0.0 ChemicalShiftOffset, omits MRSI grid VolumeAffineMatrix,
    and maps VisuSystemOrderNumber to DeviceSerialNumber instead of ManufacturersModelName."""
    # PV5.1 scan with PVM_SpecOffsetppm=0.0 and no reference ppm -> omit ChemicalShiftOffset
    sc_pv5, _ = mrs.build_mrs_metadata(
        'mrsi', (16, 16, 1, 1024), [], np.eye(4), [2.0, 2.0, 2.0],
        method=_Params({'Method': 'CSI', 'PVM_SpecOffsetppm': 0.0, 'PVM_SpecSWH': 4000.0}),
        acqp=_Params({'SFO1': 300.0, 'ACQ_station': 'BioSpec_70_20', 'ACQ_system_order_number': 'ORD-99'}),
    )
    assert 'ChemicalShiftOffset' not in sc_pv5
    assert 'VolumeAffineMatrix' not in sc_pv5
    assert sc_pv5['ManufacturersModelName'] == 'BioSpec_70_20'
    assert sc_pv5['DeviceSerialNumber'] == 'ORD-99'

    # PV360 scan with VisuSystemOrderNumber, VisuStation, PVM_FrqWorkPpm, and nonzero PVM_SpecOffsetppm
    sc_360, ext_360 = mrs.build_mrs_metadata(
        'svs', (1, 1, 1, 2048), [], np.eye(4), [2.0, 2.0, 2.0],
        method=_Params({'Method': 'Bruker:PRESS', 'PVM_FrqWorkPpm': np.array([4.7, 0.0]), 'PVM_SpecOffsetppm': -2.0}),
        acqp=_Params({'SFO1': 400.3}),
        visu_pars=_Params({'VisuSystemOrderNumber': 'SN-360-42', 'VisuStation': 'BioSpec_94_30'}),
    )
    assert sc_360['DeviceSerialNumber'] == 'SN-360-42'
    assert sc_360['ManufacturersModelName'] == 'BioSpec_94_30'
    assert sc_360['ChemicalShiftReference'] == pytest.approx(4.7)
    assert ext_360['SpecFreqChemShift'] == pytest.approx(4.7)
    assert sc_360['ChemicalShiftOffset'] == pytest.approx(2.7)


@pytest.mark.parametrize('transp', [0, 2])
@pytest.mark.parametrize('with_reco', [True, False])
def test_mrsi_odd_grid_and_reco_rotate_align_through_affine(monkeypatch, tmp_path, transp, with_reco):
    """Odd-N MRSI with nonzero FOV offset / RECO_rotate places a physical point source
    at the exact coordinate predicted by the NIfTI affine (no half-voxel or offset displacement)."""
    from types import SimpleNamespace

    from brukerapi.dataset import VISU_DICOM_PV_MATRIX

    from pvraw.api.analyzer.affine import AffineAnalyzer

    # Odd matrix sizes (15 x 13) with nonzero planned in-plane offsets (so RECO_rotate != 0.5)
    nx, ny, n_spec = 15, 13, 16
    fov_r, fov_p = 24.0, 20.0
    off_r, off_p, off_s = 3.2, -2.6, 1.5
    rot_r = 0.5 + off_r / fov_r   # 0.63333... (+2.0 voxels beyond floor(15/2)=7)
    rot_p = 0.5 + off_p / fov_p   # 0.37       (-1.69 voxels from 6.5)

    # Axial gradient orientation matrix G (rows: read, phase1, slice in PV subject frame)
    G = np.eye(3)
    read_lps, phase_lps, _normal_lps = (VISU_DICOM_PV_MATRIX @ G.T).T

    # Build the exact VisuCore geometry matching ParaVision (c0=-read, c1=-phase, transposed if transp=2)
    cols = [-read_lps, -phase_lps, np.cross(-read_lps, -phase_lps)]
    fovs = [fov_r, fov_p]
    dims = [nx, ny]
    if transp == 2:
        cols[0], cols[1] = cols[1], cols[0]
        cols[2] = np.cross(cols[0], cols[1])
        fovs = [fov_p, fov_r]
        dims = [ny, nx]
    centre_lps = VISU_DICOM_PV_MATRIX @ (G.T @ np.array([off_r, off_p, off_s]))
    origin_lps = centre_lps + read_lps * (fov_r / 2.0) + phase_lps * (fov_p / 2.0)
    visu_orient = np.column_stack(cols).T.reshape(1, 9)

    # Pick an exact target output voxel (i_tgt, j_tgt) and compute its true physical LPS coordinate
    i_tgt, j_tgt = 4, 9
    dx, dy = fovs[0] / dims[0], fovs[1] / dims[1]
    p_lps = origin_lps + cols[0] * (i_tgt * dx) + cols[1] * (j_tgt * dy)
    # Physical coordinates along read and phase gradient vectors (independent forward physics model)
    x_read = float(np.dot(p_lps, read_lps))
    x_phase = float(np.dot(p_lps, phase_lps))

    # Synthesize raw k-space directly from MRI gradient phase K[kr, kp] = exp(+2j*pi*(kr*x_r/L_r + kp*x_p/L_p))
    kr = np.arange(nx, dtype=float) - (nx // 2)  # -7 .. +7
    kp = np.arange(ny, dtype=float) - (ny // 2)  # -6 .. +6
    t = np.arange(n_spec, dtype=float)
    fid = np.exp(-t / 10.0) * np.exp(1j * 0.2 * t)
    k_grid = np.exp(2j * np.pi * (np.outer(kr, np.ones(ny)) * (x_read / fov_r)
                                  + np.outer(np.ones(nx), kp) * (x_phase / fov_p)))
    k_3d = fid[:, np.newaxis, np.newaxis] * k_grid[np.newaxis, :, :]  # (n_spec, nx, ny)
    raw_scans = k_3d.reshape(n_spec, 1, nx * ny, order='F')

    method = _Params({
        'Method': 'Bruker:CSI',
        'PVM_Matrix': np.array([nx, ny]),
        'PVM_Fov': np.array([fov_r, fov_p]),
        'PVM_SliceThick': 2.0,
        'PVM_SPackArrGradOrient': np.array([G]),
        'PVM_SPackArrReadOffset': off_r,
        'PVM_SPackArrPhase1Offset': off_p,
        'PVM_SPackArrSliceOffset': off_s,
        'PVM_EncSteps0': kr.astype(int),
        'PVM_EncSteps1': kp.astype(int),
        'PVM_SpecSWH': 2000.0,
        'PVM_EchoTime': 10.0,
    })
    acqp = _Params({
        'SFO1': 400.0,
        'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial'],
        'ACQ_patient_pos': 'Head_Prone',
        'GRPDLY': 0,
    })
    # When testing without reco, only transp=0 matches (transposition itself lives in reco)
    reco_obj = _Params({
        'RECO_rotate': np.array([[0.5], [rot_r], [rot_p]]),
        'RECO_transposition': transp,
    }) if with_reco else (_Params({'RECO_transposition': transp}) if transp else None)
    visu_pars = _Params({
        'VisuCoreOrientation': visu_orient,
        'VisuCorePosition': origin_lps.reshape(1, 3),
        'VisuCoreExtent': np.array([10.0, fovs[0], fovs[1]]),
        'VisuCoreDimDesc': ['spectroscopic', 'spatial', 'spatial'],
        'VisuCoreFrameThickness': 2.0,
        'VisuSubjectPosition': 'Head_Prone',
        'VisuSubjectType': 'Quadruped',
    })

    fake_raw = SimpleNamespace(
        type='rawdata', subtype='', dim_type=['sample', 'channel', 'scan'],
        data=raw_scans, parameters={'method': method, 'acqp': acqp},
    )
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: fake_raw)
    img, _ = mrs.build_nifti_mrs(
        tmp_path / 'rawdata.job0', reco=reco_obj, visu_pars=visu_pars,
    )
    assert img.shape == (dims[0], dims[1], 1, n_spec)

    # Peak must land squarely on (i_tgt, j_tgt) with Kronecker-delta contrast
    sp_norm = np.linalg.norm(np.asarray(img.dataobj)[:, :, 0, :], axis=2)
    peak_i, peak_j = np.unravel_index(int(np.argmax(sp_norm)), sp_norm.shape)
    assert (peak_i, peak_j) == (i_tgt, j_tgt)
    assert sp_norm[peak_i, peak_j] > 1e4 * np.median(sp_norm)

    # Confirm the reconstructed voxel coordinate maps through the NIfTI affine to p_ras
    expected_aff_ras = AffineAnalyzer._correct_orientation(
        np.block([[np.eye(3), p_lps.reshape(3, 1)], [np.zeros((1, 3)), np.ones((1, 1))]]),
        'Head_Prone', 'Quadruped', None,
    )
    expected_p_ras = expected_aff_ras[:3, 3]
    actual_p_ras = (img.affine @ np.array([peak_i, peak_j, 0.0, 1.0]))[:3]
    assert np.allclose(actual_p_ras, expected_p_ras, atol=1e-9)


def test_load_mrs_data_lazy_raw_and_epsi_error_propagation(monkeypatch, tmp_path):
    """Non-EPSI fid scans must not read ds.raw; EPSI ds.raw failures must not be swallowed."""
    class _GuardRawFid:
        type = 'fid'
        subtype = ''
        dim_type = ('k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2')

        def __init__(self, data, params):
            self.data = data
            self.parameters = params

        @property
        def raw(self):
            raise AssertionError('ds.raw must not be accessed for non-EPSI fid')

    method_csi = _Params({
        'Method': 'Bruker:CSI',
        'PVM_Matrix': np.array([4, 4]),
        'PVM_SpecSWH': 2000.0,
    })
    acqp_csi = _Params({
        'SFO1': 400.0,
        'ACQ_dim_desc': ['Spectroscopic', 'Spatial', 'Spatial'],
        'GRPDLY': 0,
    })
    fid_path = tmp_path / 'csi' / 'fid'
    fid_path.parent.mkdir()
    fid_path.write_bytes(b'')
    guard_ds = _GuardRawFid(np.ones((16, 4, 4), dtype=np.complex128), {'method': method_csi, 'acqp': acqp_csi})
    monkeypatch.setattr(mrs, 'Dataset', lambda _p: guard_ds)
    data, tags, _ = mrs.load_mrs_data(fid_path)
    assert data.shape == (4, 4, 1, 16)
    assert tags == []

    # EPSI fid whose ds.raw raises must surface the exception instead of falling back to ds.data.
    class _BrokenEpsiFid:
        type = 'fid'
        subtype = ''
        dim_type = ('k_space_encode_step_0', 'k_space_encode_step_1', 'k_space_encode_step_2', 'channel')

        def __init__(self):
            self.data = np.zeros((8, 4, 16, 1), dtype=np.complex128)
            self.parameters = {
                'method': _Params({
                    'Method': 'Bruker:EPSI',
                    'PVM_Matrix': np.array([8, 4]),
                    'SpecSize': 16,
                    'PVM_EpiNShots': 2,
                    'PVM_EpiNEchoes': 8,
                    'PVM_EpiReadEvenGrad': 0.18,
                    'PVM_EpiReadOddGrad': -0.18,
                }),
                'acqp': _Params({
                    'SFO1': 400.0,
                    'ACQ_dim_desc': ['Spatial', 'Spectroscopic', 'Spatial'],
                    'ACQ_scan_shift': -136,
                    'GRPDLY': 68.0,
                }),
            }

        @property
        def raw(self):
            raise RuntimeError('corrupt EPSI raw stream')

    monkeypatch.setattr(mrs, 'Dataset', lambda _p: _BrokenEpsiFid())
    with pytest.raises(RuntimeError, match='corrupt EPSI raw stream'):
        mrs.load_mrs_data(tmp_path / 'epsi_fid')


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
