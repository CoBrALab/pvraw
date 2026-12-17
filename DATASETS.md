# Datasets

Publicly available Bruker/ParaVision datasets used with **pvraw** — in the
automated test suite and/or for manual validation during development. For a broader
community index of Bruker ParaVision pulse sequences, software readers, and reference
datasets (364 curated entries), see
[CoBrALab/bruker-catalogue](https://github.com/CoBrALab/bruker-catalogue).

None of the raw data is committed to this repository. The test suite fetches what
it needs from public sources at runtime (see `tests/conftest.py`), and any locally
cached validation data lives under the git-ignored `resources/testdata/` directory.

> **Licensing:** always check each dataset's own license before redistributing or
> using it commercially. Where a restriction is known it is noted below; where it
> is blank, consult the source. pvraw does not re-host any of this data.

## Used by the test suite

The `tests/conftest.py` fixtures fetch the phantom studies on demand (cached under
`$PVRAW_TEST_DATA_DIR`; `data`-marked tests skip if the source is unreachable).

| Dataset | ParaVision | Source | Notes |
|---|---|---|---|
| `0.2H2` | PV5.1 | [zenodo.org/records/4048286](https://zenodo.org/records/4048286) (`0.2H2.zip`) | Multi-sequence phantom study, 32 experiments. `h2_study` fixture. |
| `lego_phantom` | PV6.0.1 | [zenodo.org/records/4048253](https://zenodo.org/records/4048253) (`20200612_094625_lego_phantom_3_1_2.zip`) | Multi-sequence phantom study, 45 experiments. `lego_study` fixture; also the loader↔API parity and handle-leak tests. |
| `LEGO_PHANTOM_API_TEST` | PV7.0.0 | [zenodo.org/records/4522220](https://zenodo.org/records/4522220) (`20210128_122257_LEGO_PHANTOM_API_TEST_1_1.zip`, 618 MB) | Multi-sequence phantom study, 39 experiments (B1Map, CPMG, CSI, DESS, FLASH, RARE, EPI, UTE, …). `pv7_study` fixture; also `dataset[2]` in the loader sweep. Converts cleanly through pvraw: **30 image scans → NIfTI, 12 spectroscopic rejected cleanly, 0 failures**. Notes: PV7.0.0 uses `VisuVersion=3` (same as PV6); adds a `pdata/*/pvmeta` JCAMP file; the `fid.npz` files are NumPy arrays added by the BrukerAPI project, not native Bruker. |
| `PV360_StdData` | PV360 v3.6 | [github.com/cecilyen/PV360_StdData](https://github.com/cecilyen/PV360_StdData) (git-LFS) | Loose scan collection (no `subject` file). `pv360_root` fixture; standalone-scan and non-PvDataset tests. |
| `brkraw-dataset` (UNC) | PV5.1, PV6.0.1 | [github.com/BrkRaw/brkraw-dataset](https://github.com/BrkRaw/brkraw-dataset) (git-LFS) | BrkRaw's own example data: `PV5.1/UNC_PV5.1_BOLD-EPI_TurboRARE.zip`, `PV6.0.1/UNC_PV6.0.1_FLASH_TurboRARE_EPI.zip`. Cloned to `testdata/brkraw-dataset/` — both zips convert cleanly in the full sweep. |

`0.2H2`, `lego_phantom` and `LEGO_PHANTOM_API_TEST` are the
[BrukerAPI](https://github.com/isi-nmr/brukerapi-python) project's public test data. The
consolidated record [zenodo.org/records/4522220](https://zenodo.org/records/4522220) bundles all
three (`0.2H2.zip` PV5.1, `20200612_..._lego_phantom_...zip` PV6.0.1, and the
`20210128_..._LEGO_PHANTOM_API_TEST_...zip` PV7.0.0 study); the PV5.1/PV6.0.1 studies are also
available as the standalone records 4048286 / 4048253 used by the older fixtures.

## Used for local validation (git-ignored `resources/testdata/`)

Public datasets pulled locally to develop or verify a change; not part of CI.

| Dataset | ParaVision | Source | License | Notes |
|---|---|---|---|---|
| `bruker2nifti_qa` | PV5/6 | [gitlab.com/naveau/bruker2nifti_qa](https://gitlab.com/naveau/bruker2nifti_qa) (git-LFS) | see repo | Materialized at `testdata/bruker2nifti_qa/` (~340 MB LFS): 4 studies — Cyceron_DWI, Cyceron_MultiEcho, McGill_Orientation (×2). Source of the `cyceron_*` header stubs in `pv6/headers/`. Converts in the full sweep; a couple of derived DWI reconstructions fail on a missing `VisuAcqGradEncoding`. |
| MRIReco.jl test data | PV6.0.1 + PV360 V3.4 | [media.tuhh.de/ibi/mrireco/MRIRecoTestData.tar.gz](http://media.tuhh.de/ibi/mrireco/MRIRecoTestData.tar.gz) (also [zenodo.org/records/24178207](https://zenodo.org/records/24178207)) | CC-BY-4.0 | Bruker scans: 2D/3D FLASH, 2D RARE, 3D UTE (radial + traj), PV360 CS FLASH. Surfaced/validated the headerless-`2dseq`, single-slice→3D, per-reco-params, and handle-leak fixes. |
| Aswendt GFAP PT 4wks | PV6.0.1 | [gin.g-node.org/Aswendt_Lab/2021_Aswendt_GFAP_PT_4wks](https://gin.g-node.org/Aswendt_Lab/2021_Aswendt_GFAP_PT_4wks) — DOI [10.12751/g-node.yzjhz3](https://doi.gin.g-node.org/10.12751/g-node.yzjhz3) | **CC BY-NC-SA 4.0** | Longitudinal mouse stroke study (raw Bruker + processed NIfTI), 82 GiB total via git-annex. One study pulled via GIN `/raw/` for validation; exposed the dangling-symlink `_fetch_dir` crash. NonCommercial → not suitable as a CI fixture. |
| `pvconv` legacy examples | PV2.1.1 + PV5.1 | [github.com/matthew-brett/pvconv](https://github.com/matthew-brett/pvconv) (`eg/`) | BSD / Artistic | 5 **big-endian** PV2.1.1 scans (`sample.001`: `BYTORDA=big`, `RECO_byte_order=bigEndian`, `PR_STA[15]=1`, `##ORIGIN= Bruker Medizintechnik GMBH`, `imnd` coexisting with PVM `method`, numeric `d3proc` `DATTYPE=3`/`SEQTYPE=0`, stubbed 0-byte `2dseq`) plus 1 PV5.1 scan (`BadBanana_01`). |
| ITK Bruker test data | PV3.0.1 + PV5.1/6.0 | [github.com/InsightSoftwareConsortium/ITK](https://github.com/InsightSoftwareConsortium/ITK) (`Testing/Data/Input/DCB120604.t61`) | Apache-2.0 | Legacy **PV3.0.1** `imnd` (`MSME_TOMO`) with real `2dseq`, no `visu_pars`, symbolic `d3proc` (`DATTYPE=ip_short`, `SEQTYPE=slices`), `SUBJECT_version_nr=2`, little-endian. |
| `dicomifier` test dataset | PV5.1 + PV6.0.1 | [github.com/fli-iam/dicomifier-data](https://github.com/fli-iam/dicomifier-data) & [ICube Nextcloud](https://iris.icube.unistra.fr/nextcloud/s/qGD3XgXoLbF9D8w) (~3.8 GB) | CeCILL-B | 20 PV5.1 + 43 PV6.0.1 scans (`FAIR_RARE`, `DtiStandard`, `DtiEpi`, `RAREVTR`, `FieldMap`, plus 4 unacquired scans lacking `ACQ_sw_version`) with reference DICOM/NIfTI conversions. |
| `acidoCEST_MRI_Matlab` | PV6.0.1 | [github.com/CAMEL-MartyPagel/acidoCEST_MRI_Matlab](https://github.com/CAMEL-MartyPagel/acidoCEST_MRI_Matlab) (`Example Data/`) | see repo | 62 MB PV6.0.1 CEST study (`cestFISP_Pagel5`, RARE, FLASH). |
| `CheShImP` example data | PV360 3.4 | [github.com/DavidGomezCabeza/CheShImP](https://github.com/DavidGomezCabeza/CheShImP) (`ExampleData/`, DOI [10.34810/data2815](https://dataverse.csuc.cat/citation?persistentId=doi:10.34810/data2815)) | CC0-1.0 | 261 MB **PV360 3.4** (`VisuVersion=7`, `Head_Supine`, 15-field `ACQ_ScanPipeJobSettings`, `SW_h=0`): 2D `ProtonLocaliser` + CSI with `fid_proc.64` and multi-RF-channel `ACQ_ReceiverSelectPerChan`. |
| `MRS4Brain` demo data | PV360 1.1 / 3.3 / 3.5 | [github.com/MRS4Brain/MRS4Brain-toolbox](https://github.com/MRS4Brain/MRS4Brain-toolbox) (`Demo/`, [zenodo.org/records/19469077](https://zenodo.org/records/19469077)) | CC-BY-4.0 | 2.0 GB **PV360 1.1** (`VisuVersion=4`, 13-field `ACQ_ScanPipeJobSettings`, **`Foot_Prone`** 2D RARE & 3D CSI), **PV360 3.3** (`VisuVersion=6`, 15-field, **`Foot_Prone`** dSPECIAL DWS), and **PV360 3.5** (`VisuVersion=8`, 16-field, SPECIAL SVS & MRSI); includes `rawdata.Navigator`, `fid_proc.64`, `fid_refscan.64`, and `pv2tsdata/<procno>/` (`DTYPA=2` & `DTYPA=0`). |
| Torino Fat-Correction CEST | PV360 1.1 | [github.com/cim-unito/Fat-Correction](https://github.com/cim-unito/Fat-Correction) | not stated | 33 MB (2 zipped 7 T PV360 1.1 CEST studies, 22 scans, `Head_Supine`, `SUBJECT_version_nr=3`, `VisuVersion=4`, plain `pulseprogram`, EXPNO `visu_pars`, and a complete `900001/` `B0Map-ADJ_B0MAP` adjustment EXPNO). |
| Yale SLIM ²H DMI fixture | PV6.0 | [osf.io/64qzy](https://osf.io/64qzy/) (`DataFigure04.zip`, 17.6 MB) | not stated | 4 T PV6.0 3D ¹H FLASH + 3D ²H DMI (`acqp`, `method`, `fid`, plus SLIM `fidorig`/`fidslim`). |
| Yale BioImage Suite Web fixture | PV6.0.1 | [github.com/bioimagesuiteweb/test](https://github.com/bioimagesuiteweb/test) (`testdata/bruker_exp`) | not stated | Compact 11.7 T PV6.0.1 MSME (`TmDOTP`) regression fixture with gold-standard converted NIfTI/JSON outputs. |
| Montrazi DMI CSI-SSFP | PV6.0.1 | [github.com/montrazi/pro_DMI_SSFP_RK_SK_SpecRecon](https://github.com/montrazi/pro_DMI_SSFP_RK_SK_SpecRecon) (1.1 GB) | not stated | 57 PV6.0.1 `Head_Prone` ²H CSI-SSFP mouse tumor/pancreas scans. |
| `cmwalker/BrukerDemo` | PV6.0.1 | [github.com/cmwalker/BrukerDemo](https://github.com/cmwalker/BrukerDemo) (`DemoData/`) | not stated | 1.9 MB 7 T PV6.0.1 (`Head_Prone`) `FLASH` + `RARE` demo studies (2/2 NIfTI ok; 0 BIDS errors). |
| `MouseCMRO2` (JHU) | PV6.0.1 | [github.com/zyliamwei/MouseCMRO2](https://github.com/zyliamwei/MouseCMRO2) (DOI [10.1016/j.mex.2025.103175](https://doi.org/10.1016/j.mex.2025.103175)) | MIT | 32 MB 11.7 T PV6.0.1 (`Head_Supine`) 4 standalone scans: 3 `Bruker:FLOWMAP` PC-MRI CBF + 1 `User:trustEPI` TRUST OEF (4/4 NIfTI ok). |
| Cardiac Radial FLASH CEST (UCB) | PV6.0.1 | [figshare.com/articles/dataset/26112346](https://figshare.com/articles/dataset/Sample_dataset_associated_with_the_manuscript_Ungated_plug-and-play_preclinical_cardiac_CEST-MRI_using_radial_FLASH_with_segmented_saturation_/26112346) (DOI [10.6084/m9.figshare.26112346.v1](https://doi.org/10.6084/m9.figshare.26112346.v1)) | CC-BY-4.0 | 2.5 GB extracted (1.13 GB zip) 7 T PV6.0.1 (`Head_Prone`) ECG-gated & ungated radial FLASH cardiac CEST (`User:cestsegCSUTE`; 5/5 NIfTI ok, 0 BIDS errors). |
| Aswendt AIDAqc (`testdata_AIDA`) | PV6.0.1 | [gin.g-node.org/Aswendt_Lab/testdata_AIDA](https://gin.g-node.org/Aswendt_Lab/testdata_AIDA) | **CC BY-NC-SA 4.0** | 9.4 T PV6.0.1 (`Head_Supine`) multi-modal mouse stroke studies (`FLASH`, `RARE`, `EPI`, `DtiEpi`, `FieldMap`, `PRESS`; 10.2 GB total via git-annex). Two complete studies (`SP_T1_13_1_1_5_20180507_093812`, `SP_T1_2_3_1_6_20171220_151213`; 1.85 GB) pulled via GIN `/raw/`; 14/14 image scans with `2dseq` convert (`SP_T1_13_1_1_5_20180507_093812` expno 20 `DtiEpi` has no `2dseq`), and with #145–#147 `PRESS` → BIDS `mrs/svs`, `DtiEpi` → `dwi/` with unit-norm `.bvec`, standalone-Hz `FieldMap` → `sourcedata/`, 0 BIDS validator errors. NonCommercial → not suitable as a CI fixture. |
| `HEAP-METRIC` CSF flow | PV6.0.1 | [github.com/ZhifengLiangLab/HEAP-METRIC](https://github.com/ZhifengLiangLab/HEAP-METRIC) (`PulseSequence/Example`) | not stated | 359 MB 9.4 T PV6.0.1 (`Head_Supine`) 4 standalone phase-contrast CSF flow scans: 3 Hadamard multi-band (`Method`: `User:pcHeapMetric`, `PULPROG`: `pcHeapMetric.ppg`; `ACQ_method` / `VisuAcqSequenceName`: `User:mbFLOWMAPVer02`) + 1 cine (`User:navFLOWMAP`); 4/4 NIfTI ok. |
| `PINNCEST` 3 T CEST | PV6.0.1 | [github.com/Lillian-kawally/PINNCEST](https://github.com/Lillian-kawally/PINNCEST) (`scan data/`) | MIT | 212 MB **3.0 T** PV6.0.1 (`Head_Supine`) phantom (`crbsa_116`) + in vivo mouse (`mouse_334`): 26 scans / 30 recos (`FLASH`, `FieldMap`, `MSME`, `RARE`, `RAREVTR`, `STEAM`, `User:cestRARE`; `VisuCreatorVersion='6.0.1;6.0.1'`); 29/29 image recos convert, 156 BIDS NIfTIs, 0 BIDS errors. |
| Arizona acidoCEST pH (`Imaging_of_pH`) | PV5.1 | [github.com/JCardenasRdz/Machine-Learning-4-MRI](https://github.com/JCardenasRdz/Machine-Learning-4-MRI) (`Imaging_of_pH/`) | MIT | 2.0 GB 7 T **PV5.1** (`VisuVersion=1`, `Head_Supine`) multi-agent pH phantoms (Salicylic Acid, Isovue, Oxilan; 27 studies, 85 scans total, `MSME`, `RAREVTR`, `cESTFISP_dualpower`); 59/59 numeric-EXPNO scans convert (26 user-renamed non-numeric EXPNO dirs: 24 `CEST_*uT`/`PCR_local` across the 3 `PBS` folders, plus `pH7.19/CEST__` and `pH8.00/1_20170401_bad`), 0 BIDS errors. |
| `spec2nii_test_data` (`bruker/`) | PV6.0.1, PV360 1.1 / 3.5 | [git.fmrib.ox.ac.uk/wclarke/spec2nii_test_data](https://git.fmrib.ox.ac.uk/wclarke/spec2nii_test_data) (`bruker/`, git-LFS) | not stated | 154 MB (473 files) multi-version MRS/MRSI fixtures (`PV-6.0.1`, `PV-360.1.1`, `PV-360.3.5`; `STEAM`, `CSI`, `User:mt_MEGA_sLASER_V35`, `User:cl_STELASER_PA_35`, `FLASH`, `RARE`, `UTE`, with `fid`, `ser`, `fid.refscan`, `fid_proc.64`, `rawdata.job0`, `rawdata.Navigator`). All 9 image scans that have a `2dseq` convert cleanly (PV-6.0.1 expno 7 `UTE` has no `2dseq`), and with #147 all 9 MRS/MRSI scans convert cleanly (0 BIDS 1.11.2 validator errors; PV6.0.1 CSI `fid` matches `2dseq` at r = +0.99996); surfaced and validated `fid.refscan` reader support in `brukerapi` ([isi-nmr/brukerapi-python#236](https://github.com/isi-nmr/brukerapi-python/pull/236)) for companion `_mrsref` export. |
| PCI Standard Datasets | PV360 3.5 / 3.6 / 3.7 | Bruker download table ([login-gated page](https://www.bruker.com/protected/en/services/communities/pci-community/paravision-versions/paravision-standard-datasets.html); forum thread [988](https://pci-community.com/t/standard-datasets-for-pv360-3-5-3-6/988)) | **Bruker login; NOT re-hostable** — Bruker legal has not approved public mirroring ("please refrain from uploading the data to other servers") | 37 datasets on an ex-vivo mouse-head phantom (10 for 3.5, 13 for 3.6, 14 for 3.7): FLASH 2D/3D/iso, RARE T1/T2, MSME, MGE (positive & all echoes), EPI, DTI (30-dir, single & multi-shell), 3D UTE, PRESS. Downloaded to git-ignored `testdata/bruker_pv360_standard/` (7.4 GB with extracted trees). The 35 original datasets convert and surfaced the single-slice ISA parametric-map affine bug (#31); the 2 newer PV360 3.7 3D FLASH datasets (`2_T1_FLASH_3D`, `14_T1_FLASH_3D_iso`, both with `Elliptical Encoding: Active` and `pdata/2` `OrthoReformating` via `recoNet`) convert cleanly on `pdata/1` and surfaced two new `pvraw` bugs on 3D multi-slice-package `pdata/2` (4D `(X,Y,1,Z)` shape mis-assembly and cross-reco `IndexError` cache leak). |

> Local, non-public acquisitions under `resources/testdata/` — `pv6/full/mch_dev_022` and
> `new-orientation/` (CIC phantom / plantest studies) — are intentionally omitted:
> they have no public source.

### Raw ParaVision datasets from Zenodo (conversion-sweep coverage)

Public **raw** Bruker/ParaVision datasets found by querying the
[Zenodo REST API](https://developers.zenodo.org/) for ParaVision / preclinical-MRI
raw data (filtering out the far more numerous Bruker NMR, crystallography and
mass-spec records, and the many "Bruker MRI" records that only ship *derived*
NIfTI/MINC). Downloaded under the git-ignored `resources/testdata/zenodo/<slug>/`
and run through the full NIfTI + BIDS conversion sweep (`tools/sweep_nifti.py`,
`tools/sweep_bids.py`). Together they extend coverage to mouse/rat/**lemur**,
fields from 7T to 9.4T, PV5.1/6.0/6.0.1/7.0.0, and acquisition types (opto-fMRI,
multishell DWI, DCE, CSI, quantitative T2/DTI maps) well beyond the phantom
fixtures. The sweep surfaced several conversion bugs, each fixed in its own PR.

| Dataset | ParaVision | Source (Zenodo) | License | Conversion notes |
|---|---|---|---|---|
| SAMRI test data | PV6.0 | [3823441](https://zenodo.org/records/3823441) (`samri_bindata-0.4.tar.xz`, 2.3 GB) | CC-BY-4.0 | Mouse, rat & **lemur**; BOLD / seEPI / geEPI / TurboRARE. 45 image scans, all convert. Surfaced the `SoftwareVersions` sidecar-schema flag (fixed in #42). |
| DHMC opto-fMRI | PV6.0.1 | [13688071](https://zenodo.org/records/13688071) (`dhmcps_brudata-0.1.tar.xz`, 385 MB) | CC-BY-4.0 | Explicit "raw Bruker ParaVision" opto-fMRI pilot; ~20 sessions (phantoms + FC000x). 180 scans, all convert cleanly. |
| Optic-pathway dMRI | PV6.0.1 | [8120834](https://zenodo.org/records/8120834) (`mouse02`+`mouse09.tar.gz`, 2 of 18 mice) | not stated | 7T multishell DWI EPI (60-dir, b∈{250,1000,2250,4000}) + 100µm FLASH T1. Surfaced the method-less-scan `bids_helper` KeyError (`mouse09/followup` scan 4, fixed in #39). |
| Rat stroke T2 (SAHA) | PV5.1 (7T) | [20933774](https://zenodo.org/records/20933774) (zip, 1.6 GB) | CC-BY-4.0 | 24 SHR-rat sessions, quantitative T2. Raw T2 (reco 1) converts; the 24 derived T2 maps (reco 2) surfaced the `FG_ISA` derived-recon parser bug (fixed in #37). |
| DCE-MRI FUS BBB | PV7.0.0 (9.4T) | [13683103](https://zenodo.org/records/13683103) (`ISIBrno_FUS_DCEMRI_v2.zip`, 4.1 GB) | CC-BY-4.0 | 3D FLASH GASOS DCE + IRLL, 11 mouse studies (63 scans). All convert cleanly. |
| HP ¹³C static CSI | PV7.0.0 (7T) | [20429962](https://zenodo.org/records/20429962) (zip, 29 MB) | CC-BY-4.0 | Hyperpolarized ¹³C-pyruvate mouse abdomen. Image scans convert; CSI spectroscopic frames cleanly rejected (no crash). |
| Operando thermocell | PV6-era | [5565584](https://zenodo.org/records/5565584) (zip, 260 MB) | CC-BY-4.0 | Electrochemical-cell MRI (temperature/redox maps), 939 scans, 934 convert. 5 empty reconstructions (all-zero-byte pdata) surfaced the `visu_pars`-is-list crash (fixed in #40). |
| MP2RAGE CS 360 (`a_MP2RAGE_CS_360`) | PV360 3.5 | [16413108](https://zenodo.org/records/16413108) (627 MB) | CC-BY-4.0 | 3D MP2RAGE compressed-sensing + fully sampled scans (`Head_Supine`, `VisuVersion=8`, 16-field `ACQ_ScanPipeJobSettings`, `PVM_EncCS*`). Companion data for `CRMSB/SEQ_BRUKER_a_MP2RAGE_CS_360`. |
| Pulseq on Bruker | PV360 3.5 | [22976086](https://zenodo.org/records/22976086) (280 MB) | CC-BY-4.0 | PV360 3.5 Pulseq radial golden/uniform, Cartesian, and 3D MP2RAGE raw scans with `pulseq_exp.seq`/`ppg`, `*.mrd`, `grad.input`/`output`, and `precom.output`. |
| MRSI semiLASER (PV5.1) | PV5.1 | [18461488](https://zenodo.org/records/18461488) (`zoo220623.eB3.zip`, 195 MB) | CC-BY-4.0 | Spectroscopic (non-image): PV5.1 MRSI semiLASER, CSI-PRESS, Fastmap, and TopSpin `ser`/`acqu*`/`proc*`/`outd` alongside single-FID reference `fid` files. |
| CRMSB Subspace MESE | PV6.0.1 | [10610639](https://zenodo.org/records/10610639) (`20230317_085834_AT_MSME_CS_44_1_1.zip`, 236 MB) | CC-BY-4.0 | 3D MESE T2-mapping raw Bruker dataset (`Head_Prone`, PV6.0.1). |
| CRMSB MP2RAGE-CS (standalone) | PV360 3.5 | [14046657](https://zenodo.org/records/14046657) (`data.zip`, 130 MB / 165 MB extracted) | CC-BY-4.0 | 7 T PV360 3.5 (`VisuVersion=8`, `Head_Supine`) 2 standalone 3D `User:a_MP2RAGE_CS_360` scans (`MP2RAGE_CS2`, `MP2RAGE_FULLY`); 2/2 NIfTI ok. |

> **Searched but not raw ParaVision (excluded):** several large "Bruker + MRI"
> Zenodo hits ship **derived** NIfTI/MINC or `.mat`, not raw studies — e.g. the forepaw
> 14.1T electrostimulation dataset ([14793797](https://zenodo.org/records/14793797):
> BIDS `*_bold`/`*_dwi` NIfTI with `.bval`/`.bvec`, no `2dseq`), Alvino/Gini
> rs-fMRI mouse ([14534419](https://zenodo.org/records/14534419) /
> [14534751](https://zenodo.org/records/14534751), 80 GB), diffusion MRS STEAM
> ([23906192](https://zenodo.org/records/23906192): MATLAB `.mat` only), bare `2dseq`
> without metadata ([4950954](https://zenodo.org/records/4950954)), and the
> Mouse-Imaging-Centre `.mnc` records. From `CoBrALab/bruker-catalogue`,
> OpenNeuro `ds006746` / `ds007100` (already BIDS NIfTI), CRMSB radial MESE
> ([10908742](https://zenodo.org/records/10908742): ISMRMRD only),
> `grandjeanlab/MultiRat` (atlas/pipeline only), and `BrkRaw/brkraw-tutorial`
> (notebooks only) also ship no raw ParaVision files. The BrukerAPI records
> ([4048286](https://zenodo.org/records/4048286) /
> [4048253](https://zenodo.org/records/4048253) /
> [4522220](https://zenodo.org/records/4522220)) are already the CI fixtures listed above.

## Candidate datasets (not yet pulled locally)

Public or PCI-Community-referenced repositories that could further extend coverage:

| Dataset | ParaVision | Source | Access / license | Notes |
|---|---|---|---|---|
| `SEQ_BRUKER_A_MP2RAGE_CS_PUBLIC` | PV6.0.1 | [github.com/aTrotier/SEQ_BRUKER_A_MP2RAGE_CS_PUBLIC](https://github.com/aTrotier/SEQ_BRUKER_A_MP2RAGE_CS_PUBLIC) | public (see repo) | MP2RAGE CS reconstruction + `pdata/$N` example. |
| `Bruker_EPI_Reco` | — | [github.com/maximeYon/Bruker_EPI_Reco](https://github.com/maximeYon/Bruker_EPI_Reco) | public (see repo) | Bruker EPI reconstruction (double-sampling); may include sample raw data. |
| TRISTAN-Liver rat DCE-MRI | PV6.0.1 | [zenodo.org/doi/10.5281/zenodo.10886556](https://zenodo.org/doi/10.5281/zenodo.10886556) (PCI-Community topic [1086](https://pci-community.com/t/software-resources-a-workflow-for-assessment-of-drug-induced-liver-injury-in-rat-models-using-dce-mri/1086)) | public (Zenodo) | PV6.0.1 T2-RARE and 3D FLASH DCE-MRI sequence files & SOPs (companion CSV signal datasets: Zenodo `7506968`, `7838397`). |
| EPFL CIBM Fast MRSI community | PV360 | [zenodo.org/communities/mrs_cibm_mri-epfl](https://zenodo.org/communities/mrs_cibm_mri-epfl/records) (PCI-Community topic [1464](https://pci-community.com/t/fast-mrsi-protocols-and-data-processing/1464)) | public (Zenodo) | ¹H and ²H fast MRSI protocols, live demos, and `MRS4Brain-toolbox` archive (`19469077`, already pulled via GitHub `MRS4Brain`). |
| AMIRE / AIDAqc multi-site benchmarks | PV6.0.1, PV360 3.5–3.6 | [gin.g-node.org/Aswendt_Lab/2023_Kalantari_AIDAqc](https://gin.g-node.org/Aswendt_Lab/2023_Kalantari_AIDAqc) (5.2 GB) & [2026_Yague_AIDAqc_Phantom](https://gin.g-node.org/Aswendt_Lab/2026_Yague_AIDAqc_Phantom) (152 GiB) | **CC-BY-NC-SA-4.0** | Multi-site raw Bruker phantom/QA archives across 8–21 international centers (indexed in `CoBrALab/bruker-catalogue`; NonCommercial). |
| CRMSB Subspace DWI | PV360 | [zenodo.org/records/22751780](https://zenodo.org/records/22751780) (`data_test.zip`, 4.06 GB) | CC-BY-4.0 | Ex vivo mouse brain raw 3D diffusion spin-echo (fully sampled + 12× undersampled; skipped locally due to Zenodo download throttling). |
| ISI CAS Brno TCN Gradient Phantom | unspecified | [zenodo.org/records/22673415](https://zenodo.org/records/22673415) (`zenodoData.zip`, 29.7 GB) | CC-BY-4.0 | Spherical water phantom gradient-waveform & radial MRI raw Bruker dataset (indexed in `CoBrALab/bruker-catalogue`; monolithic 29.7 GB archive too large for local corpus). |
| DWwave diffusion | PV6.0.1 | [osf.io/t9vqn](https://osf.io/t9vqn) | private / HTTP 401 | Arbitrary-waveform diffusion (EPI / spin-echo) sequence project (returned HTTP 401 on public API check). |
