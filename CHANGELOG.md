# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the versions follow
[semantic versioning](https://semver.org/spec/v2.0.0.html).

Released versions are on [PyPI](https://pypi.org/project/pvraw/) and on the
[releases page](https://github.com/CoBrALab/pvraw/releases).

## 1.3.0 — 2026-12-17

### Added

- Support for BIDS-MRS 1.11.2 and NIfTI-MRS v0.9 export (`svs`, `mrsi`, `unloc`, `mrsref`)
  across `fid_proc.64`, `fid_refscan.64`, `pv2tsdata`, `fid`/`ser`, and `rawdata.job0`
  sources, wired through `tonii`, `tonii_all`, `bids_helper`, and `bids_convert` (#147,
  #148).
- Support for BIDS 1.11.2 DTI derived maps (`FA`, `ADC`, `S0map`, `trace`), `T2starmap`
  from MGE ISA reconstructions, `FG_COMPLEX` splitting (`part-real`/`part-imag`/
  `part-mag`/`part-phase`), paired FAIR/CASL ASL export, `DERIVED_REGISTERED` routing,
  PET/CT non-MRI guard, and BIDS URI `IntendedFor` links (#146, #148).
- Experimental support for legacy ParaVision 2.x–3.x `2dseq` reconstructions without
  `visu_pars`, flat-root zip archives, context-manager cleanup on `BrukerLoader`, and
  `BigDelta`/`SmallDelta` diffusion metadata (#144, #149).

### Changed

- Raised dependency floors to `brukerapi>=0.5.0` and `bidsschematools>=2.0` (BIDS 1.11.2)
  (#144).
- Field maps are now split automatically into `fieldmap`/`magnitude`/`magnitude1`/
  `magnitude2` and `phase1`/`phase2`/`phasediff` by modality without `Start`/`End` volume
  ranges in `bids_helper` datasheets. Legacy datasheets with `Start`/`End` on `fmap` rows
  continue to convert (the crop is ignored with a warning) (#146, #148).
- **MRS (channel-combined CSI):** With `brukerapi` releases carrying
  `isi-nmr/brukerapi-python#238`, channel-combined pre-PV360 3.0 CSI `fid` scans (paired
  with a sibling `rawdata.job0`) are exported directly as 4-D `(X, Y, Z, N_spec)` NIfTI-MRS
  without a second spatial FFT, changing their output from 5-D (`DIM_COIL`) to 4-D (#150).
- `TablePosition` is no longer populated from `VisuCoreModalityOffset` (which records an
  inter-modality registration offset rather than table position) (#144).
- `FILE_FORMAT.md` and `DATASETS.md` are audited and expanded across ParaVision 2.1 through
  PV360 3.7 (#141, #142, #143, #152).

### Fixed

- **Critical (scaling):** Fixed a cross-reconstruction cache bug in `BaseMethods.update_nifti1header`
  where secondary reconstructions (`reco_id > 1`) inherited `scl_slope`/`scl_inter` from
  reconstruction 1. Secondary reconstructions converted with 1.2.0 should be re-converted (#145).
- **Critical (scaling):** Delegated baked per-frame intensity scaling (`scale_mode='apply'`
  and non-uniform per-frame slopes) to `brukerapi` (`scale=True`) before Frame Group
  reshaping and slice-axis normalization, fixing wrong voxel values on 2D multi-slice
  parametric and DTI derived maps (#146, #149).
- **Geometry (re-convert if comparing coordinates):** Fixed `Biped` reconstructions to
  convert from DICOM LPS to NIfTI RAS (`diag(-1, -1, 1)`), matching NIfTI convention.
  Re-convert `Biped` outputs if comparing coordinates with earlier releases (#145).
- **DWI (re-convert recommended):** Fixed `.bvec` derivation to project the patient-frame
  diffusion B-matrix (`VisuAcqDiffusionBMatrix`/`PVM_DwBMatPat`) into the image voxel
  frame with FSL radiological handedness, per-package geometry, crop-after-tile ordering,
  `PVM_DwDirectScale=Yes` magnet-to-LPS transforms, and transposition codes 2/3. Re-convert
  DWI scans rather than mixing old and new `.bvec` files (#145, #151).
- Fixed NIfTI assembly and header accuracy: 3D multi-slice-package (`OrthoReformating`)
  and combined multi-echo × multi-package splitting, non-temporal 4D `pixdim[4]`/
  `slice_duration` omission (`FG_DTI`, `FG_ISA`, `FG_FLOW`, `FG_COMPLEX`, `FG_COIL`),
  per-package `slice_code` from `PVM_ObjOrderList` (including odd-N `Reverse_interlaced`
  and 2D `disk_reverse_slice_order`), `scale_mode='none'`, `ScanToNifti._info` cache
  mutation, `acqp`-less scans, and legacy PV2/3 frame layout and geometry (#145, #149).
- Fixed BIDS metadata mappings and loader fallbacks: EPI `EffectiveEchoSpacing`/
  `TotalReadoutTime` (shots, `PVM_EpiCombine`, transposition, phase interpolation),
  `NumberOfVolumesDiscardedByScanner`, X-nucleus `SpoilingGradientMoment`,
  `MTOffsetFrequency`, `DwellTime`, `SliceTiming` (acquisition order, 2D flip,
  sequential-slice guard), `Age` units, locale-independent timestamps, method-first
  `is_multi_echo`, `subj_sex`, and archive-safe MRS `pdata` lookup (#144, #151).
- Fixed BIDS pipeline, ASL, FieldMap, derived map, and CLI bugs: skipped `.bval`/`.bvec`
  on derived `FG_DTI` maps, supported variable-TR FAIR ASL `RepetitionTimePreparation`
  arrays and `VisuGroupDepVals.valsStart` offsets, rejected single-mode CASL, handled
  PV5.1 `encdir` codes, computed uncropped fMRI `RepetitionTime`, preserved `scl_slope`/
  `scl_inter` on cropped/squeezed NIfTIs, grouped `phase1`/`phase2` fieldmaps under one
  shared `B0FieldIdentifier` with direct Hz `_fieldmap` priority, and fixed MRS support
  in `tonii -r`, `tonii_all`, and 2dseq-less `bids_helper` (#148).
- Fixed BIDS-MRS k-space reconstruction, geometry, group delay, and metadata: applied
  `RECO_rotate` linear phase shift before MRSI spatial IFFT and conjugated after IFFT,
  guarded weighted/non-Cartesian `rawdata.job0` k-space, respected compensated
  `ACQ_scan_shift`/`ACQ_jobs.scanShift < 0` and TopSpin `acqus` group delay, fixed
  SVS/MRSI affine fallbacks, and corrected `ChemicalShiftOffset`, `DeviceSerialNumber`,
  and `ManufacturersModelName` (#150).

## 1.2.0 — 2026-11-02

### Changed

- `tonii` and `tonii_all` always write the JSON sidecar of BIDS-recommended metadata next
  to each NIfTI (#139).
- In `tonii` and `tonii_all`, a sidecar that cannot be built gives a warning. Before, it
  gave "Conversion failed", although the NIfTI was already written (#139).
- `FILE_FORMAT.md` is extended and corrected across ParaVision versions: dataset layouts,
  JCAMP-DX encoding, ACQ, RECO, VISU, spectroscopy, diffusion and ASL metadata
  (#103–#138).

### Deprecated

- `-b/--bids` of `tonii` and `tonii_all` has no effect, because the sidecar is always
  written. It is still accepted, so existing command lines keep working, but it is no
  longer shown in `--help` (#139).

### Fixed

- `bids_convert` without `-j` wrote no sidecars, so func images had no `TaskName` or
  `RepetitionTime` and the dataset was not valid BIDS. The sidecars are now always
  written. `-j` only adds the template metadata, as its help already said (#139).

## 1.1.1 — 2026-08-24

### Changed

- The install instructions name PyPI first: `uv tool install pvraw` for the command-line
  tool and `uv add pvraw` for the Python API. The `git+https` form is kept for running a
  change that is not released yet, and the source checkout is the development install.
- The first-conversion tutorial installs from PyPI as well.

### Added

- This changelog.
- A GitHub release, carrying the changelog section for the version and the built sdist
  and wheel, is now created by CI for every version tag.

## 1.1.0 — 2026-08-24

First release published to PyPI.

### Added

- `pvraw info` gained a structured core (`BrukerLoader.info_dict()`) and a machine-parsable
  `--json` output (#88).

### Changed

- The subject/study identity vocabulary is named per attribute (#96) and read through
  `brukerapi`'s `Dataset` properties (#98).
- `reshipe` is replaced by a native recipe resolver (#91).
- The BIDS session is read from the study directory name (#93).
- The affine rotates from the declared subject position to the actual one (#97).
- The `brukerapi` floor is raised to 0.4.6.

## 1.0.0

The first release under the `pvraw` name. Committed but never tagged or published, so
1.1.0 is what a user can install; the entry is kept because the version string is in
released files.

The version history before it was fiction: the only tags this repo ever carried were
upstream BrkRaw's 0.3.0–0.3.4b0 from 2020. Nothing was released as 0.4.0, 0.5.0 or 0.6.0
— those were version strings in files with no release behind them. Earlier work was
installable from git only, under the name `brkraw-legacy`, and signed its output that
way; see the naming note in the README if you hold a dataset converted before 1.0.0.
