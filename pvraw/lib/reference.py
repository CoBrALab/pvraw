# The other seven keys this table used to hold belonged to the pre-ADR-0002
# reading stack, which validated VisuCoreOrientation/VisuCorePosition/
# SlicePacks itself; that validation now lives upstream in brukerapi.
ERROR_MESSAGES = {
    'PhaseEncDir': 'unexpected phase encoding direction.',
    'NotIntegrated': 'not integrated method, please contact developer.',
}

# Matadata Field Mapping for Bruker PvDataset
# BIDS Meta data will be automatically created according to below reference.
# If list is entered as value, each parameter will be tested and the first available value will be returned.
# If dict is entered as value, below condition will be tested.
#   If key - where pair:  parse value from given key and return index of 'where' from these values
#   If key - idx pair:    parse value from given key and return value of given 'idx'
#   If 'Equation' in key: each key assigned as local variable and test in Equation will be executed to return the value
#   Else, new key - value dictionary will be return (for the cases with sub-keys)
# If string is entered as value, The value of given parameter will be parsed from parameter files
# Gyromagnetic ratios (gamma / 2pi) in MHz/T (equivalently kHz/mT) used for
# B0 derivation from Larmor frequency and for X-nucleus spoiler moments.
_GYRO_MHZ_PER_T = {
    '1H': 42.5774785, 'H_1': 42.5774785,
    '2H': 6.53590, 'H_2': 6.53590,
    '3He': 32.434, 'He_3': 32.434,
    '7Li': 16.546, 'Li_7': 16.546,
    '13C': 10.7084, 'C_13': 10.7084,
    '15N': 4.316, 'N_15': 4.316,
    '17O': 5.7716, 'O_17': 5.7716,
    '19F': 40.0776, 'F_19': 40.0776,
    '23Na': 11.2686, 'Na_23': 11.2686,
    '31P': 17.2515, 'P_31': 17.2515,
    '129Xe': 11.777, 'Xe_129': 11.777,
}
_GYRO_TABLE_EXPR = repr(_GYRO_MHZ_PER_T)

COMMON_META_REF = {
    'Manufacturer': ['VisuManufacturer', 'ORIGIN'],
    'ManufacturersModelName': ['VisuStation', 'ACQ_station', 'INSTRUM'],
    'DeviceSerialNumber': {
        'SN': ['VisuSystemOrderNumber', 'ACQ_system_order_number'],
        'Equation': 'str(SN)',
    },  # BIDS type: string
    'StationName': ['VisuStation', 'ACQ_station', 'INSTRUM'],
    # BIDS RECOMMENDED scanner field is plural 'SoftwareVersions' (DICOM
    # 0018,1020); the singular 'SoftwareVersion' is the stimulus-presentation
    # field. ACQ_sw_version is the PV5.1 / legacy fallback.
    'SoftwareVersions': ['VisuAcqSoftwareVersion', 'ACQ_sw_version'],
    # PV360 writes the field strength directly in Tesla (VisuMagneticFieldStrength).
    # Earlier ParaVision versions only record the Larmor frequency, so divide by the
    # gyromagnetic ratio (MHz/T) of the acquired nucleus rather than assuming 1H.
    'MagneticFieldStrength': [
        {'B0': 'VisuMagneticFieldStrength', 'Equation': 'float(B0) if float(B0) > 0 else None'},
        {
            'Freq': ['VisuAcqImagingFrequency', 'BF1', 'IMND_bf1'],
            'Nuc': ['VisuAcqImagedNucleus', 'NUCLEUS', 'PVM_Nucleus1', 'NUC1', 'IMND_nucleus', 0],
            'Equation': (
                f"float(Freq) / {_GYRO_TABLE_EXPR}"
                "['1H' if Nuc == 0 else str(Nuc).strip('<>')] if float(Freq) > 0 else None"
            ),
        },
    ],
    # The scan-level `configscan` file is the only record of the gradient set;
    # brukerapi loads it as an optional parameter file since 0.4.5
    # (isi-nmr/brukerapi-python#190), so absence -- PV5.1 has no configscan --
    # omits the field. The value is a BIS hardware-description string
    # (FILE_FORMAT.md 4.2): '$Bis,...#$Name,B-GA12SHP FOR BC70/20 TYP 2#...',
    # and the '#$Name,' component is the gradient set specification BIDS asks
    # for; the rest is serial numbers and per-coil calibration.
    'GradientSetType': {
        'GS': 'CONFIG_SCAN_gradient_system',
        'Equation': "GS.split('#$Name,')[1].split('#')[0] if '#$Name,' in str(GS) else None",
    },
    'ReceiveCoilName': 'VisuCoilReceiveName',
    'NumberReceiveCoilActiveElements': 'PVM_EncNReceivers',  # BIDS type: integer
    # BIDS type: string (DICOM 0018,9049). Emit the transmit coil name only; a
    # nested object is a schema type error.
    'MRTransmitCoilSequence': 'VisuCoilTransmitName',
    # NOT a BIDS field -- see NON_SCHEMA_KEYS below.
    'CoilConfigName': 'ACQ_coil_config_file',
    # RecoCombineMode lives in pdata/N/reco, reachable since `reco` became a
    # parameter source. Its enum is verbatim BIDS-usable free text:
    # SumOfSquares / ShuffleImages / AddImages.
    'CoilCombinationMethod': 'RecoCombineMode',
    # SEQUENCE_SPECIFIC
    'PulseSequenceType': 'PULPROG',  # 'VisuAcqEchoSequenceType'
    'ScanningSequence': 'VisuAcqSequenceName',
    'SequenceVariant': 'VisuAcqEchoSequenceType',
    # BIDS: '2D' or '3D'. PVM_SpatDimEnum is '2D'/'3D' on PV6+; fall back to
    # VisuCoreDim (2/3) -> '2D'/'3D' for PV5.1, then ACQ_dim / IMND_dim for legacy PV2/3.
    'MRAcquisitionType': [
        'PVM_SpatDimEnum',
        {'Dim': ['VisuCoreDim', 'ACQ_dim', 'IMND_dim'],
         'Equation': "str(int(Dim)) + 'D' if int(Dim) in (2, 3) else None"},
    ],
    'SequenceName': ['VisuAcquisitionProtocol', 'ACQ_protocol_name'],  # if first component are None
    'PulseSequenceDetails': 'ACQ_scan_name',
    # IN_PLANE_SPATIAL_ENCODING
    # True shot count of a (segmented) EPI; VisuAcqKSpaceTrajectoryCnt was the
    # trajectory count and returned 1 for every scan.
    'NumberShots': ['NSegments', 'PVM_EpiNShots'],
    # PPI (parallel-imaging) acceleration; ACQ_phase_factor was the RARE/EPI
    # echo-train (segmentation) factor -- not the acceleration.
    'ParallelReductionFactorInPlane': ['PVM_EncPpiAccel1', {'key': 'PVM_EncPpi', 'idx': 1}],
    # PVM_EncPpi is per logical axis: 2 elements in 2D (read, phase), 3 in 3D
    # (read, phase, slice), verified across 1413 corpus method files. The
    # out-of-plane factor therefore exists only for 3D.
    'ParallelReductionFactorOutOfPlane': {
        'P': 'PVM_EncPpi',
        'Equation': 'float(np.atleast_1d(P)[2]) if np.size(P) > 2 else None',
    },
    # Bruker's only parallel-imaging implementation is GRAPPA (k-space, auto-
    # calibrated -- PVM_EpiGrappaThresh/Coefficients). There is no image-domain
    # PPI, so this is never SENSE. Emitted only where the scan is accelerated.
    'ParallelAcquisitionTechnique': [
        {'P': 'PVM_EncPpi',
         'Equation': "'GRAPPA' if np.max(np.atleast_1d(P)) > 1 else None"},
        {'P': 'PVM_EncPpiAccel1',
         'Equation': "'GRAPPA' if float(P) > 1 else None"},
    ],
    # PV7/PV360 only; absent from the PV5.1 and PV6 headers entirely.
    'MultibandAccelerationFactor': 'PVM_MbEncAccelFactor',
    # Phase-axis partial-Fourier fraction = 1/accel: Bruker PVM_EncPft[1] /
    # PVM_EncPftAccel1 is an acceleration factor (>= 1), emitted only when the
    # phase axis is actually under-sampled (accel > 1).
    'PartialFourier': [
        {'PFT': 'PVM_EncPftAccel1', 'Equation': '1.0/PFT if PFT>1 else None'},
        {'PFT': {'key': 'PVM_EncPft', 'idx': 1}, 'Equation': '1.0/PFT if PFT>1 else None'},
    ],
    'PartialFourierDirection': [
        {'PFT': 'PVM_EncPftAccel1', 'Equation': '"phase" if PFT>1 else None'},
        {'PFT': {'key': 'PVM_EncPft', 'idx': 1}, 'Equation': '"phase" if PFT>1 else None'},
    ],
    # Resolves the phase-encode AXIS (i/j/k) only, and is therefore NOT emitted as
    # BIDS `PhaseEncodingDirection`. That field has no unsigned value: the schema
    # says "the polarity is assumed to go from zero index to maximum index unless
    # `-` is present", so writing a bare 'j' asserts POSITIVE polarity rather than
    # abstaining -- which is what this code did for years while its comment claimed
    # otherwise.
    #
    # The sign is the product of three terms: the axis (derivable here), the k-space
    # traversal direction (derivable from PVM_EncSteps1), and the mapping from sorted
    # k-space row to image index that ParaVision's own reconstruction establishes.
    # That third term is written nowhere, so the sign is a coin flip per ParaVision
    # generation -- and a WRONG sign makes distortion correction worse than none.
    #
    # So the axis ships under a deliberately non-BIDS key (see NON_SCHEMA_KEYS),
    # which is also what dcm2niix emits when it cannot determine polarity. Set the
    # signed field yourself, from a reversed-PE acquisition, before using it for
    # TOPUP/SDC.
    'PhaseEncodingAxis': [
        {'key': 'VisuAcqGradEncoding', 'where': 'phase_enc'},
        'VisuAcqImagePhaseEncDir',
    ],
    # EPI effective echo spacing (seconds), accounting for in-plane parallel
    # acceleration, multi-shot segmentation (NSegments / PVM_EpiNShots),
    # double-sampling (PVM_EpiCombine == 'Yes', where phase blips step every 2nd
    # echo), and phase-axis reconstruction interpolation (PVM_Matrix[1] /
    # VisuCoreSize[PE], per BIDS EffectiveEchoSpacing definition). Matches
    # 1 / PVM_EpiEffBandwidth on un-interpolated corpus EPI scans
    # (FILE_FORMAT.md 4.2, 6.2). Absent for non-EPI sequences.
    'EffectiveEchoSpacing': {
        'ES': 'PVM_EpiEchoSpacing',
        'ACC': ['PVM_EncPpiAccel1', {'key': 'PVM_EncPpi', 'idx': 1}, 1],
        'SHOTS': ['NSegments', 'PVM_EpiNShots', 1],
        'COMB': ['PVM_EpiCombine', 0],
        'NMAT': [{'key': 'PVM_Matrix', 'idx': 1}, 0],
        'NPE': [
            {'key': 'VisuCoreSize', 'idx': {'key': 'VisuAcqGradEncoding', 'where': 'phase_enc'}},
            0,
        ],
        'Equation': (
            '(((2.0 if str(COMB) == "Yes" else 1.0) * (float(ES) / 1000.0)) '
            '/ (max(float(ACC), 1.0) * max(float(SHOTS), 1.0))) '
            '* ((float(NMAT) / float(NPE)) if (float(NMAT) > 0 and float(NPE) > 0) else 1.0)'
        ),
    },
    # FSL/BIDS TotalReadoutTime = EffectiveEchoSpacing * (ReconMatrixPE - 1).
    # VisuCoreSize is in post-transposition image-axis order (matching
    # VisuAcqGradEncoding), whereas PVM_Matrix is always in pre-transposition
    # logical [read, phase1, (phase2)] order (FILE_FORMAT.md 4.2, 6.9, 7.9).
    # Scaling by PVM_Matrix[1] / VisuCoreSize[PE] keeps TotalReadoutTime consistent
    # with EffectiveEchoSpacing when reconstruction interpolates the phase axis.
    'TotalReadoutTime': {
        'ES': 'PVM_EpiEchoSpacing',
        'ACC': ['PVM_EncPpiAccel1', {'key': 'PVM_EncPpi', 'idx': 1}, 1],
        'SHOTS': ['NSegments', 'PVM_EpiNShots', 1],
        'COMB': ['PVM_EpiCombine', 0],
        'NMAT': [{'key': 'PVM_Matrix', 'idx': 1}, 0],
        'NPE': [
            {'key': 'VisuCoreSize', 'idx': {'key': 'VisuAcqGradEncoding', 'where': 'phase_enc'}},
            {'key': 'PVM_Matrix', 'idx': 1},
        ],
        'Equation': (
            '((((2.0 if str(COMB) == "Yes" else 1.0) * (float(ES) / 1000.0)) '
            '/ (max(float(ACC), 1.0) * max(float(SHOTS), 1.0))) '
            '* ((float(NMAT) / float(NPE)) if (float(NMAT) > 0 and float(NPE) > 0) else 1.0)) '
            '* (int(NPE) - 1)'
        ),
    },
    # TIMING_PARAMETERS
    # Collapse uniform arrays (e.g. PV360 derived ISA / reformatted recos that
    # repeat a single TE per frame) to a scalar float; keep distinct multi-echo
    # lists for per-echo splitting in save_json.
    'EchoTime': {
        'TE': ['VisuAcqEchoTime', 'ACQ_echo_time', 'IMND_echo_time'],
        'Equation': (
            '(lambda a: None if a.size == 0 else '
            '(float(a.flat[0]) if np.unique(a).size == 1 else a.tolist()))'
            '(np.asarray(TE, dtype=float) / 1000.0)'
        ),
    },
    # BIDS wants a single number in SECONDS. Bruker VisuAcqInversionTime is in
    # ms, and is an array for multi-TI (e.g. Look-Locker) sequences -> convert
    # scalar or uniform-value arrays to seconds; leave genuinely multi-TI unset.
    'InversionTime': [
        {'TI': 'VisuAcqInversionTime',
         'Equation': 'float(np.asarray(TI, dtype=float).flat[0]) / 1000.0 '
                     'if (np.unique(np.asarray(TI, dtype=float)).size == 1 '
                     'and float(np.asarray(TI, dtype=float).flat[0]) > 0) else None'},
        {'TI': 'ACQ_inversion_time',
         'Equation': 'float(np.asarray(TI, dtype=float).flat[0]) / 1000.0 '
                     'if (np.unique(np.asarray(TI, dtype=float)).size == 1 '
                     'and float(np.asarray(TI, dtype=float).flat[0]) > 0) else None'},
    ],
    # RepetitionTime is REQUIRED for func and valid for anat/dwi, so emit it
    # for every scan. It used to live only in FMRI_META_REF, so the one-shot
    # conversion path (save_json with metadata=None) produced func sidecars
    # missing this required field.
    #
    # BIDS wants ONE number. Variable-TR sequences (RAREVTR) return an array, e.g.
    # [5.5, 3.0, 1.5, 0.8, 0.4, 0.2] -- the same trap InversionTime already guards
    # against. Uniform arrays (e.g. PV360 MGE ISA writing [800, 800, ...]) collapse
    # to their single value; genuinely varying arrays are omitted.
    'RepetitionTime': [
        {'TR': 'VisuAcqRepetitionTime',
         'Equation': 'float(np.asarray(TR, dtype=float).flat[0]) / 1000.0 '
                     'if (np.unique(np.asarray(TR, dtype=float)).size == 1 '
                     'and float(np.asarray(TR, dtype=float).flat[0]) > 0) else None'},
        {'TR': 'ACQ_repetition_time',
         'Equation': 'float(np.asarray(TR, dtype=float).flat[0]) / 1000.0 '
                     'if (np.unique(np.asarray(TR, dtype=float)).size == 1 '
                     'and float(np.asarray(TR, dtype=float).flat[0]) > 0) else None'},
    ],
    # Diffusion gradient timing (BIDS 1.11.2, seconds). PVM_DwGradSep (Delta) and
    # PVM_DwGradDur (delta) are stored in ms on Bruker DWI methods.
    'BigDelta': {
        'D': 'PVM_DwGradSep',
        'Equation': '(np.asarray(D, dtype=float) / 1000.0).tolist() '
                    'if (np.size(D) > 1 and np.all(np.asarray(D, dtype=float) > 0)) '
                    'else (float(np.asarray(D, dtype=float).flat[0]) / 1000.0 '
                    'if float(np.asarray(D, dtype=float).flat[0]) > 0 else None)',
    },
    'SmallDelta': {
        'D': 'PVM_DwGradDur',
        'Equation': '(np.asarray(D, dtype=float) / 1000.0).tolist() '
                    'if (np.size(D) > 1 and np.all(np.asarray(D, dtype=float) > 0)) '
                    'else (float(np.asarray(D, dtype=float).flat[0]) / 1000.0 '
                    'if float(np.asarray(D, dtype=float).flat[0]) > 0 else None)',
    },
    # Wall-clock duration of the acquisition, in seconds. PVM_ScanTime does not
    # exist on PV5.1 (only the display string PVM_ScanTimeStr), so the previous
    # mapping silently emitted nothing there; VisuAcqScanTime is written by every
    # ParaVision version and is identical where both exist. Deprecated by BIDS for
    # func -- dropped in the func merge, see lib/utils.get_bids_ref_obj.
    'AcquisitionDuration': {'T': 'VisuAcqScanTime', 'Equation': 'T/1000'},
    # Time between successive excitations. For most methods that is the sequence
    # TR, but MDEFT prepares a whole segment per inversion: there PVM_RepetitionTime
    # IS SegmRepTime (verified equal on PV5.1, PV6 and PV7 MDEFT scans) and the
    # excitation TR is EchoRepTime, so that is tried first.
    'RepetitionTimeExcitation': [
        {'T': 'EchoRepTime', 'Equation': 'T/1000'},
        {'T': 'PVM_RepetitionTime', 'Equation': 'T/1000 if np.ndim(T) == 0 else None'},
    ],
    # Time from one preparation (inversion) pulse to the next -- the segment TR of
    # a magnetization-prepared sequence. Only such methods declare it.
    'RepetitionTimePreparation': {'T': 'SegmRepTime', 'Equation': 'T/1000'},
    # Inter-volume delay of a (segmented) EPI, in seconds. ParaVision floors this
    # parameter at 0.001 ms, so that value means "no delay" rather than 1 ns.
    'DelayTime': {'D': 'PackDel', 'Equation': 'D/1000.0 if D > 0.001 else None'},
    # Only meaningful when the trigger module is actually enabled; PVM_TriggerDelay
    # keeps its last value otherwise (1 ms throughout the corpus, with the module Off).
    'DelayAfterTrigger': {'M': 'PVM_TriggerModule', 'D': 'PVM_TriggerDelay',
                          'Equation': "D/1000.0 if M == 'On' else None"},
    # One acquisition time per reconstructed slice (seconds). Prefer
    # PVM_ObjOrderList (always length NSLICES, even on multi-echo/multi-object
    # scans where NI > NSLICES makes ACQ_obj_order longer; FILE_FORMAT.md 4.2,
    # 5.4), falling back to ACQ_obj_order. Guard against sequential-slice
    # methods (e.g. FISP, B1Map, UTE, T1_EPI, AngioMode FLASH) where slices do
    # not interleave inside one TR: omit when TR / NS <= max(TE) (physically
    # impossible to fit all slices in one TR) or when scan time carries an
    # extra factor of NS relative to TR * lines * averages * repetitions. For
    # 2D disk_reverse_slice_order, brukerapi flips FG_SLICE in memory so voxel
    # k=0 holds slice NS-1; reverse the timing array to match reconstructed order.
    'SliceTiming': {
        'TR': ['VisuAcqRepetitionTime', 'ACQ_repetition_time'],
        'Order': ['PVM_ObjOrderList', 'ACQ_obj_order'],
        'NS': 'NSLICES',
        'TE': ['VisuAcqEchoTime', 'ACQ_echo_time', 0.0],
        'ST': ['VisuAcqScanTime', 'PVM_ScanTime', 0.0],
        'EPI': ['PVM_EpiEchoSpacing', 0.0],
        'SHOTS': ['NSegments', 'PVM_EpiNShots', 1],
        'NPRO': ['NPro', 'PVM_SpiralNbOfInterleaves', 0],
        'NPE': [
            {'key': 'PVM_EncMatrix', 'idx': 1},
            {'key': 'PVM_Matrix', 'idx': 1},
            {'key': 'ACQ_size', 'idx': 1},
            0,
        ],
        'RF': ['PVM_RareFactor', 1],
        'NA': ['PVM_NAverages', 'NA', 1],
        'NRM': ['PVM_NRepetitions', 1],
        'NRA': ['NR', 1],
        'NDIFF': ['PVM_DwNDiffExp', 1],
        'MB': ['PVM_MbEncAccelFactor', 1],
        'PD': ['PackDel', 0.0],
        'DSO': ['VisuCoreDiskSliceOrder', 0],
        'DIM': ['VisuCoreDim', 2],
        'Equation': (
            '(lambda tr, ns, te_max, st, lines, na, reps, order, rev: '
            'None if ((te_max > 0.0 and tr / ns <= te_max) '
            'or (st > 0.0 and lines > 0.0 and st >= 0.8 * ns * tr * lines * na * reps)) '
            'else ((lambda t: t[::-1].tolist() if rev else t.tolist())('
            'np.argsort(np.asarray(order)) * (tr / 1000.0 / ns))))('
            'float(np.asarray(TR, dtype=float).flat[0]), '
            'int(NS), '
            'float(np.max(np.atleast_1d(np.asarray(TE, dtype=float)))) if np.size(TE) > 0 else 0.0, '
            'float(np.asarray(ST, dtype=float).flat[0]) if np.size(ST) > 0 else 0.0, '
            '(max(float(SHOTS), 1.0) if float(np.asarray(EPI, dtype=float).flat[0]) > 0.0 '
            'else (float(NPRO) if float(NPRO) > 0.0 '
            'else (float(NPE) / max(float(RF), 1.0) if float(NPE) > 0.0 else 0.0))), '
            'max(float(NA), 1.0), '
            'max(max(float(NRM), 1.0) * max(float(NDIFF), 1.0), max(float(NRA), 1.0)), '
            'Order, '
            'int(DIM) == 2 and "reverse" in str(DSO).lower()) '
            'if (NS is not None and int(NS) > 1 and int(DIM) == 2 '
            'and np.size(Order) == int(NS) '
            'and np.unique(np.asarray(TR, dtype=float)).size == 1 '
            'and float(np.asarray(TR, dtype=float).flat[0]) > 0.0 '
            'and float(MB) <= 1 and float(PD) <= 0.001) else None'
        ),
    },
    # pvraw always reconstructs slices along the 3rd (k) axis; emit 'k' for
    # multi-slice data, else unset. (BIDS requires a string i/j/k, not the
    # integer the old where/len mapping produced.)
    'SliceEncodingDirection': {'NS': 'NSLICES', 'Equation': "'k' if (NS and NS > 1) else None"},
    # Receiver dwell time per readout point (seconds) = 1/bandwidth. Check
    # PVM_SpecSWH first (spectroscopy methods leave an unused PVM_EffSWh=50000
    # default in method), then active ACQ_jobs (scanSize = row[0] > 0, guarding
    # inactive jobs that carry dummy swh = 100 Hz; FILE_FORMAT.md 3.3, 5.3),
    # then PVM_EffSWh / SW_h (> 0, since PV360 3.4+ writes SW_h = 0) / IMND_sw_h.
    'DwellTime': [
        {'SWh': 'PVM_SpecSWH',
         'Equation': '1.0 / float(np.asarray(SWh, dtype=float).flat[0]) '
                     'if (np.size(SWh) > 0 and float(np.asarray(SWh, dtype=float).flat[0]) > 0) else None'},
        {'J': 'ACQ_jobs',
         'Equation': (
             '(lambda rows: next((1.0 / float(r[5]) for r in rows '
             'if len(r) > 5 and float(r[0]) > 0 and float(r[5]) > 0), None))'
             '(J if (isinstance(J, (list, tuple, np.ndarray)) and len(J) > 0 '
             'and isinstance(J[0], (list, tuple, np.ndarray))) else [J])'
         )},
        {'SWh': 'PVM_EffSWh', 'Equation': '1.0 / float(SWh) if float(SWh) > 0 else None'},
        {'SWh': 'SW_h', 'Equation': '1.0 / float(SWh) if float(SWh) > 0 else None'},
        {'SWh': 'IMND_sw_h', 'Equation': '1.0 / float(SWh) if float(SWh) > 0 else None'},
    ],
    # RF_AND_CONTRAST, SLICE_ACCELERATION
    # BIDS requires FlipAngle > 0; drop non-positive values.
    'FlipAngle': {'FA': ['VisuAcqFlipAngle', 'ACQ_flip_angle'],
                  'Equation': 'FA if np.all(np.asarray(FA) > 0) else None'},
    # MAGNETIZATION TRANSFER
    # Whether an MT module was played. PV360 renames the parameter to PVM_SatTrans*.
    # Pulse fields are gated on OnOff == 'On' so inactive defaults are never emitted.
    'MTState': [
        {'MT': 'PVM_MagTransOnOff', 'Equation': "MT == 'On'"},
        {'MT': 'PVM_SatTransOnOff', 'Equation': "MT == 'On'"},
    ],
    # Omit scalar MTOffsetFrequency when 0 Hz or when a CEST method stores a
    # multi-offset frequency list in separate method parameters (e.g.
    # MT_Offsets_NoM0, Cest_Offsets, PVM_ppgFreqList1), where PVM_MagTransOffset
    # holds an unused default rather than the acquired saturation offsets.
    # For SatTrans, prefer PVM_SatTransFL (always Hz) over PVM_SatTransFreqValues,
    # whose unit is governed by PVM_SatTransFreqUnit ('unit_hz' vs 'unit_ppm');
    # when only PVM_SatTransFreqValues is available in ppm, convert via Larmor frequency.
    'MTOffsetFrequency': [
        {
            'ON': 'PVM_MagTransOnOff',
            'V': 'PVM_MagTransOffset',
            'L1': ['MT_Offsets_NoM0', 0],
            'L2': ['Cest_Offsets', 0],
            'L3': ['CEST_Offsets', 0],
            'L4': ['CestArray', 0],
            'L5': ['PVM_ppgFreqList1', 0],
            'Equation': (
                "float(np.asarray(V, dtype=float).flat[0]) "
                "if (ON == 'On' and np.unique(np.asarray(V, dtype=float)).size == 1 "
                "and float(np.asarray(V, dtype=float).flat[0]) != 0.0 "
                "and all(np.unique(np.asarray(x, dtype=float)).size <= 1 "
                "for x in (L1, L2, L3, L4, L5))) else None"
            ),
        },
        {
            'ON': 'PVM_SatTransOnOff',
            'V': 'PVM_SatTransFL',
            'Equation': (
                "float(np.asarray(V, dtype=float).flat[0]) "
                "if (ON == 'On' and float(np.asarray(V, dtype=float).flat[0]) != 0.0 "
                "and np.unique(np.asarray(V, dtype=float)).size == 1) else None"
            ),
        },
        {
            'ON': 'PVM_SatTransOnOff',
            'V': 'PVM_SatTransFreqValues',
            'UNIT': ['PVM_SatTransFreqUnit', 0],
            'FREQ': ['VisuAcqImagingFrequency', 'BF1', 'IMND_bf1', 0.0],
            'Equation': (
                "(float(np.asarray(V, dtype=float).flat[0]) * float(FREQ) "
                "if (str(UNIT) == 'unit_ppm' and float(FREQ) > 0) else "
                "(float(np.asarray(V, dtype=float).flat[0]) if str(UNIT) != 'unit_ppm' else None)) "
                "if (ON == 'On' and float(np.asarray(V, dtype=float).flat[0]) != 0.0 "
                "and np.unique(np.asarray(V, dtype=float)).size == 1) else None"
            ),
        },
    ],
    'MTPulseBandwidth': [
        {'ON': 'PVM_MagTransOnOff', 'P': 'PVM_MagTransPulse1',
         'Equation': "float(np.atleast_2d(P)[0][1]) if (ON == 'On' and float(np.atleast_2d(P)[0][1]) > 0) else None"},
        {'ON': 'PVM_SatTransOnOff', 'P': 'PVM_SatTransPulse',
         'Equation': "float(np.atleast_2d(P)[0][1]) if (ON == 'On' and float(np.atleast_2d(P)[0][1]) > 0) else None"},
    ],
    'MTNumberOfPulses': [
        {'ON': 'PVM_MagTransOnOff', 'N': 'PVM_MagTransPulsNumb',
         'Equation': "int(N) if (ON == 'On' and int(N) > 0) else None"},
        {'ON': 'PVM_SatTransOnOff', 'N': 'PVM_SatTransNPulses',
         'Equation': "int(N) if (ON == 'On' and int(N) > 0) else None"},
    ],
    'MTPulseDuration': [
        {'ON': 'PVM_MagTransOnOff', 'P': 'PVM_MagTransPulse1',
         'Equation': "float(np.atleast_2d(P)[0][0]) / 1000.0 if (ON == 'On' and float(np.atleast_2d(P)[0][0]) > 0) else None"},
        {'ON': 'PVM_SatTransOnOff', 'P': 'PVM_SatTransPulse',
         'Equation': "float(np.atleast_2d(P)[0][0]) / 1000.0 if (ON == 'On' and float(np.atleast_2d(P)[0][0]) > 0) else None"},
    ],
    'MTPulseShape': [
        {'ON': 'PVM_MagTransOnOff', 'E': 'PVM_MagTransPulse1Enum',
         'Equation': (
             "(lambda s: 'HARD' if s.startswith('bp') else "
             "'GAUSSIAN' if s.startswith('gauss') else "
             "'SINC' if s.startswith('sinc') else None)(str(E).lower()) "
             "if ON == 'On' else None"
         )},
        {'ON': 'PVM_SatTransOnOff', 'E': 'PVM_SatTransPulseEnum',
         'Equation': (
             "(lambda s: 'HARD' if s.startswith('bp') else "
             "'GAUSSIAN' if s.startswith('gauss') else "
             "'SINC' if s.startswith('sinc') else None)(str(E).lower()) "
             "if ON == 'On' else None"
         )},
    ],
    # SPOILING
    # VisuAcqSpoiling (PV6+) states the spoiling regime directly and its enum maps
    # one-to-one onto the BIDS one. NotSpoiled yields SpoilingState False and no
    # SpoilingType, which is what BIDS wants -- an unspoiled sequence has no type.
    'SpoilingState': {'S': 'VisuAcqSpoiling', 'Equation': "S != 'NotSpoiled'"},
    'SpoilingType': {
        'S': 'VisuAcqSpoiling',
        'Equation': "{'RFSpoiled': 'RF', 'GradientSpoiled': 'GRADIENT', "
                    "'RFAndGradientSpoiled': 'COMBINED'}.get(S)",
    },
    # Bruker's RF-spoiling phase list is generated with a fixed 117 degree
    # increment -- MRT_RFSpoilPhaseList(117, ...) in
    # resources/PV6.0.1/prog/parx/src/FLASH/backbone.c:660. The value is not stored
    # in any parameter, so it is emitted only where the sequence declares RF
    # spoiling on (a FLASH-family parameter; PV5.1 spells it RFSpoilerOnOff).
    'SpoilingRFPhaseIncrement': [
        {'R': 'RFSpoiling', 'Equation': "117.0 if R == 'Yes' else None"},
        {'R': 'RFSpoilerOnOff', 'Equation': "117.0 if R == 'On' else None"},
    ],
    # The end-of-TR spoiler lobe. Bruker declares several spoilers per method and
    # only one is what BIDS means -- "the spoiler gradient lobe" that suppresses
    # RESIDUAL TRANSVERSE magnetization. The pulse programs settle which:
    #
    #   FLASH-family   ACQ_gradient_amplitude[6] = ReadSpoiler.ampl, and FLASH.ppg
    #                  plays g6 after the ADC under its own ';-- read spoiler --'
    #                  comment. MDEFT, which declares both spoilers, does the same.
    #   RARE-family    RARE.ppg line 69 is `d9 grad_ramp{g1, 0, g1} ;TR spoiler`,
    #                  with ACQ_gradient_amplitude[1] = RepetitionSpoiler.ampl.
    #
    # SliceSpoiler is NOT it: g9 fires before excitation, a pre-excitation crusher.
    # Neither are ReadSpoilGradL/R and SliceSpoilGradL/R, the per-echo crushers
    # around a RARE train's refocusing pulses.
    #
    # The duration is the whole lobe. BaseLevelRelations.c sets D[11] = RewGradDur
    # and D[12] = ReadSpoiler.dur - RewGradDur, so the two pulse-program delays sum
    # to `dur`, with the ramp-off (d3) excluded -- exactly BIDS's "ramp-up plus
    # plateau". The struct is (automatic, spoil, dur[ms], ampl[% of maximum]).
    # Field 0 is 'Yes' for auto-calculated spoilers and 'No' for manual ones; a
    # disabled spoiler carries ampl == 0 (or dur <= 0), so gate both duration
    # and moment on dur > 0 and ampl != 0.
    'SpoilingGradientDuration': [
        {'S': 'ReadSpoiler',
         'Equation': '(lambda r: float(r[2]) / 1000.0 if (float(r[2]) > 0 and float(r[3]) != 0) else None)'
                     '(np.atleast_2d(S)[0])'},
        {'S': 'RepetitionSpoiler',
         'Equation': '(lambda r: float(r[2]) / 1000.0 if (float(r[2]) > 0 and float(r[3]) != 0) else None)'
                     '(np.atleast_2d(S)[0])'},
    ],
    # Zeroth moment of that lobe in mT.s/m: amplitude (a percentage of the maximum
    # gradient) times duration. PVM_GradCalConst is the full-scale gradient in
    # Hz/mm for the channel-1 nucleus (PVM_Nucleus1; FILE_FORMAT.md 4.2), so
    # Gmax[mT/m] = GradCalConst / (gamma_MHz_per_T) and moment = (ampl/100) *
    # Gmax * (dur/1000).
    'SpoilingGradientMoment': [
        {
            'S': 'ReadSpoiler',
            'G': 'PVM_GradCalConst',
            'Nuc': ['PVM_Nucleus1', 'VisuAcqImagedNucleus', 'NUCLEUS', 'NUC1', 'IMND_nucleus', 0],
            'Equation': (
                f'(lambda r, g, gm: (abs(float(r[3])) / 100.0) * (float(g) / gm) * (float(r[2]) / 1000.0) '
                f'if (gm and float(r[2]) > 0 and float(r[3]) != 0) else None)'
                f'(np.atleast_2d(S)[0], G, {_GYRO_TABLE_EXPR}.get("1H" if Nuc == 0 else str(Nuc).strip("<>")))'
            ),
        },
        {
            'S': 'RepetitionSpoiler',
            'G': 'PVM_GradCalConst',
            'Nuc': ['PVM_Nucleus1', 'VisuAcqImagedNucleus', 'NUCLEUS', 'NUC1', 'IMND_nucleus', 0],
            'Equation': (
                f'(lambda r, g, gm: (abs(float(r[3])) / 100.0) * (float(g) / gm) * (float(r[2]) / 1000.0) '
                f'if (gm and float(r[2]) > 0 and float(r[3]) != 0) else None)'
                f'(np.atleast_2d(S)[0], G, {_GYRO_TABLE_EXPR}.get("1H" if Nuc == 0 else str(Nuc).strip("<>")))'
            ),
        },
    ],
    # WATER SUPPRESSION
    # The flag and the mode disagree in real data -- On/NO_SUPPRESSION appears 14
    # times and Off/VAPOR twice across the corpus -- so neither alone is a safe
    # answer. Water is suppressed only when the module is on AND a technique is set.
    'WaterSuppression': {'ON': 'PVM_WsOnOff', 'MODE': 'PVM_WsMode',
                         'Equation': "ON == 'On' and MODE != 'NO_SUPPRESSION'"},
    'WaterSuppressionTechnique': {
        'ON': 'PVM_WsOnOff', 'MODE': 'PVM_WsMode',
        'Equation': "MODE if (ON == 'On' and MODE != 'NO_SUPPRESSION') else None",
    },
    # SHIMMING
    # BIDS wants free text. PVM_ReqShimEnum is the technique itself: Current_Shim
    # (reuse the standing shim) or Map_Shim (shim computed from a field map).
    'B0ShimmingTechnique': 'PVM_ReqShimEnum',
    # INSTITUTION_INFORMATION
    'InstitutionName': 'VisuInstitution',
}


FMRI_META_REF = {  # RepetitionTime now lives in COMMON_META_REF (emitted for every scan);
    # keeping it out of here avoids a duplicate-key clash when the two-step
    # template merges 'common' and 'func' (see utils.get_bids_ref_obj).
    'VolumeTiming': {
        'TR': 'VisuAcqRepetitionTime',
        'NR': 'PVM_NRepetitions',
        'Equation': '(np.arange(NR)*(TR/1000)).tolist()',
    },
    # Dummy/steady-state scans discarded by the scanner. PVM_DummyScans does not
    # exist on PV5.1 (the EPI method declares NDummyScans locally), and it counts
    # TR PERIODS rather than volumes (PVM_DummyScansDur = PVM_DummyScans *
    # PVM_RepetitionTime). One stored volume spans SHOTS * PVM_NAverages TR
    # periods; divide by that product when exact and omit non-integral values
    # (BIDS requires integer).
    'NumberOfVolumesDiscardedByScanner': {
        'D': ['PVM_DummyScans', 'NDummyScans'],
        'SHOTS': ['NSegments', 'PVM_EpiNShots', 1],
        'NA': ['PVM_NAverages', 'NA', 1],
        'Equation': (
            '(lambda d, v: d // v if (v > 0 and d >= 0 and d % v == 0) else None)'
            '(int(D), max(int(SHOTS), 1) * max(int(NA), 1))'
        ),
    },
}


#: Merged for fieldmap modalities. `IntendedFor` is deliberately absent: it names
#: the images a fieldmap corrects, which no Bruker parameter records. It is set by
#: the converter instead (save_json's `intended_for` argument). It used to sit here
#: as `''`, which survived the None-strip and wrote an empty string into every
#: fieldmap sidecar.
FIELDMAP_META_REF = {
    # The two echo times a phase-difference fieldmap was built from, in seconds.
    # EffectiveTE (ms) holds them in order. Deliberately NOT PVM_EchoTime, which is
    # the echo *spacing* in FieldMap/RARE/MSME and only the first TE in MGE/FLASH --
    # the same name meaning two different things. Lives here rather than in
    # COMMON_META_REF so it reaches fieldmap sidecars only: on a multi-echo anat the
    # first two echoes of a train are not what these fields mean.
    'EchoTime1': {'TE': 'EffectiveTE',
                  'Equation': 'float(np.atleast_1d(TE)[0])/1000.0 if np.size(TE) > 1 else None'},
    'EchoTime2': {'TE': 'EffectiveTE',
                  'Equation': 'float(np.atleast_1d(TE)[1])/1000.0 if np.size(TE) > 1 else None'},
}

#: BIDS fields this converter fills in code rather than from a mapping table,
#: because they need something the resolver above cannot see -- the datasheet, the
#: written NIfTI, or the caller's intent. Value is where it happens.
COMPUTED_AT_WRITE = {
    'TaskName': 'save_json(task_name=...), from the datasheet task- entity',
    'IntendedFor': 'save_json(intended_for=...); no Bruker parameter records intent',
    'Units': "save_json's fieldmap branch, via _bids_fieldmap_units(VisuCoreDataUnits)",
    # ASL fields computed by lib/asl.sidecar_fields (need method name, frame groups, or volume count)
    'ArterialSpinLabelingType': 'lib/asl.sidecar_fields, from FAIR (PASL) or CASL method name',
    'BackgroundSuppression': 'lib/asl.sidecar_fields, False (ParaVision FAIR/CASL has no module)',
    'VascularCrushing': 'lib/asl.sidecar_fields, False (ParaVision FAIR/CASL has no module)',
    'M0Type': 'lib/asl.sidecar_fields, Absent unless operator declares a separate M0 scan',
    'TotalAcquiredPairs': 'lib/asl.sidecar_fields, min(label, control) from aslcontext',
    'BolusCutOffFlag': 'lib/asl.sidecar_fields, False (ParaVision FAIR has no Q2TIPS/QUIPSS)',
    'PASLType': 'lib/asl.sidecar_fields, FAIR',
    'LabelingSlabThickness': 'lib/asl.sidecar_fields, PVM_FairInvSlabThick / InvSlabThick (mm)',
    'LabelingDuration': 'lib/asl.sidecar_fields, CASL_LabelTime / PVM_CaslLabelTime (ms -> s)',
    'PostLabelingDelay': 'lib/asl.sidecar_fields, CASL_PostLabelTime / PVM_CaslPostLabelTime or unravelled VisuAcqInversionTime',
    'AcquisitionVoxelSize': 'lib/asl.sidecar_fields, PVM_SpatResol + PVM_SliceThick (mm)',
    'LabelingDistance': 'lib/asl.sidecar_fields, CASL_LabelSliceOffset / PVM_CaslLabelSliceOffset (mm)',
    'LabelingPulseAverageGradient': 'lib/asl.sidecar_fields, CASL_LabelGradient / PVM_CaslLabelGradient (mT/m)',
    'CASLType': 'lib/asl.sidecar_fields, CASL_LabelCoil / PVM_CaslLabelCoil',
    # MRS fields computed by lib/mrs.build_mrs_metadata (and bids_convert for ReferenceSignal)
    'ResonantNucleus': 'lib/mrs.build_mrs_metadata, VisuMrsResonantNuclei / PVM_Nucleus1',
    'SpectrometerFrequency': 'lib/mrs.build_mrs_metadata, VisuMrsTransmitterFreq / SFO1 / BF1 (MHz)',
    'SpectralWidth': 'lib/mrs.build_mrs_metadata, VisuMrsSpectralWidth / PVM_SpecSWH / SW_h (Hz)',
    'NumberOfSpectralPoints': 'lib/mrs.build_mrs_metadata, spectral length N of the written NIfTI-MRS FID',
    'NumberOfTransients': 'lib/mrs.build_mrs_metadata, PVM_NAverages / PVM_RefScanNA / NA',
    'OuterVolumeSuppression': 'lib/mrs.build_mrs_metadata, PVM_OvsOnOff == On',
    'ChemicalShiftReference': 'lib/mrs.build_mrs_metadata, VisuMrsChemicalShiftReference (ppm)',
    'ChemicalShiftOffset': 'lib/mrs.build_mrs_metadata, PVM_SpecOffsetppm (ppm)',
    'MatrixSize': 'lib/mrs.build_mrs_metadata, spatial grid [nx, ny, nz] matching NIfTI dim[1:4]',
    'VolumeAffineMatrix': 'lib/mrs.build_mrs_metadata, 4x4 RAS affine of the MRSI grid',
    'EncodingTechnique': 'lib/mrs.build_mrs_metadata, Cartesian or EPSI from the MRS method',
    'ReferenceSignal': 'bids_convert MRS post-pass, BIDS URI pointing to companion _mrsref',
    'MixingTime': 'lib/mrs.build_mrs_metadata, StTM / PVM_MixingTime / TM (ms -> s) for STEAM MRS',
}

#: Fields with a real Bruker source that is deliberately still not wired up, and why.
#: Every remaining entry is here because the mapping cannot be *verified* against the
#: corpus -- either the parameter never takes a meaningful value in it, or the
#: conversion to the BIDS field is a guess. Emitting an unverified value is worse than
#: emitting nothing: it is wrong data wearing the right key. Each entry says what
#: would settle it.
UNMAPPED_WITH_SOURCE = {
    'AnatomicalImage': 'session-level BIDS URI linking an MRS voxel to a planning anatomical '
                       'MRI; ParaVision does not write a DICOM referenced-series UID linking '
                       'the localizer/anatomical scan to the spectroscopy voxel',
    'ReceiveGain': 'RG / ACQ_jobs[0][4] records Bruker linear receiver gain, not dB as '
                   'BIDS-MRS requires (conversion offset depends on receiver hardware)',
    'LabelingOrientation': 'CASL_Vec / CASL_GeoCub; scanner-frame vector needs patient-frame '
                           'verification on an oblique CASL scan before emitting',
    'LabelingPulseAverageB1': 'CASL_RFPulAmpl / PVM_CaslRFPulAmpl; pulse-amplitude column '
                              'units need verification against CASL manual',
    'ScanOptions': 'PV6+ composition of VisuAcqSaturation / VisuAcqPartialFourier / '
                   'VisuAcqSpectralSuppression / VisuAcqFlowCompensation / '
                   'VisuCardiacSynchUsed / VisuRespSynchUsed into DICOM (0018,0022) codes. '
                   'ParaVision itself leaves that DICOM tag empty on PV5.1/PV6, so the '
                   'code composition would be ours to invent',
    'B1ShimmingTechnique': 'PVM_TxCoilScMode1 is AutoAdj in all 342 corpus files -- a '
                           'transmit-coil scaling adjustment, not B1 shimming, which needs '
                           'a pTx system the corpus has no example of',
    'ContrastBolusIngredient': 'VisuContrastIngredients -- PV360 only, and absent from every '
                               'file in the corpus, so the enum transform (strip '
                               '_INGREDIENT, _ -> space) cannot be checked',
}

#: Fields with no Bruker source, and why. Searched across the PV5.1 and PV6.0.1
#: installs, the manuals, and the corpus. Recording the reason is the point: it is
#: what stops the next person repeating the search, and several of these entries
#: replace comments that asserted "no source" wrongly.
NO_BRUKER_SOURCE = {
    'PhaseEncodingDirection': 'no source for the field as BIDS defines it. The AXIS is '
                              'derivable (VisuAcqGradEncoding) and so is the k-space '
                              'traversal direction (PVM_EncSteps1), but the third term -- '
                              "the map from sorted k-space row to image index that "
                              "ParaVision's reconstruction fixes -- is written nowhere. "
                              'BIDS has no unsigned value, so the axis alone ships as '
                              'PhaseEncodingAxis (see NON_SCHEMA_KEYS) rather than as a '
                              'polarity claim we cannot support',
    'ReceiveCoilActiveElements': 'VisuCoilReceiveType is the coil geometry KIND '
                                 '(VOLUME_COIL/SURFACE_COIL), not the active element set',
    'TablePosition': 'VisuCoreModalityOffset is an inter-modality registration offset '
                     'with opposite Z sign to ACQ_AtsOffsets/ACQ_AtsCurrentOffset; '
                     'Bruker ATS parameters record only a 1D cradle position along the '
                     'rail without a confirmed 3D sign/axis convention for BIDS TablePosition',
    'NumberTransmitCoilActiveElements': 'no parameter enumerates transmit elements',
    'MatrixCoilMode': 'no DICOM 0018,9008 equivalent. PVM_EncNReceivers/PVM_EncActReceivers '
                      'describe receiver count, not the analog combination mode',
    'NonlinearGradientCorrection': 'PV5.1/PV6 perform no gradient-nonlinearity unwarping; '
                                   'zero hits for nonlinear/gradwarp/unwarp in either install',
    'AnatomicalLandmarkCoordinates': 'zero hits for "landmark" in either install; no AC/PC '
                                     'or named-fiducial parameter exists',
    'InstitutionAddress': 'VisuInstitution is the only institution parameter; DICOM '
                          '(0008,0081) is absent from the conformance statement',
    'InstitutionalDepartmentName': 'DICOM (0008,1040) absent from the conformance statement',
    'B0FieldIdentifier': 'a BIDS organisational label, not a measurement; synthesised by '
                         'the converter when fieldmap pairing lands',
    'B0FieldSource': 'as B0FieldIdentifier',
    'FrameAcquisitionDuration': 'VisuAcqFrameTime is declared in PV6 but written to zero '
                                'real visu_pars files across PV5/6/7/360',
    'BackgroundSuppressionNumberPulses': 'ParaVision FAIR/CASL has no background suppression module',
    'BackgroundSuppressionPulseTime': 'as BackgroundSuppressionNumberPulses',
    'BolusCutOffDelayTime': 'ParaVision FAIR has no Q2TIPS/QUIPSS bolus cut-off module',
    'BolusCutOffTechnique': 'as BolusCutOffDelayTime',
    'LabelingEfficiency': 'no Bruker parameter; literature or simulation value',
    'LabelingLocationDescription': 'free-text anatomical description; no Bruker parameter',
    'LabelingPulseDuration': 'pCASL pulse train parameter; ParaVision ships continuous CASL, not pCASL',
    'LabelingPulseFlipAngle': 'as LabelingPulseDuration',
    'LabelingPulseInterval': 'as LabelingPulseDuration',
    'LabelingPulseMaximumGradient': 'as LabelingPulseDuration',
    'LookLocker': 'ParaVision FAIR/CASL does not implement Look-Locker ASL readout',
    'M0Estimate': 'no Bruker parameter; user-supplied calibration value',
    'PCASLType': 'ParaVision ships continuous CASL, not pCASL',
    'VascularCrushingVENC': 'ParaVision FAIR/CASL has no vascular crushing module',
    'NumberOfVolumesDiscardedByUser': 'post-hoc by definition; nothing on the scanner knows',
    'NegativeContrast': 'no parameter',
    'EchoAcquisition': 'half-echo vs full-echo MRS acquisition mode has no standard ParaVision parameter',
    'EditCondition': 'J-difference / MEGA-PRESS spectral editing metadata not written by stock ParaVision methods',
    'EditPulse': 'as EditCondition',
    'EditTarget': 'as EditCondition',
    'PulseSequencePulses': 'per-pulse RF waveform list has no uniform ParaVision schema across MRS methods',
    'PulseSequenceTiming': 'per-pulse RF event timing array has no uniform ParaVision schema across MRS methods',
    'MultipartID': 'a curator-chosen grouping key',
    'BodyPart': 'zero hits; DICOM (0018,0015) is not exported',
    'BodyPartDetails': 'as BodyPart',
    'BodyPartDetailsOntology': 'as BodyPart',
    'DeidentificationMethod': 'PV360 has only the boolean VisuInstanceDeIdentified, not the '
                              'array of objects BIDS defines',
    'DeidentificationMethodCodeSequence': 'as DeidentificationMethod',
    'Resolution': 'a derivatives entity descriptor, not an acquisition property',
    'Density': 'as Resolution',
    'SampleStaining': 'microscopy only',
    'SamplePrimaryAntibody': 'microscopy only',
    'SampleSecondaryAntibody': 'microscopy only',
    'HardcopyDeviceSoftwareVersion': 'deprecated by BIDS; never emit',
    'Instructions': 'user-supplied; describes the session, not the scan',
    'TaskDescription': 'user-supplied',
    'CogAtlasID': 'user-supplied',
    'CogPOID': 'user-supplied',
}

#: Keys we emit that BIDS does not define. Legal -- a sidecar may carry extra keys --
#: but recorded here so they are distinguishable from a typo'd real field, and so the
#: guard test below can tell "deliberate" from "unaccounted for".
NON_SCHEMA_KEYS = {
    'CoilConfigName': 'ACQ_coil_config_file; useful provenance with no BIDS equivalent',
    'PhaseEncodingAxis': 'the PE axis without a polarity claim. BIDS '
                         'PhaseEncodingDirection has no unsigned value, so a bare "j" '
                         'would assert positive polarity we cannot prove. Same key '
                         'dcm2niix emits when it cannot determine the sign',
}


DATASET_DESC_REF = {
    'Name': 'Untitled',
    # Filled from the loaded schema (lib.bids.BIDS_VERSION) at write time; the key is
    # kept here to hold its position in the emitted JSON. Left empty on purpose: an
    # unfilled value is stripped with the other placeholders, which is a safer failure
    # than shipping a version literal that has drifted from the schema we validate with.
    'BIDSVersion': '',
    'DatasetType': 'raw',
    'License': '',
    'Authors': [],
    'Acknowledgements': '',
    'HowToAcknowledge': '',
    'Funding': [],
    'EthicsApprovals': [],
    'ReferencesAndLinks': [],
    'DatasetDOI': '',
}

XYZT_UNITS = {'EPI': ('mm', 'sec')}
