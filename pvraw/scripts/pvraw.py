import argparse
import contextlib
import json
import os
import re
import sys
import warnings

from .. import BrukerLoader, __version__
from ..lib import asl, derived
from ..lib.errors import FileNotValidError, InvalidApproach, ValueConflictInField
from ..lib.utils import get_value, mkdir, save_meta_files, set_rescale


def main():
    parser = argparse.ArgumentParser(prog='pvraw',
                                     description="pvraw command-line interface")
    parser.add_argument("-v", "--version", action='version', version=f'%(prog)s v{__version__}')

    subparsers = parser.add_subparsers(title='Sub-commands',
                                       description='To run this command, you must specify one of the functions listed'
                                                   'below next to the command. For more information on each function, '
                                                   'use -h next to the function name to call help document.',
                                       help='description',
                                       dest='function',
                                       metavar='command')

    # Help text shared by more than one sub-command, so the same option cannot end up
    # documented two different ways. Every option states its default here.
    input_str = "input raw Bruker data"
    input_dir_str = "input directory that contains multiple raw Bruker data"
    output_dir_str = "output directory name (default: Data)"
    output_fnm_str = ("output filename, without the extension (default: <SubjID>_<StudyID>, "
                      "or the name of the input folder when the dataset has no subject file)")
    # The JSON sidecar is now always written. -b/--bids is accepted and ignored so
    # existing command lines keep working, and is hidden from --help.
    bids_opt = argparse.SUPPRESS
    subjtype_opt = ("override subject type in case the original setting was not properly set. "
                    "available options are (Biped, Quadruped, Phantom, Other, OtherAnimal) "
                    "(default: the subject type recorded in the data)")
    position_opt = ("the position the animal was actually in, as <BodyPart>_<Side>; BodyParts are "
                    "(Head, Foot, Tail), sides are (Supine, Prone, Left, Right), e.g. Foot_Supine. "
                    "The position recorded in the data is what ParaVision was told, and is not "
                    "trusted (default: Head_Prone, i.e. prone, head first)")
    # ADR 0002: brukerapi exposes one scaling switch, so slope and offset cannot be
    # suppressed independently. --ignore-slope and --ignore-offset are aliases.
    rescale_opt = ("write the raw stored values, with no slope or offset in the header "
                   "(default: keep the scaling)")
    slope_opt = f"alias of --ignore-rescale, slope cannot be suppressed on its own; {rescale_opt}"
    offset_opt = f"alias of --ignore-rescale, offset cannot be suppressed on its own; {rescale_opt}"
    localizer_opt = ("skip the scan if it is a localizer/tripilot "
                     "(default: skip; pass --no-ignore-localizer to convert them)")

    info = subparsers.add_parser("info", help='Prints out the information of the internal contents in Bruker raw data')
    info.add_argument("input", help=input_str, type=str)
    info.add_argument("--json", help="print the summary as JSON on stdout; warnings go to "
                                     "stderr so stdout stays parsable "
                                     "(default: human-readable text)",
                      action='store_true')

    nii = subparsers.add_parser("tonii", help='Convert a single raw Bruker data into NifTi file(s)')
    niiall = subparsers.add_parser("tonii_all", help="Convert All raw Bruker data located in the input directory")
    bids_helper = subparsers.add_parser("bids_helper", help="Creates a BIDS datasheet "
                                                            "for guiding BIDS data converting.")
    bids_convert = subparsers.add_parser("bids_convert", help="Convert ALL raw Bruker data located "
                                                              "in the input directory based on the BIDS datasheet")

    # Adding arguments for each parser
    # tonii
    nii.add_argument("input", help=input_str, type=str)
    nii.add_argument("-b", "--bids", help=bids_opt, action=argparse.BooleanOptionalAction,
                     default=False)
    nii.add_argument("-o", "--output", help=output_fnm_str, type=str, default=None)
    nii.add_argument("-s", "--scanid", help="Scan ID, option to specify particular scans to "
                                            "convert; one id or a comma-separated list of them, "
                                            "e.g. -s 3 or -s 3,4,7 "
                                            "(default: convert every scan)",
                     type=id_list, metavar='ID[,ID...]')
    nii.add_argument("-r", "--recoid", help="RECO ID, option to specify particular "
                                            "reconstruction ids to convert, as one id or a "
                                            "comma-separated list; only read together with -s, "
                                            "since without it every reconstruction of every scan "
                                            "is converted (default: 1)",
                     type=id_list, default=[1], metavar='ID[,ID...]')
    nii.add_argument("-t", "--subjecttype", help=subjtype_opt, type=str, default=None)
    nii.add_argument("-p", "--position", help=position_opt, type=str, default=None)
    nii.add_argument("--ignore-slope", help=slope_opt, action=argparse.BooleanOptionalAction,
                     default=False)
    nii.add_argument("--ignore-offset", help=offset_opt, action=argparse.BooleanOptionalAction,
                     default=False)
    nii.add_argument("--ignore-rescale", help=rescale_opt, action=argparse.BooleanOptionalAction,
                     default=False)
    nii.add_argument("--ignore-localizer", help=localizer_opt,
                     action=argparse.BooleanOptionalAction, default=True)

    # tonii_all
    niiall.add_argument("input", help=input_dir_str, type=str)
    niiall.add_argument("-o", "--output", help=output_dir_str, type=str, default='Data')
    niiall.add_argument("-b", "--bids", help=bids_opt, action=argparse.BooleanOptionalAction,
                        default=False)
    niiall.add_argument("-t", "--subjecttype", help=subjtype_opt, type=str, default=None)
    niiall.add_argument("-p", "--position", help=position_opt, type=str, default=None)
    niiall.add_argument("--ignore-slope", help=slope_opt, action=argparse.BooleanOptionalAction,
                        default=False)
    niiall.add_argument("--ignore-offset", help=offset_opt, action=argparse.BooleanOptionalAction,
                        default=False)
    niiall.add_argument("--ignore-rescale", help=rescale_opt,
                        action=argparse.BooleanOptionalAction, default=False)
    niiall.add_argument("--ignore-localizer", help=localizer_opt,
                        action=argparse.BooleanOptionalAction, default=True)

    # bids_helper
    bids_helper.add_argument("input", help=input_dir_str, type=str)
    bids_helper.add_argument("output", help="output BIDS datasheet filename", type=str)
    bids_helper.add_argument("-f", "--format", help="file format of BIDS datasheets. Use this "
                                                    "option if you did not specify the extension "
                                                    "on output (default: csv)",
                             type=str, choices=('csv', 'tsv'), default='csv')
    bids_helper.add_argument("-j", "--json", help="create JSON syntax template for parsing "
                                                  "metadata from the header "
                                                  "(default: no template)",
                             action=argparse.BooleanOptionalAction, default=False)
    # Long-only on purpose: -s and -t mean --scanid and --subjecttype in the converting
    # sub-commands, and one letter must not mean two things.
    bids_helper.add_argument("--subj", help="switch subject and study IDs "
                                            "(default: keep the recorded subject ID)",
                             action=argparse.BooleanOptionalAction, default=False)
    bids_helper.add_argument("--sess", help="switch session and study ID "
                                            "(default: keep the recorded session ID)",
                             action=argparse.BooleanOptionalAction, default=False)

    # bids_convert
    bids_convert.add_argument("input", help=input_dir_str, type=str)
    bids_convert.add_argument("datasheet", help="input BIDS datahseet filename", type=str)
    bids_convert.add_argument("-j", "--json", help="input JSON syntax template filename "
                                                   "(default: none, the sidecars carry only what "
                                                   "the converter derives)", type=str, default=None)
    bids_convert.add_argument("-o", "--output", help=output_dir_str, type=str, default='Data')
    bids_convert.add_argument("-t", "--subjecttype", help=subjtype_opt, type=str, default=None)
    bids_convert.add_argument("-p", "--position", help=position_opt, type=str, default=None)
    bids_convert.add_argument("--ignore-slope", help=slope_opt,
                              action=argparse.BooleanOptionalAction, default=False)
    bids_convert.add_argument("--ignore-offset", help=offset_opt,
                              action=argparse.BooleanOptionalAction, default=False)
    bids_convert.add_argument("--ignore-rescale", help=rescale_opt,
                              action=argparse.BooleanOptionalAction, default=False)

    args = parser.parse_args()

    if args.function == 'info':
        try:
            study = BrukerLoader(args.input)
        except FileNotValidError as error:
            print(error.message, file=sys.stderr)
            sys.exit(1)
        if not study.is_pvdataset:
            print(f"'{args.input}' is not a valid PvDataset "
                  "(no subject file or no scans found).", file=sys.stderr)
            sys.exit(1)
        if args.json:
            json.dump(study.info_dict(), sys.stdout, indent=2)
            print()
        else:
            study.info()

    elif args.function == 'tonii':
        path     = args.input
        study    = BrukerLoader(path)
        scale_mode = set_rescale(args)
        ignore_localizer = args.ignore_localizer
        study = override_header(study, args.subjecttype, args.position)

        if study.is_pvdataset:
            if args.output:
                output = args.output
            elif study.subj_id is not None:
                output = f'{study.subj_id}_{study.study_id}'
            else:
                # standalone scan without a subject file: name after the input dir
                output = os.path.basename(os.path.normpath(path))
            # -s and -r each take a list. Without -s the study is converted whole, and
            # -r is not read: one reco id means nothing across scans that do not share it.
            all_scans = sorted(set(study.avail_reco_id) | set(study.avail_scan_id))
            for scan_id in (args.scanid or all_scans):
                if scan_id not in all_scans:
                    print(f'No ScanID:{scan_id} in this study, available are '
                          f'{all_scans}; skipping.')
                    continue
                avail = study.avail_reco_id.get(scan_id) or []
                scanname = str(get_value(study.get_acqp(scan_id), 'ACQ_scan_name'))
                scanname = scanname.replace(' ', '-')
                if _is_mrs_scan(study, scan_id):
                    if args.scanid:
                        mrs_targets = []
                        for req_rid in args.recoid:
                            _src = study.get_mrs_sources(scan_id, reco_id=req_rid)
                            if _src['primary'] is None:
                                print(f'Skipped (no loadable MRS data): ScanID:{scan_id}, RecoID:{req_rid}')
                                continue
                            mrs_targets.append((_src['reco_id'] or req_rid, _src))
                    else:
                        mrs_targets = _collect_mrs_entries(study, scan_id)
                        if not mrs_targets:
                            print(f'Skipped (no loadable MRS data): ScanID:{scan_id}')
                            continue
                    for rid, sources in mrs_targets:
                        output_fname = f'{output}-{str(scan_id).zfill(2)}-{rid}-{scanname}'
                        try:
                            study.save_mrs(scan_id, output_fname, reco_id=rid)
                            print(f'NIfTI-MRS file is generated... [{output_fname}]')
                            if sources['reference'] is not None:
                                ref_fname = f'{output_fname}_mrsref'
                                study.save_mrs(scan_id, ref_fname, reco_id=rid, is_ref=True)
                                print(f'NIfTI-MRS reference is generated... [{ref_fname}]')
                        except Exception as e:
                            report_conversion_error(scan_id, rid, e)
                    continue
                if not avail:
                    continue
                if ignore_localizer and is_localizer(study, scan_id, avail[0]):
                    print(f'Identified a localizer, the file will not be converted: ScanID:{scan_id!s}')
                    continue
                for reco_id in (args.recoid if args.scanid else avail):
                    if reco_id not in avail:
                        print(f'No RecoID:{reco_id} for ScanID:{scan_id}, available are '
                              f'{avail}; skipping.')
                        continue
                    output_fname = f'{output}-{str(scan_id).zfill(2)}-{reco_id}-{scanname}'
                    try:
                        written = study.save_as(scan_id, reco_id, output_fname, scale_mode=scale_mode)
                        save_meta_files(study, args, scan_id, reco_id, output_fname, written=written)
                        print(f'NifTi file is generated... [{output_fname}]')
                    except Exception as e:
                        report_conversion_error(scan_id, reco_id, e)
        else:
            print(f'{path} is not PvDataset.')

    elif args.function == 'tonii_all':
        from os.path import isdir, isfile
        from os.path import join as opj

        path = args.input
        scale_mode = set_rescale(args)
        ignore_localizer = args.ignore_localizer
        invalid_error_message = f'[Error] Invalid input path: {path}\n'
        empty_folder = '        The input path does not contain any raw data.'
        wrong_target = '        The input path indicates raw data itself. \n' \
                       '        You must input the parents folder instead of path of the raw data\n' \
                       '        If you want to convert single session raw data, use (tonii) instead.'

        list_of_raw = sorted([d for d in os.listdir(path) if isdir(opj(path, d)) \
                              or (isfile(opj(path, d)) and (('zip' in d) or ('PvDataset' in d)))])
        if not len(list_of_raw):
            # raise error with message if the folder is empty (or does not contains any PvDataset)
            print(invalid_error_message, empty_folder)
            raise InvalidApproach(invalid_error_message)
        if BrukerLoader(path).is_pvdataset:
            # raise error if the input path is identified as PvDataset
            print(invalid_error_message, wrong_target)
            raise InvalidApproach(invalid_error_message)

        base_path = args.output
        mkdir(base_path)
        for raw in list_of_raw:
            sub_path = os.path.join(path, raw)
            study = BrukerLoader(sub_path)
            if study.is_pvdataset:
                study = override_header(study, args.subjecttype, args.position)
                if len(study.avail_scan_id):
                    subj_path = os.path.join(base_path, f'sub-{study.subj_id}')
                    mkdir(subj_path)
                    sess_path = os.path.join(subj_path, f'ses-{study.session_id}')
                    mkdir(sess_path)
                    all_scans = sorted(set(study.avail_reco_id) | set(study.avail_scan_id))
                    for scan_id in all_scans:
                        recos = study.avail_reco_id.get(scan_id) or []
                        if _is_mrs_scan(study, scan_id):
                            mrs_entries = _collect_mrs_entries(study, scan_id)
                            if not mrs_entries:
                                print(f'Skipped (no loadable MRS data): ScanID:{scan_id}')
                                continue
                            output_path = os.path.join(sess_path, 'mrs')
                            mkdir(output_path)
                            filename = f'sub-{study.subj_id}_ses-{study.session_id}_{str(scan_id).zfill(2)}'
                            for rid, sources in mrs_entries:
                                mrs_stem = f'{filename}_reco-{str(rid).zfill(2)}'
                                try:
                                    study.save_mrs(scan_id, mrs_stem, dir=output_path, reco_id=rid)
                                    if sources['reference'] is not None:
                                        study.save_mrs(scan_id, f'{mrs_stem}_mrsref',
                                                       dir=output_path, reco_id=rid, is_ref=True)
                                except Exception as e:
                                    report_conversion_error(scan_id, rid, e)
                            continue
                        if not recos:
                            continue
                        method = scanMethod(study, scan_id)
                        if method is None:
                            # A scan can carry reconstruction data (2dseq) without a
                            # method file (e.g. an adjustment/reference scan). Skip it
                            # rather than fail on the method lookup below.
                            print(f'ScanID:{scan_id} has no method file; skipping.')
                            continue
                        if ignore_localizer and is_localizer(study, scan_id, recos[0]): # add option to exclude localizer during mass conversion
                            print(f'Identified a localizer, the file will not be converted: ScanID:{scan_id!s}')
                        else:
                            if re.search('epi', method, re.IGNORECASE) and not re.search('dti', method, re.IGNORECASE):
                                output_path = os.path.join(sess_path, 'func')
                            elif re.search('dti', method, re.IGNORECASE):
                                output_path = os.path.join(sess_path, 'dwi')
                            elif re.search('flash', method, re.IGNORECASE) or re.search('rare', method, re.IGNORECASE):
                                output_path = os.path.join(sess_path, 'anat')
                            else:
                                output_path = os.path.join(sess_path, 'etc')
                            mkdir(output_path)
                            filename = f'sub-{study.subj_id}_ses-{study.session_id}_{str(scan_id).zfill(2)}'
                            for reco_id in recos:
                                output_fname = os.path.join(output_path, f'{filename}_reco-{str(reco_id).zfill(2)}')
                                try:
                                    written = study.save_as(scan_id, reco_id, output_fname, scale_mode=scale_mode)
                                    save_meta_files(study, args, scan_id, reco_id, output_fname, written=written)
                                except Exception as e:
                                    report_conversion_error(scan_id, reco_id, e)
                    print(f'{raw} is converted...')
                else:
                    print(f'{raw} does not contains any scan data to convert...')
            else:
                print(f'{raw} is not PvDataset.')

    elif args.function == 'bids_helper':
        import pandas as pd

        from ..lib import tabular
        path = os.path.abspath(args.input)
        ds_output = os.path.abspath(args.output)
        make_json = args.json
        swap_id = args.subj
        swap_sess = args.sess

        if swap_id and swap_sess:
            warnings.warn('\nBoth switch subject/study IDs and switch session/study ID options are on. You probably do not want this!\n')

        # [220202] for back compatibility
        ds_fname, ds_output_ext = os.path.splitext(ds_output)
        if ds_output_ext in ['.csv', '.tsv']:
            # infer format from extension
            ds_format = ds_output_ext[1:]
        else:
            ds_format = args.format

        # [220202] make compatible with csv and tsv
        output = f'{ds_fname}.{ds_format}' 

        Headers = ['RawData', 'SubjID', 'SessID', 'ScanID', 'RecoID', 'DataType',
                   'task', 'acq', 'ce', 'rec', 'dir', 'run', 'inv', 'flip', 'mt', 'part',
                   'nuc', 'voi', 'modality', 'b0group', 'Start', 'End']
        df = pd.DataFrame(columns=Headers)

        # if the path directly contains scan files for one participant
        if 'subject' in os.listdir(path):
            dNames = ['']
        else:         # old way, when you run against the parent folder (which contains one or more scan folder).
            dNames = sorted(os.listdir(path))

        study_dates = {}    # RawData -> study date, for the collision warning
        claims = {}         # (SubjID, SessID, DataType, method, task) -> {RawData, ...}
        for dname in dNames:
            dpath = os.path.join(path, dname)

            try:
                dset = BrukerLoader(dpath)
            except Exception:
                dset = None

            if dset is not None and dset.is_pvdataset:
                rawdata = dset.path
                study_dates[rawdata] = tabular.session_date(dset.subject)

                if swap_id:
                    subj_id = dset.study_id
                else:
                    subj_id = dset.subj_id

                if swap_sess:
                    sess_id = dset.study_id
                else:
                    sess_id = dset.session_id

                # make subj_id bids appropriate
                subj_id = cleanSubjectID(subj_id)

                # make sess_id bids appropriate
                sess_id = cleanSessionID(sess_id)

                all_scan_ids = sorted(set(dset.avail_scan_id) | set(dset.avail_reco_id))
                for scan_id in all_scan_ids:
                    recos = dset.avail_reco_id.get(scan_id) or []
                    if _is_mrs_scan(dset, scan_id):
                        from ..lib import mrs as _mrs

                        method_obj = dset.get_method(scan_id)
                        acqp_obj = dset.get_acqp(scan_id)
                        # Prefer per-reco fid_proc.64 when present; otherwise emit one
                        # scan-level entry (pv2tsdata / fid / ser / rawdata.job0) so
                        # multi-reco 2dseq folders do not duplicate the raw FID.
                        mrs_entries = _collect_mrs_entries(dset, scan_id, warn_missing=True)
                        for _rid, _src in mrs_entries:
                            vp = _read_visu_pars_any(dset, scan_id, _rid)
                            suffix = _mrs.classify_mrs(method_obj, acqp_obj, vp, is_ref=False)
                            nuc = _mrs.nucleus_label(method_obj, acqp_obj, vp)
                            base_row = dict(zip(Headers, [rawdata, subj_id, sess_id, scan_id, _rid, 'mrs']))
                            if nuc.upper() != '1H':
                                base_row['nuc'] = nuc
                            main_row = dict(base_row, modality=suffix)
                            df = pd.concat([df, pd.DataFrame([main_row])], ignore_index=True)
                            if _src['reference'] is not None:
                                ref_row = dict(base_row, modality='mrsref')
                                df = pd.concat([df, pd.DataFrame([ref_row])], ignore_index=True)
                            m_str = scanMethod(dset, scan_id) or suffix
                            claims.setdefault((subj_id, sess_id, 'mrs', m_str, None), set()).add(rawdata)
                        continue
                    if not recos:
                        continue
                    from ..lib import bids as _bids

                    # Guard non-MRI modalities (PV360 PET/CT) BEFORE checking for an
                    # MRI method file: PET/CT scans use configscan/acqp/reco +
                    # visu_pars and may carry no MRI method file (FILE_FORMAT.md §13.4).
                    non_mri_recos = {
                        _rid for _rid in recos
                        if _bids.is_non_mri_modality(dset.get_visu_pars(scan_id, _rid))
                    }

                    method = scanMethod(dset, scan_id)
                    if method is None and not non_mri_recos:
                        # Reconstruction data with no method file (e.g. an
                        # adjustment/reference scan): can't be classified, so skip
                        # it rather than fail on the method lookup below.
                        warnings.warn(f'ScanID:[{scan_id}] has no method file; skipping.')
                        continue
                    # For FieldMap scans, check across all recos of the scan whether
                    # both a Hz B0 map and a companion magnitude image exist. BIDS Case 3
                    # (_fieldmap) requires a matching _magnitude file; PV6/7/360 MAPSHIM
                    # scans that only write a standalone Hz reco are routed to 'etc'
                    # (sourcedata/) rather than failing FIELDMAP_WITHOUT_MAGNITUDE_FILE.
                    scan_fmap_has_hz = False
                    scan_fmap_has_mag = False
                    if method is not None and assignDataType(method) == 'fmap':
                        for _rid in recos:
                            _vp = dset.get_visu_pars(scan_id, _rid)
                            _fg = dset.get_frame_groups(scan_id, _rid)
                            _sfxs = [m for m, _, _ in _bids.fieldmap_plan(_vp, _fg)]
                            if 'fieldmap' in _sfxs:
                                scan_fmap_has_hz = True
                            if any(s.startswith('magnitude') for s in _sfxs):
                                scan_fmap_has_mag = True

                    for reco_id in recos:
                        if method is None and reco_id not in non_mri_recos:
                            warnings.warn(f'ScanID:[{scan_id}] has no method file; skipping.')
                            continue
                        dataset = dset.study.get_scan(scan_id).get_dataset(reco_id)
                        visu_pars = dset.get_visu_pars(scan_id, reco_id)
                        if (dset._get_dim_info(visu_pars, dataset=dataset)[1] == 'spatial_only'
                                and not is_localizer(dset, scan_id, reco_id)):
                            groups = dset.get_frame_groups(scan_id, reco_id)
                            derived_map = None
                            dti_map_list = []
                            fmap_plan = None

                            # Guard non-MRI modalities (PV360 PET/CT) so they are
                            # never misclassified as MRI while BIDS pet/ is deferred.
                            if reco_id in non_mri_recos or _bids.is_non_mri_modality(visu_pars):
                                mod_id = get_value(visu_pars, 'VisuInstanceModality')
                                datatype = 'etc'
                                warnings.warn(
                                    f'ScanID:[{scan_id}] RecoID:[{reco_id}] has '
                                    f'VisuInstanceModality={mod_id!r} (non-MRI); '
                                    'PET/CT BIDS conversion is deferred and scan is marked as "etc".')
                            elif derived.is_derived(groups):
                                found = derived.isa_map(visu_pars, method=dset.get_method(scan_id))
                                dti_map_list = derived.dti_maps(visu_pars) if not found else []
                                if found:
                                    _, derived_map, _ = found
                                    datatype = 'anat'
                                elif dti_map_list:
                                    datatype = 'dwi'
                                else:
                                    datatype = 'etc'
                                    warnings.warn(
                                        f'ScanID:[{scan_id}] RecoID:[{reco_id}] is a derived '
                                        'reconstruction with no single BIDS suffix (tensor or '
                                        'unrecognised fit); it goes to derivatives/.')
                            elif derived.is_derived_registered(visu_pars):
                                datatype = 'etc'
                                warnings.warn(
                                    f'ScanID:[{scan_id}] RecoID:[{reco_id}] is a '
                                    'DERIVED_REGISTERED reconstruction (e.g. OrthoReformating); '
                                    'routed to derivatives/.')
                            elif asl.labeling_type(method):
                                if asl.is_paired_asl(method, dset.get_method(scan_id), visu_pars):
                                    datatype = 'perf'
                                else:
                                    datatype = 'etc'
                                    warnings.warn(
                                        f'ScanID:[{scan_id}] RecoID:[{reco_id}] is single-mode '
                                        'ASL without control/label pairs; marked as "etc".')
                            else:
                                datatype = assignDataType(method)
                                if datatype == 'func' and numRepetitions(dset, scan_id) <= 1:
                                    datatype = 'etc'
                                    warnings.warn(f'ScanID:[{scan_id}] is a single-volume EPI '
                                                  '(PVM_NRepetitions<=1), not a BOLD time-series. '
                                                  'Marked as "etc"; set DataType/modality in the '
                                                  'datasheet to convert it.')
                                elif datatype == 'anat' and re.search('rarevtr', method, re.IGNORECASE) \
                                        and any(name == 'movie' and size > 1 for name, size in groups):
                                    datatype = 'etc'
                                    warnings.warn(
                                        f'ScanID:[{scan_id}] RecoID:[{reco_id}] is a variable-TR '
                                        'RAREVTR stack; marked as "etc" rather than T2w.')
                                elif datatype == 'fmap' and scan_fmap_has_hz and not scan_fmap_has_mag:
                                    datatype = 'etc'
                                    warnings.warn(
                                        f'ScanID:[{scan_id}] RecoID:[{reco_id}] is a B0 fieldmap '
                                        'without a companion magnitude reconstruction; BIDS requires '
                                        'a matching _magnitude file (FIELDMAP_WITHOUT_MAGNITUDE_FILE), '
                                        'so it is marked as "etc" (sourcedata/).')
                                elif datatype == 'fmap':
                                    fmap_plan = _bids.fieldmap_plan(
                                        visu_pars, groups, has_hz_sibling=scan_fmap_has_hz
                                    )
                                    if not fmap_plan:
                                        datatype = 'etc'
                                        warnings.warn(
                                            f'ScanID:[{scan_id}] RecoID:[{reco_id}] is a phase '
                                            'reconstruction on a FieldMap scan that already has a '
                                            'direct Hz B0 map; marked as "etc" (sourcedata/) so '
                                            'only the direct fieldmap/magnitude pair is written to '
                                            'fmap/.')

                            item = dict(zip(Headers, [rawdata, subj_id, sess_id, scan_id, reco_id, datatype]))

                            if datatype == 'func':
                                item['task'] = bidsTaskLabel(visu_pars)
                            claim_method = method or str(get_value(visu_pars, 'VisuInstanceModality') or '')
                            claims.setdefault((subj_id, sess_id, datatype, claim_method, item.get('task')),
                                              set()).add(rawdata)

                            rows_to_add = []
                            if datatype == 'fmap':
                                for m, s, e in fmap_plan:
                                    row_item = dict(item)
                                    row_item['modality'] = m
                                    row_item['Start'] = s
                                    row_item['End'] = e
                                    rows_to_add.append(row_item)
                            elif datatype == 'perf':
                                item['modality'] = 'asl'
                                rows_to_add.append(item)
                            elif dti_map_list:
                                for _, suffix in dti_map_list:
                                    row_item = dict(item)
                                    row_item['modality'] = suffix
                                    rows_to_add.append(row_item)
                            elif datatype == 'dwi':
                                item['modality'] = 'dwi'
                                rows_to_add.append(item)
                            elif derived_map:
                                item['modality'] = derived_map
                                rows_to_add.append(item)
                            elif datatype == 'anat' and re.search('MGE', method, re.IGNORECASE):
                                item['modality'] = ('MEGRE'
                                                    if dset.is_multi_echo(scan_id, reco_id)
                                                    else 'T2starw')
                                rows_to_add.append(item)
                            elif datatype == 'anat' and re.search('MSME|RAREVTR', method, re.IGNORECASE):
                                item['modality'] = ('MESE'
                                                    if dset.is_multi_echo(scan_id, reco_id)
                                                    else 'T2w')
                                rows_to_add.append(item)
                            else:
                                rows_to_add.append(item)

                            # Auto-populate BIDS part- entity (and split FG_COMPLEX into
                            # part-real / part-imag rows) when allowed by the BIDS schema.
                            parts = _bids.complex_parts(visu_pars, groups) if datatype != 'etc' else []
                            for row_item in rows_to_add:
                                mod_sfx = (row_item.get('modality')
                                           or (_bids.default_suffix(datatype, method) if method else None))
                                if parts and mod_sfx and _bids.entity_allowed(datatype, mod_sfx, 'part'):
                                    for p_label in parts:
                                        p_row = dict(row_item)
                                        p_row['part'] = p_label
                                        df = pd.concat([df, pd.DataFrame([p_row])], ignore_index=True)
                                else:
                                    df = pd.concat([df, pd.DataFrame([row_item])], ignore_index=True)
        warnSessionCollisions(claims, study_dates)
        # -f is restricted to csv/tsv by argparse, and the extension branch above only
        # ever sets one of the two, so there is no third case to reject here.
        df.to_csv(output, index=None, sep=',' if ds_format == 'csv' else '\t')

        if make_json:
            # Imported here rather than at module scope: loading the BIDS schema costs a
            # 589 KB JSON parse, and only the BIDS sub-commands need it.
            from ..lib.bids import BIDS_VERSION

            json_fname = f'{ds_fname}.json'
            print('Creating JSON syntax template for parsing the BIDS required metadata '
                  f'(BIDS v{BIDS_VERSION}): {json_fname}')
            with open(json_fname, 'w') as f:
                from ..lib.reference import (
                    COMMON_META_REF,
                    FIELDMAP_META_REF,
                    FMRI_META_REF,
                )
                ref_dict = {'common': COMMON_META_REF,
                                'func': FMRI_META_REF,
                                'fmap': FIELDMAP_META_REF}
                json.dump(ref_dict, f, indent=4)

        print('[Important notice] The function helps to minimize the BIDS organization but does not guarantee that '
              'the dataset always meets the BIDS requirements. '
              'Therefore, after converting your data, we recommend validating '
              'your dataset using an official BIDS validator.')

    elif args.function == 'bids_convert':
        import pandas as pd

        from ..lib.utils import bids_validation, build_bids_json
        
        pd.options.mode.chained_assignment = None
        path = args.input
        datasheet = args.datasheet
        root_path = args.output
        datasheet_ext = os.path.splitext(datasheet)[-1]

        # [220202] make compatible with csv and tsv
        if 'csv' in datasheet_ext:
            df = pd.read_csv(datasheet, dtype={'SubjID': str, 'SessID': str, 'run': str}, index_col=None, header=0, sep=',')
        elif 'tsv' in datasheet_ext:
            df = pd.read_csv(datasheet, dtype={'SubjID': str, 'SessID': str, 'run': str}, index_col=None, header=0, sep='\t')
        else:
            print(f'{datasheet_ext} if not supported format.')
            raise InvalidApproach('Invalid input for datasheet!')
            
        json_fname = args.json
        scale_mode = set_rescale(args)

        # check if the project is session included
        if all(pd.isnull(df['SessID'])):
            # SessID was removed (not column, but value), this need to go to documentation
            include_session = False
        else:
            # if SessionID appears in datasheet, then by default session appears.
            include_session = True

        mkdir(root_path)

        # prepare the required file for converted BIDS dataset
        generateModalityAgnosticFiles(root_path, json_fname)

        # Rows for the modality-agnostic tables, collected while converting and
        # written once at the end: a subject's row is only correct after its scans
        # are known, and _scans.tsv needs the filenames the converter chose.
        participant_rows = []
        session_rows = {}        # subject label -> [session row, ...]
        scan_rows = {}           # (subject label, session label or None) -> [row, ...]
        mrs_links = {}           # (rawdata, scan_id, reco_id, subject, session) -> {'main': [...], 'ref': [...]}

        print('Inspect input BIDS datasheet...')

        claimed = {}    # output stem -> RawData that wrote it; see claimOutput
        # if the path directly contains scan files for one participant
        if 'subject' in os.listdir(path):
            dNames = ['']
        else:         # old way, when you run against the parent folder (which contains one or more scan folder).
            dNames = sorted(os.listdir(path))

        for dname in dNames:
            dpath = os.path.join(path, dname)
            try:
                dset = BrukerLoader(dpath)
                dset = override_header(dset, args.subjecttype, args.position)
                if dset.is_pvdataset:
                    rawdata = dset.path
                    filtered_dset = df[df['RawData'].isin([rawdata])].reset_index()

                    # add Filename, Dir, and Entities columns (object dtype)
                    filtered_dset['FileName'] = pd.Series([None] * len(filtered_dset),
                                                          index=filtered_dset.index, dtype=object)
                    filtered_dset['Dir'] = pd.Series([None] * len(filtered_dset),
                                                     index=filtered_dset.index, dtype=object)
                    filtered_dset['Entities'] = pd.Series([None] * len(filtered_dset),
                                                          index=filtered_dset.index, dtype=object)

                    if len(filtered_dset):
                        subj_id = next(iter(set(filtered_dset['SubjID'])))
                        subj_code = f'sub-{subj_id}'

                        filtered_dset = completeFieldsCreateFolders(df, filtered_dset, dset, include_session, root_path, subj_code)

                        run_assignments = resolveRunAssignments(filtered_dset)
                        conflict_tested = set()
                        converted_any = False
                        from ..lib import bids as _bids_mod
                        # Converting data according to the updated sheet
                        print(f'Converting {dname}...')

                        for i, row in filtered_dset.iterrows():
                            if pd.isnull(row.FileName) or pd.isnull(row.modality):
                                # No valid BIDS suffix, so it must not enter the
                                # validated tree -- but dropping it loses the scan.
                                # It goes to derivatives/ or sourcedata/ instead,
                                # both of which the validator ignores by definition.
                                try:
                                    convertUnvalidated(root_path, dset, row, subj_code,
                                                       include_session, scale_mode, claimed)
                                except Exception as e:
                                    report_conversion_error(row.ScanID, row.RecoID, e)
                                continue

                            claim_key = None
                            existing_files = (set(os.listdir(row.Dir))
                                              if (row.Dir and os.path.isdir(row.Dir)) else set())
                            try:
                                row_entities = dict(row.Entities) if isinstance(row.Entities, dict) else None
                                if pd.notnull(row.run):
                                    bids_validation(df, int(row['index']) if 'index' in row else i,
                                                    'run', row.run, 3, dtype=int)
                                run_val = run_assignments.get(i)
                                if run_val is not None:
                                    if row_entities is not None:
                                        row_entities['run'] = run_val
                                    fname = f'{row.FileName}_run-{run_val}'
                                else:
                                    fname = f'{row.FileName}'

                                stem_preview = (_bids_mod.build_stem(row_entities, str(row.modality))
                                                if row_entities is not None
                                                else f'{fname}_{row.modality}')
                                conflict_key = (row.Dir, stem_preview)
                                if conflict_key in conflict_tested:
                                    raise ValueConflictInField(
                                        f'ScanID:[{row.ScanID}] Conflict error. '
                                        'The [run] index value must be unique '
                                        'among the scans with the same modality.')
                                conflict_tested.add(conflict_key)

                                claim_key = os.path.join(row.Dir, stem_preview)
                                claimOutput(claimed, claim_key, rawdata)
                                written = build_bids_json(
                                    dset, row, fname, json_fname,
                                    scale_mode=scale_mode, entities=row_entities)
                                recordScanRows(
                                    scan_rows, root_path, dset, row, include_session,
                                    written)
                                if written and str(row.DataType).lower() == 'mrs':
                                    sess_lbl = (f'ses-{row.SessID}'
                                                if (include_session and pd.notnull(row.SessID))
                                                else None)
                                    m_key = (rawdata, int(row.ScanID),
                                             int(row.RecoID) if pd.notnull(row.RecoID) else 1,
                                             subj_code, sess_lbl)
                                    bucket = mrs_links.setdefault(m_key, {'main': [], 'ref': []})
                                    role = 'ref' if str(row.modality) == 'mrsref' else 'main'
                                    bucket[role].extend(written)
                                if written:
                                    converted_any = True
                            except Exception as e:
                                # Clean up any partial files written by the failed row before
                                # releasing the output claim so no orphan stays on disk.
                                if row.Dir and os.path.isdir(row.Dir):
                                    for created in set(os.listdir(row.Dir)) - existing_files:
                                        with contextlib.suppress(OSError):
                                            os.unlink(os.path.join(row.Dir, created))
                                if claim_key is not None and claimed.get(claim_key) == rawdata:
                                    del claimed[claim_key]
                                # One scan failing to convert must not abort the whole
                                # study's BIDS conversion. Report the exact failing row.
                                report_conversion_error(row.ScanID, row.RecoID, e)

                        # Record the participant only if at least one scan actually
                        # converted; otherwise participants.tsv would list a subject
                        # with no data (BIDS PARTICIPANT_ID_MISMATCH).
                        if converted_any:
                            recordParticipant(participant_rows, session_rows, dset,
                                              subj_code, filtered_dset, include_session)
                        print('...Done.')
            except FileNotValidError:
                pass

        writeFieldmapLinks(root_path, scan_rows)
        writeMrsReferenceLinks(root_path, mrs_links)
        writeParticipantTables(root_path, participant_rows, session_rows, scan_rows)
    else:
        parser.print_help()


def _pdata_reco_ids(dset, scan_id):
    """Sorted numbered PROCNO directories under ``pdata/`` (even without ``2dseq``)."""
    recos = set(dset.avail_reco_id.get(scan_id) or ())
    with contextlib.suppress(Exception):
        pdata = dset.study.get_scan(scan_id).pvobj.path / 'pdata'
        if pdata.exists() and pdata.is_dir():
            for child in pdata.iterdir():
                if child.is_dir() and child.name.isdigit():
                    recos.add(int(child.name))
    return sorted(recos)


def _read_visu_pars_any(dset, scan_id, reco_id):
    """Read ``visu_pars`` for ``(scan_id, reco_id)``, even when ``2dseq`` is absent."""
    recos = dset.avail_reco_id.get(scan_id) or []
    if reco_id in recos:
        with contextlib.suppress(Exception):
            return dset.get_visu_pars(scan_id, reco_id)
    with contextlib.suppress(Exception):
        from brukerapi.jcampdx import JCAMPDX

        vp_path = dset.study.get_scan(scan_id).pvobj.path / 'pdata' / str(int(reco_id)) / 'visu_pars'
        if vp_path.exists() and vp_path.is_file():
            return JCAMPDX(vp_path)
    return None


def _is_mrs_scan(dset, scan_id):
    """True when ``scan_id`` is an MRS scan, checking ``pdata/*/visu_pars`` if ``2dseq`` is absent."""
    if dset.is_mrs(scan_id):
        return True
    if not (dset.avail_reco_id.get(scan_id) or []):
        from ..lib import mrs as _mrs

        for rid in _pdata_reco_ids(dset, scan_id):
            vp = _read_visu_pars_any(dset, scan_id, rid)
            if vp is not None and _mrs.is_mrs_scan(
                method=dset.get_method(scan_id),
                acqp=dset.get_acqp(scan_id),
                visu_pars=vp,
            ):
                return True
    return False


def _collect_mrs_entries(dset, scan_id, warn_missing=False):
    """Return ``[(reco_id, sources), ...]`` for an MRS scan across ``pdata/`` and scan root."""
    pdata_recos = _pdata_reco_ids(dset, scan_id)
    entries = []
    for rid in pdata_recos:
        src = dset.get_mrs_sources(scan_id, reco_id=rid)
        if src['source_type'] == 'fid_proc':
            entries.append((rid, src))
    if not entries:
        src = dset.get_mrs_sources(scan_id)
        if src['primary'] is not None:
            entries.append((src['reco_id'] or (pdata_recos[0] if pdata_recos else 1), src))
        elif warn_missing:
            probe_errors = src.get('probe_errors') or []
            reason = (
                '; '.join(f'{name}: {err}' for name, err in probe_errors)
                if probe_errors else 'no MRS binary file found'
            )
            warnings.warn(
                f'ScanID:[{scan_id}] is an MRS scan with no loadable source '
                f'({reason}); skipping.',
                UserWarning,
            )
    return entries


def id_list(text):
    """A scan/reco id, or a comma-separated list of them: ``3`` or ``3,4,7``.

    One option that takes a list, rather than a repeatable option or a
    space-separated one: ``-s`` sits next to a positional input path, and a
    greedy ``nargs='+'`` would swallow it.
    """
    try:
        ids = [int(value) for value in text.split(',') if value.strip()]
    except ValueError:
        raise argparse.ArgumentTypeError(f'not a whole number: {text!r}') from None
    if not ids:
        raise argparse.ArgumentTypeError(f'no id given: {text!r}')
    return ids


def report_conversion_error(scan_id, reco_id, error):
    """Print a skip notice for non-image data, or a failure notice otherwise."""
    if 'non-image data' in str(error):
        print(f'Skipped (non-image data): ScanID:{scan_id}, RecoID:{reco_id}')
    else:
        print(f'Conversion failed: ScanID:{scan_id}, RecoID:{reco_id} ({error})')


def warnSessionCollisions(claims, study_dates):
    """Warn when the same kind of scan comes from two raw datasets of one subject and session.

    ParaVision files every study of a visit under one session, so several
    study directories (one per study template) share a session number; a
    directory whose name lost its session number falls back to
    ``SUBJECT_study_nr`` and can share one too. Scans of one datatype, method
    and task in two of them resolve to the same filename, and run indices are
    assigned within one dataset only. ``claims`` maps
    ``(SubjID, SessID, DataType, method, task)`` to the RawData names that hold
    such a scan; the warning lists them oldest first so the user can set run.
    """
    for (subj_id, sess_id, datatype, method, task), dirs in claims.items():
        if len(dirs) < 2:
            continue
        dirs = sorted(dirs, key=lambda d: (study_dates.get(d) or '', d))
        listing = ', '.join(f'{d} ({study_dates.get(d)})' for d in dirs)
        what = f'{datatype} {method}' + (f' task-{task}' if task else '')
        warnings.warn(f'sub-{subj_id} ses-{sess_id}: {what} comes from {len(dirs)} datasets: '
                      f'{listing}. They are studies of one ParaVision session, and run indices '
                      'are assigned within one dataset only, so these scans map to one file. '
                      'Set run (or SessID) in the datasheet, or bids_convert will refuse the second.')


def cleanSubjectID(subj_id):
    """To replace the underscore in subject id.
    Args:
        subj_id (str): the orignal subject id.
    Returns:
        str: the replaced subject id.
    """


    subj_id = str(subj_id)
    
    # underscore will mess up bids output
    if '_' in subj_id:
        subj_id = subj_id.replace('_', 'Underscore')
        # warn user that the subject/participantID has a '_' and is replaced with 'Underscore'
        warnings.warn('Participant or subject ID has "_"s, replaced with "Underscore" to make it bids compatiable. You should avoid use "_" in participant/subject ID for BIDS purpose')

    # Hyphen will mess up bids output
    if '-' in subj_id:
        subj_id = subj_id.replace('-', 'Hyphen')
        # warn user that the subject/participantID has a '-' and is replaced with 'Hyphen'
        warnings.warn('Participant or subject ID has "-"s, replaced with "Hyphen" to make it bids compatiable. You should avoid use "-" in participant/subject ID for BIDS purpose')

    # A BIDS label must be alphanumeric; drop any remaining special characters
    # (e.g. the '.' in a version-derived id like '3.7'), which are invalid in a
    # sub-<label> and make every file under the subject unrecognizable to the
    # BIDS validator.
    cleaned = re.sub(r'[^a-zA-Z0-9]', '', subj_id)
    if cleaned != subj_id:
        warnings.warn('Participant or subject ID had non-alphanumeric characters; '
                      'removed to make it BIDS compatible. Avoid special characters '
                      'in participant/subject IDs.')
        subj_id = cleaned
    return subj_id


# This could integrate with cleanSubjectID, but mind the different warning messages
def cleanSessionID(sess_id):
    """To replace the underscore in session id.
    Args:
        sess_id (str): the orignal session id.
    Returns:
        str: the replaced session id.
    """

    
    sess_id = str(sess_id)

    # underscore will mess up bids output
    if '_' in sess_id:
        sess_id = sess_id.replace('_', 'Underscore')
        # warn user that the subject/participantID has a '_' and is replaced with 'Underscore'
        warnings.warn('Session ID has "_"s, replaced with "Underscore" to make it bids compatiable. You should avoid use "_" in session ID for BIDS purpose')

    # Hyphen will mess up bids output
    if '-' in sess_id:
        sess_id = sess_id.replace('-', 'Hyphen')
        # warn user that the subject/participantID has a '-' and is replaced with 'Hyphen'
        warnings.warn('Session ID has "-"s, replaced with "Hyphen" to make it bids compatiable. You should avoid use "-" in session ID for BIDS purpose')

    # A BIDS label must be alphanumeric; drop any remaining special characters
    # (e.g. a '.' in a version-derived id), invalid in a ses-<label>.
    cleaned = re.sub(r'[^a-zA-Z0-9]', '', sess_id)
    if cleaned != sess_id:
        warnings.warn('Session ID had non-alphanumeric characters; removed to make '
                      'it BIDS compatible. Avoid special characters in session IDs.')
        sess_id = cleaned

    return sess_id


def bidsTaskLabel(visu_pars):
    """A BIDS task label (alphanumeric only) derived from the Bruker protocol name.

    func data must carry a ``task-`` entity; deriving it from the acquisition
    protocol gives an accurate, user-overridable default.
    """
    proto = (get_value(visu_pars, 'VisuAcquisitionProtocol')
             or get_value(visu_pars, 'VisuAcqSequenceName') or 'task')
    label = re.sub(r'[^0-9a-zA-Z]', '', str(proto))
    return label or 'task'


def scanMethod(dset, scan_id):
    """The Bruker method name of a scan, or None when unavailable.

    Reads PVM ``method`` first; on legacy PV2/3 datasets that lack both
    ``method`` and ``visu_pars``, falls back to ``acqp.ACQ_method`` or
    ``imnd.IMND_method``.
    """
    name = get_value(dset.get_method(scan_id), 'Method')
    if name is None:
        avail = dset.avail_reco_id.get(scan_id) or []
        visu_pars = dset.get_visu_pars(scan_id, avail[0]) if avail else None
        if visu_pars is None:
            name = get_value(dset.get_acqp(scan_id), 'ACQ_method')
            if name is None:
                try:
                    params = dset._parameters(scan_id)
                    name = get_value(params.get('imnd'), 'IMND_method')
                except Exception:
                    name = None
    return None if name is None else str(name)


def numRepetitions(dset, scan_id):
    """Number of temporal repetitions (volumes) for a scan; 1 when unknown."""
    try:
        nr = get_value(dset.get_method(scan_id), 'PVM_NRepetitions')
        if nr is None:
            nr = get_value(dset.get_acqp(scan_id), 'NR', 1)
        return int(nr) if nr is not None else 1
    except Exception:
        return 1


def assignDataType (method):
    """To assign the dataType based on method.

    The rules live in ``lib.bids.datatype_of_method`` (shared with ``info``'s
    conversion prediction); what this wrapper adds is the datasheet-editing
    guidance for the cases the user has to decide.

    Args:
        method (str): the Bruker method name (see scanMethod).
    Returns:
        str: the datatype.
    """
    from ..lib.bids import datatype_of_method

    datatype = datatype_of_method(method)
    if datatype == 'anat' and re.search('MSME', method, re.IGNORECASE):
        # warn user for MSME default to anat and MESE
        msg = "MSME found in your scan, default to anat DataType and MESE modality, " + \
        "please update the datasheet to indicate the proper DataType if different than default."
        warnings.warn(msg)
    elif datatype == 'etc':
        # warn user to manually update the DataType in datasheet
        msg = "\n \n ----- Important ----- \
        \n We do not know how to classify some of your scan and marked them as etc.\
        \n To produce valid BIDS outputs, please update the datasheet to indicate the proper DataType for them \n"
        warnings.warn(msg)

    return datatype


def generateModalityAgnosticFiles(root_path, json_fname):
    """To create ModalityAgnosticFiles in output folder.
    Args:
        root_path (str): the root output folder
        json_fname (str): I do not under why this variable is needed.
    Returns:
        nothing: just generate files.
    """
    import datetime
    import json
    from copy import deepcopy

    from ..lib.bids import BIDS_VERSION
    from ..lib.reference import DATASET_DESC_REF

    data_des = os.path.join(root_path, 'dataset_description.json')
    readme = os.path.join(root_path, 'README')
    changes = os.path.join(root_path, 'CHANGES')

    if not os.path.exists(data_des):
        desc = deepcopy(DATASET_DESC_REF)
        # Assigning an existing key keeps its position, so BIDSVersion stays second.
        desc['BIDSVersion'] = BIDS_VERSION
        # Record pvraw as the generator (BIDS recommended provenance).
        desc['GeneratedBy'] = [{'Name': 'pvraw',
                                    'Version': __version__,
                                    'CodeURL': 'https://github.com/CoBrALab/pvraw'}]
        # Drop empty placeholders so the sidecar only ships meaningful values.
        desc = {k: v for k, v in desc.items() if v not in ('', [], {})}
        with open(data_des, 'w') as f:
            json.dump(desc, f, indent=4)
    if not os.path.exists(readme):
        with open(readme, 'w') as f:
            f.write(f'This dataset was converted using pvraw (v{__version__}) on '
                    f'{datetime.datetime.now().astimezone().isoformat()}.\n')
            f.write('\n## Acquisition times\n'
                    'The `acq_time` columns hold the scanner clock as recorded, not a\n'
                    'shifted one. If you are sharing this dataset, shift the dates\n'
                    'first -- BIDS asks for that, and a converter cannot do it for you\n'
                    'without destroying the timing you may still need.\n')
            f.write('\n## Species\n'
                    'The `species` column is `n/a`: ParaVision records a body plan\n'
                    '(Biped/Quadruped/Phantom), never a binomial name. Fill it in --\n'
                    'BIDS reads an absent species as `homo sapiens`.\n')
            f.write('\n## How to cite?\n - https://doi.org/10.5281/zenodo.3818615\n')
    if not os.path.exists(changes):
        with open(changes, 'w') as f:
            f.write(f'1.0.0 {datetime.datetime.now().astimezone().date().isoformat()}\n'
                    f' - Dataset created with pvraw v{__version__}.\n')

    # participants.tsv and participants.json are deliberately NOT written here.
    # Both are written after conversion by writeParticipantTables, and only when
    # there is a participant to record: a study whose every scan is unclassifiable
    # produces no rows at all, and a sidecar written up front would then be left
    # describing a table that does not exist (SIDECAR_WITHOUT_DATAFILE).



def resolveRunAssignments(filtered_dset):
    """Assign BIDS ``run-`` labels consistently per ``(ScanID, RecoID)`` source.

    Colliding rows (identical directory, non-run entities including ``part``,
    and suffix) receive distinct zero-padded ``run`` indices. The assigned run
    is then propagated to every sibling row produced by the same
    ``(ScanID, RecoID)`` source (e.g. ``part-real``/``part-imag`` halves of an
    ``FG_COMPLEX`` reconstruction, dual-frame ``fieldmap``/``magnitude``, or
    sibling DTI derived maps), and between companion ``fieldmap``/``magnitude``
    reconstructions so paired files always share the same ``run-`` label.
    """
    import pandas as pd

    valid = []
    meta = {}
    assigned = {}
    source_runs = {}

    for idx, row in filtered_dset.iterrows():
        if pd.isnull(row.FileName) or pd.isnull(row.modality):
            continue
        valid.append(idx)
        entities = dict(row.Entities) if isinstance(row.Entities, dict) else None
        if entities is not None:
            base_entities = tuple(sorted(
                (k, str(v)) for k, v in entities.items() if k not in ('part', 'run')
            ))
            part = entities.get('part')
        else:
            base_entities = str(row.FileName)
            part = None
        base_key = (str(row.Dir), base_entities)
        modality = str(row.modality)
        exact_key = (base_key, part, modality)
        source_key = (row.ScanID, row.RecoID, base_key)
        meta[idx] = (row.ScanID, base_key, modality, exact_key, source_key)

        explicit = None
        if 'run' in row and pd.notnull(row.run):
            with contextlib.suppress(TypeError, ValueError):
                explicit = str(int(row.run)).zfill(2)
        assigned[idx] = explicit
        if explicit is not None:
            source_runs.setdefault(source_key, explicit)

    # 1. Assign runs for every colliding (Dir, entities-with-part, modality) group.
    exact_groups = {}
    for idx in valid:
        exact_groups.setdefault(meta[idx][3], []).append(idx)

    for idxs in exact_groups.values():
        if len(idxs) <= 1:
            continue
        used = {assigned[i] for i in idxs if assigned[i] is not None}
        for idx in idxs:
            if assigned[idx] is not None:
                continue
            src = meta[idx][4]
            if src in source_runs and source_runs[src] not in used:
                val = source_runs[src]
            else:
                n = 1
                while str(n).zfill(2) in used:
                    n += 1
                val = str(n).zfill(2)
            assigned[idx] = val
            used.add(val)
            source_runs.setdefault(src, val)

    # 2. Propagate each source reconstruction's run to all its sibling rows.
    for idx in valid:
        if assigned[idx] is None:
            src = meta[idx][4]
            if src in source_runs:
                assigned[idx] = source_runs[src]

    # 3. Keep BIDS Case 1/2/3 fieldmap + magnitude companions on the same run.
    fmap_mods = ('fieldmap', 'phase1', 'phase2', 'phasediff')
    mag_mods = ('magnitude', 'magnitude1', 'magnitude2')
    scan_mag_runs = {}
    scan_fm_runs = {}
    base_mag_runs = {}
    for idx in valid:
        scan_id, base_key, modality, _, _ = meta[idx]
        if modality in mag_mods:
            base_mag_runs.setdefault(base_key, []).append(assigned[idx])
            if assigned[idx] is not None:
                scan_mag_runs.setdefault((scan_id, base_key), assigned[idx])
        elif modality in fmap_mods and assigned[idx] is not None:
            scan_fm_runs.setdefault((scan_id, base_key), assigned[idx])

    for idx in valid:
        if assigned[idx] is not None:
            continue
        scan_id, base_key, modality, _, _ = meta[idx]
        if modality in fmap_mods:
            if (scan_id, base_key) in scan_mag_runs:
                assigned[idx] = scan_mag_runs[(scan_id, base_key)]
            elif modality == 'fieldmap':
                mags = base_mag_runs.get(base_key, [])
                if mags and all(r is not None for r in mags):
                    assigned[idx] = mags[0]
        elif modality in mag_mods and (scan_id, base_key) in scan_fm_runs:
            assigned[idx] = scan_fm_runs[(scan_id, base_key)]

    return assigned


def claimOutput(claimed, stem, rawdata):
    """Refuse to write one output stem twice in one conversion.

    Two raw datasets with the same SubjID and SessID -- two studies of one
    ParaVision session (one per study template), or directories without a
    session number that fell back to SUBJECT_study_nr -- can resolve to the same
    filename. The later one would silently overwrite the earlier one. The
    converter assigns run indices within one dataset only, so nothing else
    catches this.
    """
    if stem in claimed:
        raise ValueConflictInField(
            f'{claimed[stem]} already wrote {os.path.basename(stem)}; {rawdata} maps to the same '
            'file. The two datasets share subject and session: give the datasheet rows '
            'different run (or SessID) values.')
    claimed[stem] = rawdata


def convertUnvalidated(root_path, dset, row, subj_code, include_session, scale_mode, claimed):
    """Convert a scan that has no valid BIDS datatype, outside the validated tree.

    Two destinations, because they are two different things. A ParaVision-computed
    stack with no single BIDS suffix -- a DTI tensor reconstruction, an unrecognised
    fit -- is a derivative. A scan we simply could not classify is not derived at
    all; it is source data we are declining to interpret.

    Both directories are ignored by the validator by definition, so the data is kept
    without costing an error. Naming inside them is ours, so it is the plainest thing
    that stays traceable to the scan it came from.
    """
    import pandas as pd

    from ..lib import derived

    try:
        groups = dset.get_frame_groups(row.ScanID, row.RecoID)
    except Exception:
        groups = []
    if derived.is_derived(groups) or derived.is_derived_registered(
            dset.get_visu_pars(row.ScanID, row.RecoID)):
        base = os.path.join(root_path, 'derivatives', 'pvraw')
        writeDerivativesDescription(base)
    else:
        base = os.path.join(root_path, 'sourcedata')

    parts = [subj_code]
    if include_session and pd.notnull(row.SessID):
        parts.append(f'ses-{row.SessID}')
    directory = os.path.join(base, *parts)
    mkdir(directory)
    stem = '_'.join([*parts, f'scan-{row.ScanID}', f'reco-{row.RecoID}'])
    claimOutput(claimed, os.path.join(directory, stem), dset.path)

    niiobj = dset.get_niftiobj(row.ScanID, row.RecoID, scale_mode=scale_mode)
    for i, nii in enumerate(niiobj if isinstance(niiobj, list) else [niiobj]):
        name = f'{stem}_chunk-{str(i + 1).zfill(2)}' if isinstance(niiobj, list) and \
            len(niiobj) > 1 else stem
        nii.to_filename(os.path.join(directory, f'{name}.nii.gz'))


def writeDerivativesDescription(base):
    """The dataset_description.json a derivatives directory needs to stand alone."""
    import json

    from ..lib.bids import BIDS_VERSION

    mkdir(base)
    path = os.path.join(base, 'dataset_description.json')
    if os.path.exists(path):
        return
    with open(path, 'w') as f:
        json.dump({
            'Name': 'pvraw derived reconstructions',
            'BIDSVersion': BIDS_VERSION,
            'DatasetType': 'derivative',
            'GeneratedBy': [{'Name': 'pvraw', 'Version': __version__,
                             'CodeURL': 'https://github.com/CoBrALab/pvraw'}],
        }, f, indent=4)


def recordScanRows(scan_rows, root_path, dset, row, include_session, written):
    """Note each written image in the ``_scans.tsv`` rows for its subject/session.

    One datasheet row can become several files -- multi-echo and multi-slicepack
    both split -- so the converter has to say what it actually wrote.
    """
    import pandas as pd

    from ..lib import tabular

    if not written:
        return
    subject = f'sub-{row.FileName.split("_")[0].replace("sub-", "", 1)}'
    session = f'ses-{row.SessID}' if (include_session and pd.notnull(row.SessID)) else None
    # `filename` is relative to the directory holding the table, which is the
    # session directory when there is one and the subject directory otherwise.
    base = os.path.join(root_path, subject, session) if session \
        else os.path.join(root_path, subject)
    try:
        visu_pars = dset.get_visu_pars(row.ScanID, row.RecoID)
    except Exception:
        visu_pars = None
    try:
        acqp = dset.get_acqp(row.ScanID)
    except Exception:
        acqp = None
    try:
        acquired = tabular.acq_time(visu_pars, acqp=acqp)
    except Exception:
        acquired = None
    for path in written:
        scan_rows.setdefault((subject, session), []).append({
            'filename': os.path.relpath(path, base).replace(os.sep, '/'),
            'acq_time': acquired,
            # The datasheet's say on which fieldmap covers this scan, if given.
            'b0group': row.b0group if ('b0group' in row and pd.notnull(row.b0group)) else None,
        })


def recordParticipant(participant_rows, session_rows, dset, subj_code, filtered_dset,
                      include_session):
    """Note one converted subject, and its sessions when the dataset has any."""
    from ..lib import tabular

    subject = dset.subject
    participant_rows.append(tabular.participant_row(subject, subj_code))
    # The taxon comes from the subject frame the scan was acquired in, read per
    # scan -- never from the study `subject` file, which says Human on every PV5.1
    # study regardless of specimen.
    converted = filtered_dset.dropna(subset=['FileName'])
    if len(converted):
        first = converted.iloc[0]
        try:
            visu_pars = dset.get_visu_pars(first.ScanID, first.RecoID)
        except Exception:
            visu_pars = None
        if tabular.is_non_human(visu_pars):
            warnings.warn(
                f'{subj_code}: acquired in the rodent (quadruped) subject frame, so '
                'the subject is not human -- but ParaVision records no species name. '
                'BIDS reads an absent species as "homo sapiens", so set the species '
                'column in participants.tsv before sharing this dataset.')
    if include_session:
        acquired = tabular.session_date(subject)
        for sess_id in filtered_dset['SessID'].dropna().unique():
            rows = session_rows.setdefault(subj_code, [])
            label = f'ses-{sess_id}'
            if not any(r['session_id'] == label for r in rows):
                rows.append({'session_id': label, 'acq_time': acquired})


def writeFieldmapLinks(root_path, scan_rows):
    """Link each fieldmap to the images it corrects, in both BIDS mechanisms.

    Run after conversion because it needs the final filenames: run- indices are
    only resolved while converting, and IntendedFor has to name what was written.

    Two mechanisms on purpose. `B0FieldIdentifier`/`B0FieldSource` pair by name and
    survive a rename, which is the spec's current answer; `IntendedFor` is a path
    list and is still what most tools read.
    """
    from ..lib import bids

    for (subject, session), rows in scan_rows.items():
        directory = os.path.join(root_path, subject, session) if session \
            else os.path.join(root_path, subject)
        groups = bids.pair_fieldmap_groups(rows)
        b0_index = 0
        for fieldmaps, targets in groups:
            if not targets:
                warnings.warn(f'{", ".join(fieldmaps)}: no image follows this fieldmap that it could '
                              'correct, so it is left unlinked. Set b0group in the '
                              'datasheet if it belongs to a scan acquired before it.')
                continue
            b0_index += 1
            identifier = next(
                (r.get('b0group') for r in rows
                 if r['filename'] in fieldmaps and r.get('b0group')),
                None,
            )
            identifier = identifier or f'b0map{b0_index}'
            # BIDS 1.11.2 standard: BIDS URIs (`bids::sub-...`) for IntendedFor.
            prefix = f'{session}/' if session else ''
            intended_uris = [f'bids::{subject}/{prefix}{t}' for t in targets]
            fmap_fields = {
                'B0FieldIdentifier': identifier,
                'IntendedFor': intended_uris,
            }
            prefixes = set()
            for fieldmap in fieldmaps:
                _patchSidecar(directory, fieldmap, fmap_fields)
                prefixes.add(fieldmap.rsplit('_', 1)[0])
            # Also link sibling magnitude / magnitude1 / magnitude2 images that
            # belong to the same fieldmap stem so they carry B0FieldIdentifier
            # and IntendedFor without validator warnings.
            for r in rows:
                fname_r = r['filename']
                if fname_r not in fieldmaps and fname_r.rsplit('_', 1)[0] in prefixes \
                        and bids.suffix_of(fname_r) in ('magnitude', 'magnitude1', 'magnitude2'):
                    _patchSidecar(directory, fname_r, fmap_fields)
            for target in targets:
                _patchSidecar(directory, target, {'B0FieldSource': identifier})


def writeMrsReferenceLinks(root_path, mrs_links):
    """Link companion ``_mrsref`` files into main MRS sidecars via ``ReferenceSignal``."""
    for (_, _, _, subject, session), bucket in mrs_links.items():
        refs = bucket.get('ref') or []
        mains = bucket.get('main') or []
        if not refs or not mains:
            continue
        directory = os.path.join(root_path, subject, session) if session \
            else os.path.join(root_path, subject)
        ref_uris = [
            f"bids::{os.path.relpath(p, root_path).replace(os.sep, '/')}"
            for p in refs
        ]
        val = ref_uris[0] if len(ref_uris) == 1 else ref_uris
        for main_path in mains:
            rel = os.path.relpath(main_path, directory).replace(os.sep, '/')
            _patchSidecar(directory, rel, {'ReferenceSignal': val})


def _patchSidecar(directory, nifti_relpath, fields):
    """Merge `fields` into the sidecar of `nifti_relpath`, if it has one."""
    import json

    path = os.path.join(directory, nifti_relpath).replace('.nii.gz', '.json')
    if not os.path.exists(path):
        # magnitude images are written without a sidecar, by design
        return
    with open(path) as f:
        sidecar = json.load(f)
    sidecar.update(fields)
    with open(path, 'w') as f:
        json.dump(sidecar, f, indent=4)


def writeParticipantTables(root_path, participant_rows, session_rows, scan_rows):
    """Write participants.tsv/.json and every _sessions.tsv / _scans.tsv."""
    import json

    from ..lib import tabular

    if participant_rows:
        # Merged, not overwritten: converting a second study into an existing dataset
        # must add to this table. Replacing it leaves the earlier subject's directory
        # with no row, which is a PARTICIPANT_ID_MISMATCH error.
        tabular.merge_participants(os.path.join(root_path, 'participants.tsv'),
                                   participant_rows)
        # Written with the table, never before it: the sidecar of a table that was
        # never created is an error, and every column here needs describing anyway
        # because `weight` is not a BIDS-defined column.
        descriptions = {'participant_id': {'Description': 'Participant identifier'}}
        descriptions.update(tabular.PARTICIPANT_DESCRIPTIONS)
        with open(os.path.join(root_path, 'participants.json'), 'w') as f:
            json.dump(descriptions, f, indent=4)
    for subject, rows in session_rows.items():
        tabular.write_tsv(os.path.join(root_path, subject, f'{subject}_sessions.tsv'),
                          ('session_id', 'acq_time'), rows)
    for (subject, session), rows in scan_rows.items():
        stem = f'{subject}_{session}' if session else subject
        directory = os.path.join(root_path, subject, session) if session \
            else os.path.join(root_path, subject)
        tabular.write_tsv(os.path.join(directory, f'{stem}_scans.tsv'),
                          ('filename', 'acq_time'), rows)


def completeFieldsCreateFolders (df, filtered_dset, dset, multi_session, root_path, subj_code):
    """Resolve BIDS path, directory and suffix for each scan and create the folders.

    Filenames, entity ordering and suffix validity are delegated to the BIDS schema
    via ``pvraw.lib.bids`` rather than assembled by hand here.  ``FileName`` holds the
    entity prefix (everything up to but excluding ``run``/``echo`` and the suffix); the
    converter appends those downstream so they land in spec-correct positions.

    Args:
        df (dataframe): original pandas dataframe (used for friendly datasheet errors)
        filtered_dset (dataframe): filtered pandas dataframe for one raw dataset
        dset (object): BrukerLoader(dpath) object
        multi_session (bool): whether the dataset uses sessions
        root_path (str): the root path of output folder
        subj_code (str): subject folder name, e.g. ``sub-001``
    Returns:
        dataframe: the completed filtered_dset.
    """
    import numpy as np
    import pandas as pd

    from ..lib import bids
    from ..lib.utils import bids_validation

    subj_id = subj_code.replace('sub-', '', 1)
    # modality may be assigned suffix strings below; ensure it can hold them.
    filtered_dset['modality'] = filtered_dset['modality'].astype(object)

    for i, row in filtered_dset.iterrows():
        # Resolve the BIDS suffix (datasheet 'modality'); auto-infer when blank.
        if pd.isnull(row.modality):
            method = scanMethod(dset, row.ScanID) or ''
            suffix = bids.default_suffix(row.DataType, method)
            if suffix is None:
                # Unknown method: cannot emit a valid BIDS suffix. Leave modality
                # blank; the converter routes these scans out of the validated tree.
                filtered_dset.loc[i, 'modality'] = np.nan
                continue
            filtered_dset.loc[i, 'modality'] = suffix
        else:
            bids_validation(df, i, 'modality', row.modality, 30, dtype=str)
            suffix = row.modality
        bids.validate_suffix(row.DataType, suffix)

        # Collect all datasheet entity labels (run/echo/chunk resolved at write time).
        entities = {'subject': subj_id}
        if multi_session:
            entities['session'] = row.SessID
        for col, ent in (('task', 'task'), ('acq', 'acquisition'), ('ce', 'ceagent'),
                         ('rec', 'reconstruction'), ('dir', 'direction'),
                         ('inv', 'inversion'), ('flip', 'flip'),
                         ('mt', 'mtransfer'), ('part', 'part'),
                         ('nuc', 'nucleus'), ('voi', 'volume')):
            if hasattr(row, col):
                val = getattr(row, col)
                if pd.notnull(val):
                    # BIDS integer indices (inv/flip) drop float '.0' from CSV parsing
                    # before validation so sparse numeric columns do not fail on '.'.
                    if (col in ('inv', 'flip')
                            and isinstance(val, (int, float, np.integer, np.floating))
                            and not isinstance(val, (bool, np.bool_))
                            and float(val).is_integer()):
                        val = str(int(val))
                    bids_validation(df, i, col, val, 64)
                    entities[ent] = val

        rel_dir, prefix = bids.build_prefix(entities, row.DataType)
        dtype_path = os.path.join(root_path, *rel_dir.split('/'))
        mkdir(dtype_path)
        filtered_dset.loc[i, 'FileName'] = prefix
        filtered_dset.loc[i, 'Dir'] = dtype_path
        if 'Entities' in filtered_dset.columns:
            filtered_dset.at[i, 'Entities'] = entities

    return filtered_dset


def is_localizer(dset, scan_id, reco_id):
    from ..lib.bids import is_localizer_protocol
    return is_localizer_protocol(dset.get_visu_pars(scan_id, reco_id),
                                 acqp=dset.get_acqp(scan_id))


def override_header(pvobj, subjtype, position):
    """override subject position and subject type"""
    if position is not None:
        try:
            pvobj.override_position(position)
        except Exception:
            msg = f"Unknown position string [{position}]. Please check your input option." + \
                  "The position variable can be defiend as <BodyPart>_<Side>," + \
                  "available BodyParts are (Head, Foot, Tail) and sides are (Supine, Prone, Left, Right). (e.g. Head_Supine)"
            raise InvalidApproach(msg)
    if subjtype is not None:
        try:
            pvobj.override_subjtype(subjtype)
        except Exception:
            msg = f"Unknown subject type [{subjtype}]. Please check your input option." + \
                  "available options are (Biped, Quadruped, Phantom, Other, OtherAnimal)"
            raise InvalidApproach(msg)
    return pvobj


if __name__ == '__main__':
    main()
