# SPDX-License-Identifier: MPL-2.0
# Includes KUL_NIS, KUL_VBG and KUL_FWT script excerpts by Stefan Sunaert,
# Ahmed M. Radwan and contributors. See THIRD_PARTY_NOTICES.md.
"""Checked adaptations of specific upstream revisions, never the source trees."""
import subprocess

REVISIONS = {
    "KUL_NIS": ("KUL-Radneuron", "2c11248436041bffa0a63ae7f819317b03efb3ad"),
    "KUL_FWT": ("KUL-Radneuron", "f3c95d95c40cdf4fee91d4f425bd095069bbef4e"),
    "KUL_VBG": ("KUL-Radneuron", "8ec6cee1cc15f222791d807c333daf2ff2483d78"),
    "FastSurfer": ("Deep-MI", "7e5334356e5abc0b600c11d6e9890e386d176433"),
    "resseg": ("fepegar", "6e61554406b8166dfaf19327567c792a7b3ae746"),
}
FILTERS = {
    'scil_filter_tractogram.py': 'scil_tractogram_filter_by_roi',
    'scil_detect_streamlines_loops.py': 'scil_tractogram_detect_loops',
    'scil_outlier_rejection.py': 'scil_bundle_reject_outliers',
    'scil_smooth_streamlines.py': 'scil_tractogram_smooth',
}


def edit(text, old, new, count=1):
    if text.count(old) != count:
        raise ValueError(f"Unexpected upstream code around {old!r}")
    return text.replace(old, new)


def voi_driver(text):
    """Get atlas-dependent IDs from the matched MSBP scale-3 colour table."""
    labels = {249: 'Brain_Stem-Midbrain', 250: 'Brain_Stem-Pons', 251: 'Brain_Stem-Medulla',
              248: 'Left-Hypothalamus', 124: 'Right-Hypothalamus'}
    # FWT's bundle arrays use a 124-label hemisphere offset. MSBP can
    # insert subfields before the left cortex and the brainstem.
    cortical = [(7, 'medialorbitofrontal', 3), (14, 'rostralmiddlefrontal', 6),
                (20, 'superiorfrontal', 8), (31, 'precentral', 6),
                (54, 'superiorparietal', 7), (61, 'inferiorparietal', 4),
                (67, 'precuneus', 4), (72, 'cuneus', 2), (76, 'lateraloccipital', 5),
                (81, 'lingual', 3), (84, 'fusiform', 4), (88, 'parahippocampal', 1),
                (89, 'entorhinal', 1),
                (91, 'inferiortemporal', 4), (95, 'middletemporal', 4),
                (100, 'superiortemporal', 5), (105, 'transversetemporal', 1), (106, 'insula', 3)]
    for hemi, offset in [('rh', 0), ('lh', 124)]:
        for start, region, count in cortical:
            for i in range(count):
                labels[start + offset + i] = f'ctx-{hemi}-{region}_{i+1}'
    lookup = '''
# This MSBP release numbers labels differently when subfields are enabled.
lut="${subj_MS_sc3%.nii.gz}_FreeSurferColorLUT.txt"
declare -A sc3
atlas_id() {
    awk -v name="$1" '$2==name && $1~/^[0-9]+$/ {id=$1; n++} END {if(n!=1 || id<1) exit 1; print id}' "$lut"
}
'''
    for key, label in labels.items():
        original = '${subj_MSsc3_inFA} ' + str(key) + ' -eq'
        if original in text:
            text = edit(text, original, '${subj_MSsc3_inFA} ${sc3[' + str(key) + ']} -eq')
        lookup += f'sc3[{key}]=$(atlas_id "{label}") || exit 1\n'
        lookup += f'echo "{label} ${{sc3[{key}]}}"\n'
    anchor = 'subj_MS_sc1=($(find'
    text = edit(text, anchor, lookup + anchor)
    text = edit(text, 'source_map="${subj_MSsc3_inFA}"', '''source_map="${subj_MSsc3_inFA}"
            Vs_Is[$z]=${sc3[${Vs_Is[$z]}]:?Unknown MSBP label}''')
    # Some custom mask names contain FS. Resolve these before atlas tags.
    text = edit(text, 'if [[ ${Vs_Ls[$z]} == *"MSBP"* ]]; then', '''if [[ ${Vs_Ls[$z]} == *_custom ]]; then
            source_map=""
        elif [[ ${Vs_Ls[$z]} == *"MSBP"* ]]; then''')
    # Missing FS suffixes otherwise inherit the preceding region's source.
    for side in ('LT', 'RT'):
        for stem, n in [('Unseg_WM', 1), ('IFG_POp_GM', 1), ('vDC', 2)]:
            text = edit(text, f'"{stem}_{side}"', f'"{stem}_{side}_FS"', n)
        text = edit(text, f'"IFG_POp_GM_{side}_FS" "IFG_POp_WM_RT"',
                    f'"IFG_POp_GM_{side}_FS" "IFG_POp_WM_{side}_FS"')
    # Match the exact completion marker even when M1_CST precedes CST.
    start = text.index('    srch_dotdones[$q]=$(find')
    end = text.index('    if [[ -z ${srch_dotdones[$q]} ]]; then', start)
    text = text[:start] + '    if [[ ! -f ${dotdones[$q]} ]]; then' + text[end:].split('then', 1)[1]
    # Repeated labels across asynchronous jobs must never share scratch files.
    text = edit(text, '${tmpo_d}/${Vs_Ls[$z]}_tmp.nii.gz',
                '${tmpo_d}/${tck_VOIs_2seg}_${z}_tmp.nii.gz', 2)
    text = edit(text, '    sleep 5\n\n    # so the mrcalc', '    wait\n\n    # so the mrcalc')
    start = text.index('CST_RT_excs_Ls=(')
    end = text.index('tck_VOIs_2seg=', start)
    right = edit(text[start:end], 'SFG_GM_LT_FS', 'SFG_GM_RT_FS')
    text = text[:start] + edit(right, '"1028"', '"2028"') + text[end:]
    # find does not follow a symlink passed as its starting directory.
    return edit(text, 'pr_d="${function_path}/KUL_FWT_templates"',
                'pr_d=$(readlink -f "${function_path}/KUL_FWT_templates")')


def graft_driver(text):
    # The quoted task_eval string previously contained two newlines before &&.
    # Join only the final native transform chain. The alternative -E path is separate.
    start = text.index('        task_in="antsApplyTransforms -d 3 -i ${Lmask_binv_s3_nobrain}')
    end = text.index('        task_exec', start)
    lines = text[start:end].splitlines()
    if len(lines) != 6 or '${clean_mask_nat}' not in lines[2] or 'MultiLabel' not in lines[2]:
        raise ValueError("Unexpected VBG native transform chain")
    default = lines[2].strip().removeprefix('&& ')
    select = f'''        native_mask="{default}"
        if [[ "$DUALTRACT_GRAFT_MASK" == initial_freesurfer ]]; then
            native_mask="fslmaths ${{str_pp}}_brain_mask_FS.nii.gz -bin ${{T1_BM_4_FS}}"
        fi
'''
    lines[1] = lines[1].rstrip() + ' \\'
    lines[2] = '        && ${native_mask} \\'
    text = text[:start] + select + '\n'.join(lines) + '\n' + text[end:]
    text = edit(text, 'mri_convert -rl ${fs_output}/${subj}/mri/brainmask.mgz ${T1_BM_4_FS}',
                'mri_convert -rt nearest -rl ${fs_output}/${subj}/mri/brainmask.mgz ${T1_BM_4_FS}', 2)
    text = edit(text, 'mri_mask ${FS_brain} ${T1_BM_4_FS}', 'mri_mask ${FS_brain} ${clean_BM_mgz}', 2)
    return edit(text, '        task_in="mri_aparc2aseg',
                '        export SUBJECTS_DIR="$fs_output"\n        task_in="mri_aparc2aseg')


def segmentation_driver(text):
    text = edit(text, 'ncpu=15', 'ncpu=${DUALTRACT_KUL_CORES:-8}')
    text = edit(text, 'if [ -n "$DUALTRACT_ROOT" ]; then', '''if [[ "$DUALTRACT_KUL_BACKEND" == rootless ]]; then
            task_in="kul-container hd-glio-auto run $hdglioinputdir $hdgliooutputdir/output"
            hdglio_type="local OCI"
        elif [ -n "$DUALTRACT_ROOT" ]; then''')
    text = edit(text, '    KUL_hd_glio_auto\n', '''    KUL_hd_glio_auto
    python -m tractography.kul_masks "$T1w" "$hdgliooutputdir/output" || exit 1
''')
    text = edit(text, 'output/mask.nii.gz dilate', 'output/mask_native.nii.gz dilate')
    text = edit(text, 'hdglio_segmentation=$hdgliooutputdir/output/segmentation.nii.gz',
                'hdglio_segmentation=$hdgliooutputdir/output/segmentation_native.nii.gz')
    text = edit(text, '    # STEP 5 - make final segmentations', '''
    [[ -s "$input_resseg1" && -s "$input_resseg2" && -s "$input_fastsurfer" ]] || exit 1
    set -eo pipefail
    # MRtrix 3.0.8 has no maskfilter fill. Keep the pipe binary and use FSL.
    fill_binary_holes() (
        tmp=$(mktemp -d "${TMPDIR:-/tmp}/fill.XXXXXXXX") || exit 1
        trap 'rm -f "$tmp/input.nii.gz" "$tmp/filled.nii.gz"; rmdir "$tmp"' EXIT
        mrconvert - "$tmp/input.nii.gz" -datatype uint8 &&
        fslmaths "$tmp/input.nii.gz" -fillh "$tmp/filled.nii.gz" -odt char &&
        mrconvert "$tmp/filled.nii.gz" - -datatype bit
    )
    # STEP 5 - make final segmentations''')
    text = edit(text, 'maskfilter - fill - -nthreads $ncpu', 'fill_binary_holes', 2)
    text = edit(text, 'maskfilter -nthreads $ncpu - fill -', 'fill_binary_holes')
    text = edit(text, '    # clean and fill the cavity', '''    # No overlap means there is no cavity output to clean.
    if [[ "$resseg_use" == 0 ]]; then
        cp "$hdglio_output3" "$global_output_full"
        exit 0
    fi
    # clean and fill the cavity''')
    # The downstream contract ends at the masks. mrview requires a display.
    return text[:text.index('# create a figure')].rstrip() + '\n'


def adapt(name, text):
    if name == "KUL_FWT_make_VOIs.sh":
        return voi_driver(text)
    if name == "KUL_FWT_make_TCKs.sh":
        # A slice yields mask paths, not numeric indices (ML and DRT).
        text = edit(text, '${TCK_I_b[$vi]}', '${vi}')
        text = edit(text, 'KUL_FWT_FBC_4TCKs.py -i', 'kul-fbc -i')
        # The common block maps the final only after warping it to MNI.
        start = text.index('                    task_in="tckmap -precise -force -nthreads ${ncpu} -template ${UKBB_temp} ${tck_filt5_inT}')
        end = text.index('                else', start)
        text = text[:start] + text[end:]
        # Modern --drawn_roi consumes multiple arguments. Put positional paths first.
        args = '${drawn_incs_str} ${drawn_excs_str} ${auto_X_f}'
        paths = '${tck_init} ${tck_filt1}'
        text = edit(text, f'{args} {paths}', f'{paths} {args}')
        for old, new in FILTERS.items():
            text = edit(text, old, new, 2 if 'smooth' in old else 1)
    if name == "KUL_VBG.sh":
        text = edit(text, '-tta 0 -mode accurate -s 1 -device cpu', '--disable_tta --save_bet_mask -device cpu', 2)
        text = edit(text, '-mode accurate -s 1', '--save_bet_mask')
        text = edit(text, '-o ${output}_i ', '-o ${output}_i.nii.gz ', 2)
        text = edit(text, '${output}_i_mask.nii.gz', '${output}_i_bet.nii.gz')
        # Upstream checks sleep's status after backgrounding eval | tee.
        # Fail at the actual command, preserving the explicit HD-BET retry.
        text = edit(text, '''    eval ${task_in} | tee -a ${prep_log} 2>&1 &

    echo " pid = $! basicPID = $$ " | tee -a ${prep_log}

    wait ${pid}

    ### STEFAN NEED TO DO: is the sleep needed, or can it be shorter?

    sleep 5

    if [ $? -eq 0 ]; then''', '''    if (set -o pipefail; eval "${task_in}" 2>&1 | tee -a "${prep_log}"); then''')
        text = edit(text, '        echo Fail | tee -a ${prep_log}',
                    '''        echo Fail | tee -a "${prep_log}"
        if [[ ${1:-} == retry ]]; then return 1; fi''')
        text = edit(text, '''        task_exec

        # if hd-bet in GPU mode fails, run CPU mode
        if [[ ! -f "${output}_i.nii.gz" ]]; then''',
                    '''        if ! task_exec retry || [[ ! -f "${output}_i.nii.gz" ]]; then''')
        text = graft_driver(text)
    if name == "KUL_main_functions.sh":
        # The old help-text parser treats a plain release as a numeric git suffix.
        start = text.index("mrtrix_version_major=$(mrconvert |")
        if not text.rstrip().endswith("fi") or "Has_legacy=$(dwi2mask" not in text[start:]:
            raise ValueError("Unexpected MRtrix version detection code")
        text = text[:start] + """if [[ $(mrconvert -version | head -1) != '== mrconvert 3.0.8 ==' ]]; then
    echo "Expected the locked MRtrix 3.0.8 runtime" >&2
    exit 1
fi
# The stable 3.0.8 dwi2mask takes input and output directly.
mrtrix3new=1
"""
    if name == "KUL_anat_biascorrect.sh":
        # Upstream documents -s but never parses it. Restrict its search when supplied.
        text = edit(text, 'getopts "p:v:"', 'getopts "p:v:s:"')
        text = edit(text, 'p_flag=0', 'p_flag=0\nselected_session=""')
        text = edit(text, 'p) #participant', '''s) [[ "$OPTARG" =~ ^[[:alnum:]]+$ ]] || exit 2
            selected_session="/ses-$OPTARG" ;;
        p) #participant''')
        text = edit(text, 'bidsdir="BIDS/sub-$participant"',
                    'bidsdir="BIDS/sub-$participant$selected_session"\n    [[ -d "$bidsdir" ]] || exit 1')
    if name == "KUL_anat_segment_tumor.sh":
        text = edit(text, '[ $nT2w -lt 1 ] || [ $nT1w -lt 1 ]', '[ $nT2w -lt 1 ] || [ $nFLAIR -lt 1 ]')
        text = edit(text, 'Check the derivatives folder"\n        #exit 1', 'Check the derivatives folder"\n        exit 1')
        text = edit(text, 'eval "$(conda shell.bash hook)"', '', 3)
        text = edit(text, 'conda activate resseg', '', 2)
        text = edit(text, 'conda activate fastsurfer_gpu', '')
        text = edit(text, 'conda deactivate', '', 3)
        text = edit(text, '--seg_only --py python', '--seg_only --py $DUALTRACT_ROOT/envs/models/bin/python')
        text = edit(text, 'if [ ! -f /usr/local/KUL_apps/HD-GLIO-AUTO/scripts/run.py ]; then',
                    'if [ -n "$DUALTRACT_ROOT" ]; then')
        text = edit(text, 'task_in="python /usr/local/KUL_apps/HD-GLIO-AUTO/scripts/run.py -i $hdglioinputdir -o $hdgliooutputdir/output"', 'exit 1')
        text = edit(text, 'docker run --gpus all', 'docker run --rm --pull=never --gpus all')
        text = edit(text, 'source=$hdglioinputdir,target=/input', 'source=$hdglioinputdir,target=/input,readonly')
        text = edit(text, '            hdglio_type="local install"', '')
        text = edit(text, 'jenspetersen/hd-glio-auto"', 'sha256:ff04e0dec039962eccee01021cc4587bbc9458c49339288603fddb3f09a30624"')
        text = segmentation_driver(text)
    return text


def link(src, dest):
    if dest.is_symlink() and dest.readlink() == src:
        return
    dest.symlink_to(src)


def runtime(root):
    src, out = root / 'src', root / 'runtime'
    out.mkdir(exist_ok=True)
    for project, files in {
        'KUL_NIS': ['KUL_main_functions.sh', 'KUL_anat_biascorrect.sh', 'KUL_anat_segment_tumor.sh'],
        'KUL_VBG': ['KUL_VBG.sh'],
        'KUL_FWT': ['KUL_FWT_make_TCKs.sh', 'KUL_FWT_make_VOIs.sh'],
        'FastSurfer': [],
    }.items():
        folder = out / project
        folder.mkdir(exist_ok=True)
        for file in (src / project).iterdir():
            if file.name.startswith('.') or file.name == 'checkpoints':
                continue
            target = folder / file.name
            if file.name in files:
                content = adapt(file.name, file.read_text())
                if target.is_symlink():
                    if target.readlink() != file:
                        raise ValueError(f'Unexpected runtime link {target}')
                    target.unlink()
                target.write_text(content)
                target.chmod(0o700)
            else:
                link(file, target)
            if file.name.endswith('.sh') and file.name in files:
                subprocess.run(['bash', '-n', target], check=True)

    # Don't download and execute a moving torch.hub target or reuse a shared /tmp model.
    base = src / 'resseg' / 'src' / 'resseg'
    for file in base.rglob('*.py'):
        dest = out / 'resseg' / file.relative_to(base)
        dest.parent.mkdir(exist_ok=True, parents=True)
        text = file.read_text()
        if file.name == 'resseg.py' and file.parent == base:
            text = edit(text, 'torch.hub.load(repo, model_name, trust_repo=True)', 'ressegnet()')
            text = 'from .model import ressegnet\n' + text
        if file.name == 'model.py':
            text = edit(text, '_download_file(WEIGHTS_URL)', "Path(__file__).parents[2] / 'src/resseg/self_semi_37-b571f7ba.pth'")
            text = edit(text, 'torch.load(weights_path)', "torch.load(weights_path, map_location='cpu', weights_only=True)")
        if file.name == 'inference.py':
            text = edit(text, 'tio.datasets.Colin27().t1.path', "Path(__file__).parents[1] / 'colin27_t1_tal_lin.nii'")
        if file.name == 'resseg_mni.py':
            text = edit(text, 'str(tio.datasets.Colin27().t1.path)', "str(Path(__file__).parents[2] / 'colin27_t1_tal_lin.nii')")
            text = 'from pathlib import Path\n' + text
        dest.write_text(text)

    # Redirect HD-BET to the verified offline cache instead of the user's home.
    hd = root / 'envs/models/lib/python3.11/site-packages/HD_BET'
    dest = out / 'HD_BET'
    dest.mkdir(exist_ok=True)
    for file in hd.glob('*.py'):
        content = file.read_text()
        if file.name == 'paths.py':
            content = edit(content, "os.path.expanduser('~')", "os.environ['DUALTRACT_ROOT']")
        (dest / file.name).write_text(content)
