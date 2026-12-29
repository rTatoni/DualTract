# SPDX-License-Identifier: MPL-2.0
"""Reproduce the bilateral CST run from the release's native corrected .sz."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time
import zipfile

from images import fetch, sha
from tractography.cli import parse
from tractography.workflow import atomic_json, execute
from tractography.private_run import private_directory

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
PREFIX = "sub-0002_ses-01"
DSI_URL = "https://github.com/frankyeh/DSI-Studio/releases/download/2026.7.25/dsi_studio_linux_universal_cpu.zip"
DSI_HASH = "38e9be05293521ddcf3eabc83f2a6df65f648ff36d3b4e13295afdca8d1b407f"


def dsi_studio(root):
    folder = root / 'dsi-studio-linux-universal-cpu'
    exe = folder / 'dsi_studio'
    if not folder.exists():
        archive = PROJECT / 'private/ucsd-kul/dsi.zip'
        if not archive.exists() or sha(archive) != DSI_HASH:
            archive = root / 'dsi.zip'
            fetch(DSI_URL, archive, DSI_HASH)
        with tempfile.TemporaryDirectory(dir=root) as tmp, zipfile.ZipFile(archive) as z:
            z.extractall(tmp)
            (Path(tmp) / folder.name).rename(folder)
        exe.chmod(0o700)
    if sha(exe) != "ccb5ea7ec73a6f72a4dddf91a1cd62ac3d5d8517d57da9243b64ca25b86e1422":
        raise RuntimeError("Unexpected DSI Studio executable")
    return exe


def scan(dataset, suffix):
    matches = list(dataset.glob(f"*/{PREFIX}_{suffix}"))
    if len(matches) != 1 or not matches[0].is_file():
        raise ValueError(f"Expected exactly one {PREFIX}_{suffix} in {dataset}")
    return matches[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("both", "kul", "tractseg"), default="both", nargs="?")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    saved = os.environ.get("UCSD_KUL_EXAM")
    if saved and args.method != 'tractseg':
        parser.error("Use tractseg with UCSD_KUL_EXAM to avoid starting KUL")
    root = Path(os.environ["DUALTRACT_ROOT"])
    dataset = Path(os.environ.get("UCSD_DATA", PROJECT.parent / "datasets/UCSD-PTGBM/GitHub")).resolve()
    work = Path(os.environ.get("UCSD_OUT", PROJECT / "private" / f"ucsd-0002-{args.method}")).absolute()
    t1 = scan(dataset, 'run-pre_T1w.nii.gz')
    source = scan(dataset, 'dwi.sz')
    extra = {}
    if args.method != 'tractseg':
        extra = {key: str(scan(dataset, suffix + '.nii.gz')) for key, suffix in
                 [('t1ce', 'run-post_T1w'), ('t2', 'T2w'), ('flair', 'FLAIR')]}
    if not args.resume:
        work.mkdir(mode=0o700, parents=True, exist_ok=False)
    private_directory(work)
    inputs = work / 'input'
    anatomy = work / 'anatomy.json'
    started = time.monotonic()
    if not args.resume:
        subprocess.run([root / 'envs/models/bin/python', '-m', 'tractography.dsi', source,
                        inputs, '--dsi-studio', dsi_studio(root)], cwd=PROJECT, check=True)
        if extra:
            atomic_json(anatomy, extra)
    elif (inputs.is_symlink() or sha(source) != sha(inputs / 'source.sz')
          or (extra and json.loads(anatomy.read_text()) != extra)):
        raise ValueError("Different source data. Select a fresh UCSD_OUT.")
    prep = time.monotonic()
    cmd = ["--method", args.method, "--config", HERE / "ucsd.yaml", "--subject", "0002",
           "--session", "01", "--preprocessed", inputs / "native.nii.gz",
           "--processing-record", inputs / "processing.json", "--t1", t1,
           "--out", work / "exam", "--bundles", "CST_left", "CST_right"]
    if extra:
        cmd.extend(["--kul-anatomy", anatomy])
    if args.resume:
        cmd.append("--resume")
    print(f"Starting {args.method} on {PREFIX} in {work}", flush=True)
    execute(parse(list(map(str, cmd))))
    stats = dict(setup_seconds=int(os.environ.get("DUALTRACT_SETUP_SECONDS", 0)),
                 workflow_seconds=time.monotonic()-prep)
    stats['input_check_seconds' if args.resume else 'export_seconds'] = prep-started
    atomic_json(work / ("resume-time.json" if args.resume else "time.json"), stats)
    print(stats)
    if args.method == "both" or saved:
        kul_exam = Path(saved).resolve(strict=True) if saved else work / 'exam'
        subprocess.run([root / 'envs/models/bin/python', HERE / 'compare.py',
                        kul_exam, work / 'exam', work / 'comparison'], check=True)


if __name__ == "__main__":
    main()
