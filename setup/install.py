# SPDX-License-Identifier: MPL-2.0
"""Install DualTract on Linux x86-64 without changing the login shell."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile

from compat import REVISIONS, FILTERS, adapt, link, runtime
from images import fetch, sha

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
LOCKS = HERE / 'locks'
ROOT = Path(os.environ.get("DUALTRACT_ROOT", "~/.local/share/dualtract")).expanduser().resolve()
ENVS = ROOT / 'envs'
CORE = ENVS / 'core/bin/python'
WEIGHTS = {
    220: 'tract_segmentation_v3', 143: 'endings_segmentation_v4',
    62: 'peak_regression_part1_v2', 130: 'peak_regression_part2_v2',
    91: 'peak_regression_part3_v2', 148: 'peak_regression_part4_v2',
}


def run(*cmd, **kwargs):
    return subprocess.run(cmd, check=True, **kwargs)


def output(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def environment(name, check):
    spec = LOCKS / f"{name}.conda"
    pip = LOCKS / f"{name}.txt"
    prefix = ENVS / name
    print(f"Checking {name}", flush=True)
    if not check and not prefix.exists():
        conda = os.environ.get('CONDA_EXE') or shutil.which("conda")
        require(conda, "Activate Conda or set CONDA_EXE to its executable.")
        run(conda, "create", "-y", "-q", "--no-default-packages", "--prefix", prefix,
            "--file", spec)
    expected = {line.split('#')[-1] for line in spec.read_text().splitlines()
                if line.startswith("https://")}
    installed = {json.loads(f.read_text()).get("sha256")
                 for f in (prefix / "conda-meta").glob("*.json")}
    require(installed == expected, f"{prefix} absent, incomplete or changed. Use a fresh DUALTRACT_ROOT.")
    if name == "containers":
        return
    python = prefix / 'bin/python'
    if pip.exists():
        versions = [line.split()[0].split("==") for line in pip.read_text().splitlines() if line]
        verify = ("import importlib.metadata as m,json,sys; "
                  "sys.exit(any(m.version(n)!=v for n,v in json.loads(sys.argv[1])))")
        if subprocess.run([python, '-c', verify, json.dumps(versions)],
                          stderr=subprocess.DEVNULL).returncode:
            require(not check, f"{name} pip packages missing or changed.")
            run(python, "-m", "pip", "install", "--no-deps", "--require-hashes", "-r", pip)
            run(python, "-c", verify, json.dumps(versions))
    run(python, "-m", "pip", "check")


def sources(check):
    for name, (owner, revision) in REVISIONS.items():
        dest = ROOT / 'src' / name
        if not check and not dest.exists():
            dest.parent.mkdir(exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
                run('git', 'init', '-q', temp)
                run('git', '-C', temp, 'remote', 'add', 'origin',
                    f'https://github.com/{owner}/{name}.git')
                run('git', '-C', temp, 'fetch', '--depth=1', 'origin', revision)
                run('git', '-C', temp, 'checkout', '--quiet', '--detach', revision)
                Path(temp).rename(dest)
        require(output("git", "-C", dest, "rev-parse", "HEAD") == revision, f"{name} revision changed")
        require(not output('git', '-C', dest, 'status', '--porcelain', '--untracked-files=all'),
                f"{name} modified. Preserve edits and use a clean prefix.")


def assets(check):
    for filename, (url, digest) in json.loads((LOCKS / 'assets.json').read_text()).items():
        folder = ROOT / ('weights' if filename.startswith(('best_weights_', 'release_')) else 'assets')
        path = folder / filename
        if check:
            require(sha(path) == digest, f"Bad checksum for {filename}")
        else:
            folder.mkdir(exist_ok=True)
            fetch(url, path, digest)
            if filename.endswith(".pkl"):
                checkpoints = ROOT / 'runtime/FastSurfer/checkpoints'
                checkpoints.mkdir(exist_ok=True)
                link(path, checkpoints / filename)
    if check:
        for epoch, suffix in WEIGHTS.items():
            dest = ROOT / f"weights/pretrained_weights_{suffix}.npz"
            require(dest.samefile(ROOT / f"weights/best_weights_ep{epoch}.npz"), "Incorrect TractSeg weight mapping")
        for file in (ROOT / 'runtime/FastSurfer/checkpoints').glob('*.pkl'):
            require(file.samefile(ROOT / 'assets' / file.name), "Incorrect FastSurfer weight mapping")
        for zip_path, directory, wanted in [
            ('weights/release_v1.5.0.zip', 'hd-bet_params/release_2.0.0', None),
            ('assets/colin.zip', 'runtime', 'colin27_t1_tal_lin.nii'),
        ]:
            with zipfile.ZipFile(ROOT / zip_path) as archive:
                for entry in archive.infolist():
                    if entry.is_dir() or (wanted and entry.filename != wanted):
                        continue
                    digest = hashlib.sha256(archive.read(entry)).hexdigest()
                    require(sha(ROOT / directory / entry.filename) == digest, f"Damaged {entry.filename}")
        return
    for epoch, suffix in WEIGHTS.items():
        link(ROOT / f"weights/best_weights_ep{epoch}.npz",
             ROOT / f"weights/pretrained_weights_{suffix}.npz")
    with zipfile.ZipFile(ROOT / 'weights/release_v1.5.0.zip') as archive:
        archive.extractall(ROOT / 'hd-bet_params/release_2.0.0')
    with zipfile.ZipFile(ROOT / 'assets/colin.zip') as archive:
        archive.extract("colin27_t1_tal_lin.nii", ROOT / 'runtime')


def commands(core_only):
    paths = [ROOT / "bin", ENVS / "core/bin"]
    settings = {'DUALTRACT_ROOT': str(ROOT), 'PYTHONNOUSERSITE': '1', 'PYTHONDONTWRITEBYTECODE': '1'}
    if not core_only:
        paths += [ENVS / 'imaging/bin', *(ROOT / 'runtime' / n for n in REVISIONS if n.startswith('KUL_')),
                  ENVS / 'containers/bin', ROOT / 'runtime/freesurfer/bin', ROOT / 'runtime/freesurfer/mni/bin']
        settings.update(FSLDIR=str(ENVS / 'imaging'), FSLOUTPUTTYPE='NIFTI_GZ',
                        FREESURFER_HOME=str(ROOT / 'runtime/freesurfer'),
                        FASTSURFER_HOME=str(ROOT / 'runtime/FastSurfer'),
                        TRACTSEG_WEIGHTS_DIR=str(ROOT / 'weights'),
                        MPLCONFIGDIR=str(ROOT / 'mpl'))
    settings['PATH'] = os.pathsep.join(map(str, paths)) + os.pathsep + os.environ['PATH']
    return settings


def launchers(settings, core_only):
    bindir = ROOT / 'bin'
    bindir.mkdir(exist_ok=True)
    if not core_only:
        link(HERE / 'dcm2niix', bindir / 'dcm2niix')
        link(HERE / 'kul-container', bindir / 'kul-container')
        link(HERE / 'kul-fbc', bindir / 'kul-fbc')
        for env, tools in [('models', ['TractSeg', 'Tracking', 'flip_peaks']),
                           ('filters', FILTERS.values()), ('export', ['importTractography'])]:
            for tool in tools:
                link(ENVS / env / 'bin' / tool, bindir / tool)
        for tool, target in [('hd-bet', 'hd-bet'), ('resseg', 'python -m resseg.cli.resseg'),
                             ('resseg-mni', 'python -m resseg.cli.resseg_mni')]:
            path = bindir / tool
            path.write_text('#!/bin/sh\nexport PYTHONPATH="$DUALTRACT_ROOT/runtime"\n'
                            f'exec "$DUALTRACT_ROOT"/envs/models/bin/{target} "$@"\n')
            path.chmod(0o700)
    # Keep the distribution metadata in Conda. The source remains editable.
    metadata = ROOT / 'project.sha256'
    fingerprint = str(PROJECT) + ' ' + sha(PROJECT / 'pyproject.toml')
    probe = [CORE, '-B', '-I', '-c', 'import tractography; print(tractography.__file__)']
    installed = subprocess.run(probe, capture_output=True, text=True)
    if (not metadata.exists() or metadata.read_text() != fingerprint or installed.returncode
            or Path(installed.stdout.strip()).resolve().parent != PROJECT / "tractography"):
        run(CORE, '-m', 'pip', 'install', '--no-deps', '--no-build-isolation', '-e', PROJECT)
        metadata.write_text(fingerprint)
    lines = ['# Generated by setup.sh. Source in a fresh shell.', 'unset PYTHONPATH PYTHONHOME']
    conda = os.environ.get('CONDA_EXE') or shutil.which("conda")
    if conda:
        hook = Path(output(conda, 'info', '--base')) / 'etc/profile.d/conda.sh'
        lines += [f'source {shlex.quote(str(hook))} || return 1',
                  f'conda activate {shlex.quote(str(ENVS / "core"))} || return 1']
    for key, value in settings.items():
        if key == 'PATH':
            value = value.removesuffix(os.environ['PATH'])
            lines.append(f'export PATH={shlex.quote(value)}"$PATH"')
        else:
            lines.append(f'export {key}={shlex.quote(value)}')
    (ROOT / ('activate-core.sh' if core_only else 'activate.sh')).write_text('\n'.join(lines) + '\n')


def verify(settings, core_only):
    env = {**os.environ, **settings}
    run(CORE.parent / "dualtract", "--help", env=env, cwd=ROOT, stdout=subprocess.DEVNULL)
    run(CORE, '-m', 'tractography', '--help', env=env, cwd=ROOT, stdout=subprocess.DEVNULL)
    loaded = output(CORE, '-B', '-I', '-c', 'import tractography; print(tractography.__file__)')
    require(Path(loaded).resolve().parent == PROJECT / 'tractography', 'Wrong project checkout')
    if core_only:
        return
    for project, script in [('KUL_NIS', 'KUL_anat_segment_tumor.sh'),
                            ('KUL_VBG', 'KUL_VBG.sh'),
                            ('KUL_FWT', 'KUL_FWT_make_VOIs.sh'),
                            ('KUL_FWT', 'KUL_FWT_make_TCKs.sh')]:
        original = ROOT / 'src' / project / script
        installed = ROOT / 'runtime' / project / script
        require(installed.read_text() == adapt(script, original.read_text()),
                f"Stale {script}. Re-run setup without --check.")
    run(CORE, HERE / "verify.py", env=env, cwd=ROOT)
    run(CORE, HERE / "smoke.py", env=env, cwd=ROOT)
    run(ENVS / "models/bin/python", HERE / "models.py", env={**env, 'PYTHONPATH': str(ROOT/'runtime')},
        cwd=ROOT)


def main():
    parser = argparse.ArgumentParser(prog='./setup.sh', description=__doc__)
    group_load = parser.add_mutually_exclusive_group()
    group_load.add_argument('--load-images', action='store_true', help='Import verified images into a local Docker daemon')
    group_load.add_argument('--check', action='store_true', help='Verify an existing installation without downloading')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--core-only', action='store_true', help='Install only the Python package and core dependencies')
    group.add_argument('--without-images', action='store_true', help='Skip Docker images and licensed stages')
    parser.add_argument('--rootless', action='store_true',
                        help='Use Bubblewrap and the pinned CUDA overlay instead of Docker for KUL')
    args = parser.parse_args()
    if args.rootless and (args.load_images or args.core_only or args.without_images):
        parser.error("--rootless requires the full setup without --load-images")
    if args.load_images and (args.without_images or args.core_only):
        parser.error("--load-images needs the full installation")
    require(platform.system() == 'Linux' and platform.machine() == 'x86_64', 'Requires Linux x86-64')
    require(sys.version_info >= (3, 10), 'Requires Python 3.10+ as the installer interpreter')
    require(ROOT != Path.home() and ROOT != PROJECT and not ROOT.is_relative_to(PROJECT),
            'Choose a private DUALTRACT_ROOT outside the repository')
    require(not any(c in str(ROOT) for c in " :\n\t"), 'Use a prefix without spaces or colons for KUL')
    if not args.check:
        ROOT.mkdir(parents=True, exist_ok=True)
    require((ROOT / '.dualtract-prefix').exists() or (not args.check and not any(ROOT.iterdir())),
            'Refusing to adopt a non-empty or unknown prefix. Choose a new DUALTRACT_ROOT.')
    with (ROOT / '.dualtract-prefix').open('r' if args.check else 'a') as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        environment("core", args.check)
        if not args.core_only:
            for name in ['imaging', 'models', 'filters', 'export', 'containers']:
                environment(name, args.check)
            sources(args.check)
            if not args.check:
                runtime(ROOT)
            assets(args.check)
        settings = commands(args.core_only)
        if args.rootless:
            settings['DUALTRACT_KUL_BACKEND'] = 'rootless'
        if not args.check:
            launchers(settings, args.core_only)
        verify(settings, args.core_only)
        if not args.core_only and not args.without_images:
            from host import host
            return host(ROOT, args.check, args.load_images, rootless=args.rootless)
        print("Selected subset passed. Full host readiness was not checked.")
        return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        sys.exit(f"Setup failed: {error}")
