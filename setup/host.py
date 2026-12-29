# SPDX-License-Identifier: MPL-2.0
"""Image cache and local-only host checks. Never start host services."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

from compat import link
from images import IMAGES, cache, sha

FS_LAYER = '4bdcaaef4c2cf26b16984450351c81631da8b185871f1eebb9c0aa865f35a320'
FS_TOOLS = ['recon-all', 'mri_convert', 'mri_annotation2label', 'mri_aparc2aseg', 'mri_cc', 'mri_mask', 'mri_convert.bin', 'mri_mask.bin']


def freesurfer(root, folder, check):
    target = root / 'freesurfer'
    if not check and not target.exists():
        layer = folder / FS_LAYER
        if sha(layer) != FS_LAYER:
            raise ValueError('Unverified FreeSurfer layer')
        with tempfile.TemporaryDirectory(dir=root) as tmp, tarfile.open(layer, 'r|gz') as archive:
            for item in archive:
                if not item.name.startswith('opt/freesurfer/') or item.name.endswith(('/license.txt', '/.license')):
                    continue
                # Ignore image-level links to paths outside this prefix and special files.
                if item.issym() and item.linkname.startswith('/'):
                    continue
                if item.isfile() or item.isdir() or item.issym() or item.islnk():
                    archive.extract(item, tmp, filter='data')
            (Path(tmp) / 'opt/freesurfer').rename(target)
    # Legacy scripts use /bin/tcsh, absent on a stock Ubuntu desktop. Keep the
    # extracted files pristine and adapt only the interpreter in a runtime tree.
    overlay = root / 'runtime/freesurfer'
    if not check:
        (overlay / 'bin').mkdir(parents=True, exist_ok=True)
        for file in target.iterdir():
            if file.name not in {'bin', 'license.txt', '.license'}:
                link(file, overlay / file.name)
        for file in (target / 'bin').iterdir():
            dest = overlay / 'bin' / file.name
            if file.is_file():
                with file.open('rb') as stream:
                    line = stream.readline(150)
                    if re.match(rb'^#! *(/usr)?/bin/t?csh\b', line):
                        shebang = re.sub(rb'^#! *(/usr)?/bin/t?csh\b',
                                         b'#!' + os.fsencode(root / 'envs/containers/bin/tcsh'), line)
                        dest.write_bytes(shebang + stream.read())
                        dest.chmod(0o700)
                        continue
            link(file, dest)
    problems = []
    for name in FS_TOOLS:
        file = overlay / 'bin' / name
        if not os.access(file, os.X_OK):
            problems.append(f"Missing FreeSurfer tool {name}")
            continue
        with file.open('rb') as stream:
            first = stream.read(80)
        if first.startswith(b'#!'):
            interpreter = first.splitlines()[0][2:].split()[0].decode()
            if not os.access(interpreter, os.X_OK):
                problems.append(f"{name} requires {interpreter}")
        elif first.startswith(b'\x7fELF'):
            result = subprocess.run(['ldd', file], capture_output=True, text=True)
            if result.returncode and 'statically linked' not in result.stderr:
                problems.append(f"Could not inspect {name}")
            problems += [f"{name}: {line.strip()}" for line in result.stdout.splitlines() if 'not found' in line]
    return problems


def host(root, check, load_images, *, rootless=False):
    problems = []
    docker = shutil.which('docker')
    info = {}
    if docker and not rootless:
        endpoint = os.environ.get('DOCKER_HOST') or subprocess.check_output(
            [docker, 'context', 'inspect', '--format', '{{.Endpoints.docker.Host}}'], text=True).strip()
        if endpoint.startswith('unix://'):
            result = subprocess.run([docker, 'info', '--format', '{{json .}}'], timeout=20,
                                    capture_output=True, text=True)
            if result.returncode == 0:
                info = json.loads(result.stdout)
    if not info and not rootless:
        problems.append("A working local Docker daemon and CLI are required. No services were started.")
    elif not rootless and 'nvidia' not in info.get('Runtimes', {}):
        problems.append("NVIDIA Docker runtime unconfirmed for HD-GLIO-AUTO")
    for tag, digest in IMAGES.items():
        print(f"Checking {tag}", flush=True)
        folder = cache(root, tag, digest, check)
        if 'multiscalebrainparcellator' in tag:
            problems.extend(freesurfer(root, folder, check))
        if not info:
            continue
        config = json.loads((folder / 'manifest.json').read_text())['config']['digest']

        def inspect():
            result = subprocess.run([docker, 'image', 'inspect', '--format', '{{.Id}}', tag],
                                    text=True, capture_output=True)
            return result.stdout.strip() if result.returncode == 0 else None

        current = inspect()
        if not current and load_images:
            home = root / 'container-home'
            conf = home / '.config/containers'
            conf.mkdir(parents=True, exist_ok=True)
            (conf / 'registries.conf').write_text('unqualified-search-registries = ["docker.io"]\n')
            subprocess.run([root / 'envs/containers/bin/skopeo', 'copy', f'dir:{folder}',
                            f'docker-daemon:{tag}'], check=True,
                           env={**os.environ, 'HOME': str(home), 'DOCKER_HOST': endpoint})
            current = inspect()
        if current != config:
            problems.append(f"{tag} unavailable or different in Docker. Existing tags were preserved.")
    if rootless:
        from rootless import prepare, MSBP, GPU
        prepare(root, check)
        for name in (MSBP, GPU):
            subprocess.run([root / 'envs/core/bin/python', root / 'bin/kul-container', name, 'check'],
                           check=True, env={**os.environ, 'DUALTRACT_ROOT': str(root)})
    license_file = Path(os.environ.get("FS_LICENSE") or root / 'runtime/freesurfer/license.txt')
    if not (license_file.is_file() and os.access(license_file, os.R_OK) and license_file.stat().st_size):
        problems.append("FreeSurfer licence pending. Set FS_LICENSE when available.")
    for issue in problems:
        print(f"Pending: {issue}")
    if problems:
        return 2
    print("Software checks passed. Imaging execution and clinical accuracy remain unverified.")
    return 0
