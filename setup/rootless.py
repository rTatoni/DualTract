# SPDX-License-Identifier: MPL-2.0
"""Stage pinned images and a Python 3.6 CUDA overlay without a Docker daemon."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

from images import IMAGES, cache, fetch, sha

LOCK = Path(__file__).parent / "locks/rootless.json"
GPU = "hd-glio-auto"
MSBP = "multiscalebrainparcellator"


def prepare(root, check):
    if not shutil.which("bwrap"):
        raise RuntimeError("Rootless mode needs Bubblewrap with unprivileged user namespaces")
    base = root / "rootless"
    downloads = base / "downloads"
    if not check:
        downloads.mkdir(mode=0o700, parents=True, exist_ok=True)
    wheels = []
    for name, (url, digest) in json.loads(LOCK.read_text()).items():
        local = downloads / name
        if not check:
            fetch(url, local, digest)
        elif sha(local) != digest:
            raise ValueError(f"Bad rootless asset {name}")
        if name.endswith('.whl'):
            wheels.append(local)
        else:
            package = local
    overlay = base / sha(LOCK)
    if not overlay.exists() and not check:
        with tempfile.TemporaryDirectory(dir=base) as temp:
            for wheel in wheels:
                with zipfile.ZipFile(wheel) as archive:
                    archive.extractall(temp)
            Path(temp).rename(overlay)
    if not (overlay / 'torch/__init__.py').is_file():
        raise ValueError("Incomplete HD-GLIO CUDA overlay")
    for tag, digest in IMAGES.items():
        name = tag.split('/')[1].split(':')[0]
        dest = base / digest
        if not check and not dest.exists():
            print(f"Unpacking verified {name} layers", flush=True)
            folder = cache(root, tag, digest, check=True)
            with tempfile.TemporaryDirectory(dir=base) as temp:
                tmp = Path(temp)
                subprocess.run(['dpkg-deb', '-x', package, tmp], check=True)
                subprocess.run([root / 'envs/containers/bin/skopeo', 'copy', f'dir:{folder}',
                                f'oci:{tmp}/oci:locked'], check=True, stdout=subprocess.DEVNULL,
                               env={**os.environ, 'HOME': temp, 'TMPDIR': temp})
                fs = tmp / 'rootfs'
                subprocess.run([tmp / 'usr/bin/umoci', 'raw', 'unpack', '--rootless',
                                '--image', f'{tmp}/oci:locked', fs], check=True)
                for mount in (('input', 'output') if name == GPU else ('bids_dir', 'output_dir')):
                    (fs / mount).mkdir(exist_ok=True)
                if name == MSBP:
                    # FreeSurfer looks up the current uid. Never mount the host passwd file.
                    passwd = fs / 'etc/passwd'
                    if not any(row.split(':')[2] == str(os.getuid()) for row in passwd.read_text().splitlines()):
                        with passwd.open('a') as f:
                            f.write(f'\ndualtract:x:{os.getuid()}:{os.getgid()}:DualTract:/tmp:/bin/bash\n')
                fs.rename(dest)
        if not (dest / 'usr').is_dir():
            raise ValueError(f"Missing rootless image {name}")
