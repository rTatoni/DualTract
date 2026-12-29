# SPDX-License-Identifier: MPL-2.0
"""Cache content-addressed Linux images even on hosts without a Docker daemon."""
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import time

# Docker Hub linux/amd64 manifests. Retain the names used by the upstream CLIs.
IMAGES = {
    "sebastientourbier/multiscalebrainparcellator:v1.1.1":
        "2d79b1fcecd46219aebc9502d0751bdbdfc0af29fc439749a4ff6c034dcbea24",
    "jenspetersen/hd-glio-auto:latest":
        "401b2d8b0d4ab9ed1a2e7438790c81cb7de9e97f9548677cebc7cee0cc7f7b56",
}
CURL = ["curl", "-4", "--proto", "=https", "--fail", "--silent", "--show-error",
        "--location", "--connect-timeout", "20", "--speed-limit", "1024", "--speed-time", "60"]


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(url, dest, digest, repo=None):
    if dest.exists() and sha(dest) == digest:
        return
    part = dest.with_name(dest.name + ".part")
    for attempt in range(5):
        try:
            headers = ""
            if repo:
                # Request anonymous pull scope. Keep the ephemeral token out of argv and logs.
                token = json.loads(subprocess.check_output(CURL + [
                    f"https://auth.docker.io/token?service=registry.docker.io&scope=repository:{repo}:pull"
                ]))["token"]
                headers = ("Accept: application/vnd.docker.distribution.manifest.v2+json\n"
                           f"Authorization: Bearer {token}\n")
            result = subprocess.run(CURL + ["-H", "@-", "-C", "-", "-o", str(part), url],
                                    input=headers, text=True)
            if result.returncode == 33:  # server does not support Range
                part.unlink(missing_ok=True)
            result.check_returncode()
            if sha(part) != digest:
                part.unlink()
                raise ValueError(f"Checksum mismatch: {dest.name}")
            part.replace(dest)
            return
        except (ValueError, subprocess.CalledProcessError):
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


def cache(root, tag, digest, check=False):
    repo = tag.split(':')[0]
    folder = root / 'images' / repo.split('/')[1]
    url = f'https://registry-1.docker.io/v2/{repo}'
    if not check:
        folder.mkdir(parents=True, exist_ok=True)
    manifest = folder / 'manifest.json'
    if not check:
        fetch(f'{url}/manifests/sha256:{digest}', manifest, digest, repo)
    if sha(manifest) != digest:
        raise ValueError(f"Invalid manifest for {tag}")
    data = json.loads(manifest.read_text())

    def blob(record):
        key = record["digest"].removeprefix('sha256:')
        dest = folder / key
        if not check:
            fetch(f'{url}/blobs/sha256:{key}', dest, key, repo)
        if dest.stat().st_size != record['size'] or (check and sha(dest) != key):
            raise ValueError(f"Invalid layer for {tag}: {key}")

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(blob, [data["config"], *data["layers"]]))
    return folder
