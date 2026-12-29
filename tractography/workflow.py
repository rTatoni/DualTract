# SPDX-License-Identifier: MPL-2.0
"""Private run directories and checked command execution."""
import json
import os
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

from .private_run import check_layout, exclusive_directory, private_directory
from .protocol import METHODS


def atomic_json(path, data):
    """Replace a private JSON file only after the new contents are complete."""
    payload = json.dumps(data, indent=2, allow_nan=False) + "\n"
    file = tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, prefix=f".{path.stem}-", delete=False,
    )
    tmp = Path(file.name)
    try:
        with file:
            file.write(payload)
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


class _RunDirectory:
    """Fresh private directory with its own atomic status file."""

    def __init__(self, out, *, existing=False, **initial):
        self.out = out.resolve()
        self.status_path = self.out / "status.json"
        if existing:
            try:
                status = json.loads(self.status_path.read_text())
            except (OSError, ValueError):
                status = None
            self.status = status if isinstance(status, dict) else {}
        else:
            self.out.mkdir(parents=True, mode=0o700)
            self.reset(**initial)

    def record(self, **updates):
        self.reset(**{**self.status, **updates})

    def reset(self, **status):
        atomic_json(self.status_path, status)
        self.status = status


class Run(_RunDirectory):
    """Command workspace for one stage."""

    def __init__(self, out, *, existing=False):
        super().__init__(out, existing=existing, state="pending")
        self.work = self.out / "work"
        self.work.mkdir(mode=0o700, exist_ok=existing)

    def retire(self, *products):
        """Move earlier attempts aside without deleting any private products."""
        pending = [self.out / name for name in products]
        pending = [p for p in pending if p.is_symlink() or p.exists()]
        if not pending:
            return
        history = self.out.parent / "history"
        history.mkdir(mode=0o700, exist_ok=True)
        private_directory(history)
        attempt = Path(tempfile.mkdtemp(dir=history, prefix=self.out.name + "-"))
        for path in pending:
            dest = attempt / path.relative_to(self.out)
            dest.parent.mkdir(parents=True, exist_ok=True)
            path.rename(dest)

    def restart(self, **status):
        """Reset a whole reconstruction or registration, including partial work."""
        previous = [child.name for child in self.out.iterdir() if child != self.status_path]
        if previous != ["work"] or any(self.work.iterdir()):
            self.retire(*previous)
            self.work.mkdir(mode=0o700)
        self.reset(state="pending", **status)

    def command(self, *args, outputs=(), cwd=None, private_args=(), capture_stdout=False,
                path_prepend=None, env_overrides=None):
        cmd = [str(x) for x in args]
        logged = ["<private>" if arg in private_args else arg for arg in cmd]
        directory = Path(cwd) if cwd is not None else self.work
        env = {**os.environ, **(env_overrides or {}), "FSLOUTPUTTYPE": "NIFTI_GZ"}
        if path_prepend is not None:
            env["PATH"] = str(path_prepend) + os.pathsep + env.get("PATH", os.defpath)
        self.record(command=cmd[0], state="running")
        result = None
        try:
            with (self.out / "commands.log").open("a") as log:
                print(json.dumps(logged), file=log, flush=True)
                result = subprocess.run(
                    cmd, check=True, cwd=directory,
                    stdout=subprocess.PIPE if capture_stdout else log,
                    stderr=log if capture_stdout else subprocess.STDOUT,
                    env=env,
                )
            for output in outputs:
                target = directory / output
                if not target.is_file() or target.stat().st_size == 0:
                    raise RuntimeError(f"Missing or empty output: {target.name}")
            if capture_stdout:
                return result.stdout
        except (OSError, subprocess.CalledProcessError, RuntimeError) as exc:
            if capture_stdout and Path(cmd[0]).name.startswith("KUL_FWT_"):
                stdout = exc.stdout if isinstance(exc, subprocess.CalledProcessError) else getattr(result, "stdout", None)
                if stdout:
                    (self.out / (Path(cmd[0]).name + ".stdout")).write_bytes(stdout)
            if private_args and isinstance(exc, subprocess.CalledProcessError):
                exc.cmd = logged
            self.record(state="failed", error=str(exc))
            raise


class UnifiedRun(_RunDirectory):
    """Separate the overall status from each stage's work, logs and status."""

    def __init__(self, out, method, *, _locked=False, _resume=False):
        if method not in METHODS:
            raise ValueError(f"Unknown method: {method}")
        super().__init__(out, existing=_locked, method=method, state="pending")
        self.resuming = _resume
        if _locked and not _resume:
            self.reset(method=method, state="pending")

        def stage(name):
            path = self.out / name
            return Run(path, existing=_resume and path.exists())

        self.shared = stage("shared")
        self.registration = stage("registration")
        self.inactive = {name: stage(name) for name in ("kul", "tractseg")
                         if _resume and method not in ("both", name) and (out / name).exists()}
        self.branches = {name: stage(name) for name in ("kul", "tractseg")
                         if method in ("both", name)}

    @classmethod
    @contextmanager
    def locked(cls, out, method, *, case, resume=False):
        """Keep the lock from the identity check through the last status update."""
        if method not in METHODS or not case.get("identity"):
            raise ValueError("Invalid method or case identity")
        with exclusive_directory(out, resume):
            if resume:
                check_layout(out, case)
            else:
                atomic_json(out / "case.json", case)
            yield cls(out, method, _locked=True, _resume=resume)


def execute(args):
    """Import after defining the run classes used by the stage modules."""
    from .unified import execute_unified
    return execute_unified(args)
