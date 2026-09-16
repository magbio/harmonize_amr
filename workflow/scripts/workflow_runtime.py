"""Small, Linux-compatible helpers for safe run-directory reuse."""
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
import tempfile


@contextmanager
def run_lock(directory: Path):
    """Hold one run's launcher lock until its child exits. Never remove the inode."""
    with (directory / ".harmonize-launch.lock").open("a+") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError(f"Another launcher/validator is using {directory}") from exc
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def atomic_text(path: Path, text: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent,
                                         delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(text)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def write_metadata(files: dict[Path, str], allow_change: bool = False):
    """Check ALL files before writing any; preserve identical file mtimes."""
    changed = [path for path, text in files.items()
               if path.is_file() and path.read_text(encoding="utf-8") != text]
    if changed and not allow_change:
        raise ValueError(
            "Run configuration differs: " + ", ".join(map(str, changed)) +
            ". Repeat the original command, use --resume, or choose a new output "
            "directory. Use --allow-config-change only for deliberate changes."
        )
    for path, text in files.items():
        if not path.is_file() or path.read_text(encoding="utf-8") != text:
            if path.is_file():
                atomic_text(path.with_suffix(path.suffix + ".previous"),
                            path.read_text(encoding="utf-8"))
            atomic_text(path, text)
