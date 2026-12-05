"""Files written whole: each is written under a name of the run's own
beside it and renamed when complete, so a file in place is never half
written, and two runs that write the same file do not write into each
other. The temporary file is removed on any failure, an interrupt too.
Standard library only.
"""
import contextlib
import os
import uuid


def tmp_path(path):
    """A name of this run's own beside `path`, with its extension (GDAL wants it)."""
    return path.with_name(f"part.{os.getpid()}.{uuid.uuid4().hex[:8]}.{path.name}")


@contextlib.contextmanager
def temporary(path):
    """A temporary file beside `path` (tmp_path), removed when the block
    ends, on a failure or an interrupt too; rename it to keep it."""
    tmp = tmp_path(path)
    try:
        yield tmp
    finally:
        tmp.unlink(missing_ok=True)


def write_whole(path, write, mode="w", **kw):
    """Write `path` with write(file) through a temporary file (temporary):
    on a failure `path` is left as it was. `kw` goes to open()."""
    with temporary(path) as tmp:
        with open(tmp, mode, **kw) as f:
            write(f)
        tmp.replace(path)
