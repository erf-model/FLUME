#!/usr/bin/env python3
"""Remove one key from a FLUME checkpoint's Header, then run a command.

Usage: drop_checkpoint_key.py <checkpoint> <key> <command...>

Makes <checkpoint> look as a checkpoint written before <key> was added (for
example flood_maps/depths, which FLUME writes since the checkpoint of the
flood maps holds the depths they were made with), then runs the command
and exits with its status. Used as the start of the restart command of a
restart test, after the first part of the run wrote the checkpoint.
"""
import re
import subprocess
import sys
from pathlib import Path


def main():
    if len(sys.argv) < 4:
        sys.exit("FAIL: usage: drop_checkpoint_key.py <checkpoint> <key> <command...>")
    header = Path(sys.argv[1]) / "Header"
    key = sys.argv[2]
    text = header.read_text()
    if not text.startswith("FLUME_checkpoint\n"):
        sys.exit(f"FAIL: {header} is not the Header of a FLUME checkpoint")
    new, n = re.subn(rf"^{re.escape(key)} .*\n", "", text, flags=re.M)
    if n != 1:
        sys.exit(f"FAIL: {header} holds {n} line(s) of the key {key}, not 1")
    header.write_text(new)
    print(f"drop_checkpoint_key.py: removed {key} from {header}", flush=True)
    sys.exit(subprocess.run(sys.argv[3:], check=False).returncode)


if __name__ == "__main__":
    main()
