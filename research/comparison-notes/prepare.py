"""Restore pinned public inputs from a full repository clone without network access."""
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

root = Path(__file__).resolve().parent
repo = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else root
for short, pin in json.loads((root / 'pins.json').read_text()).items():
    if len(pin) != 40 or short != pin[:8] or not all(c in '0123456789abcdef' for c in pin):
        raise ValueError(pin)
    dest = root / 'brox' / short
    if dest.exists():
        raise FileExistsError(f'Use a clean input directory. Found {dest}')
    args = ['git', '-C', str(repo), 'archive', pin, 'computations']
    if short == 'fc6a4e52':
        args.append('checkpoints/CP-IR39-prismatic-trace.md')
    data = subprocess.check_output(args)
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(dest, filter='data')
    print(short, pin)
