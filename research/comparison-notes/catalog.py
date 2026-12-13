"""Read-only navigation for the comparison notes. Emits one JSON object per line."""
import argparse
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
CORRECTIONS = {
    'formal/MinimalLayer.lean': 'rounds/101/Correction.md',
    'natural/Reading/MinimalLayer.lean': 'rounds/101/Correction.md',
    'formal/SparseSigns.lean': 'rounds/103/SparseRepair.md',
    'natural/Reading/SparseSigns.lean': 'rounds/103/SparseRepair.md',
    'rounds/029/Phase.md': 'rounds/029/phase-review.md',
    'rounds/093/Sparse.md': 'rounds/103/SparseRepair.md',
    'rounds/093/Amplify.md': 'rounds/103/SparseRepair.md',
    'rounds/094/Belyi.md': 'rounds/101/Correction.md',
}
LINK = re.compile(r'\[[^\]\n]+\]\(([^)\n]+)\)')
DECL = re.compile(r'^(?:public |private |noncomputable )*(?:theorem|lemma|def|Theorem)\s+([^\s(:]+)', re.M)

def files():
    for folder in ('rounds', 'studies', 'formal', 'natural', 'phase2', 'degree', 'differentials', 'frobenius', '.'):
        for pattern in ('*', '*/*', '*/*/*') if folder != '.' else ('*',):
            for path in sorted((ROOT / folder).glob(pattern)):
                rel = path.relative_to(ROOT)
                if rel.name=='comparison-index.jsonl' or any(p.startswith('.') for p in rel.parts) or not path.is_file():
                    continue
                if path.suffix in {'.md','.lean','.py','.gp','.cpp','.sh','.tsv','.txt','.json','.jsonl','.toml'} or path.name=='lean-toolchain':
                    yield path

def record(path):
    raw = path.read_bytes()
    text = raw.decode()
    key = path.relative_to(ROOT).as_posix()
    title = path.name
    links, sources = set(), set()
    if path.suffix == '.md':
        title = text.splitlines()[0].lstrip('# ')
        for dest in LINK.findall(text):
            if dest.startswith(('http://','https://')):
                sources.add(dest)
                continue
            name = dest.partition('#')[0]
            if not name or (not Path(name).suffix and Path(name).name != 'lean-toolchain'):
                continue
            target = (path.parent / name).resolve()
            ref = target.relative_to(ROOT).as_posix()
            if not target.is_file():
                raise ValueError(f'{key} links to missing file {ref}')
            links.add(ref)
    entry = {'path':key, 'title':title, 'sha256':hashlib.sha256(raw).hexdigest(),
             'links':sorted(links), 'sources':sorted(sources)}
    if key in CORRECTIONS:
        entry['read_with'] = CORRECTIONS[key]
    if path.suffix == '.lean':
        entry['declarations'] = [s.rstrip('.') for s in DECL.findall(text)]
        if key.startswith('formal/') and (ROOT/'natural/Reading'/path.name).is_file():
            entry['companion'] = 'natural/Reading/'+path.name
    return entry, text

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('query', nargs='?', default='', help='literal text, case insensitive')
    parser.add_argument('--check',action='store_true',help='validate source links without printing records')
    args = parser.parse_args()
    records = {r['path']:(r,t) for r,t in map(record,files())}
    for key,(r,t) in sorted(records.items()):
        for ref in r['links'] + [r[x] for x in ('read_with','companion') if x in r]:
            if ref not in records:
                raise ValueError(f'{key} refers to an unindexed file {ref}')
        if not args.check and args.query.casefold() in (key+'\n'+t).casefold():
            print(json.dumps(r,ensure_ascii=False))

if __name__ == '__main__':
    main()
