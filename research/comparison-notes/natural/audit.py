"""Check that every native theorem has exactly one matching English declaration."""
from pathlib import Path
import re
root=Path('.build/audit')
root.mkdir(exist_ok=True,parents=True)
native={p.name for p in Path('../formal').glob('*.lean')}
assert native=={p.name for p in Path('Reading').glob('*.lean')}
for name in sorted(native):
    orig=(Path('../formal')/name).read_text()
    s=(Path('Reading')/name).read_text()
    expected=re.findall(r'^theorem (\S+)',orig,re.M)
    observed=re.findall(r'^Theorem read_(\S+)\. ',s,re.M)
    assert expected==observed,(name,expected,observed)
    lines=[]
    for line in s.replace('import Formula','import Audit').splitlines():
        if line.startswith('Theorem read_'):
            ident=line.split(' ')[1][:-1]
        lines.append(line)
        if line.endswith('].'):
            lines.append(f'#same_statement {ident} «{ident[5:]}»')
    assert sum(x.startswith('#same_statement') for x in lines)==len(expected)
    (root/name).write_text('\n'.join(lines)+'\n')
