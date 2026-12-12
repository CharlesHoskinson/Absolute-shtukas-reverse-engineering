from pathlib import Path
import os,json,sys
p=Path(os.environ['TMPDIR'])/'shtuka48'
f=(p/'11.gp').read_text().splitlines()
if len(sys.argv)==1:
 items=f[1][3:-2].split('],[[')
 for j in range(16):
    group=items[j::16]
    group[0]=group[0].removeprefix('[[')
    group[-1]=group[-1].removesuffix(']')
    (p/f'chunk{j}.gp').write_text(f[0]+'\nV=[[['+'],[['.join(group)+']];\ngo(m,pp,V)\n')
else:
 items=[]
 for j in range(16):
    row=(p/f'chunk{j}.txt').read_text().splitlines()[-1]
    assert row.startswith('certificate')
    items.append('['+row.split(' ',2)[2]+',1]')
 (p/'combined.gp').write_text(f[0]+'\nV=['+','.join(items)+'];\ngo(m,pp,V)\n')
