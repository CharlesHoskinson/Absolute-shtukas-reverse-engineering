"""Run the indicated checks from the directory containing this file."""
from pathlib import Path
import os
import subprocess
import sys

root = Path(__file__).resolve().parent
groups = {
    'boundaries': ['rounds/138/Coefficients.py', 'rounds/138/Transfer.py', 'rounds/138/Effective.py', 'rounds/138/Cohomology.py', 'rounds/138/Leakage.py', 'rounds/138/Projection.py', 'rounds/138/Excursion.py', 'rounds/138/Inverse.py', 'rounds/138/Residue.py', 'rounds/138/Collisions.py', 'rounds/138/Dyadic.py', 'rounds/138/Tail.py'],
    'extensions': sorted(str(p.relative_to(root)) for p in (root/'rounds/131').glob('[A-Z]*.py')),
    'planes': [f'rounds/{i}/check.py' for i in range(105,122)],
    'core': ['rounds/123/check.py','differentials/check.py','frobenius/check.py','degree/check.py',
             'rounds/065/check.py','rounds/068/check.py','rounds/073/test.py',
             'rounds/091/check.py','rounds/093/check.py','rounds/094/check.py',
             'rounds/101/counter.py','rounds/102/check.py'],
    'dyadic': ['rounds/101/check.py','rounds/103/check.py','rounds/104/check.py'],
    'marked': ['rounds/049/'+name+'.py' for name in ('factors','product49','local49','lines')],
    'studies': sorted(str(p.relative_to(root)) for p in (root/'studies').glob('*/*.py')),
}
for name in sys.argv[1:] or ['core']:
    if name not in groups:
        raise SystemExit('Choose from '+', '.join(groups))
    for file in groups[name]:
        env = os.environ.copy()
        if name == 'planes':
            folder = root/'brox/6259b957/computations'
            env['PYTHONPATH'] = str(folder/'CP-IR71')
        if name == 'dyadic':
            pin = '2ab6dc6e' if '101/' in file else '6259b957'
            folder = root/'brox'/pin/'computations'
            env['PYTHONPATH'] = os.pathsep.join(str(folder/f'CP-IR{i}') for i in (70,71))
        print(file, flush=True)
        subprocess.run([sys.executable,'-B',file], cwd=root, env=env, check=True)
