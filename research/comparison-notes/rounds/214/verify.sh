set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/PellResidue.olean ../formal/PellResidue.lean --root=../formal
bash run.sh .build/audit/PellResidue.lean
bash run.sh ../rounds/214/Print.lean
