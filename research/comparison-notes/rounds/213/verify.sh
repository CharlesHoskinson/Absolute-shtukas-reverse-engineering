set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/QuotientResidue.olean ../formal/QuotientResidue.lean --root=../formal
bash run.sh .build/audit/QuotientResidue.lean
bash run.sh ../rounds/213/Print.lean
