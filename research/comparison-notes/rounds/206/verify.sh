set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/PrimePivot.olean ../formal/PrimePivot.lean --root=../formal
bash run.sh .build/audit/PrimePivot.lean
bash run.sh ../rounds/206/Print.lean
