set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/PellTrace.olean ../formal/PellTrace.lean --root=../formal
bash run.sh .build/audit/PellTrace.lean
bash run.sh ../rounds/191/Print.lean
