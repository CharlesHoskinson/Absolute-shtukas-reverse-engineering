set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/PellOrder.olean ../formal/PellOrder.lean --root=../formal
bash run.sh .build/audit/PellOrder.lean
bash run.sh ../rounds/221/Print.lean
