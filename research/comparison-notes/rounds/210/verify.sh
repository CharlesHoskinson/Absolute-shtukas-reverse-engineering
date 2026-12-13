set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/OrderGap.olean ../formal/OrderGap.lean --root=../formal
bash run.sh .build/audit/OrderGap.lean
bash run.sh ../rounds/210/Print.lean
