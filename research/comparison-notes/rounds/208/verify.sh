set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/ForcedOrders.olean ../formal/ForcedOrders.lean --root=../formal
bash run.sh .build/audit/ForcedOrders.lean
bash run.sh ../rounds/208/Print.lean
