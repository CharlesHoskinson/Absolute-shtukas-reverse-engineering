set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/OrderMass.olean ../formal/OrderMass.lean --root=../formal
bash run.sh .build/audit/OrderMass.lean
bash run.sh ../rounds/207/Print.lean
