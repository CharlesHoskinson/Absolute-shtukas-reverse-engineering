set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/DepthCharge.olean ../formal/DepthCharge.lean --root=../formal
bash run.sh .build/audit/DepthCharge.lean
bash run.sh ../rounds/220/Print.lean
