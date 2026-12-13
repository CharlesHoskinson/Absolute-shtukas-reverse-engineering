set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/MovingDepth.olean ../formal/MovingDepth.lean --root=../formal
bash run.sh .build/audit/MovingDepth.lean
bash run.sh ../rounds/219/Print.lean
