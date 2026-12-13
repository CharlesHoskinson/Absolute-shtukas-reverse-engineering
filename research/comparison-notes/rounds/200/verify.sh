set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/SquareShadow.olean ../formal/SquareShadow.lean --root=../formal
bash run.sh .build/audit/SquareShadow.lean
bash run.sh ../rounds/200/Print.lean
