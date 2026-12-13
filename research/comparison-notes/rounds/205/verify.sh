set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/CubicGrid.olean ../formal/CubicGrid.lean --root=../formal
bash run.sh .build/audit/CubicGrid.lean
bash run.sh ../rounds/205/Print.lean
