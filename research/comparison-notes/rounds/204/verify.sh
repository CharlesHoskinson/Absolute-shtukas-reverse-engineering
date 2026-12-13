set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/DyadicCover.olean ../formal/DyadicCover.lean --root=../formal
bash run.sh .build/audit/DyadicCover.lean
bash run.sh ../rounds/204/Print.lean
