set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/ContactPencil.olean ../formal/ContactPencil.lean --root=../formal
bash run.sh .build/audit/ContactPencil.lean
bash run.sh ../rounds/216/Print.lean
