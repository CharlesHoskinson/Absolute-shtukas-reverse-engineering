set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/JointDigits.olean ../formal/JointDigits.lean --root=../formal
bash run.sh .build/audit/JointDigits.lean
bash run.sh ../rounds/215/Print.lean
