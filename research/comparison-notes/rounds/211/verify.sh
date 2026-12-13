set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/PrimeRemoval.olean ../formal/PrimeRemoval.lean --root=../formal
bash run.sh .build/audit/PrimeRemoval.lean
bash run.sh ../rounds/211/Print.lean
