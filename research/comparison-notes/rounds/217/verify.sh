set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/QuinticChart.olean ../formal/QuinticChart.lean --root=../formal
bash run.sh .build/audit/QuinticChart.lean
bash run.sh ../rounds/217/Print.lean
