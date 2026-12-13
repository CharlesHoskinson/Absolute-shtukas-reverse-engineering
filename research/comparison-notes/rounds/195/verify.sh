set -euo pipefail
cd "$(dirname "$0")/../../natural"
python3 -B audit.py
bash run.sh -o .build/TraceBlocks.olean ../formal/TraceBlocks.lean --root=../formal
bash run.sh .build/audit/TraceBlocks.lean
bash run.sh ../rounds/195/Print.lean
