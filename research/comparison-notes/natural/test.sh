set -euo pipefail
cd "$(dirname "$0")"
export LEAN_PATH="$PWD/.build:$(cd ../formal && lake env printenv LEAN_PATH)"
export leanbin="$(cd ../formal && lean --print-prefix)/bin/lean"
mkdir -p .build/read
if [ "$#" = 0 ]; then set -- Reading/*.lean; fi
printf '%s\n' "$@" | xargs -P 3 -n1 bash -ec 'f=$(basename "$1"); "$leanbin" -j2 "$1" >".build/read/$f.log" 2>&1 || { echo "$1"; exit 1; }' --
