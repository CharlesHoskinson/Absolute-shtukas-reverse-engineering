set -euo pipefail
cd "$(dirname "$0")"
export LEAN_PATH="$PWD/.build:$(cd ../formal && lake env printenv LEAN_PATH)"
leanbin="$(cd ../formal && lean --print-prefix)/bin/lean"
exec "$leanbin" "$@"
