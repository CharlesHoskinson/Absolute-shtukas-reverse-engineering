set -euo pipefail
cd "$(dirname "$0")"/../formal
root=$(cd .. && pwd)
lib=$root/library/natural_lean
out=$root/natural/.build
mkdir -p "$out/Natural"
export LEAN_PATH="$out:$(lake env printenv LEAN_PATH)"
export LEAN_SYSROOT=$(lean --print-prefix)
leanbin=$LEAN_SYSROOT/bin/lean
cd "$lib"
for f in Natural/{Util,Init,Grammar,Prop,Proof,Decl,Lsp} Natural; do
 "$leanbin" -o "$out/$f.olean" "$f.lean"
done
