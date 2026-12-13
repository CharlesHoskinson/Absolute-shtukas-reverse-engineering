set -euo pipefail
cd "$(dirname "$0")"
out=$PWD/.build
export LEAN_PATH="$out:$(cd ../formal && lake env printenv LEAN_PATH)"
export leanbin="$(cd ../formal && lean --print-prefix)/bin/lean" out
mkdir -p "$out/logs"
cd ../formal
# The first two imports form a chain ending in FullGrid. PrimeRemoval imports OrderGap.
for f in CMSeparation CMExtra OrderGap; do
  "$leanbin" -j2 -o "$out/$f.olean" "$f.lean" >"$out/logs/$f.log" 2>&1 || { cat "$out/logs/$f.log"; exit 1; }
done
printf '%s\n' *.lean | grep -Ev '^(CMSeparation|CMExtra|OrderGap)\.lean$' | xargs -P 3 -n1 bash -ec 'f=${1%.lean}; "$leanbin" -j2 -o "$out/$f.olean" "$1" >"$out/logs/$f.log" 2>&1 || { echo "$1"; tail -5 "$out/logs/$f.log"; exit 1; }' --
