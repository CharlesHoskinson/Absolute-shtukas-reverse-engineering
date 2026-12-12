set -euo pipefail
: "${TMPDIR:?Set TMPDIR to a writable temporary directory}"
: "${GP:=gp}"
export GP
TMPDIR=$(mktemp -d "$TMPDIR/character48.XXXXXXXX")
export TMPDIR
out="$TMPDIR/shtuka48"
mkdir -p "$out/fields"
uvpython() {
 uv run --offline --no-project --with numpy --with sympy --with python-flint python -B "$@"
}
ids=(1 5 6 9 11 12 13)
for m in "${ids[@]}"; do
 (cat rounds/048/field.gp; echo "doone($m)") | "$GP" -fq >"$out/fields/$m.out"
 grep '^done' "$out/fields/$m.out"
done
uvpython rounds/048/logs.py "${ids[@]}"
uvpython rounds/048/pick.py
for m in 1 5 6 9 12 13; do bash rounds/048/reduce.sh "$m"; done
uvpython rounds/048/slice.py
sed '/for(j=1,matsize(dd)/d;s/realprecision,256/realprecision,480/;s/k=4;/k=3;/' rounds/048/reduce.gp >"$out/chunk.gp"
for j in {0..15};do
 (cat "$out/chunk.gp" "$out/chunk$j.gp") | "$GP" -fq >"$out/chunk$j.txt"
done
uvpython rounds/048/slice.py combine
(cat rounds/048/accumulate.gp "$out/combined.gp") | "$GP" -fq
(cat rounds/048/mini.gp "$out/data11.gp" "$out/combined.gp") | "$GP" -fq >"$out/11.fast"
uvpython rounds/048/export.py >"$out/recovered.gp"
echo "$out/recovered.gp"
