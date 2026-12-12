set -euo pipefail
(cat rounds/048/reduce.gp "$TMPDIR/shtuka48/$1.gp") | "${GP:-gp}" -fq >"$TMPDIR/shtuka48/$1.fast"
grep '^certificate' "$TMPDIR/shtuka48/$1.fast"|cut -c1-100
