#!/usr/bin/env bash
# Strict identity gate: byte-for-byte equality after removing ONLY @PG header lines.
# Exit 0 = identical, 1 = different, 2 = error (missing/empty/malformed input or a failed filter).
# Sanity checks: file ends with a newline; no header line after the first alignment record.
set -u
a=$1; b=$2
for f in "$a" "$b"; do
  [ -s "$f" ] || { echo "ERROR empty/missing $f"; exit 2; }
  [ "$(tail -c1 "$f" | od -An -c | tr -d ' ')" = '\n' ] || { echo "ERROR no trailing newline: $f"; exit 2; }
  awk 'BEGIN{r=0} /^@/{ if(r){print "ERROR header after records line " NR; exit 3} next } {r=1}' "$f" \
    || { echo "ERROR malformed $f"; exit 2; }
done
d=$(mktemp -d "${TMPDIR:-/home/wxedward/bwa-opt/tmp}/cmpstrict.XXXXXX") || exit 2
trap 'rm -rf "$d"' EXIT
mkfifo "$d/a" "$d/b" || exit 2
grep -v '^@PG' "$a" > "$d/a" & pa=$!
grep -v '^@PG' "$b" > "$d/b" & pb=$!
cmp "$d/a" "$d/b" > "$d/cmp.out" 2>&1; rc=$?
# Unblock any filter still writing after cmp stopped early (difference found).
( exec 3<"$d/a"; cat <&3 >/dev/null ) 2>/dev/null & ( exec 3<"$d/b"; cat <&3 >/dev/null ) 2>/dev/null &
wait $pa; sa=$?; wait $pb; sb=$?
# grep: 0 = lines selected, 1 = none selected (impossible for a valid SAM), >1 = error; 141 = SIGPIPE after cmp exit.
if [ $rc -eq 0 ]; then
  if [ $sa -eq 0 ] && [ $sb -eq 0 ]; then echo "STRICT_IDENTICAL"; exit 0; fi
  echo "ERROR filter failed (grep status $sa/$sb)"; exit 2
elif [ $rc -eq 1 ]; then
  echo "STRICT_DIFFERENT: $(head -1 "$d/cmp.out")"; exit 1
else
  echo "ERROR cmp failed: $(head -1 "$d/cmp.out")"; exit 2
fi
