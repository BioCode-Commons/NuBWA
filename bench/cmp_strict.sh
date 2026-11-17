#!/usr/bin/env bash
# Strict identity gate: byte-for-byte equality after removing ONLY @PG header lines.
# Exit 0 = identical, 1 = different, 2 = error. Also sanity-checks that the file ends with a newline
# and that no header line appears after the first alignment record.
set -uo pipefail
a=$1; b=$2
for f in "$a" "$b"; do
  [ -s "$f" ] || { echo "ERROR empty/missing $f"; exit 2; }
  [ "$(tail -c1 "$f" | od -An -c | tr -d ' ')" = '\n' ] || { echo "ERROR no trailing newline: $f"; exit 2; }
  awk 'BEGIN{r=0} /^@/{ if(r){print "ERROR header after records line " NR; exit 3} next } {r=1}' "$f" || { echo "ERROR malformed $f"; exit 2; }
done
if cmp -s <(grep -v $'^@PG\t' "$a") <(grep -v $'^@PG\t' "$b"); then echo "STRICT_IDENTICAL"; exit 0; fi
echo "STRICT_DIFFERENT: $(cmp <(grep -v $'^@PG\t' "$a") <(grep -v $'^@PG\t' "$b") 2>&1 | head -1)"; exit 1
