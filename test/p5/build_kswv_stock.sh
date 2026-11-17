#!/bin/bash
# Extract stock kswv (upstream 97978f9) into $1 and generate the renamed class declaration.
set -e
D=$1; R=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
mkdir -p "$D"
git -C "$R" show 97978f9:src/kswv.cpp > "$D/kswv_stock.cpp"
git -C "$R" show 97978f9:src/kswv.h > "$D/kswv_stock_orig.h"
python3 - "$D" <<'PY'
import sys
d = sys.argv[1]
up = open(d + '/kswv_stock_orig.h').read()
a = up.index('class kswv {'); b = up.index('};', a) + 2
open(d + '/kswv_stock_decl.h', 'w').write('#pragma once\n#include "kswv.h"\n' + up[a:b].replace('kswv', 'kswv_stock') + '\n')
src = open(d + '/kswv_stock.cpp').read().replace('#include "kswv.h"', '#include "kswv_stock_orig.h"')
open(d + '/kswv_stock.cpp', 'w').write(src)
PY
