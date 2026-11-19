"""Instrument a scratch copy of the current 16-bit kernel for the cell oracle."""
from pathlib import Path
import sys
s = Path(sys.argv[1]).read_text()
s = s.replace('#include "bandedSWA.h"', '''#include "bandedSWA.h"
extern int pair8_trace_row;
void pair8_trace_cell(int, __m512i, __m512i, __m512i, __m512i);
void pair8_trace_snapshot(int,int,const int16_t*,const int16_t*);''', 1)
a = s.index('void bsw16_cols(')
b = s.index('#endif  //avx512', a)
p = s[a:b]
p = p.replace('        e11 = e_new;', '        e11 = e_new;\n        pair8_trace_cell(j,e11,h11,f21,h10m);')
p = p.replace('        __m512i e11 = zero512;', '        pair8_trace_row=i;\n        __m512i e11 = zero512;')
p = p.replace('        /* exit due to zero score by a row */', '        pair8_trace_snapshot(i,ncol,H_h,F);\n        /* exit due to zero score by a row */')
Path(sys.argv[2]).write_text(s[:a]+p+s[b:])
