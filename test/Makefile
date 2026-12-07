##/*************************************************************************************
##                           The MIT License
##
##   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
##   Copyright (C) 2019  Intel Corporation, Heng Li.
##
##   Permission is hereby granted, free of charge, to any person obtaining
##   a copy of this software and associated documentation files (the
##   "Software"), to deal in the Software without restriction, including
##   without limitation the rights to use, copy, modify, merge, publish,
##   distribute, sublicense, and/or sell copies of the Software, and to
##   permit persons to whom the Software is furnished to do so, subject to
##   the following conditions:
##
##   The above copyright notice and this permission notice shall be
##   included in all copies or substantial portions of the Software.
##
##   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
##   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
##   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
##   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
##   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
##   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
##   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
##   SOFTWARE.
##
##Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
##                                Heng Li <hli@jimmy.harvard.edu> 
##*****************************************************************************************/


# These diagnostics link against a plain AVX-512BW libbwa.a from the root build.
CXXFLAGS += -std=c++17 -O2 -fopenmp -fpermissive -mavx512bw
CPPFLAGS += -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -I../src -I../ext/safestringlib/include
LDLIBS += ../libbwa.a ../ext/safestringlib/libsafestring.a -lz -lpthread -lm

PROGRAMS := fmi_test bwt_seed_strategy_test sa2ref_test xeonbsw

.DEFAULT_GOAL := all
.PHONY: all clean
all: $(PROGRAMS)

$(filter-out xeonbsw,$(PROGRAMS)): %: %.o ../libbwa.a ../ext/safestringlib/libsafestring.a
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $< $(LDLIBS) -o $@

xeonbsw: main_banded.o ../libbwa.a ../ext/safestringlib/libsafestring.a
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $< $(LDLIBS) -o $@

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -MMD -MP -c $< -o $@

clean:
	rm -f *.o *.d $(PROGRAMS)

-include $(PROGRAMS:%=%.d) main_banded.d
