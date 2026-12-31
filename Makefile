# add_bc — build and test
#
# Point HTSLIB_PREFIX at an htslib >= 1.10 installation (tested with 1.24),
# e.g. a conda/micromamba env prefix.
#
#   make HTSLIB_PREFIX=...   build ./add_bc (dynamic link)
#   make static              build ./add_bc_static (self-contained; downloads deps)
#   make test                run the functional test suite (needs samtools on PATH,
#                            or SAMTOOLS=/path/to/samtools)
#   make clean

CC      ?= gcc
CFLAGS  ?= -O3 -Wall -Wextra
HTSLIB_PREFIX ?= /usr/local

CPPFLAGS += -I$(HTSLIB_PREFIX)/include
LDFLAGS  += -L$(HTSLIB_PREFIX)/lib -Wl,-rpath,$(HTSLIB_PREFIX)/lib
LDLIBS   += -lhts -lpthread -lz -lm

all: add_bc

add_bc: add_bc.c
	$(CC) $(CFLAGS) $(CPPFLAGS) -o $@ $< $(LDFLAGS) $(LDLIBS)

static:
	./scripts/build_static.sh

test: add_bc
	./tests/run_tests.sh

clean:
	rm -f add_bc add_bc_static

.PHONY: all static test clean
