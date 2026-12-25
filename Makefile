CC      ?= cc
CFLAGS  ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
# Results must follow IEEE double arithmetic to track the reference: no -ffast-math, and no
# contraction into fused multiply-adds (the few the reference has are explicit fma() calls).
CFLAGS  += -ffp-contract=off
CPPFLAGS += -Iinclude -D_POSIX_C_SOURCE=200809L -D_DARWIN_C_SOURCE
LDLIBS  += -lm -lpthread

SRC := $(wildcard src/*.c)
OBJ := $(SRC:src/%.c=build/%.o)

all: build/lest

build/lest: $(OBJ)
	$(CC) $(CFLAGS) -o $@ $(OBJ) $(LDLIBS)

build/%.o: src/%.c include/lest.h src/internal.h src/compat.h | build
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

build:
	mkdir -p build

# unit tests (reference values in tests/data come from tests/gen_*.py, which need Sage)
build/test_beta_cdf: tests/test_beta_cdf.c build/num.o
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/test_gb: tests/test_gb.c build/gb.o build/num.o
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/test_beta_tail: tests/test_beta_tail.c build/num.o
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/test_sage_sqrt: tests/test_sage_sqrt.c $(filter-out build/main.o,$(OBJ))
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/test_chi2: tests/test_chi2.c build/num.o
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/test_validate: tests/test_validate.c $(filter-out build/main.o,$(OBJ))
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $^ $(LDLIBS)

build/ntru.o: src/ntru_tables.h

test: build/test_beta_cdf build/test_gb build/test_beta_tail build/test_sage_sqrt build/test_chi2 \
      build/test_validate
	./build/test_beta_cdf
	./build/test_gb
	./build/test_beta_tail
	./build/test_sage_sqrt
	./build/test_chi2
	./build/test_validate

# compare against the main LWE reference dataset
check: build/lest test
	python3 tools/check.py

# every comparison with the reference that needs no Sage: the main LWE dataset, both held-out
# sets, whole estimates, SIS lattice, the NTRU and SIS large_norm datasets, and the check that
# malformed input is refused
check-all: build/lest test
	python3 tools/check_all.py

PREFIX ?= /usr/local
install: build/lest
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 build/lest $(DESTDIR)$(PREFIX)/bin/lest

clean:
	rm -rf build

.PHONY: all test check check-all install clean
