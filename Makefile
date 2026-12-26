CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/kinetics.c
HEADERS := src/kinetics.h

.PHONY: all test check clean
all: test_kinetics

test_kinetics: $(MODEL) tests/test_kinetics.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_kinetics.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_kinetics
	./test_kinetics

# Build and tests.
check: all test

clean:
	rm -f test_kinetics theory_figs
