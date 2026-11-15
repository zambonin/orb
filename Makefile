CFLAGS = -std=c11 -Wall -Wextra -pedantic -O3 -march=native -Iinclude
LDLIBS = -lflint -lgmp -lm
LIB_OBJ = $(patsubst %.c,%.o,$(wildcard src/*.c src/math/*.c))
BENCH_OBJ = $(patsubst %.c,%.o,$(wildcard src/bench/*.c))
TESTS = $(basename $(wildcard src/test/t-*.c))
LIB = liborb.a

all: $(LIB) $(TESTS)

$(LIB_OBJ) $(BENCH_OBJ) $(TESTS:=.o): $(wildcard include/orb/*.h) Makefile

$(LIB): $(LIB_OBJ)
	$(RM) $@
	$(AR) rcs $@ $^

$(TESTS): %: %.o $(LIB)

src/bench/compare: $(BENCH_OBJ) $(LIB)

test: $(patsubst src/test/t-%,test-%,$(TESTS))

test-%: src/test/t-%
	./$<

clean:
	$(RM) $(LIB_OBJ) $(BENCH_OBJ) $(TESTS:=.o) $(TESTS) src/bench/compare $(LIB)
