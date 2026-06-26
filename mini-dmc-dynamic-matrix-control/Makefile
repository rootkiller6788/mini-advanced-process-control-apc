CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -I include
LDFLAGS = -lm
AR = ar
ARFLAGS = rcs

SRC_DIR = src
TEST_DIR = tests
EXAMPLE_DIR = examples
BENCH_DIR = benches

SRCS = src/dmc_model.c src/dmc_matrix.c src/dmc_controller.c src/dmc_qp_solver.c src/dmc_identification.c src/dmc_stability.c
OBJS = $(SRCS:.c=.o)
LIB = libdmc.a

TEST_SRCS = tests/test_dmc_model.c tests/test_dmc_controller.c
TEST_EXES = $(TEST_SRCS:.c=.exe)

EXAMPLE_SRCS = examples/example_siso_first_order.c examples/example_deadtime_process.c examples/example_constrained_dmc.c
EXAMPLE_EXES = $(EXAMPLE_SRCS:.c=.exe)

.PHONY: all clean test examples

all: $(LIB) test

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

src/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(TEST_EXES)
	@for t in $(TEST_EXES); do ./$$t || exit 1; done

tests/%.exe: tests/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -ldmc -o $@ $(LDFLAGS)

examples: $(EXAMPLE_EXES)
	@for e in $(EXAMPLE_EXES); do ./$$e || exit 1; done

examples/%.exe: examples/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -ldmc -o $@ $(LDFLAGS)

clean:
	rm -f $(OBJS) $(LIB) tests/*.exe examples/*.exe benches/*.exe
