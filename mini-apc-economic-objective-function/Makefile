CC       = gcc
CFLAGS   = -Wall -Wextra -std=c11 -O2 -g
INCLUDES = -I./include
LDFLAGS  = -lm

SRCS = src/economic_objective.c src/lp_optimizer.c src/qp_optimizer.c src/constraint_model.c src/production_economics.c
OBJS = build/economic_objective.o build/lp_optimizer.o build/qp_optimizer.o build/constraint_model.o build/production_economics.o

.PHONY: all test examples clean check

all: build libapc_econ.a test examples

build:
	mkdir -p build

libapc_econ.a: $(OBJS)
	ar rcs libapc_econ.a $(OBJS)

build/%.o: src/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

test: libapc_econ.a tests/test_main.c
	$(CC) $(CFLAGS) $(INCLUDES) tests/test_main.c -L. -lapc_econ $(LDFLAGS) -o build/test_runner
	./build/test_runner

examples: libapc_econ.a examples/example_refinery_lp.c examples/example_utility_optimization.c examples/example_apc_justification.c
	$(CC) $(CFLAGS) $(INCLUDES) examples/example_refinery_lp.c -L. -lapc_econ $(LDFLAGS) -o build/example_refinery_lp
	$(CC) $(CFLAGS) $(INCLUDES) examples/example_utility_optimization.c -L. -lapc_econ $(LDFLAGS) -o build/example_utility_optimization
	$(CC) $(CFLAGS) $(INCLUDES) examples/example_apc_justification.c -L. -lapc_econ $(LDFLAGS) -o build/example_apc_justification

clean:
	rm -rf build libapc_econ.a

check: clean all
	./build/example_refinery_lp
	./build/example_utility_optimization
	./build/example_apc_justification
