CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -Wno-unused-parameter -Wno-unused-variable -O2 -Iinclude
LDFLAGS  = -lm
SRCDIR   = src
OBJDIR   = build
TESTDIR  = tests

SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(OBJDIR)/%.o)
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(OBJDIR)/%_test)

.PHONY: all clean test

all: $(OBJS)
	@echo "MVID library compiled successfully ($(words $(OBJS)) objects)"

$(OBJDIR)/%.o: $(SRCDIR)/%.c
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(OBJDIR)/%_test: $(TESTDIR)/%.c $(OBJS)
	@mkdir -p $(OBJDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

test: $(TEST_BINS)
	@for t in $(TEST_BINS); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "All tests passed."

clean:
	rm -rf $(OBJDIR)
