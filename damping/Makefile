CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: damping

damping: src/damping.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: damping
	./damping

clean:
	rm -f damping
