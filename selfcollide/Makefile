CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: selfcollide

selfcollide: src/selfcollide.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: selfcollide
	./selfcollide

clean:
	rm -f selfcollide
