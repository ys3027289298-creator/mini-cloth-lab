CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: rest

rest: src/rest.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: rest
	./rest

clean:
	rm -f rest
