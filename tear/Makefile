CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: tear

tear: src/tear.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: tear
	./tear

clean:
	rm -f tear
