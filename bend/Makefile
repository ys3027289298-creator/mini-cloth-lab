CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: bend

bend: src/bend.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: bend
	./bend

clean:
	rm -f bend
