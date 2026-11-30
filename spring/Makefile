CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: spring

spring: src/spring.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: spring
	./spring

clean:
	rm -f spring
