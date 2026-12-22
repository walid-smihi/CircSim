# Compilation sur PC (tests et banc d'essai de l'interface)
# Usage : make -f host.mk test
CC ?= gcc
CFLAGS ?= -O2 -Wall -lm
SRC = src/mna.c src/circuit.c src/steps.c

test: build/test_mna build/test_steps
	./build/test_mna
	./build/test_steps

build/test_mna: test/test_mna.c src/mna.c
	@mkdir -p build
	$(CC) -o $@ test/test_mna.c src/mna.c $(CFLAGS)

build/test_steps: test/test_steps.c $(SRC)
	@mkdir -p build
	$(CC) -o $@ test/test_steps.c $(SRC) $(CFLAGS)

build/host: host/host.c src/app.c $(SRC)
	@mkdir -p build
	$(CC) -Ihost -o $@ host/host.c src/app.c $(SRC) $(CFLAGS)

clean:
	rm -rf build

.PHONY: test clean
