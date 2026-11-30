CC      := clang
FLINT_C := $(shell pkg-config --cflags flint)
FLINT_L := $(shell pkg-config --libs flint) -lmpfr -lgmp
CFLAGS  := -O2 -Wall -Iinclude $(FLINT_C)
CORE    := src/field.c src/modpoly.c

# everything used by the scripts in this package
all: claw test_list test_list_prof claw_prof test_rootmont test_lazy bench_mw bench_torus bench_closed gs test_neighbors

test_neighbors: $(CORE) src/roots_mont.c test_neighbors.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

clean:
	rm -f test_neighbors test_list test_rootmont test_lazy bench_mw gs bench_torus bench_closed test_list_prof claw_prof claw claw_orig
	rm -f tools/*.sage.py

test_list: $(CORE) src/roots_mont.c src/isogeny_list.c test_list.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

test_list_prof: $(CORE) src/roots_mont.c src/isogeny_list.c test_list.c
	$(CC) $(CFLAGS) -DCLAW_PROF $^ -o $@ $(FLINT_L)

claw_prof: $(CORE) src/roots_mont.c src/isogeny_list.c src/attack.c src/main.c
	$(CC) $(CFLAGS) -DCLAW_PROF $^ -o $@ $(FLINT_L)

test_rootmont: $(CORE) src/roots_mont.c test_rootmont.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

test_lazy: $(CORE) src/roots_mont.c test_lazy.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

bench_mw: $(CORE) src/roots_mont.c bench_mw.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

gs: $(CORE) src/roots_mont.c gs.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

bench_torus: $(CORE) src/roots_mont.c bench_torus.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

bench_closed: $(CORE) src/roots_mont.c bench_closed.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

claw: $(CORE) src/roots_mont.c src/isogeny_list.c src/attack.c src/main.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)

claw_orig: $(CORE) src/roots_mont.c src/isogeny_list.c src/attack.c src/main_orig.c
	$(CC) $(CFLAGS) $^ -o $@ $(FLINT_L)
