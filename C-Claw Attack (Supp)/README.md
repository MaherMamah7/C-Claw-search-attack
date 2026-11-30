# Supplementary material: C implementation of the Frobenius-claw attack

C implementation of Wesolowski's Frobenius-claw attack on the endomorphism
ring problem, with the root-finders, the prime ordering and the cost model of
the paper, and the result files behind its tables. Instance generation and
the verification of every chain are done in SageMath; C runs the list
construction and the claw search.

The same binary contains both the baseline (FLINT, `fq_nmod`) and our flat
word-size Montgomery implementation; environment variables select the
configuration. Every configuration is checked against the FLINT path before
it is timed.

## Requirements

- a C compiler (the Makefile uses `clang`; `make CC=gcc` also works)
- FLINT (we used 3.6.0) with GMP and MPFR, found through `pkg-config`
- SageMath, for instance generation and verification (`tools/*.sage`)
- Python 3

Primes must satisfy p < 2^63, and s must be the least quadratic non-residue
modulo p.

## Build

```sh
make all            # every program used by the scripts below
make claw           # the attack:       ./claw p s ja jb B X
make test_list      # list builder:     ./test_list p s ja jb B X   (prints |L| and the list)
make test_rootmont  # root-finders against FLINT on a polynomial with known roots
make test_lazy      # lazy against eager reduction, bit for bit
make clean
```

`./claw` prints `SOLVED <deg> <|L|> <nedges>` followed by the chain, or `NOSOLVE`.

## Configurations

| variable | default | effect |
|---|---|---|
| `CLAW_FLAT=1` | off (FLINT) | our flat Montgomery implementation |
| `CLAW_TORUS=1` | off | torus method (Section 4.3); applies to p = f*2^e-1 with e >= 16, f < 256, p = 3 mod 4 |
| `CLAW_CLOSED=0` | on | disable the closed forms for l = 2, 3 (Section 4.4) |
| `CLAW_BINARY=1` | off | binary splitting with our arithmetic (configuration 3b) |
| `CLAW_MW=<m>` | 4 | split width of multi-way splitting (Section 4.2) |
| `CLAW_CHAIN=0` | on | binary exponentiation instead of the addition chain |
| `CLAW_LAZY=0` | on where valid | eager reduction instead of lazy reduction |
| `CLAW_LORDER=inc` | `desc` | increasing prime order instead of decreasing |
| `CLAW_COUNT=1`, `CLAW_RFSTATS=1`, `CLAW_CFSTATS=1`, `CLAW_LZSTATS=1` | off | operation, root-finding, closed-form and lazy-reduction counters |

The configurations of the paper:

| name | environment | meaning |
|---|---|---|
| a, 1 | `CLAW_LORDER=inc` | original: FLINT, increasing order |
| 2 | (none) | FLINT, decreasing order |
| 3b | `CLAW_FLAT=1 CLAW_BINARY=1 CLAW_CLOSED=0 CLAW_LORDER=inc` | our arithmetic, original algorithm |
| 3 | `CLAW_FLAT=1 CLAW_CLOSED=0 CLAW_LORDER=inc` | 4-way splitting, increasing order |
| 4 | `CLAW_FLAT=1 CLAW_CLOSED=0` | 4-way splitting, decreasing order |
| 5 | `CLAW_FLAT=1 CLAW_TORUS=1 CLAW_CLOSED=0` | torus, decreasing order |
| b, 6 | `CLAW_FLAT=1 CLAW_TORUS=1` (special p), `CLAW_FLAT=1` (generic p) | final: torus or 4-way splitting, closed forms, decreasing order |
| 7 | configuration 6 with `CLAW_LORDER=inc` | final, increasing order |

## Primes

`results/start_curves.txt` lists, for each prime, p, s and the start
j-invariant (as two coordinates over F_p) used for the list builds.

| name | p | form |
|---|---|---|
| P7 | 7*2^45-1 | special |
| P8 | 2^48-93 | generic |
| P9 | 57*2^44-1 | special |
| P10 | 2^50-117 | generic |
| P1 | 165*2^45-1 | special |
| P2g | 2^52-173 | generic |
| P11 | 231*2^46-1 | special |
| P12 | 2^54-53 | generic |
| P5 | 3*2^55-1 | special |
| P6 | 2^57-13 | generic |

## Tables of the paper

| table | produced by | result file |
|---|---|---|
| Table 1 (cost model) | `order_cost_table/run_table.sh` | printed (see `order_cost_table/README.txt`) |
| Table 2, row 2^52-173 | `tools/micro_tables.sh micro_mw_P2g` | `results/micro_mw_P2g.txt` |
| Table 2, rows for 165*2^45-1 | `sh tools/micro_P1.sh` | `results/micro_mw_P1.txt` |
| Table 3 (torus) | `sh tools/micro_P1.sh` | `results/micro_torus_P1.txt` |
| Table 4 (closed forms) | `tools/micro_tables.sh micro_closed` | `results/micro_closed.txt` |
| Table 5, 6 (list building) | `run_batch.sh list5_P1 list5_P5 list5_P7 list5_P6 list5atk_P7 list5atk_P1 list5atk_P5 list5atk_P6` | `results/list5_*.txt`, `results/list5atk_*.txt` |
| Table 7 (attack), configurations a and b | `run_batch.sh attack_P1 attack_P2g attack_P5 ... attack_P12` | `results/attack_*.txt` |
| Table 7, configuration 3b | `run_binary_attacks.sh binattack_P1 binattack_P2g ...` | `results/binattack_*.txt` |

Each part of `run_batch.sh`, `run_binary_attacks.sh` and `tools/micro_tables.sh`
writes `results/<part>.txt` and is skipped if that file already ends with its
`=== END <part> ===` marker. To measure again, move `results/` aside first
(keep `results/start_curves.txt`). The scripts refuse to start while another
measurement is running, and run one part at a time.

Running times on an Apple M1: about 70 minutes for the eight list builds,
about 1.5 hours for the ten attacks (dominated by FLINT), about 15 minutes for
the ten 3b runs, and a few minutes for each micro-benchmark script. Timings
depend on the machine; the protocol (minimum of five runs for list builds,
same-session totals over 40 instances for attacks) is described in Section 5.1.

`results/superseded/` holds results that are not used in the paper, with a
short explanation.

## Layout

| file | role |
|---|---|
| `src/field.c` | F_{p^2} = F_p[T]/(T^2-s) through FLINT `fq_nmod`, matching Sage `GF((p,2),modulus=[-s,0,1])` |
| `src/modpoly.c`, `include/modpoly_data.h` | classical Phi_l for l <= 31 (generated by `gen_modpoly.sage`), specialization, batched multipoint evaluation, FLINT root-finding |
| `src/roots_mont.c` | our implementation: Montgomery F_{p^2}, lazy reduction, binary and multi-way splitting, addition chain, torus method, closed forms |
| `src/isogeny_list.c` | the list L(E,X,B), in either prime order |
| `src/attack.c`, `src/main.c` | claw search and chain reconstruction; command-line interface |
| `src/main_orig.c` | a naive per-entry port used during development; not used in the paper |
| `test_*.c`, `bench_*.c`, `gs.c` | tests and per-call benchmarks |
| `closed_forms_reference.py` | exact-arithmetic Python check of the Cardano and Ferrari formulas |
| `tools/` | Sage and shell harnesses: attacks (`c4_attack*.sage`), list builds (`list_builds.py`), micro-benchmarks, correctness checks (`correctness.py`, `verify_*.sage`) |
| `order_cost_table/` | the cost model of Section 3 |
| `run_batch.sh`, `run_binary_attacks.sh`| the measurement drivers used for the paper; parts for primes not in the paper were not run |

## Conventions

- **Distinct roots.** Like the original implementation, both root-finding
  paths return the distinct roots of Phi_l(j,U), and the list stores one entry
  per distinct root.
- **Backtracking.** By default (`legacy`, as in the original implementation)
  a root equal to the parent's j-invariant is skipped. `./claw ... strict`
  instead removes one occurrence of the parent only when the last edge has
  degree l, as in the enumeration of Lemma 1.
- The two agree with Lemma 1 unless some Phi_l(j,U) on the list has a repeated
  root, or a parent is also an l-neighbour for a second degree l. In every list
  built for the paper, the numbers of entries and root-findings agree exactly
  with Proposition 1, so neither case occurred. Claws are detected on
  j-invariants, so neither convention affects the correctness of the attack.
- **Randomness.** Random field elements come from a 64-bit xorshift generator
  with a fixed seed, so that runs are reproducible; the analysis in Section 4
  assumes uniformly random elements.
- The verification scripts (`tools/correctness.py`, `tools/list_builds.py`,
  `tools/c4_attack*.sage`) exit with an error if a list differs from the FLINT
  reference, a chain fails verification, or the configurations disagree, so
  that no failed part receives an `=== END ===` marker.

## Limitations

- Word-size primes only, p < 2^63; the input is not validated.
- s must be the least non-residue modulo p.
- Phi_l is tabulated for l <= 31, so B <= 31.
- The closed forms and the quadratic formula require p = 3 mod 4.
