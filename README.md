# Deterministic Hashing

C++ implementations of deterministic static dictionary constructions: given a fixed set of *n* integer keys, build a hash function with few or no collisions, **without using randomness**. Written for my bachelor thesis at the University of Wrocław (supervisor: Dr. Paweł Gawrychowski).

## Why deterministic hashing?

Hash tables are fast on average, but their worst case depends on the keys. A fixed hash function can be defeated by keys that all collide, and a randomized one only gives guarantees in expectation. Deterministic constructions give a **guaranteed** bound on collisions for every input, which matters when keys may be adversarial (for example, hash-flooding attacks) or when results must be reproducible.

## Algorithms (`src/`)

| File | Algorithm | Result | Construction time |
|---|---|---|---|
| `dd_rand.cpp` | Double displacement, randomized | No collisions | O(n) expected |
| `dd_derand.cpp` | Double displacement, derandomized | No collisions | O(n log n) |
| `ruz_1.cpp` | Ružić's slower construction | At most *n* collisions, for \|U\| ≤ 2<sup>⌈2 log N − 2 log log N⌉</sup> | O(n log² n) |
| `ruz_2.cpp` | Ružić's faster construction | At most *3Φ²n* collisions, same universe bound | O(n log log n) |

*N* is the smallest power of two ≥ *n*; *U* is the universe of keys. Collisions count unordered pairs of distinct keys with equal hash values.

The thesis covers double displacement in full. Ružić's faster construction is described and implemented only partially, because of its complexity.

## Construction time

Average construction time in seconds (excluding I/O), from the thesis, on an Apple M1 with 16 GB RAM:

| Keys | dd_rand | dd_derand | ruz_1 | ruz_2 |
|---|---|---|---|---|
| 2<sup>10</sup> | 0.001 | 0.001 | 0.003 | 0.006 |
| 2<sup>14</sup> | 0.012 | 0.026 | 0.031 | 0.174 |
| 2<sup>16</sup> | 0.058 | 0.135 | 0.157 | 0.386 |
| 2<sup>18</sup> | 0.264 | 0.768 | 0.659 | 2.125 |
| 2<sup>20</sup> | 1.123 | 4.216 | 4.210 | 44.110 |

`dd_rand`, `dd_derand` and `ruz_1` scale as their bounds predict. `ruz_2` slows down sharply on the largest inputs, most likely because those keys are larger and push up memory use.

## Running it

Requirements: a C++11 compiler and Python 3.

```bash
make check-<dataset>-<algorithm>
# e.g.
make check-correctness-dd_derand
make check-performance-dd_rand
```

This compiles the algorithm, runs it on every test case in the dataset, checks the output format and prints the number of collisions per test. Add `DEBUG=1` to build with AddressSanitizer and debug assertions.

Each program reads *n* followed by *n* distinct keys on standard input, and prints every key with its hash value.

### Datasets (`tests/`)

| Dataset | Used for |
|---|---|
| `correctness/` | Large keys; verifies `dd_rand` and `dd_derand` |
| `correctness_small/` | Keys small enough that no universe reduction is needed; verifies `ruz_1` and `ruz_2` |
| `performance/` | Large inputs, for timing and scalability |

A file named `x_….in` contains 2<sup>x</sup> keys (for example `20_b0.in` has 1,048,576 keys). Keys are generated so that large groups share the same suffix of least-significant bits, so an incorrect implementation would likely show many collisions.

## Thesis

**[Read the thesis (PDF)](thesis/thesis.pdf)**: "Deterministic Hashing", 17 pages. The LaTeX source (`thesis.tex`, `references.bib`) and the presentation slides (`thesis_presentation.tex`) are in the same folder.

## Limitations

This is research code written to validate the algorithms, not an optimized library:

- each algorithm is a standalone program, not a reusable API;
- hash functions are composed through `std::function`, which adds indirection on every lookup;
- the timings above come from the thesis setup, not a benchmark harness.
