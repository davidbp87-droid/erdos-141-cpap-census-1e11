# Erdős #141 — exact census of consecutive primes in arithmetic progression to 10^11

## Problem and outcome class

Erdős Problem #141 asks: for every $k \ge 3$, are there $k$ consecutive
primes in arithmetic progression (a CPAP-$k$)? Examples are known for
$3 \le k \le 10$ (Dubner–Forbes–Lygeros–Mizony–Nelson–Zimmermann, Math.
Comp. 71 (2002)); $k \ge 11$ and infinitude for any fixed $k\ge3$ are open.
No Erdős prize is attached to #141.

**Outcome class: finite partial result.** This package does not solve
#141, does not find a CPAP-11, and is not prize-eligible. It extends the
exact exhaustive census of equal-gap prime blocks from $10^9$ to $10^{11}$.

## Result (exact, exhaustive)

A CPAP-$k$ window is $k$ consecutive primes forming an arithmetic
progression, equivalently $k-1$ equal adjacent prime gaps. A window is
counted when its last term is $\le X$. A *maximal* block is a maximal
equal-gap run of consecutive primes within $[2,X]$ (a run still open at
$X$ is counted at its truncated length; this affects only the maximal
counts, not the window counts or the best length).

For $X = 10^{11}$ ($\pi(X) = 4{,}118{,}054{,}813$):

| k | CPAP-$k$ windows, last term $\le 10^{11}$ | maximal blocks of length $k$ | first start |
|---|---:|---:|---:|
| 3 | 89,648,445 | 81,775,964 | 3 |
| 4 | 3,941,664 | 3,920,209 | 251 |
| 5 | 10,847 | 10,369 | 9,843,019 |
| 6 | 239 | 239 | 121,174,811 |
| 7–10 | 0 | 0 | — |

In particular:

- The longest block of consecutive primes in arithmetic progression with
  last term $\le 10^{11}$ has length **6**; there is **no CPAP-7 with last
  term $\le 10^{11}$**.
- There are exactly **239 CPAP-6 blocks** with last term $\le 10^{11}$,
  all with common difference 30; all 239 starts are listed in
  `logs/census_1e11.txt` (`CPAP6PLUS` lines). The second is at
  1,128,318,991 and the last at 99,981,755,323.
- Gap-sequence fingerprint (FNV-1a 64 over the two little-endian bytes of
  each prime gap from 2 to the largest prime $\le 10^{11}$):
  `b657956c9880d353`.

At $X=10^9$ the same code gives $\pi=50{,}847{,}534$, best length 6,
CPAP-5 windows 85, CPAP-6 windows 1 — reproducing the July 2026
Erdős Problem a Day working report on #141 (exact census through $10^9$:
longest block length 6, unique, no CPAP-7 ending by $10^9$).

## Prior state and novelty caveat (checked 24 Dec 2026)

- erdosproblems.com/141 and the Erdős Problem a Day board (23 Dec 2026)
  list #141 as open, no prize; CPAPs known only for $k\le10$, CPAP-11
  would need common difference divisible by 2310.
- The July 26, 2026 working report on #141 (erdosproblemaday.com/report/141)
  gives the exact census through $10^9$ quoted above and notes exact
  minima (OEIS A006560) are known only for $k\le6$; $a(7)$ is expected
  $>10^{21}$ and $a(7) \le 71{,}137{,}654{,}873{,}189{,}893{,}604{,}531$
  (Zimmermann, via OEIS). So the absence of CPAP-7 below $10^{11}$ is
  expected; the new content is the exact $10^{11}$ census table and the
  complete CPAP-6 list.
- Dated web searches on 24 Dec 2026 (CPAP census / CPAP-6 count /
  Erdős #141 submissions) found no exact census beyond $10^9$ and no
  December 2026 submission on #141. This is a search result, not a
  priority proof.

## Method

`census.c`: segmented odd-only sieve (block $2^{24}$ odd slots) with a
presieve pattern for $p\in\{3,5,7,11,13\}$, streaming gap-run detection.
Single-threaded, run under `nice -n 10`; wall time 12m33s on a shared
machine (3m42s user CPU).

`alt_census.c`: independent second implementation — segmented **bitset**
odd sieve, different block size ($2^{21}$ odd slots), no presieve, primes
extracted word-by-word. Its full $10^{11}$ output is byte-identical to
`census.c` (see `logs/alt_census_1e11.txt` and the `diff` in `run.sh`
notes below).

## Verification

`verify.py` (Python 3, standard library only) checks the shipped log
independently of both C programs:

- $\pi(10^m)$ checkpoints against known values, including
  $\pi(10^{11}) = 4{,}118{,}054{,}813$;
- window counts consistent with maximal-block counts
  ($\mathrm{windows}[k]=\sum_{j\ge k}\mathrm{maximal}[j](j-k+1)$);
- first starts for $k=3,4,5,6$ against OEIS A006560;
- every one of the 239 listed CPAP-6 blocks: all six terms prime and
  every intermediate integer composite, by deterministic Miller–Rabin
  for $<2^{64}$ — i.e. they really are consecutive primes;
- a pure-Python recount to $10^7$ matching windows, maximal counts and
  the gap hash of `census.c` at $10^7$;
- negative controls (3,7,11 is not a CPAP-3; a shifted CPAP-6 start is
  rejected; 561 is composite).

`logs/verify_1e11.txt`: 512 PASS lines, `ALL CHECKS PASS`.

## Reproduce

```sh
./run.sh            # clean-copy test: builds both, census+alt at 10^10, diff, verify shipped 10^11 log
gcc -O3 -march=native -o census census.c -lm
nice -n 10 ./census 100000000000        # full 10^11 census (~4 min CPU)
gcc -O3 -march=native -o alt_census alt_census.c -lm
nice -n 10 ./alt_census 100000000000    # independent rerun; diff against census output
python3 verify.py logs/census_1e11.txt
```

## Honest limits

- Finite census only; #141 remains open, no CPAP-11, no prize.
- "No CPAP-7" means no CPAP-7 whose **last term** is $\le 10^{11}$; a
  hypothetical CPAP-7 starting just below $10^{11}$ and ending above it
  is not excluded by this phrasing (its start would exceed
  $10^{11}-6d$ for its difference $d\ge210$).
- Exactness rests on the two independent sieve implementations agreeing
  on the full output (including $\pi$ checkpoints and the gap hash) and
  on `verify.py`; there is no formal proof certificate for the sieve.
- Adversarial self-audit only (single agent, depth-limited); no
  independent human or subagent review is claimed.

## AI disclosure

This work was produced with AI assistance (Muse, an AI agent) under the
direction of David Balsa, who takes responsibility for the submission.
Code, computation, verification and drafting were AI-generated and
machine-checked as described above; no human peer review is claimed.
