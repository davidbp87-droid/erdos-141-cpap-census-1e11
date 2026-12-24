# Submission — Erdős #141 — PARTIAL (finite exact census)

**Claim.** Exact exhaustive census of consecutive primes in arithmetic
progression (CPAP-$k$: $k$ consecutive primes in AP, i.e. $k-1$ equal
adjacent prime gaps) with last term $\le 10^{11}$: longest block has
length 6; no CPAP-7 ends by $10^{11}$; exactly 239 CPAP-6 blocks (all
common difference 30, all starts listed in the repo log), 10,847 CPAP-5
windows, 3,941,664 CPAP-4 windows, 89,648,445 CPAP-3 windows;
$\pi(10^{11}) = 4{,}118{,}054{,}813$; gap-sequence FNV-1a fingerprint
`b657956c9880d353`. This extends the July 2026 working-report census
through $10^9$ (longest block 6, unique) by a factor 100 in height.

**Outcome class.** Finite partial result only. Erdős #141 (CPAP-$k$ for
every $k\ge3$) remains open; no CPAP-11 is found or claimed; no prize is
attached to #141 and none is claimed.

**How to check.** Repo: https://github.com/davidbp87-droid/erdos-141-cpap-census-1e11

- `./run.sh` — builds both implementations, runs census and the
  independent bitset implementation at $10^{10}$, diffs full outputs,
  verifies the shipped $10^{11}$ log.
- Full rerun: `gcc -O3 -march=native -o census census.c -lm &&
  nice -n 10 ./census 100000000000` (segmented odd sieve + presieve,
  ~4 min CPU), and likewise `alt_census.c` (independent segmented bitset
  sieve, no presieve, different block size); outputs at $10^{11}$ are
  byte-identical (`logs/census_1e11.txt`, `logs/alt_census_1e11.txt`).
- `python3 verify.py logs/census_1e11.txt` — standard-library-only
  verifier: $\pi(10^m)$ checkpoints vs known values, window/maximal
  consistency, first starts vs OEIS A006560, deterministic Miller–Rabin
  proof that each of the 239 listed CPAP-6 blocks consists of
  consecutive primes (terms prime, all intermediates composite),
  pure-Python recount to $10^7$, negative controls. 512 PASS,
  `ALL CHECKS PASS` (`logs/verify_1e11.txt`).
- At $10^9$ the code reproduces the prior census exactly
  ($\pi=50{,}847{,}534$, CPAP-5 windows 85, CPAP-6 windows 1 at
  121,174,811).

**Novelty caveat.** Dated searches on 24 Dec 2026 found no exact CPAP
census beyond $10^9$ and no December 2026 submission on #141;
erdosproblems.com/141 lists the problem open, CPAPs known for $k\le10$
only (Dubner et al. 2002), $a(7)$ unknown (expected $>10^{21}$). The
absence of CPAP-7 below $10^{11}$ is therefore expected; the new content
is the exact table and complete CPAP-6 list to $10^{11}$. Search-based
novelty only, not a priority proof. "No CPAP-7" means last term
$\le10^{11}$.

**AI disclosure.** Produced with AI assistance (Muse, an AI agent):
code, computation, verification and drafting were AI-generated under my
direction and machine-checked as above. Adversarial self-audit only; no
independent human review is claimed. I take responsibility for this
submission.

— David Balsa <davidbp87@gmail.com>
