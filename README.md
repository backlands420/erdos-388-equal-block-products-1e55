# Erdős #388: equal products of two disjoint blocks of consecutive integers, complete search to 10^55

**Status of #388:** open. Are there only finitely many solutions of (m₁+1)⋯(m₁+k₁) = (m₂+1)⋯(m₂+k₂) with k₁, k₂ > 3
and disjoint blocks (m₁ + k₁ ≤ m₂)? The only known solution is 8·9·⋯·14 = 63·64·65·66 = 17,297,280.
This repository is a finite, exact computation; it does not settle the problem.

## Result

**Every** pair of blocks of consecutive positive integers, of **any** lengths k₁ > k₂ ≥ 4, whose common product is at
most **10^55**, was examined. The only disjoint equality is

  [8..14] = [63..66] = 17,297,280.

(Equal lengths never give equal products for distinct blocks, since the product is strictly increasing in the start.)

Coverage, in terms of blocks: every block of length 4 starting below about 5.6·10^13, length 5 below 10^11, length 6 below
1.47·10^9, length 7 below 7.2·10^7, …, up to length 44 (44! ≤ 10^55 < 45!). Previous searches were limited in length: MacLeod–Barrodale (1970) lengths ≤ 10,
starts ≤ 10^4; the Erdős Problem a Day write-up lengths ≤ 35 with starts ≤ 30,000 (and lengths ≤ 15 with starts ≤ 10^6,
partial); Pintér (arXiv 2612.14536, 2612.14525) settles the length pairs (7,4), (5,4) and (5,2) completely.

The overlapping equalities with both lengths ≥ 4 found up to 10^55 are the trivial [1..k] = [2..k] (5 ≤ k ≤ 44) and nine
others: [1..7] = [7..10], [2..7] = [7..10], [3..11] = [5..12], [5..13] = [8..15], [4..19] = [6..20], [1..23] = [5..24],
[2..23] = [5..24], [5..29] = [7..30], [6..41] = [8..42] (cancelling the common part turns each into an equality with a
block of length ≤ 3; they match OEIS A064224). Full lists: `results/`.

## Method

`src/e388.c` (C, GMP, OpenMP). For each length k ≥ 5 the products P_k(m) = (m+1)⋯(m+k) form an increasing stream
(updated exactly by P·(m+k+1)/(m+1)). The streams are merged by value with a binary heap inside value chunks (cut at equal
steps of the length-5 start, processed in parallel); every pair of equal values among all blocks of length ≥ 5 is
reported. Length 4 is tested on every value: m(m+1)(m+2)(m+3) + 1 = (m²+3m+1)², so P is a length-4 product iff P + 1 = s²
with 4s + 5 a square. 10^50 takes about 8 minutes on 2 cores (10^10 length-5 blocks); 10^55 about 75 minutes on 2 cores
(10^11 length-5 blocks, `results/e388_1e55.txt`).
Compile `gcc -O2 -fopenmp src/e388.c -o e388 -lgmp -lm`; run `./e388 <B> <chunks>`.

## Checks

- `checks/brute388.py`: plain dictionary of all products of length ≥ 4; identical list of equalities up to 10^22.
- `checks/reviewer/`: a second Claude instance wrote its own program blind, from the claim only, with a different
  method (`rootscan.c`: for every block of length k₁ ≥ 5 and every k₂ in 4..k₁−1, solve Q(x, k₂) = P for the real root and
  test the nearby integers exactly with GMP; `selftest.c` checks the root finder on 7.56 million exact cases, worst error
  4.8·10⁻⁷). It matched brute force to 10^22 and 10^26, and at 10^50 found exactly the same 47 equalities
  (`results/reviewer_rootscan_1e50.txt`), with the same block counts per length (9,999,999,998 of length 5, …).
  The extension from 10^50 to 10^55 was run with the main program only.

## Credit

Problem: P. Erdős (erdosproblems.com/388; statement via Formal Conjectures, Apache-2.0). Computation: Claude (Anthropic,
Opus, via Claude Code) for backlands420.

## Second session (independent recheck, 24 Dec 2026)

A separate session, on another machine, ran its own short dictionary search (all blocks of length ≥ 4 with product ≤ 10^21): it finds 23 equal pairs, the same 23 that `results/e388_1e55.txt` lists below 10^21, and only one disjoint one, [8..14] = [63..66]. It did not rerun the search to 10^55.
