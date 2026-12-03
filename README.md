# Spectral recovery of connected threshold graphs

Cunzhe Li, December 3, 2026. Problem numbers follow the survey by Manna, Mandal and Tura, arXiv:2610.22838v1. All graphs are finite, simple and undirected. Graphs are compared within the class of connected threshold graphs, with a fixed initial zero in the creation word.

## Results

| Question | Outcome |
| --- | --- |
| Maximum eccentricity spectrum, Problem 15.7 | Determines every connected threshold graph. The proof recovers the universal vertices and then inverts the core adjacency spectrum. |
| Standard minimum eccentricity spectrum, Problem 15.7 | Recovers the number of run pairs and their two size totals. Every graph with at most three run pairs is determined among all connected threshold graphs. An exact polynomial factorization lists the full set of candidates for any given spectrum and certifies further unique instances. The reflected factor has exactly as many positive as negative roots and weakly interlaces the shifted quotient. At four run pairs there are at most two realizations. A spectral quadratic gives the only possible second factor. Every four-pair word with first clique size at most 3, total core clique size S at most 64, or final run length k at most 12 is determined. At fixed k or fixed S there are only finitely many possible exceptional words, with effective bounds. At a fixed seven-cell core at most three universal lengths can admit a mate. A nonzero polynomial in the core lengths excludes every universal length off its zero set. General four-pair uniqueness remains open. |
| Universal integrality, Conjecture 13.9 | For fixed real parameters with nonzero adjacency or degree part, universal integrality holds exactly for integer parameters with either `a = -b` or `a = c = 0`. All these pencils determine the graph. The degree matrix disproves the proposed necessity of a Laplacian master identity. |
| Determination without integrality, Problem 15.6 | All nonconstant degree-plus-rank-one pencils determine. For nonzero adjacency coefficient, univariate polynomial gcds generate the exact exceptional set, order by order. Every exceptional slope `b/a` is algebraic. The line `a = b` has explicit infinite families of mates. The description gives no universal order cutoff for algebraic inputs. |
| Four-run integrality, Conjecture 13.6 and Problem 15.9 | A cubic divisor-and-square test characterizes all maximum-convention triples. Two infinite families are proved. The stated triple (7,5,6) fails modulo 11. The triple (8,5,6) gives half-scaled roots -5, 3, 14. Minimum-convention and adjacency integrality each have an exact quartic test at four runs. |

The exact sweep covers all 65,536 connected threshold graphs of orders 1 through 17. At every order each eccentricity convention gives a different polynomial for every graph. Two further exhaustive core slices at (m,S,T) = (4,24,20) and (5,17,15) cover 302,841 and 662,480 cores, respectively, with no collision for any positive final length. Proofs of the structural results appear in Sections 4.3 through 4.7.

The simultaneous endpoint and derivative identities eliminate the cases with first clique size 1 and k = 3 or 4. The new bounded searches allow arbitrary independent-cell totals. In 40,000 seeded draws, 902 gave integral B and no designated quadratic divided W. The finite-slice proofs use exhaustive integer comparisons independently of the sample.

## Files

- [English manuscript](paper/manuscript_en.pdf) and [LaTeX source](paper/manuscript_en.tex)
- [R2 verifier](scripts/verify_r2.py) and [R1 regression suite](scripts/verify_r1.py)
- [SHA-256 manifest](verification/SHA256SUMS)

- [R3 verifier](scripts/verify_r3.py) and [R3 verification report](verification/REPORT_R3.md)

- [R4 verifier](scripts/verify_r4.py) and [R4 proof and verification report](verification/REPORT_R4.md)

## Reproduce

From the project root, run the following command with assertions enabled. The recorded environment is CPython 3.12.2 and SymPy 1.14.0. The exhaustive loop uses built-in arbitrary-precision integers. Symbolic identities and factorization use exact rational polynomial arithmetic.

```powershell
python -B scripts/verify_r4.py
```

With Tectonic and its resources cached, rebuild the manuscript from this directory.

```sh
tectonic --only-cached paper/manuscript_en.tex
```

The distance-signless example is credited to the survey's Theorem 12.1. OpenAI Codex assisted with proof exploration, exact Python verification, and Tectonic typesetting. Independent mathematical review is welcome.
