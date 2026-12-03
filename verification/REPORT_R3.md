# R3 verification report

Cunzhe Li, December 3, 2026

## Mathematical scope

For the standard minimum eccentricity matrix, a connected threshold graph with four run pairs is determined within the whole class whenever its first clique size is one, its final run length is at most 12, or the sum of its core clique sizes is at most 64. The independent-cell total is unrestricted. The first condition and the range of final lengths through 4 follow analytically. The two numerical thresholds 12 and 64 use exhaustive integer certificates in Section 4.5. For every fixed final length, and for every fixed sum of core clique sizes, only finitely many words could have a mate. The proof gives effective bounds in each case.

Unconditional four-pair uniqueness remains open. R3 found no explicit cospectral pair. The R1 result for at most three pairs, the R2 bound of two realizations at four pairs, and all prior results remain in force. The five-pair slice in the transcript belongs to the R2 regression suite. R3 concentrates on four pairs.

## Exact certificates

- The cubic trace gives a positive weighted sum over the three independent cells. The two values at the endpoints determine the final length from the four outer clique sizes. The two derivatives relate the first independent size on either side to the last independent size on the opposite side. Both identities remain valid when the shifted quotient vanishes at positive one.
- In the fixed-size search, the ordered clique endpoints, total clique size, final length, and integral quadratic constant define a record. For total clique sizes through 64, 8,533 records survive the elementary moment budget, 334 admit a solution to the first oriented derivative equation, and 53 pairs of outer length choices satisfy both orientations. Enumeration of the middle cells gives zero pairs of completed cores. Each endpoint record covers every possible independent-cell total.
- For final lengths 5 through 12 and total clique size at least 65, the analytical bounds leave 255 endpoint records after the derivative lower-bound and odd-denominator tests. There is one candidate odd size parameter with an integral quadratic constant after intersecting the two finite supersets. Neither orientation pair can be completed at that size. The degree-two bound in the proof handles a vanishing denominator even if the corresponding derivative equation allows arbitrarily large sizes by itself.
- The verifier computes the two endpoint slopes from the coefficient polynomials for every seven-cell core with sizes 1 or 2 and final lengths 1, 3, 4, and 17. It also checks the derivative algebra symbolically. These checks exercise singleton cells and the zero at positive one.
- The R1 and R2 scripts match the preceding published ZIP byte for byte. Their SHA-256 values are `d1624d6ad51d4cae4235a86a5d6b2e341bf52faa37a42f8f9ac004264589af7b` and `d9e3bb9c005ceb2495dcc01d49c4c15404790bb12c79991284becb56ae4e63ae`. Removing the two new English sections reproduces the entire preceding manuscript after its abstract, modulo line endings.

## Quadratic reconnaissance and root positions

The reproducible sample uses Python's random generator with seed 901. On successive draws the seven run sizes are uniform integers from 1 through a limit cycling over 3, 12, 200, and 10,000. The final length is chosen from the list 1, 2, 3, 4, 10, 100, and the square of that limit. The 40,000 draws use replacement. Exactly 902 (2.255 percent) gave a positive integer quadratic constant. None gave a zero quadratic remainder. All 902 failed at least one of the six-root moment tests in Section 4.6. A separate integral example passes every one of those inequalities.

| Core and final length | B | Remainder of W modulo the designated quadratic, constant term first | Residual moments of orders 2, 4, 6 |
| --- | ---: | --- | --- |
| (3,3,2,2,3,3,1), 2 | 96 | (-96075128, 21452552) | (110, 13718, 6971582) |
| (1,3,1,1,1,1,1), 10 | 128 | (17749360, -1677424) | (6, -3194, -846330) |
| (3,13,17,13,6,17,15), 49 | 7205 | (-706975615094, -96952039314) | (1906, 1959966, 2553190966) |

For the first two rows, the verifier isolates both quadratic roots and all eight roots of each shifted quotient and reflected polynomial in rational intervals of width at most 1/1000. The numbers of W roots below the negative and positive quadratic roots are (1,7) and (0,8). For Q they are (0,6) and (0,7). Thus the candidate negative root can occur on either side of the smallest W root. The forbidden band from simultaneous positive residues catches the first row and permits the second. These diagnostics explain why neither the extremal-root comparison nor the even-moment inequalities settle the general case.

## Timed runs

Windows, CPython 3.12.2, SymPy 1.14.0. Each run used `python -B scripts/verify_r3.py` with assertions enabled and an external timeout of 25 seconds. The monotonic clock covers interpreter startup through process exit. The two directories were tested sequentially. Within each run the unchanged R2 entry point (which executes R1 in full) ran alongside the independent R3 checks. Both processes must succeed.

| Working directory | Wall seconds | Exit | Standard error |
| --- | ---: | ---: | --- |
| Project root | 19.948357700 | 0 | Empty |
| English release | 18.580593600 | 0 | Empty |

The captured stdout bytes agree in both runs. The following transcript preserves the output lines and their spacing.

~~~text
n= 1 graphs=   1 distinct_min=   1 distinct_max=   1
n= 2 graphs=   1 distinct_min=   1 distinct_max=   1
n= 3 graphs=   2 distinct_min=   2 distinct_max=   2
n= 4 graphs=   4 distinct_min=   4 distinct_max=   4
n= 5 graphs=   8 distinct_min=   8 distinct_max=   8
n= 6 graphs=  16 distinct_min=  16 distinct_max=  16
n= 7 graphs=  32 distinct_min=  32 distinct_max=  32
n= 8 graphs=  64 distinct_min=  64 distinct_max=  64
n= 9 graphs= 128 distinct_min= 128 distinct_max= 128
n=10 graphs= 256 distinct_min= 256 distinct_max= 256
n=11 graphs= 512 distinct_min= 512 distinct_max= 512
n=12 graphs=1024 distinct_min=1024 distinct_max=1024
n=13 graphs=2048 distinct_min=2048 distinct_max=2048
n=14 graphs=4096 distinct_min=4096 distinct_max=4096
n=15 graphs=8192 distinct_min=8192 distinct_max=8192
n=16 graphs=16384 distinct_min=16384 distinct_max=16384
n=17 graphs=32768 distinct_min=32768 distinct_max=32768
Exact sweep: 65536 connected threshold graphs.
Full vertex matrices vs. quotient/twin polynomials and degree recovery: n <= 8.
Exact cubic, mod-11 obstruction, two infinite-family identities and quartic quotients: OK.
Split discriminant, exceptional-slope gcd and signless-Laplacian pencil mates: OK.
Adjacency inverse, five-run transfer coefficients and symbolic family factorizations: OK.
Reflected factorization and exact recovery of two four-pair words: OK.
All exact checks passed.
Sturm certificates: 200 samples per m=2..6; every W has m roots of each sign.
Interlacing, reflection identity, endpoint values, cubic Newton sum and mixed-sign witnesses: OK.
Four-pair quadratic tests, sextic flip and three integral triples: OK.
(m,S,T)=(4, 24, 20): 302841 cores; 4823 candidate pairs; no collision for any positive k.
(m,S,T)=(5, 17, 15): 662480 cores; 99276 candidate pairs; no collision for any positive k.
All exact R2 checks passed.
Even-moment reconstruction, endpoint slopes, rational root ranks and residue band: OK.
40000 draws: 40000 positive B; 902 integral; 0 quadratic divisors; 0 pass the even-moment bounds.
S <= 64, arbitrary k,T: endpoint records / first slope / paired lengths / completions = (8533, 334, 53, 0).
5 <= k <= 12, S >= 65: endpoint records / integral-B sizes / paired lengths / completions = (255, 1, 0, 0).
All exact R3 checks passed.
~~~

## PDF review

The specified Tectonic 0.17 executable compiled `paper/manuscript_en.tex` with `--only-cached` on December 3, 2026. It exited with code zero. The final build produced no overfull or underfull box warnings. Fontconfig reported an unavailable default configuration. All fonts and equations rendered on the inspected pages.

Poppler rendered all 13 letter-size pages at 110 dpi. Each page was inspected for clipping, equation layout, page numbering and paragraph placement. PyMuPDF 1.28.2 independently checked every word box, the page dimensions (612 by 792 points), and the separate footer number. The final page contains substantive text, the disclosure, and all three references. Body bounds below exclude only the page number.

| Page | Body words | Left | Top | Right | Bottom | Content inspected |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 465 | 64.80 | 105.64 | 547.21 | 729.58 | Title, date, abstract, two conventions |
| 2 | 565 | 64.80 | 66.97 | 547.21 | 720.25 | Run quotient and maximum recovery |
| 3 | 632 | 64.80 | 66.97 | 547.21 | 730.58 | Minimum spectrum and short words |
| 4 | 651 | 64.80 | 66.97 | 547.21 | 730.58 | Reflection product and inverse |
| 5 | 639 | 64.80 | 66.97 | 547.21 | 729.58 | Border matrix and inertia |
| 6 | 622 | 64.80 | 66.97 | 547.21 | 727.63 | Resolvent residues and four-pair bound |
| 7 | 615 | 64.80 | 66.97 | 547.21 | 730.58 | Endpoint corollary, old slices, new endpoint values |
| 8 | 672 | 64.80 | 66.97 | 547.21 | 729.58 | Endpoint slopes and both exceptional final lengths |
| 9 | 647 | 64.80 | 66.97 | 547.21 | 721.72 | Finiteness proof, certificates and moments |
| 10 | 683 | 64.80 | 66.97 | 547.21 | 708.95 | Rational root ranks and real pencils |
| 11 | 604 | 64.80 | 64.20 | 547.21 | 714.06 | Parameter elimination and cubic quotient |
| 12 | 646 | 64.80 | 66.97 | 547.21 | 701.68 | Integral families and quartics |
| 13 | 336 | 64.80 | 66.97 | 547.21 | 510.62 | Parameter table, disclosure and references |

## Release integrity

The English distribution contains the manuscript source and PDF, the three verification scripts, the README, this report and `verification/SHA256SUMS`. The manifest covers every other member. Archive validation checks CRC integrity, member names and uncompressed bytes against the distribution, and SHA-256 against the manifest. The language audit covers UTF-8 text, member names, extracted PDF text and PDF metadata including XML metadata. The PDF has no attached files.
