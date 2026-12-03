# R4 verification report

Cunzhe Li, December 3, 2026

## Scope

The minimum eccentricity spectrum determines every connected four-pair threshold graph whose first clique has size at most three. For a fixed seven-cell core there are at most three positive universal lengths that could admit any mate. In the grid of core lengths from 1 through \(L\), only \(O(L^6)\) of the \(L^7\) cores could have a mate at even one universal length. Section 4.7 gives the proofs. The unrestricted four-pair problem remains open. No explicit pair was found.

The bound \(k<(4a-2)(a+1)\) depends on the first clique size \(a\). The three-value bound depends on fixing the core. Neither gives an absolute upper bound for \(k\) over the remaining positive integer parameter space.

## Two certificates

In either orientation, multiply (5) by \(a(k+2)\) and use \(h<1\). This gives \(k(e-a)<(4a-2)e\). Since \(e-a\ge1\), the stated bound follows. Order the first cliques as \(a<b\). For \(a=2,3\), after R3 the lower bounds are \(k\ge13,\ S\ge65\). The last possible \(k\) is respectively 17 or 39, so \(S\ge k+2\) throughout. The program enumerates the R3 ranges for \(b,e\), recovers \(d\) by exact division, and intersects the two R3 finite supersets of odd \(c=2S-1\). No upper bound is placed on the independent lengths.

| Smaller first clique | Endpoint records | Integral-\(B\) size records | Joint outer length choices | Feasible budgets |
|---:|---:|---:|---:|---:|
| 2 | 9 | 3 | 0 | 0 |
| 3 | 63 | 7 | 1 | 0 |

The unique joint choice has \(k=34,S=77,B=14536\), with first and last cliques \((3,51)\), \((9,4)\) and adjacent independent lengths \((45,6)\), \((34,5780)\). Even the smallest middle term gives total costs at least 2,617,640 and 5,259,490. Equation (4) allows 1,828,656.

For the fixed-core certificate, compute \(A,D\) from \(cB=Ak+D\), \(P=W_0,\ V=W_1-W_0\), where the subscripts here are universal lengths. Reduce \(K=AP+(cy(y+c)-D)V\) modulo \(y^2+cy-z\). The two remainder coefficients \(U(z),J(z)\) have degrees at most four and three. A collision requires a common zero \(B\), \(k=(cB-D)/A>0\) integral, and \(B\mid D V(0)\). These operations also apply when a leading coefficient vanishes. \(K(0)=-DV(0)\ne0\), and its degrees eight and seven have coefficients \(M,2cM\). This excludes four distinct quadratic divisors with the prescribed linear coefficient. The maximum-degree resultant is a genuine nonzero polynomial by the full-degree coprime specialization modulo 5 in the manuscript. An individual zero of this polynomial can also come from a degree drop. The verifier checks specialization, degree, remainder identities and the constant term using independently evaluated \(W_k,Q\).

The exceptional variety actually intersects the positive real divisibility locus. For core \((21,t,31,9,79,25,56)\), hold the clique lengths fixed and interpolate \(U,J\) at \(t=1,2,3\). The transfer product is affine in this single independent length, so interpolation through degree two is exact after multiplication by \(A\) and \(D\). The verifier checks opposite resultant signs at \(t=39967017/10^6,39967019/10^6\), fixed leading degrees, and opposite signs of the linear subresultant at \(z=55338,55340\) throughout this interval. At a resultant zero the linear subresultant therefore identifies a real common \(B\). Rational polynomial root counts give \(93<k<94\). This demonstrates why positivity and the single quadratic divisor alone cannot yield a contradiction over the reals. No integer graph is represented by this certificate.

## Why the 902 draws failed

The R3 generator, seed 901 and list with repeated choices were replayed without modification. Counts in the middle column overlap. The final column assigns each draw to its first failure in the displayed order.

| Failed condition | Failures among 902 | First failure |
|---|---:|---:|
| \(P_2>0\) | 66 | 66 |
| \(P_4>0\) | 125 | 59 |
| \(P_6>0\) | 127 | 2 |
| \(P_2^2\le6P_4\) | 126 | 0 |
| \(P_4^2\le P_2P_6\) | 138 | 11 |
| \(P_4\le P_2^2\) | 680 | 669 |
| \(P_6\le P_2P_4\) | 775 | 95 |

Of the 902 integral draws, 662 came from component limit 3, 228 from limit 12, 12 from limit 200 and zero from limit 10,000. Only 12 had \(S\ge65\). All twelve violated \(P_6\le P_2P_4\). Only two lay in all three parts of the original R4 gap. Both violated both upper bounds. Only 26 of the 902 passed \(B\mid Q(0)\). None of the 157 with \(k\ge13\) passed that divisibility test.

The upper bounds measure how much sixth and fourth power can be carried by one squared root. The additional zero cubic sum forces any squared root to be at most half of \(P_2\), since the opposite-sign roots must balance its cube. Consequently \(2P_4\le P_2^2,\ 2P_6\le P_2P_4\). The graph with core \((24,38,32,11,79,24,57)\) and \(k=107\) passes even these strengthened tests, all R3 moment tests, and the forbidden-band test. Its exact residual moments are \((12422,39488262,233045370758)\), \(S=192\), \(B=59032\), and \(Q(0)\bmod B=54808\). Thus it fails the constant term. The 902 sample failures have an exact accounting, but they do not extend to an identity excluding every integral core in the gap.

## Pole locations

Each row below uses a fully specified threshold graph and its own cubic-trace value of \(B\). A displayed integer \(n\) for a root represents the enclosing interval \([n,n+1]\). The eight entries in each row refer to all roots of the shifted quotient \(Q\), with multiplicity. Exact SymPy rational isolations of width at most \(1/1000\) determined membership before rounding the enclosures outward.

| Core | \(k\) | \(B\) | Lower integers for \(\alpha,\beta\) | Lower integers for the eight poles | Poles in band |
|---|---:|---:|---|---|---:|
| (21,16,31,9,79,25,56) | 149 | 50772 | -479, 105 | -85,-48,-24,20,29,38,85,504 | 0 |
| (4,59,48,35,77,47,61) | 45 | 78202 | -528,148 | -152,-79,-53,6,18,56,94,529 | 1 |
| (24,38,32,11,79,24,57) | 107 | 59032 | -501,117 | -109,-59,-29,27,32,36,76,513 | 0 |
| (200,1,1,1,1,1,1) | 20000 | 1636620112/405 | -2223,1817 | -8,-2,-2,0,1,2,202,20207 | 0 |
| (4,40000,5,1,700,1,2) | 1000 | 274047346464/1421 | -14616,13194 | -11397,-5,-4,1,4,6,370,13441 | 1 |

The last two graphs probe extreme imbalance before the integrality filter. In the first row the second-largest pole and the magnitude of the smallest pole are both below \(\beta\), and the largest pole is above \(-\alpha\). Section 4.7 explains this behavior analytically. Subtract the normalized all-ones rank-one matrix from the quotient. The residual core has norm at most \(N-1\), so all seven smaller poles stay bounded when the core is fixed. The largest pole is at least \(k\), and the two magnitude-band endpoints grow as \(\sqrt{Ak/c}\). For the first core the arithmetic progression \(k=149+373j\) preserves integrality of \(B\). The band test alone eventually misses every graph along this progression. The endpoint identities impose further conditions on candidates.

## Endpoint space for every \(k=13,\ldots,35\)

The separate integer probe used \(S\ge65\), with unrestricted \(S,T\). In the table, “intersection” counts the odd \(c\) in both R3 supersets before checking divisibility of \(c\) by the denominator of \((1+h)/(1-h)\). The next column counts records after this divisibility. “Joint” counts pairs returned by the two oriented derivative equations.

| \(k\) | Endpoints | Intersection | Integral \(B\) | Joint |
|---:|---:|---:|---:|---:|
| 13 | 90 | 0 | 0 | 0 |
| 14 | 134 | 0 | 0 | 0 |
| 15 | 268 | 76 | 10 | 0 |
| 16 | 474 | 259 | 78 | 0 |
| 17 | 149 | 31 | 1 | 0 |
| 18 | 515 | 211 | 32 | 1 |
| 19 | 420 | 716 | 29 | 0 |
| 20 | 909 | 920 | 175 | 0 |
| 21 | 1006 | 2286 | 192 | 0 |
| 22 | 730 | 421 | 114 | 0 |
| 23 | 470 | 526 | 41 | 0 |
| 24 | 2827 | 5613 | 522 | 1 |
| 25 | 1397 | 3741 | 400 | 5 |
| 26 | 1063 | 1869 | 522 | 0 |
| 27 | 1420 | 4171 | 653 | 0 |
| 28 | 4225 | 16904 | 5515 | 3 |
| 29 | 1075 | 1904 | 28 | 0 |
| 30 | 3051 | 11980 | 871 | 0 |
| 31 | 2095 | 3831 | 207 | 0 |
| 32 | 3271 | 10801 | 2051 | 1 |
| 33 | 4374 | 25827 | 4855 | 6 |
| 34 | 3687 | 23089 | 4943 | 5 |
| 35 | 3150 | 17879 | 980 | 0 |
| Total | 36800 | 133055 | 22219 | 22 |

For the 22,219 integral size records, the first orientation has a solution on 646 and the second on 146. All 22 joint choices fail the minimum budget on **each** side already, before enumerating the middle lengths. In particular no completed candidate reached a full quotient comparison. The endpoint survivors have no common graph polynomial \(Q\) to isolate. To inspect nearby actual quotients without inventing such a polynomial, fix a surviving record's two outer cliques and adjacent independent sizes, set \(s_2=t_2=1\), and choose \(s_3\) to give its prescribed \(S\). Against the *record's* band (not the artificial completion's cubic-trace band), the two resulting graphs have 3 and 4 poles in the band at \((k,S)=(18,68)\), 3 and 4 at \((25,2813)\), and 1 and 1 at \((34,77)\). These comparisons are diagnostic. The budget already certifies exclusion.

The second derivative supplies an independent rejection of all 22. Write \(x=y+1\) and subtract the right-hand side of the second-order identity in Section 4.7 from the left. The difference has the form
\[
 C+\frac{\ell}{4e^2j^2v}-\frac{h}{4a^2i^2s}.
\]
Here \(s=s_2\) on the first side and \(v=s_3\) on the other. Both variables range from 1 up to the corresponding total of the two inner cliques minus 1. Exact extrema over these boxes allow zero on the first side in four records and on the second side in fifteen. Both boxes allow zero only at \((24,248)\) and \((33,193)\). For each, iterating the finitely many \(s\) and solving linearly for \(1/v\) gives no integral \(v\) in the first orientation. The fast verifier recomputes the full Taylor coefficients from the original polynomials for 384 words/lengths. It also replays all 22 records and both independent rejection mechanisms.

For reproduction of the broad search, the original R3 call \(\texttt{long_core_search}(35,65)\) covers \(k=5,\ldots,35\). Its first four counters in excess of \(\texttt{long_core_search}(12,65)\) correspond to the endpoints, integral sizes, joint choices and completed pairs here. The scratch probe used the identical loop bounds, generated \(d\) by the integer formula in Section 4.7, and stored the interval branches of \(\texttt{c_candidates}\) by their odd end values. In (8), with \(g=1/i-D\), the negative branch covers odd \(c<C/(-g)\); the zero branch uses exactly the R3 quadratic bound and parity test; the positive branch enumerates \(j\) and solves for \(c\) exactly. Unions and intersections of those intervals and isolated values avoid large sets. The broad loop is outside the timed entry point. The independent small-first-clique theorem uses the original R3 superset routine directly.

## Regression, manuscript and release

The timed command was \(\texttt{python -B scripts/verify_r4.py}\) using CPython 3.12.2 and SymPy 1.14.0 on Windows, assertions enabled. It starts the unchanged R3 entry point, which in turn runs R2 and R1. R4 checks run concurrently with that process. An external 25-second timeout enclosed each entire interpreter invocation. The two working directories were tested sequentially.

| Directory | Wall seconds | Exit | Standard error |
|---|---:|---:|---|
| Project root | 17.680118 | 0 | Empty |
| English release | 17.248830 | 0 | Empty |

Both stdout streams were byte-identical. Their SHA-256 was `5d4e03bd95c4456f9fe7252dc39f959c7d73c1c52a29595f01b2737c21c19ef5`. All three earlier verification scripts were compared byte for byte against the incoming R3 ZIP. Removing only the new abstract sentences and Section 4.7 recovers the archived English source line for line after normalization of line endings. The incoming ZIP digest was 52382b5bb18bfd844e9071099d0c3f5218a9030e027ae5d1d25cc07a164ac494.

Tectonic 0.17 compiled the English source using only cached resources. Its exit code was zero, with no overfull or underfull box warnings. Fontconfig emitted its existing default-configuration warning. Poppler rendered all 15 letter-size pages at 110 dpi. The complete rendered pages were inspected. PyMuPDF separately checked every word box and footer number. Body word counts on pages 1 through 15 were 469, 554, 636, 643, 647, 627, 629, 646, 680, 667, 638, 732, 607, 640 and 405. The outer horizontal text bounds are 64.8 and 547.2 points. The final page contains the coefficient table, the collision equation, the disclosure and all three references.

Release 1.1.0 includes the source, PDF, four verifiers, R3 and R4 reports, README, Zenodo metadata, citation metadata, license and a SHA-256 manifest covering all other members. The ORCID is 0009-0003-2593-5945. The release was audited for member names, byte equality, manifest coverage, CRCs, English text and absence of CJK in extracted PDF text and metadata. The draft author email was updated locally.
