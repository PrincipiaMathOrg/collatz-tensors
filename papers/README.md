# Thirteen papers on arithmetic tensors and Collatz

**[Comparative review · PDF](00-review.pdf)** · [LaTeX source](00-review.tex) · [Individual ratings as CSV](ratings.csv) · [Repository overview](../README.md)

The conjecture remains open. These are research papers with explicit mathematical statements and paper proofs of the reductions. The unanswered statements are marked **Open obligation** and have PDF bookmarks. Each paper specifies a set of statements sufficient for the full conjecture. Some are equivalent to it. An equivalent formulation identifies the precise estimate that would be needed without implying it is easier to prove.

We use the shortcut map $T(2a)=a$, $T(2a+1)=3a+2$ on positive integers. A trajectory avoiding 1 is either unbounded or eventually enters an additional cycle. Eliminating both possibilities gives convergence for the ordinary Collatz map by reinserting the omitted even steps.

## For an argument that applies to every cycle

All three reviewers put **[09, inverse histories](09-inverse-histories.pdf)** first on the universal cycle question. A single extra cycle can be followed backward from its minimum. Even after the initial dates and paths of low odd count are discarded, this one history has more mass than the proposed budget for an entire interval. See pages 5 and 12 for the open upper bounds, and pages 13–15 for the obstruction coming from repeated visits.

The [comparative review, pages 2–6](00-review.pdf#page=2), starts with the intuition behind backward averaging, residue collisions, positive corrections, signed scores and cheaper companion paths. Each sketch identifies the unproved step. The collision estimate (*) in the review would exclude all extra cycles. For full Collatz it can be paired with E in 09.

After the fourth round, [page 13 of the review](00-review.pdf#page=13) adds the intuition for a stopped inverse-history test, a harmonic comparison of three classes and an obstruction for potentials built from binary blocks. The [survival checks](../checks/survival.py) verify the new constants and integer examples. The scores retain their original scope.

Three additions follow all the votes. [The cyclic algebra in 02](02-semigroup-multiplication.pdf#page=6) gives a rank test on every period. The [three-point exterior tensor and linear readings](02-semigroup-multiplication.pdf#page=9) see the same reduced denominator. Any two erased equations leave more than $2K/5$ bits. The upper with all readings present is open. See [cyclic_algebra.py](../checks/cyclic_algebra.py) and [erased_readings.py](../checks/erased_readings.py).

[The shifted crossing in 09](09-inverse-histories.pdf#page=46) changes the matrix cut in a signed sum. The integral construction gives an upper on the two separate ranks. The [block rank inequality](09-inverse-histories.pdf#page=49) gives a lower on the price of cancelling mismatched prefixes. [H](09-inverse-histories.pdf#page=52) asks for control of the directed circuits among these prefixes. The [exact replay](../checks/shifted_crossing.py) checks the algebra. The crossing came after the scoring rounds.

[Positive bridges in 09](09-inverse-histories.pdf#page=41) put positive mass at every fixed odd integer at least three, without a real density theorem. [Obligation V](09-inverse-histories.pdf#page=45) asks for one upper bound. The difference of the two ranks isolates cycles, and the smaller rank isolates escape. See the [independent finite checks](../checks/critical_bridges.py). This refinement came after the scoring rounds.

[A single central coefficient in 09](09-inverse-histories.pdf#page=26) uses the same incidence with every word weight allowed. See [the one-bit test W](09-inverse-histories.pdf#page=35), [the real density input](09-inverse-histories.pdf#page=27) and [the finite replay](../checks/central_grid.py). The three follow-up assessments of the central coefficient, in promise/barriers/calculation order, were **4/5/2** for arithmetic, **4/5/1** for dynamics and **4/4/2** for geometry. They assess this refinement separately from the original ranking. [Page 16 of the review](00-review.pdf#page=16) gives the intuition.

[Interval packing in 09](09-inverse-histories.pdf#page=20) gives a cycle test with all overlaps counted. [The carry calculation in 03](03-digit-addition.pdf#page=14) gives a test at a single height for each length and odd count and two obstructions to proving it by local monotonicity. Their checks are [annulus.py](../checks/annulus.py) and [vertical.py](../checks/vertical.py).

## Read by proof obligation

Letters are local to a paper. Pick one sufficient option within a row. Joint options require every named part.

| ID | Paper | Source | Sufficient options | Qualifications |
|---|---|---|---|---|
| 01 | [Affine residues](01-affine-residues.pdf) | [TeX](01-affine-residues.tex) | A p. 2 **or** B p. 5 | A is an exact coverage problem. B is sufficient. |
| 02 | [Semigroup multiplication](02-semigroup-multiplication.pdf) | [TeX](02-semigroup-multiplication.tex) | S p. 4 **or** M p. 5 **or** C and E p. 16 | S is equivalent. M is sufficient. C is equivalent to cycle exclusion. |
| 03 | [Digit addition](03-digit-addition.pdf) | [TeX](03-digit-addition.tex) | I p. 2, S p. 4, **or** V p. 4 | C p. 7 also needs P and D. Y p. 14 excludes cycles and still needs boundedness. Pages 10–13 and 15–23 give obstructions to local scores. |
| 04 | [Walsh parity probes](04-walsh-parity.pdf) | [TeX](04-walsh-parity.tex) | T p. 5 | W p. 3 also needs G and D. |
| 05 | [First crossings](05-first-crossings.pdf) | [TeX](05-first-crossings.tex) | S or P p. 4, A p. 9, **or** J p. 12 | E **and** C p. 7 give another route. |
| 06 | [Signed path substitutions](06-signed-substitutions.pdf) | [TeX](06-signed-substitutions.tex) | G p. 8, D p. 9 **or** H p. 20 | R p. 9 covers cycles only. Combine with G for escape. |
| 07 | [Weighted return incidence](07-return-incidence.pdf) | [TeX](07-return-incidence.tex) | Z+P p. 35, C+E p. 14, **or** N p. 24 with E p. 14 | These routes use the logarithmic estimate and finite calculation on pp. 2–4. The large base on p. 9 is optional. |
| 08 | [Growing repetitions](08-growing-repetitions.pdf) | [TeX](08-growing-repetitions.tex) | W p. 21 | The lift bound is equivalent to Collatz. The tests on p. 20 eliminate classes before computing the lift. |
| 09 | [Inverse histories](09-inverse-histories.pdf) | [TeX](09-inverse-histories.tex) | **V p. 45 or H p. 52** by itself, C p. 5, L p. 12 or J p. 18 with E p. 6, **or** B p. 24 or Q p. 25 with P p. 24. With the real input on p. 27, any one of R or N p. 26, W p. 35, Z p. 37 suffices alone. | All cycle tests are universal. E and P each test boundedness. The discounted version on p. 13 also suffices with E. |
| 10 | [Paired bases](10-paired-bases.pdf) | [TeX](10-paired-bases.tex) | P p. 4, B p. 10 with (ST), R p. 14, H p. 17 **or** U p. 20 | Closed-path P suffices for cycles. Unrestricted P is equivalent to a uniform logarithmic time bound. Only B uses (ST) on p. 6. H and U require no specified rate. |
| 11 | [Basin heights and cyclic addition](11-basin-tensors.pdf) | [TeX](11-basin-tensors.tex) | D p. 10 plus any of C p. 10, P p. 16, F p. 18 or T p. 20 | C uses the stated ATG results. P, F and T are independent of them. The denominator-five example on p. 17 defeats an extension to rational inputs. |
| 12 | [Inverse clocks](12-inverse-clocks.pdf) | [TeX](12-inverse-clocks.tex) | D plus one of C, W or A, all p. 9 | C is a rank test modulo three. W concerns the real transfer. A uses the cited ATG comparison. Page 21 gives the converses for the cycle tests. |
| 13 | [Fourier clock projections](13-clock-projections.pdf) | [TeX](13-clock-projections.tex) | F p. 4, L p. 16, **or** D p. 4 plus any cycle test | C p. 4, R p. 10, G p. 13, S p. 19 and T p. 20 each cover every positive cycle. |

## Where the strongest estimates stop

- **13, Fourier clock projections.** At the two cuts on page 4, every fixed negative frequency contributes to both projections. The difference retains exactly the positive basins of extra cycles in the limit. [Pages 6–10](13-clock-projections.pdf#page=6) compute the optimal common comparison and the cost of identifying a frequency with its conjugate. [Page 16](13-clock-projections.pdf#page=16) asks for a lower bound on the same comparison over a specified set of embeddings. The [checks](../checks/angular_trace.py) cover the finite clock counts, assignment weights and the two controls on fifths.
- **12, inverse clocks.** The minimum forces a full addition table with fewer final labels than odd positions. Reading one statistic of cumulative clocks also forces a large diagonal. Page 20 measures a single rational determinant at three and over the reals. The [checks](../checks/inverse_clocks.py) include a denominator-five orbit that survives even the two-digit test.

- **09, inverse histories.** The forward and backward averages over complete residue systems are identical binomial tails. A separate argument on real intervals bounds one contribution per distinct initial and middle state pair, using a discount for near returns. The remaining terms form one geometric series per start. Its amplification can be large. Page 21 gives an injective time assignment for odd departures. The interval test has mean one on the rows of any cycle. On every additional cycle the maximum exceeds one, whereas the ordinary basin has row sums at most one.
- **10, paired bases.** Observe the same trajectory by its states and by its successive increments. The product at two, three and infinity has an exact logarithm. A bound of 2.5 bits per correction up to a sublinear error would suffice. A bounded number of positive terms admits an estimate using the Subspace Theorem. No uniform result is proved when the number of terms grows with the path length.

- **06, signed substitutions.** On a readable prefix above the cutoff, a 34-vertex graph produces a smaller iterate or a positive integer of lower weight. Infinite affine continuation transfers the same type of failure. For the residual inputs it suffices to find one lower-weight $y$ with $\liminf_n(p_n(m)-p_n(y))/n\le 1/8$, where $p_n$ counts odd departures. A lower-weight integer can be numerically larger. H uses a common weight for the graph and five additional classes, including every starting position in the four grouped families. The comparison on the remaining inputs is missing.
- **05, first crossings.** The signed sums select infinitely many odd dates on each hypothetical failing orbit. Only a single gap of length one can grow between consecutive selected dates. The refined score gives a sharp bound of $7/8$ on the additive correction. Rounding alone admits a false cycle through 71. The remaining problem keeps the exact word numerator and asks for an obstruction to infinitely many jumps.
- **07, weighted returns.** A determinant excludes every extra cycle whose binary return codings can reach a singleton, using a real logarithmic estimate and an exact finite computation. Independently, every parsing of a primitive extra lap of minimum $m$ by two words used at least twice each satisfies $|A|+|B|\le 167\log_2 m$. N adds order and divisibility tests obtained by permuting parts of a cycle at the least possible minimum for its counts. Z and P also use order tests in both time directions and an alternation bound that applies without a parsing assumption. An integrality obstruction for the surviving words is still missing. A simple path also needs a reason to admit the prohibited structure.
- **03, digit addition.** The two restrictions have an exponential separation on a least failure. Reversing that estimate requires an injection within a strict budget. A signed alternative would also work. Long true rises with prescribed endpoint residues rule out a large class of regular potentials.
- **08, growing repetitions.** The panel recurrence lets three sets of primes constrain the same minor. Page 9 gives a finite example needing all three factors at the parameters shown. Pages 13–17 cover any lengths with up to two active terms and give a bound with growing numbers of terms and interruptions. After the third review, pages 22–28 added an elementary bound at both ends for every active count $u\ge1$. If a least extra lap consists of $N$ such panels, the argument gives $N<16(4\cdot10^9 u B)^2$ with $B=\min(512^u,S(20\min(K,S-K)+1))$. Here $S$ is the sum of the lengths of the repeated words and $K$ their total number of ones. The [multiplier check](../checks/panel_multipliers.py) verifies finite instances of the auxiliary identities. The observations that would give a contradiction for every small lift are missing.
- **02, semigroup multiplication.** Restoring carries changes the sum over 64 odd classes modulo 128 from $+51$ to $-2$. Transferring the desired sign to a weighted average along actual integer trajectories is open. A fixed failing odd start $m$ would force a lower limit of at least $1/(5m^2)$.
- **01, affine residues.** The original rank ignores changes in the affine offsets. Meeting a smaller positive integer restores the missing order condition. There are true progression certificates, but long initial odd runs obstruct any uniformly bounded menu of clocks.
- **04, Walsh parity.** The unconditional shift test retains a positive contribution from any failure. Even the optimal set of $q$ shifts gets within $2/q$ of the original squared temporal bias, so tuning the shifts alone cannot remove that bias.

- **11, basin heights.** The two-error estimate for finite abelian codes on pp. 4–10 uses complementary constraints in the ATG boundary argument. The optimized parity test does not distinguish a cycle from the ordinary loop. On pp. 14–16 the pressure of legal inverse histories agrees to all algebraic orders near zero with the prediction from a complete residue system. A cycle forces a strict excess at exponent $3/2$. The missing upper there would also imply logarithmic arrival times at each target on simple paths. Pages 18–21 give two alternatives. One asks for a single empty level per target. The other is equivalent to absence of extra cycles and allows arbitrarily slow simple paths. Pages 22–23 calculate the exact distribution at the transition of the tensor. The [finite checks](../checks/basin_tensors.py) include the derivative identities.

## How the ranking was made

Three Astra agents each assessed the whole collection from an arithmetic, dynamical or geometric perspective. Their first three rounds cover the [21 December snapshot](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/e1243aa4c16bd7be4cdebb45b9d1bc67a8e45d02), the [first seven papers](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/06bf81be268268940277d0b149c137c2cb21f2b6/papers), and the [eight-paper collection](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/a8dc0717b4bd18efabf939693b547154f01e8220/papers). The third round includes the extensions to 06 and 07 and the new determinant in 08. The fourth round assesses [all ten papers](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/a93ede9a5846bac71359bbb24ea45892a80840cd/papers) for the universal cycle question. The additional collision estimate in the review itself was written after the votes. The agents submitted their scores separately. They use the same model and helped develop or check the mathematics. These correlated judgments measure research priority and carry no probabilistic interpretation.

Scores in every cell read **promise / barriers / calculation** on scales of 1 to 5.

- **Promise** rates how directly the construction could yield a proof. The fourth round asks for coverage of every extra cycle. Earlier rounds asked about covering both kinds of failure. Higher is better.
- **Barriers** rates the severity of the missing mathematics or inputs. A 5 signals a major unresolved structural obstacle. Lower is better.
- **Calculation** rates how plausible it is that one calculation or parameter choice could finish the argument. A 5 would require an identified finite decision problem whose positive answer suffices. No reviewer went above 2.

The aggregate weights the factors and reviewers equally. Add $P+(6-B)+C$ over the three reviewers for a total from 9 to 45. Ties use the majority preference from their separate orders. The [raw data](ratings.csv) include 96 assessments in four rounds and nine follow-up assessments. Each reviewer inserted 11 into their `universal` order in the `basin` round, followed by 12 in `clocks` and 13 in `projections`. Every earlier pair retains its relative order. The basin scores were given for the geometric construction before the independent pressure estimate was added. The clock scores cover the addition table and weighted construction before the final convex statistic and two-digit congruence. The projection reviews assessed the two clocks and the initial strip bounds. The common comparison formula was developed during the reviews.

### Universal cycle assessments of all thirteen papers

| Rank | ID | Construction | Arithmetic | Dynamics | Geometry | Total |
|---:|---:|---|:---:|:---:|:---:|---:|
| 1 | 09 | [Inverse histories](09-inverse-histories.pdf) | 4/5/2 | 4/4/2 | 4/4/2 | 23 |
| 2 | 06 | [Signed path substitutions](06-signed-substitutions.pdf) | 3/4/2 | 4/5/2 | 4/4/2 | 22 |
| 3 | 05 | [First crossings](05-first-crossings.pdf) | 3/4/2 | 4/4/2 | 3/4/2 | 22 |
| 4 | 07 | [Weighted return incidence](07-return-incidence.pdf) | 3/5/1 | 4/4/2 | 4/4/2 | 21 |
| 5 | 10 | [Paired bases](10-paired-bases.pdf) | 4/5/1 | 4/5/2 | 3/5/2 | 19 |
| 6 | 12 | [Inverse clocks](12-inverse-clocks.pdf) | 3/5/1 | 4/5/1 | 3/4/2 | 18 |
| 7 | 03 | [Digit addition](03-digit-addition.pdf) | 3/4/2 | 3/5/2 | 2/5/2 | 18 |
| 8 | 13 | [Fourier clock projections](13-clock-projections.pdf) | 3/5/1 | 4/5/1 | 3/5/2 | 17 |
| 9 | 02 | [Semigroup multiplication](02-semigroup-multiplication.pdf) | 3/4/2 | 2/5/1 | 2/5/1 | 15 |
| 10 | 08 | [Growing repetitions](08-growing-repetitions.pdf) | 2/5/1 | 3/5/1 | 3/5/1 | 14 |
| 11 | 01 | [Affine residues](01-affine-residues.pdf) | 2/5/1 | 3/5/1 | 3/5/1 | 14 |
| 12 | 11 | [Basin heights](11-basin-tensors.pdf) | 2/5/1 | 3/5/1 | 2/5/1 | 13 |
| 13 | 04 | [Walsh parity probes](04-walsh-parity.pdf) | 2/5/1 | 3/5/1 | 2/5/1 | 13 |

| Reviewer | Preference from first to last |
|---|---|
| Arithmetic | 09 · 10 · 06 · 05 · 12 · 13 · 07 · 03 · 02 · 11 · 08 · 01 · 04 |
| Dynamics | 09 · 07 · 10 · 05 · 13 · 12 · 06 · 11 · 08 · 03 · 04 · 01 · 02 |
| Geometry | 09 · 07 · 06 · 12 · 13 · 10 · 05 · 08 · 01 · 03 · 04 · 11 · 02 |

Arithmetic prefers 10 after 09 for its exact product and the possibility of combining corrections. Dynamics and geometry put 07 second for its tests at arbitrary circular shifts. The points put 06 and 05 ahead of 07 and 10. Two reviewers put 06 above 05 and two put 11 above 04. All three put 08 above 01 and 12 above 03. These preferences resolve the four ties.

For the first ten papers the direct majority order is **09 · 07 · 10 · 06 · 05 · 08 · 03 · 01 · 04 · 02**. Every earlier item beats each later item in that list. After including 11, a majority prefers 11 to 08, 08 to 03 and 03 to 11. These preferences measure research priorities separately from the three numerical scores. With any strictly positive weights on those three means, only 05 can overtake 09. It does so when the barrier weight is more than twice the promise weight.

### Earlier assessments of all eight papers

| Rank | ID | Construction | Arithmetic | Dynamics | Geometry | Total |
|---:|---:|---|:---:|:---:|:---:|---:|
| 1 | 06 | [Signed path substitutions](06-signed-substitutions.pdf) | 4/4/2 | 4/4/2 | 4/4/2 | 24 |
| 2 | 05 | [First crossings](05-first-crossings.pdf) | 3/4/2 | 4/4/2 | 3/4/2 | 22 |
| 3 | 07 | [Weighted return incidence](07-return-incidence.pdf) | 3/5/1 | 4/4/2 | 4/4/2 | 21 |
| 4 | 03 | [Digit addition](03-digit-addition.pdf) | 3/4/2 | 4/5/2 | 3/5/2 | 20 |
| 5 | 08 | [Growing repetitions](08-growing-repetitions.pdf) | 3/5/1 | 4/4/2 | 4/5/1 | 19 |
| 6 | 02 | [Semigroup multiplication](02-semigroup-multiplication.pdf) | 3/4/2 | 3/5/2 | 2/5/1 | 17 |
| 7 | 01 | [Affine residues](01-affine-residues.pdf) | 2/5/1 | 3/5/1 | 3/4/2 | 16 |
| 8 | 04 | [Walsh parity probes](04-walsh-parity.pdf) | 2/5/2 | 4/5/2 | 2/5/1 | 16 |

| Reviewer | Preference from first to last |
|---|---|
| Arithmetic | 06 · 08 · 05 · 07 · 03 · 02 · 01 · 04 |
| Dynamics | 07 · 06 · 08 · 05 · 03 · 04 · 01 · 02 |
| Geometry | 06 · 07 · 08 · 05 · 01 · 03 · 04 · 02 |

Two reviewers placed 06 first. Dynamics preferred 07 after its new restrictions at arbitrary shifts. Each reviewer placed 08 above both 05 and 03, citing the simultaneous divisibility estimates. The calculation and barrier scores put 08 below them in the equal-weight aggregate.

A head-to-head majority comparison gives **06 · 07 · 08 · 05 · 03 · 01 · 04 · 02**. Every earlier paper in this order wins its comparison with every later paper. The main ranking uses majority only for equal point totals. In either ordering 06 leads. It also leads for any strictly positive weights on the three mean scores.

### First release of seven papers

| Rank | ID | Construction | Arithmetic | Dynamics | Geometry | Total |
|---:|---:|---|:---:|:---:|:---:|---:|
| 1 | 06 | [Signed path substitutions](06-signed-substitutions.pdf) | 3/4/2 | 4/4/2 | 4/4/2 | 23 |
| 2 | 05 | [First crossings](05-first-crossings.pdf) | 3/4/2 | 4/4/2 | 3/4/2 | 22 |
| 3 | 07 | [Weighted return incidence](07-return-incidence.pdf) | 3/5/1 | 4/4/2 | 4/4/2 | 21 |
| 4 | 03 | [Digit addition](03-digit-addition.pdf) | 3/4/2 | 4/5/2 | 3/5/2 | 20 |
| 5 | 02 | [Semigroup multiplication](02-semigroup-multiplication.pdf) | 3/4/2 | 3/5/2 | 2/5/1 | 17 |
| 6 | 01 | [Affine residues](01-affine-residues.pdf) | 2/5/1 | 3/5/1 | 3/4/2 | 16 |
| 7 | 04 | [Walsh parity probes](04-walsh-parity.pdf) | 2/5/2 | 4/5/2 | 2/5/1 | 16 |

| Reviewer | Preference from first to last |
|---|---|
| Arithmetic | 06 · 05 · 03 · 02 · 07 · 01 · 04 |
| Dynamics | 06 · 07 · 05 · 03 · 04 · 01 · 02 |
| Geometry | 06 · 07 · 05 · 01 · 03 · 04 · 02 |

At this stage all three put 06 first. Two preferred 07 to 05. The equal-weight calculation put 05 second because it has lower aggregate barriers and a better calculation score. Ranking by promise alone tied 06 with 07. Arithmetic and geometry put 01 ahead of 04 in the 16-point tie.

### Original assessments

| Rank | ID | Construction | Arithmetic | Dynamics | Geometry | Total |
|---:|---:|---|:---:|:---:|:---:|---:|
| 1 | 07 | [Weighted return incidence](07-return-incidence.pdf) | 3/5/1 | 4/4/2 | 4/4/2 | 21 |
| 2 | 04 | [Walsh parity probes](04-walsh-parity.pdf) | 2/5/2 | 4/5/2 | 3/5/2 | 18 |
| 3 | 03 | [Digit addition](03-digit-addition.pdf) | 3/4/2 | 3/5/2 | 2/5/1 | 17 |
| 4 | 06 | [Signed path substitutions](06-signed-substitutions.pdf) | 2/5/1 | 3/5/1 | 3/4/2 | 16 |
| 5 | 05 | [First crossings](05-first-crossings.pdf) | 1/5/1 | 2/5/1 | 2/5/1 | 11 |
| 6 | 02 | [Semigroup multiplication](02-semigroup-multiplication.pdf) | 2/5/1 | 2/5/1 | 1/5/1 | 11 |
| 7 | 01 | [Affine residues](01-affine-residues.pdf) | 1/5/1 | 1/5/1 | 1/5/1 | 9 |

| Reviewer | Preference from first to last |
|---|---|
| Arithmetic | 03 · 07 · 04 · 06 · 02 · 05 · 01 |
| Dynamics | 07 · 04 · 03 · 06 · 05 · 02 · 01 |
| Geometry | 07 · 06 · 04 · 03 · 05 · 02 · 01 |

Dynamics and geometry put 05 ahead of 02 in the 11-point tie. The most substantial changes came from the genuine lower-weight comparison in 06 and the exact jump rule in 05. The new unconditional alternative in 04 also limits what optimizing the shifts can accomplish.

## Reproduction

From the repository root with Python 3.10 or later, run

```sh
python -B verify.py
python -B papers/build.py --check
python -B papers/build.py
```

The first command uses the Python standard library. It replays examples, exact integer and rational calculations and finite controls. The second builds the PDFs twice per document in the ignored `papers/build/` directory. The third also replaces the distributed PDFs. Supply numbers to select papers, for example `python -B papers/build.py --check 5 6 7 8`.

The [build script](build.py) uses pdfLaTeX with shell escape disabled. Install a TeX distribution with the packages in [collatzpaper.sty](collatzpaper.sty), including Latin Modern, AMS math packages, mathtools, geometry, microtype, booktabs, xcolor, fancyhdr and hyperref. Build from this directory with the shared style file when compiling an individual source by hand.

The checks cannot prove the open estimates, the external inputs, or the complete paper arguments. The series does not claim Lean verification. The campaign references in the papers give background. Some Principia pages may require access. The [original notes](../notes/) and [finite programs](../checks/) are public here.
