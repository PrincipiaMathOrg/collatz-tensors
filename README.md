# Collatz tensors

Thirteen arithmetic constructions for the Collatz conjecture. Each has a standalone LaTeX paper, a compiled PDF and exact finite checks. The [paper index](papers/README.md) lists the statements in each paper that would imply full Collatz.

**22 December 2026 · Open problem.** Both the exclusion of unbounded orbits and the exclusion of additional cycles remain open. The papers distinguish mathematical proofs of reductions, external inputs, finite evidence and unproved estimates. The papers have no Lean certification here.

## Which argument can reach every cycle?

Three Astra reviewers each assessed [the first ten constructions](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/a93ede9a5846bac71359bbb24ea45892a80840cd/papers) and then inserted the basin tensor, inverse clocks and Fourier clock projections in three follow-up rounds. **All three put [inverse histories](papers/09-inverse-histories.pdf) first.** At the minimum of any hypothetical cycle, one backward path has a known total weight. A bound on repeated visits to a single state would complete the cycle argument. This version needs a separate proof of boundedness.

[Paper 09, pages 41–45](papers/09-inverse-histories.pdf#page=41) gives an elementary rank test. Select prefixes with $n$ ones whose multiplicative factor stays at least one, ending at length $K=\lfloor n\log_2 3\rfloor$. The two ranks count how many reach the next $n$ odd steps by $K$ or by $\lfloor8n/5\rfloor$ further steps. **Their difference tests all cycles.** The smaller rank tests escape. Proving that the larger rank is negligible compared with $\binom K n/K$ along a subsequence would prove full Collatz. This is [open obligation V](papers/09-inverse-histories.pdf#page=45). The reduction uses no density hypothesis.

[Pages 46–52](papers/09-inverse-histories.pdf#page=46) use the integral crossing identity from [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex#L15-L41). Splitting the tensor into two terms measured on different cuts saves about 10.8% of the full exponent, even with every placement allowed. A sharp inequality over any field shows how much cancellation this forces between different prefixes. [H on page 52](papers/09-inverse-histories.pdf#page=52) asks for a bound on the cancellations that return to their starting prefix.

[Paper 09, pages 26–40](papers/09-inverse-histories.pdf#page=26), gives a different test that handles both questions together. Take all odd $u$ between 1 and $3^n$, start at $u\cdot 3^{-n}\bmod 2^{2n+1}$, and read parity after $2n$ shortcut steps. Under the stated real density input, Collatz is equivalent to the lower limit of the fraction of ones being at most $1/2$. The conditional proof is on [pages 34–36](papers/09-inverse-histories.pdf#page=34). **The upper bound is open.**

Read the [comparative review](papers/00-review.pdf) for the intuition and missing steps in five approaches on pages 2–6. The [individual scores](papers/README.md#how-the-ranking-was-made) and [raw data](papers/ratings.csv) include the earlier reviews, which focused on both types of failure.

| Rank | Paper | Promise ↑ | Barriers ↓ | Calculation ↑ | Points | One route to full Collatz |
|---:|---|---:|---:|---:|---:|---|
| 1 | [09 · Inverse histories](papers/09-inverse-histories.pdf) | 4.00 | 4.33 | 2.00 | 23 | Control repeated arrivals at the cycle minimum and rule out unbounded paths via E. |
| 2 | [06 · Signed path substitutions](papers/06-signed-substitutions.pdf) | 3.67 | 4.33 | 2.00 | 22 | Force a transfer or compare odd counts with a start of lower weight. |
| 3 | [05 · First crossings](papers/05-first-crossings.pdf) | 3.33 | 4.00 | 2.00 | 22 | Rule out infinite paths of admissible jumps with the exact numerator. |
| 4 | [07 · Weighted return incidence](papers/07-return-incidence.pdf) | 3.67 | 4.33 | 1.67 | 21 | Exclude the remaining circular words and force structure on simple paths. |
| 5 | [10 · Paired bases](papers/10-paired-bases.pdf) | 3.67 | 5.00 | 1.67 | 19 | Price divisibility on positive paths, or compress the correction numerator. |
| 6 | [12 · Inverse clocks](papers/12-inverse-clocks.pdf) | 3.33 | 4.67 | 1.33 | 18 | Find a missing direction in a clock matrix, then prove D for simple paths. |
| 7 | [03 · Digit addition](papers/03-digit-addition.pdf) | 2.67 | 4.67 | 2.00 | 18 | Build an injection with all auxiliary data charged, or bound a signed score. |
| 8 | [13 · Fourier clock projections](papers/13-clock-projections.pdf) | 3.33 | 5.00 | 1.33 | 17 | Prove a half bound for one projection, or a lower bound on a common comparison. |
| 9 | [02 · Semigroup multiplication](papers/02-semigroup-multiplication.pdf) | 2.33 | 4.67 | 1.33 | 15 | Bound the signed average of the rank score on actual odd trajectories. |
| 10 | [08 · Growing repetitions](papers/08-growing-repetitions.pdf) | 2.67 | 5.00 | 1.00 | 14 | Prove that surviving words with high odd counts have no small initial lift. |
| 11 | [01 · Affine residues](papers/01-affine-residues.pdf) | 2.67 | 5.00 | 1.00 | 14 | Cover each dyadic interval by meetings with smaller positive starts. |
| 12 | [11 · Basin heights](papers/11-basin-tensors.pdf) | 2.33 | 5.00 | 1.00 | 13 | Control the inverse count for each integer at exponent $3/2$ and prove D for simple paths. |
| 13 | [04 · Walsh parity probes](papers/04-walsh-parity.pdf) | 2.33 | 5.00 | 1.00 | 13 | Bound correlations for a growing set of distinct time shifts. |

Each factor runs from 1 to 5. Scores are means. The points add promise, 6 minus barrier severity, and prospect of a finish by calculation for each reviewer. Their preference votes break the four ties. These judgments guide research priorities. **No reviewer rated any construction above 2 for a finish by one calculation or choice of parameters.**

## What remains after subtracting two clocks

[Paper 13](papers/13-clock-projections.pdf) uses one flat vector and two sets of Fourier frequencies. Each frequency is an odd starting integer. Select it if the orbit completes a prescribed number of odd moves by a deadline. Negative integers and escaping positive orbits eventually pass both deadlines. All ordinary starts eventually miss both. **The difference retains exactly the positive basins of additional cycles in the limit.** [Page 4](papers/13-clock-projections.pdf#page=4) gives the two sufficient upper bounds.

[Pages 6–10](papers/13-clock-projections.pdf#page=6) adapt the harmonic amplitude from the [annular comparison in the Hodge manuscript](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L15693-L15878). We solve the common comparison for commuting projections. At fixed positive amplitude, real symmetry alone forces a cost strictly above the required half for either individual projection. [The lower bound L](papers/13-clock-projections.pdf#page=16) asks how much mass can be assigned at nearby embeddings. That lower remains open. [The trit test T](papers/13-clock-projections.pdf#page=20) would exclude extra cycles from the sign of one coefficient.

## What changes when a word closes up

[Paper 02, pages 6–16](papers/02-semigroup-multiplication.pdf#page=6) computes the rank lost on closing a chain of carries. [Pages 9–11](papers/02-semigroup-multiplication.pdf#page=9) compare scored exterior powers at three points and the incremental cost of a linear reading at each prime. The same reduced denominator determines both measurements.

With any two equations erased, the sum of the independent inputs still carries **more than $2K/5$ bits** on every positive-gap word with $K\ge2$ odd steps and $2^S>3^K$. A genuine additional cycle would leave zero bits after either equation was restored. Two denominator-five words disprove a proposed bound on this change. [Obligation C](papers/02-semigroup-multiplication.pdf#page=16) instead asks for decay of a weighted sum of repeated measurements. E would handle escape.

## A length test for every cycle

[Paper 09, pages 20–25](papers/09-inverse-histories.pdf#page=20) measures the same intervals by starting and ending integer. At each odd endpoint the intervals from its own cycle tile the test interval exactly. If the total length in every starting row also fit, the last interior term would have the same binary denominator across the cycle. That would put every odd phase within a factor of $4/3$ of the others. Any growing step between odd phases exceeds a factor of $3/2$.

The open upper bound **B** on page 24 would exclude all additional cycles. A different bound **Q** on page 25 allows up to 27 clock offsets in a row. Either suffices together with **P** for escape. The two upper bounds fail on a rational lap with denominator five.

[Paper 03, pages 14–23](papers/03-digit-addition.pdf#page=14) asks whether the carries of a proposed lap vanish at a specified binary height. It proves two limitations of monotone scores on short windows. The test **Y** ties height to period and remains open.

These additions and the cyclic algebra in Paper 02 came after the ratings above.

## What one integer can reveal about an entire cycle

[Paper 12](papers/12-inverse-clocks.pdf) counts inverse paths by total duration. At the minimum of a hypothetical cycle with $K$ odd positions, an auxiliary clock with fewer than $K$ labels recovers the addition table modulo $K$. The main path still carries the phase. [Two controls on page 4](papers/12-inverse-clocks.pdf#page=4) explain why the number of auxiliary labels alone cannot bound the rank.

The [amplified construction](papers/12-inverse-clocks.pdf#page=6) uses one endpoint test and a single sum of cumulative clocks to force a large diagonal. [Pages 18–21](papers/12-inverse-clocks.pdf#page=18) derive two ternary digits of precision per inverse step and a real estimate for the same rational determinant. Its required denominator is large. A contradictory upper bound is missing. [Page 9](papers/12-inverse-clocks.pdf#page=9) lists the three cycle tests and the separate condition for escape.

## What Paper 11 tests

[Paper 11](papers/11-basin-tensors.pdf) records time and odd departures on an entire basin. Raising its weight to a power produces the graph of addition. An extension of the ATG boundary argument to finite abelian codes keeps the graph expensive even at one bit of precision. At the chosen accuracy, the proposed arithmetic saving would also work on the ordinary loop.

The [second test on pages 14–17](papers/11-basin-tensors.pdf#page=14) retains the multiplier of a return. For each fixed odd target prime to three, the growth rate of the inverse count agrees to every algebraic order near exponent zero with the rate of the complete-residue average. The needed upper bound is at exponent $3/2$. A rational orbit through $347/5$ shows why that bound requires extra information. The [finite tree criterion](papers/11-basin-tensors.pdf#page=18) needs just one empty level per fixed target.

On [pages 19–21](papers/11-basin-tensors.pdf#page=19) a derivative of the inverse sum gives a test for **all positive cycles**. A signed sum over odd integers up to $R$ uses at most $R$ odd steps per start. It stays bounded if there are no extra cycles and grows exponentially if any extra cycle exists. Proving an upper bound of $R$ infinitely often is the open step **T**. It allows arbitrarily slow simple paths. Escape still requires **D**. See [the short review](papers/00-review.pdf#page=14).

### Additions to the first ten papers

The [review on page 13](papers/00-review.pdf#page=13) gives the intuition and the remaining gaps. The scores of 01–10 refer to the linked snapshot. The follow-up scores of 11 precede its second inverse test.

- [09, pages 16–19](papers/09-inverse-histories.pdf#page=16) stops a random inverse history at its $j$th division by three. At probability $3/4$ the normalized survival probabilities have a finite sum. **J** asks for an exponential rate along a subsequence, or a weaker rate at $5/7$. Either would exclude every extra cycle.
- [10, pages 15–21](papers/10-paired-bases.pdf#page=15) weights each integer by its worst prefix. Either **H** or **U** would give full Collatz. A complete basin of fractions with denominator five violates the proposed comparison of three classes. The second test uses an interval identity that fails on that basin.
- [03, pages 10–13](papers/03-digit-addition.pdf#page=10) proves that a potential for its signed score cannot have a continuous leading dependence on fixed congruences, logarithmic mantissa and the frequencies of binary blocks at different relative positions.

### Further results

- [Paper 09](papers/09-inverse-histories.pdf), pages 5–15, gives two sufficient bounds **C** and **L** for every extra cycle. **E** would exclude unbounded trajectories. A discount for near returns isolates one geometric series per starting integer. The remaining sum includes repetitions on the cycle itself.
- [Paper 10](papers/10-paired-bases.pdf), pages 3–5, reads one list of states in two bases of linear forms. The closed-path case of **P** applies to every cycle. Its unrestricted form would even give a logarithmic bound on total stopping time. Fixed dimension admits a bound using the Subspace Theorem. A 65-step rational loop shows how an argument that ignores denominators can fail.
- [Review, pages 3–4](papers/00-review.pdf#page=3), gives an all-cycle collision test. A random placement model has the right sign at order 22. The actual residues of rotated words are linked. Two small rational loops already produce 19 words in one nonzero residue.
- [Paper 06](papers/06-signed-substitutions.pdf), pages 13–20, uses one weight for the original graph and five additional classes of trajectories. The paths can take different numbers of steps. **H on page 20** asks for a cheaper comparison on the remaining inputs.
- [Paper 07](papers/07-return-incidence.pdf), pages 16–35, studies changes of order at an extremal cut and both time directions at every shift. The tests also apply when no initial return coding works. **Z and P on page 35** separate the residual cycle and escape questions.
- [Paper 08](papers/08-growing-repetitions.pdf) uses three divisibility bounds on one matrix of sampled states. With one or two active terms, reading enough of the prescribed growing repetitions requires an initial integer with at least a fixed fraction as many bits as the pattern, apart from constant boundary states. **W on page 21** asks for a lower bound on the least positive lift of every surviving word with high prefix counts.
- **After the eight-paper review**, [Paper 08, pages 22–28](papers/08-growing-repetitions.pdf#page=22) gives an elementary bound at both endpoints for any fixed number of active terms. It bounds the number of panels in one least period of a hypothetical extra cycle. The bound is uniform in the spacers and polynomial in the repeated length. An arbitrary lap need not have the required form.

## Start with a crossing

Follow the shortcut map from 41, recording the first value at least twice the last recorded value. Six such heights, including the starting point, are

$$
41,\quad107,\quad242,\quad593,\quad1619,\quad3644.
$$

Choose any subset and add its heights. There are 64 choices. Each new height exceeds the sum of the previous ones, so the 64 sums are distinct. The largest is 6246.

Record two residues of each sum. Modulo 128 and 81, all 64 choices remain distinguishable because the moduli are coprime and their product exceeds 6246. Modulo 4 and 3, the same choices give just 12 distinct pairs. The [crossing calculation](notes/crossings.md) explains how to read the residues from the odd steps before and after each recorded height.

This gives a concrete lower bound. With all 64 pairs distinct, the matrix whose rows indicate the observed pairs has orthonormal rows. A rank-16 approximation must incur at least 48 units of squared Frobenius error. To rule out escape by this method we would need to show that an escaping orbit forces a cheaper description of the same observations, counting all auxiliary data. That step remains open.

## Original construction notes

The ranks below refer to specific matrices obtained by grouping or fixing tensor indices. The rank of a slice, the range of a path and an arithmetic determinant measure different things.

| # | Construction | Established or proposed measurement | Where the argument stops |
|---|---|---|---|
| 1 | [Affine residues](notes/reversal-residues.md) | Exact increase in log rank after adding observations | Repeating the same congruences cannot give a further saving. |
| 2 | [Semigroup multiplication](notes/reversal-semigroup.md) | Ranks of multiplication by the same monomial in two quotients | A general comparison fails for other divisors. A proof must use additional arithmetic. |
| 3 | [Digit addition](notes/reversal-semigroup.md#4-a-common-restriction-giving-a-strict-gap-for-every-exceptional-word) | Fractions of inputs that survive after all carries are forbidden | Different slices can have different ranks. The missing comparison must constrain both. |
| 4 | [Walsh parity probes](notes/walsh.md) | Conditional limiting Gram matrix for correlations with outcome labels | An artificial stopping rule at 5 passes the same test. The strict upper bound is open. |
| 5 | [First crossings](notes/crossings.md) | Injectivity gives an error lower bound after summing over auxiliary values | No compression bound is known here for arbitrary escaping orbits. |
| 6 | [Signed path substitutions](notes/substitution-tensor.md) | A suitable signed relation increases the range or gives descent under additional conditions | No proof forces such a relation for every candidate cycle. |
| 7 | [Weighted return incidence](notes/return-incidence.md) | A determinant argument excludes cycles reducible to one occurrence by the stated two-block rules | Both choices can have three or more return lengths. |

## Reproduce the checks

Use Python 3.10 or later with its standard library. Run from the repository root with assertions enabled.

```sh
python -B checks/examples.py
python -B verify.py
```

The first command shows the first eight examples. The second runs those examples and all the finite programs below. A successful run checks specific inputs and arithmetic identities. It cannot verify the asymptotic claims or the external theorems cited by the papers.

| Program | Coverage |
|---|---|
| [Semigroup](checks/atgd_reversal_semigroup.py) | 120 short words, carry identities and controls with generalized divisors |
| [Crossings](checks/crossings.py) | Binary and ternary readouts on finite trajectory segments |
| [Substitutions](checks/atgd_substitution_tensor.py) | Graph, rational periodic paths and the five-column construction |
| [Returns](checks/atgd_return_incidence.py) | Rational interval bounds, a finite starting range and 1,024 substitution cases |
| [Paper calculations](checks/paper_cases.py) | Rank tables, signed scores, predecessor restrictions, jump bounds and the return count estimates |
| [Signed transfers](checks/signed_transfer.py) | The original 13 affine maps and their identities over the rationals |
| [Extended transfers](checks/expanded_transfer.py) | The 34-vertex graph, entrance and paired walks, and a restriction on early mergers |
| [Joint comparisons](checks/seven_transfer.py) | Five additional classes, different numbers of steps and the starting positions inside groups |
| [Return paths](checks/return_paths.py) | Exact rational clipping for the 377 cases in the simple-path argument |
| [Extremal cycles](checks/extremal_words.py) | Ordered shifts, simultaneous rearrangements, congruences and three grouped comparisons |
| [Ordered cuts](checks/ordered_cuts.py) | Shifts, binary and ternary readings, alternations, local reversals and separating families |
| [Growing repetitions](checks/growing_repetitions.py) | Negative indices, determinant bounds, twelve patterns and the three-factor obstruction |
| [Panel multipliers](checks/panel_multipliers.py) | Normalized prime orders, shared cancellation equations and recovery of a nonzero coefficient |
| [Inverse histories](checks/inverse_histories.py) | Forward and backward averages, the discount and the repeated-state term |
| [Paired bases](checks/paired_bases.py) | Products at three places, prescribed words, signed and rational returns and translated sums |
| [Cycle controls](checks/cycle_controls.py) | Entropy comparisons and exact rotations in the collision example |
| [Survival checks](checks/survival.py) | Inverse probabilities, rational bounds for the three classes, a denominator-five control and simultaneous integer intervals |
| [Basin tensors](checks/basin_tensors.py) | Concentration, dual codes, weighted inverse paths and the rational control |
| [Shifted crossing](checks/shifted_crossing.py) | Fermion fields, the integer Pascal inverse, both matrix cuts on the physical digits, and equality over the rationals and modulo two |
| [Positive bridges](checks/critical_bridges.py) | Placement on the rational grid, both ranks by three exact readings and a cycle on fifths |
| [One parity bit](checks/central_grid.py) | Weight blocks, exact durations, signed differences, the pre- and post-landing split and the denominator 31 control |
| [Interval packing](checks/annulus.py) | Exact binomial sums, variable times, odd endpoint addresses and a rational lap |
| [Carry windows](checks/vertical.py) | Finite lift identities, tests at a single height and samples from a real parameter |
| [Cyclic algebra](checks/cyclic_algebra.py) | Ranks after closing the word, coefficient identities and commuting substitutions |
| [Erased readings](checks/erased_readings.py) | Finite part of the uniform estimate, minors on small words and the two rational controls |
| [Inverse clocks](checks/inverse_clocks.py) | Both controls, the diagonal on repeated turns, clock matrices, local ranks and the weighted transfer |
| [Fourier clock projections](checks/angular_trace.py) | Binary labels, coset multiplicities, conjugate scalings, one-sided intervals and the positive controls on fifths |

To rebuild the thirteen papers and the review, run `python -B papers/build.py` with pdfLaTeX installed. The [paper index](papers/README.md#reproduction) lists the dependencies and the check-only option.

## Sources and scope

These notes come from the [Principia Collatz campaign](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5), in the research collections `atg-delta` and `atg-dec21`. The two constructions in the semigroup note share an arithmetic setup. The crossing checker is extracted from the campaign's combined checker. The examples and replay command are specific to this collection.

References to campaign notes by filename identify related work outside this snapshot. Some Principia links require project access. See the [earlier Hankel and arithmetic tensor investigations](https://github.com/antoshashakov/collatz-atg) for background. The [affine residue note](notes/reversal-residues.md) links to the RH and BSD manuscript sections that inspired the comparisons.
