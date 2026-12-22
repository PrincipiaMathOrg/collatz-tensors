# Collatz tensors

Eight arithmetic constructions for the Collatz conjecture. Each has a [standalone LaTeX paper](papers/), a compiled PDF and an [executable example](checks/examples.py). The [paper index](papers/README.md) lists exactly which statements in each paper would imply full Collatz.

**22 December 2026 · Open problem.** Neither unbounded orbits nor nontrivial cycles have been excluded. The papers separate proved implications, external inputs, finite evidence and open obligations. These arguments have no Lean certification here.

## Three reviews of the eight constructions

Read the [comparative review](papers/00-review.pdf), [individual scores](papers/README.md#how-the-ranking-was-made) or [raw data](papers/ratings.csv). Three Astra reviewers assessed all eight methods. **Signed path substitutions** ranks first. It produces a positive integer of smaller weight in several classes. The unresolved question is how to transfer failure to a cheaper start in all remaining cases.

| Rank | Paper | Promise ↑ | Barriers ↓ | Calculation ↑ | Points | One route to full Collatz |
|---:|---|---:|---:|---:|---:|---|
| 1 | [06 · Signed path substitutions](papers/06-signed-substitutions.pdf) | 4.00 | 4.00 | 2.00 | 24 | Force a transfer or compare odd counts with a start of lower weight. |
| 2 | [05 · First crossings](papers/05-first-crossings.pdf) | 3.33 | 4.00 | 2.00 | 22 | Rule out infinite paths of admissible jumps with the exact numerator. |
| 3 | [07 · Weighted return incidence](papers/07-return-incidence.pdf) | 3.67 | 4.33 | 1.67 | 21 | Exclude the remaining circular words and force structure on simple paths. |
| 4 | [03 · Digit addition](papers/03-digit-addition.pdf) | 3.33 | 4.67 | 2.00 | 20 | Build an injection with all auxiliary data charged, or bound a signed score. |
| 5 | [08 · Growing repetitions](papers/08-growing-repetitions.pdf) | 3.67 | 4.67 | 1.33 | 19 | Prove that surviving words with high odd counts have no small initial lift. |
| 6 | [02 · Semigroup multiplication](papers/02-semigroup-multiplication.pdf) | 2.67 | 4.67 | 1.67 | 17 | Bound the signed average of the rank score on actual odd trajectories. |
| 7 | [01 · Affine residues](papers/01-affine-residues.pdf) | 2.67 | 4.67 | 1.33 | 16 | Cover each dyadic interval by meetings with smaller positive starts. |
| 8 | [04 · Walsh parity probes](papers/04-walsh-parity.pdf) | 2.67 | 5.00 | 1.67 | 16 | Bound correlations for a growing set of distinct time shifts. |

Each factor runs from 1 to 5. The columns show means. Points sum promise, 6 minus barrier severity, and the prospect of completion by one calculation across the three reviewers. The reviewers’ preferences break the 16-point tie by two votes to one. These judgments guide research priorities. **No reviewer gave any method more than 2 out of 5 for a finish by one calculation or parameter choice.**

The [reviewed papers](https://github.com/PrincipiaMathOrg/collatz-tensors/tree/a8dc0717b4bd18efabf939693b547154f01e8220/papers) include the new Hankel argument. All three reviewers placed 08 in their personal top three. Its structural barrier and low calculation score put it fifth by equal weighting. Paper 06 leads for any strictly positive weighting of the three mean scores.

### Recent results

- [Paper 06](papers/06-signed-substitutions.pdf), pages 13–20, uses one weight for the original graph and five additional classes of trajectories. The paths can take different numbers of steps. **H on page 20** asks for a cheaper comparison on the remaining inputs.
- [Paper 07](papers/07-return-incidence.pdf), pages 16–35, studies changes of order at an extremal cut and both time directions at every shift. The tests also apply when no initial return coding works. **Z and P on page 35** separate the residual cycle and escape questions.
- [Paper 08](papers/08-growing-repetitions.pdf) uses three divisibility bounds on one matrix of sampled states. With one or two active terms, reading enough of the prescribed growing repetitions requires an initial integer with at least a fixed fraction as many bits as the pattern, apart from constant boundary states. **W on page 21** asks for a lower bound on the least positive lift of every surviving word with high prefix counts.
- **After the review**, [Paper 08, pages 22–28](papers/08-growing-repetitions.pdf#page=22) gives an elementary bound at both endpoints for any fixed number of active terms. It bounds the number of panels in one least period of a hypothetical extra cycle. The bound is uniform in the spacers and polynomial in the repeated length. An arbitrary lap need not have the required form.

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

The first command shows all eight examples. The second also runs the twelve finite check programs below. A successful run checks specific inputs and arithmetic identities. It cannot verify the asymptotic claims or the external theorems cited by the papers.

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

To rebuild all nine PDFs, run `python -B papers/build.py` with pdfLaTeX installed. The [paper index](papers/README.md#reproduction) lists the dependencies and the check-only option.

## Sources and scope

These notes come from the [Principia Collatz campaign](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5), in the research collections `atg-delta` and `atg-dec21`. The two constructions in the semigroup note share an arithmetic setup. The crossing checker is extracted from the campaign's combined checker. The examples and replay command are specific to this collection.

References to campaign notes by filename identify related work outside this snapshot. Some Principia links require project access. See the [earlier Hankel and arithmetic tensor investigations](https://github.com/antoshashakov/collatz-atg) for background. The [affine residue note](notes/reversal-residues.md) links to the RH and BSD manuscript sections that inspired the comparisons.
