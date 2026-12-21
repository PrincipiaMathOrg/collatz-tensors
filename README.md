# Collatz tensors

Seven ways to measure how much information a Collatz trajectory carries. Each construction comes with a small [executable example](checks/examples.py). Six research notes give the mathematical arguments, assumptions and open questions.

**Research snapshot, 21 December 2026.** Both the exclusion of divergent orbits and the exclusion of nontrivial cycles remain open. These are working papers with finite checks. The repository contains no Lean certification of these arguments.

## Start with a crossing

Follow the shortcut map from 41, recording the first value at least twice the last recorded value. Six such heights, including the starting point, are

$$
41,\quad107,\quad242,\quad593,\quad1619,\quad3644.
$$

Choose any subset and add its heights. There are 64 choices. Each new height exceeds the sum of the previous ones, so the 64 sums are distinct. The largest is 6246.

Record two residues of each sum. Modulo 128 and 81, all 64 choices remain distinguishable because the moduli are coprime and their product exceeds 6246. Modulo 4 and 3, the same choices give just 12 distinct pairs. The [crossing calculation](notes/crossings.md) explains how to read the residues from the odd steps before and after each recorded height.

This gives a concrete lower bound. With all 64 pairs distinct, the matrix whose rows indicate the observed pairs has orthonormal rows. A rank-16 approximation must incur at least 48 units of squared Frobenius error. To rule out escape by this method we would need to show that an escaping orbit forces a cheaper description of the same observations, counting all auxiliary data. That step remains open.

## Construction guide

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

The first command shows all seven examples. The second also runs the four finite check programs below. A successful run checks specific inputs and arithmetic identities. It cannot verify the asymptotic claims or the external theorems cited by the papers.

| Program | Coverage |
|---|---|
| [Semigroup](checks/atgd_reversal_semigroup.py) | 120 short words, carry identities and controls with generalized divisors |
| [Crossings](checks/crossings.py) | Binary and ternary readouts on finite trajectory segments |
| [Substitutions](checks/atgd_substitution_tensor.py) | Graph, rational periodic paths and the five-column construction |
| [Returns](checks/atgd_return_incidence.py) | Rational interval bounds, a finite starting range and 1,024 substitution cases |

## Sources and scope

These notes come from the [Principia Collatz campaign](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5), in the research collections `atg-delta` and `atg-dec21`. The two constructions in the semigroup note share an arithmetic setup. The crossing checker is extracted from the campaign's combined checker. The examples and replay command are specific to this collection.

References to campaign notes by filename identify related work outside this snapshot. Some Principia links require project access. See the [earlier Hankel and arithmetic tensor investigations](https://github.com/antoshashakov/collatz-atg) for background. The [affine residue note](notes/reversal-residues.md) links to the RH and BSD manuscript sections that inspired the comparisons.
