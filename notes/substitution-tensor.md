# Signed path tensors under arbitrary two-block substitutions

21 December 2026. Paper results for the cycle step. [Exact checks](../checks/atgd_substitution_tensor.py). The finite assertions about words below do not purport to give integer Collatz cycles.

An auxiliary binary word can be chosen **after** seeing the candidate cycle, by treating two different stretches as letters. Its signed relation can be applied to the whole physical path even if the letters have different lengths and odd counts. This gives two comparisons.

* At fixed counts on an extra cycle, the range of the centered cumulative odd count has a maximum. Every nonconstant projected multiplier increases this range strictly. The same maximum therefore rules out all such moves at once. The maximum over primitive words suffices under a mild additional condition.
* A particular five-column relation gives a **smaller minimum** under the independent inequalities $AB<1<AB^2$ for the two block slopes A,B and a check at the boundary. This addresses the numerical minimum without assuming it maximizes the range. It handles exponentially many critical-slope candidate words on which no two translates can even have positive output gaps.

The two-translate case and its minimum/variance distinction are in translated covers (campaign note `translated-covers.md`), building on the clocks (campaign note `CLOCK_SELECTORS.md`) and combining rotations (campaign note `TWO_SPANS.md`). A new aspect here is that the auxiliary shifts can be chosen before applying **any** binary substitution. This lets a short certificate recognize words invisible to the two-translate test in either physical order.

## 1. The incidence tensor

Take a binary word e of period n with m ones. Extend over the integers, with $J_0=0$, $J_{t+1}=J_t+e_t$. The path has vertices $(t,J_t)$ and period vector $(n,m)$. Take finitely many translations $(h_i,p_i)$ with signed integer coefficients $c_i$ summing to 1. The test is the Laurent polynomial identity at every t
$$
       \sum_i c_i z^{J_{t+h_i}-p_i}=z^{J'_t},\qquad
             J'_{t+1}-J'_t=e'_t\in\{0,1\}.                              \tag{1}
$$
There is no normalization requirement on $J'_0$. Necessarily $J'_{t+n}=J'_t+m$ and $e'_t=\sum_i c_i e_{t+h_i}$ by differentiation at 1. The array with entries $1_{J_t=j,\ e_t=b}$ has coordinates time, height and departing symbol. Its signed sum of translates is the **entire** corresponding array for the primed path. Indeed subtract (1) at $t+1$ from (1) at t and cancel $1-z$ to isolate departures of symbol 1. Subtract these from the vertex array to isolate symbol 0. This additional identity is what permits substitution.

### Arbitrary blocks

Replace the letters 0,1 by any finite nonempty shortcut bit words $B_0,B_1$, of lengths $s_0,s_1$ and odd counts $k_0,k_1$. Define
$$
   M(t,j)=(s_0t+(s_1-s_0)j,\ k_0t+(k_1-k_0)j),\qquad
   (S,K)=M(n,m),\quad (u_i,v_i)=M(h_i,p_i).
$$
Put $\Delta=s_0 k_1-k_0s_1$. The physical paths have the images of the auxiliary vertices as boundaries. Place the copy of a block at its departure vertex and include all shortcut vertices up to but excluding its endpoint. Time is strictly increasing on both paths, even when M is singular on the plane. For the output use time and height origins given by $M(0,J'_0)$ at its index-zero boundary.

Replacing each departure in the tensor by that translated finite block is additive and takes the translations $(h_i,p_i)$ to $(u_i,v_i)$. It therefore preserves (1) with the new times and heights. More explicitly each translated input block starts at $M(t+h_i,J_{t+h_i})-M(h_i,p_i)$. The signed sum of the starts with their symbols agrees with the primed starts by the tensor identity, so the same is true after expanding each block. All sums at a given physical time are finite. This proves the lifting assertion with no assumption on injectivity or on the uniqueness of the parsing.

### Arithmetic evaluation

Let H and $H'$ denote the physical heights, and $b_t=H_{t+1}-H_t$. Assume the input is a genuine extra cycle $2X_{t+1}=3^{b_t}X_t+b_t$. Necessarily $3^K<2^S<4^K$ by the product of the steps at the odd states. Put $U_t=3^{-H_t}X_t$. The recurrence is
$$
                  2U_{t+1}=U_t+(3^{-H_t}-3^{-H_{t+1}})/2.
$$
Evaluate the lifted identity at $z=1/3$. The transformed array gives the actual solution
$$
                 X'_t=3^{H'_t}\sum_i c_i3^{v_i} U_{t+u_i}.                \tag{2}
$$
It is periodic and satisfies the primed shortcut recurrence. Its denominator is supported at 3, but by the period equation also divides $2^S-3^K$. The latter is prime to 3. Thus the solution is integral. Its positivity follows from the positive numerator over this positive period determinant. The recurrence forces the prescribed parities. It is still extra since $S<2K$.

### Geometric evaluation

Take the physical displacement $R_t=SH_t-Kt$ and histogram $A(z)=\sum_{0\le t<S} z^{R_t}$. Define
$$
             \alpha_i=K u_i-S v_i=\Delta(mh_i-np_i),\qquad
             P(z)=\sum_i c_i z^{\alpha_i}.
$$
At each physical time the lifted relation gives
$$
         z^{R'_t}=\sum_i c_i z^{\alpha_i} z^{R_{t+u_i}},
         \qquad A'(z)=P(z) A(z).                                         \tag{3}
$$
After combining like exponents and removing zeros, let width be the difference between highest and lowest exponent. Since Laurent polynomials over the integers have no zero divisors and extremal terms multiply, the range of R increases **exactly** by the width of P. This test only requires P to have at least two terms. The change in variance is
$$
           \sum_i c_i \alpha_i^2-\left(\sum_i c_i \alpha_i\right)^2
$$
by taking moments in (3). A common change of height origin adjusts neither statistic.

Among integer extra cycles with fixed S,K allowing repetitions, choose one of maximal range. There are finitely many words and each has at most one real periodic orbit. The same extremal witness forbids **all** relations with positive width, under any choice of blocks, cuts and translations. With $\Delta=0$ one gets $P=1$, a control showing why the two block-count directions matter. Equations (2) and (3) are the two evaluations of the same auxiliary tensor. The unresolved step is to force a suitable relation on a genuine extremal lap, or to use its absence arithmetically.

### Primitive-period condition

Use an indeterminate z and the vector $(z^{R_t})_t$. In (3) the operator is $\sum_i c_i z^{\alpha_i} T^{u_i}$ on S-periodic vectors over $\mathbb Q(z)$, T the cyclic shift. If a single translate occurs at the largest exponent with nonzero coefficient, the leading coefficient matrix is a nonzero scalar times a permutation. Therefore the determinant has nonzero leading term. The same works at the smallest exponent or whenever the corresponding coefficient matrix is invertible. No unit coefficient is needed. An invertible operator commuting with T preserves the set of periods of the vector in both directions. The periods of R are exactly those of its bits, since a bit period d implies $H_{t+d}-H_t=dK/S$. The periods of the bits are also the periods of the actual states by uniqueness of the periodic solution. Thus the maximization can be done among primitive laps when testing such operators.

## 2. Five columns

Choose positive columns at $(0,0),\pm(1,1)$ and negative columns at $\pm(3,2)$, all of magnitude one. At a seven-bit window $a b c d e f g$ centered at d, the tests are
$$
  \{2-a-b-c,\ d+e+f-2\}\ \subseteq_{\rm multiset}\ \{0,1-c,d-1\},
       \qquad c+d+e-a-g\in\{0,1\}.                                      \tag{4}
$$
The first is precisely the cancellation in (1). The residual height is $J'_t=J_t+a+b-e-f$ and its difference is the second expression. We can impose no 00 as an extra guard. In fact pruning the seven-bit graph in §3 gives it for free on periodic words.

At $1/2<m/n<3/4$ and $\Delta\ne0$ the outer exponents in (3) are $\pm|\Delta|(n-m)$, unique. The range gain is $2|\Delta|(n-m)$, and the variance gain is $2\Delta^2(2m-n)(3n-4m)>0$. This preserves primitive counts. For the unsubstituted auxiliary bits the rules are closely related to Theorem A of the rotations paper (campaign note `TWO_SPANS.md`). It is their application through arbitrary substitutions that matters here.

### A smaller periodic point at the numerical minimum

Let the input maps on the block boundaries be
$$
                0:\ x\mapsto A x+a,\qquad 1:\ x\mapsto B x+b,
$$
where $A=3^{k_0}/2^{s_0}$ and $B=3^{k_1}/2^{s_1}$, $a,b\ge0$ and at least one is positive. Suppose a genuine extra cycle has a parsing satisfying (4) and no 00, and has its numerical minimum x at a block boundary indexed by 0, so $x=x_0$. Assume
$$
                  P=AB<1<PB,\qquad x>\frac{a+A b}{1-P}.                 \tag{5}
$$
Then it has a partner with a **strictly smaller periodic point** at the same counts. In particular a least extra periodic minimum cannot satisfy these hypotheses. Here P is a scalar, distinct from the Laurent polynomial in §1.

Indeed the next symbol is 1 because a 0 would strictly decrease at x. This follows from $A<P<1$ and the threshold. The previous symbol cannot be 1 as $B>1$. Hence no 00 forces the two symbols before x to be 10. A 110 ending at x is impossible since its slope $PB$ exceeds one. The next two symbols are 11 since 10 would strictly decrease at x. Thus the necessary local input is
$$
                               1010\mid 11.
$$

For the output at auxiliary boundary t, formula (2) has the equivalent block form, with $Q=B/A$,
$$
             y_t=\sum_i c_i Q^{J'_t-J_{t+h_i}+p_i} x_{t+h_i}.             \tag{6}
$$
To verify (6) directly, divide $x_t$ by $A^t Q^{J_t}$. The normalized step adds the relevant intercept a or b divided by $A^{t+1}Q^{J_{t+1}}$. Taking the translated sums with weights $c_i A^{h_i}Q^{p_i}$ gives the primed step by the **symbol** identity in §1 evaluated at $1/Q$. Undo the normalization at $(t,J'_t)$ to obtain (6). This is periodic, so by uniqueness it coincides with the output at the corresponding physical boundary. In particular it is positive and integral even if Q involves both 2 and 3 in its reduced expression.

At $t=-1$ the six symbols in (6) are 101011, giving
$$
          y_{-1}=x+\frac{x_{-1}+x_{-2}-x_{-4}-x_2}{Q}.
$$
There is a short direct comparison. From $x_2=B^2x+(B+1)b$ and $x_{-1}=(x-a)/A$ we get $x_2>x_{-1}$ since $AB^2>1$. Also $x_{-4}>x_{-2}$ by applying the inverse of the contracting map 10 twice above its fixed point. Therefore $0<y_{-1}<x$. This is a direct comparison of four actual rotations. In a one-sided problem $x_{-4}$ may have a denominator supported at 3, so this particular descent requires the specified history.

### Example on unequal lengths

Take $0\mapsto2222$ and $1\mapsto1121$ in **odd gaps**. The shortcut words are 10101010 and 11101. Their maps are
$$
           \frac{81x+175}{256},\qquad \frac{81x+73}{32}.
$$
Thus $P=6561/8192$, $PB=531441/262144$, and the threshold is $11513/1631<8$. All odd starts below 8 terminate. At a cycle minimum the current gap is 1 and the previous pair cannot be 12 or end in 1. These facts place it at the start of a 1121 block following 2222. Hence (5) suffices at the actual minimum. As an exact check the output is
$$
            y_{-1}=\frac{195841451807x-353748584825}{352638738432}.
$$
Whenever both letters occur with density of 1 greater than one half, the word has adjacent 1-blocks and also a join 01. The run lengths of the gap 1 vary, including a run of three across adjacent 1-blocks. The even spacing between their last and next even shortcut inputs is 5. Consequently neither the constant one-run argument of block multipliers (campaign note `block-multipliers.md`) nor the even-spacing alphabet of Theorem A applies.

## 3. Words missed by every pair on the physical clock

There are exponentially many auxiliary necklaces satisfying (4) whose images under $0\mapsto2222,\ 1\mapsto1121$ have **coprime counts**, $S/K\to\log_2 3$ from above and *no pair* of proper odd shifts with positive new gaps. Thus no proper pair passes the two-translate test in any of its three orders (campaign note `translated-covers.md#3a-the-two-departure-orders`). This is a coverage statement on candidate words, not an assertion that any of them is an integer cycle.

Use the following property on a length-n auxiliary word with $m>n/2$.
$$
 \text{For all } r,s\ne0\bmod n,\ \exists j\quad
                  e_j=0,\quad e_{j+r}=e_{j+s}=1.                         \tag{7}
$$
Equal shifts are allowed. At physical odd dates
$$
                g_{4j+i}=2-e_j\quad(i=0,1,3),\qquad g_{4j+2}=2 .
$$
Consider any two nonzero shifts $h,k\bmod 4n$. If neither is divisible by four, use position $4j+2$. Both shifted positions sample a variable slot. By density greater than half one can choose j so both samples are 1 in e. The new gap $g_{4j+2+h}+g_{4j+2+k}-g_{4j+2}$ is zero. If $h=4r$, choose a slot $i\in\{0,1,3\}$ such that $i+k$ is again variable and lies in a different block. This is possible for $0<k<4n$. For $k=1,2,3$ use slot 3,3,1 respectively. For the corresponding negative shifts reverse these pairs. For $4\le k\le4n-4$ every slot crosses a block boundary and at most one goes to slot 2. Now (7) gives a zero new gap again, with $s=\lfloor(i+k)/4\rfloor$. A translated column of shift zero in the odd order would have constant deviation, so either it coincides with the original or the other does. Such a move is improper. This proves the claim.

### Existence and exact ratio

Take the directed graph of length-six strings, with an edge for each seven-bit extension satisfying (4), deleting dead ends in both directions. Label each vertex by its fourth bit. The following finite facts are used. They can be checked by the [short integer script](../checks/atgd_substitution_tensor.py).

* The pruned graph has 13 vertices, avoids 00 and admits paths of length 23 between any ordered pair. Hence any length at least 23 is possible.
* For each $1\le d,f\le23$ all of 011,101,110 occur along some walk at times $0,d,d+f$. By the preceding fact this works with arbitrary positive separations, reducing each to at most 23. Single letters and pairs needed below are also possible.
* There are closed walks of (length, number of ones) $(2,1),(4,3),(7,4)$, for example with labels 10, 1011, 1011010. A length-N walk here emits the N departing vertex labels.

Put $p=(8-4\log_2 3)/3\in(1/2,3/4)$ by integer powers. Between any fixed endpoints, all sufficiently large lengths L and integer weights $pL+O(1)$ are attainable, uniformly for any fixed discrepancy bound. Indeed connect through the three displayed walks by connectors of length 23 each. The target after subtracting the connectors lies in the interior of the cone of the three vectors, with positive real coefficients all of order L. Round the coefficient of $(4,3)$ and solve on the two others, which have determinant 1. This changes the other coefficients by a bounded amount and gives nonnegative integers.

Fix a common endpoint and a sufficiently large **constant** N. In a loop of any length $N\le L\le 2N$ based there, of any integer weight within 2 of $pL$, one can prescribe up to three distinct positions at distance at least 46 from the ends with one zero and up to two ones. In fact use the walk fact to choose vertices with those labels linked across the short intervening distances. On each sufficiently long interval use the preceding filling property to within 1 of the target density, and leave shorter intervals at any admissible filling. The total error is bounded by a constant independent of N. Correct the whole error on the longest of the at most four intervals, whose length is at least $L/4$. The stated filling property with this larger fixed discrepancy applies there. More precisely first fix the threshold for discrepancy 1 and use it to bound all short errors, then choose N large enough for the resulting correction. The same construction allows either letter at a single interior site. Thus each block has at least two choices.

For large primes $n>3$, take m the greatest odd integer below $pn$. Split n into lengths N with one final length between N and $2N$. Assign counts within 2 of p times each length summing to m by rounding. Independently choose each loop uniformly with those parameters. For fixed nonzero $r,s\bmod n$, all but at most $3\cdot 92$ times the number of blocks among the n choices of j have all three sites in the interiors. With N large this leaves a positive fraction. Greedily keep trials using mutually disjoint sets of blocks. Each selected trial excludes at most $18N$ possible starts since it involves at most three blocks and each has at most $2N$ positions. Hence there are $\gg n/N$ independent trials. For each, the prescribed labels in (7) have probability bounded below by a positive constant depending only on N, by the loop construction and the finite number of walks. Repeated sites when $r=s$ require only one label there. A union bound over fewer than $n^2$ pairs now proves (7) with probability tending to one. The product is uniform on at least two choices per block and the emitted bits determine the walk, so there are exponentially many words.

Here $K=4n,\ S=8n-3m$. These are coprime by primality and oddness, $S/K>\log_2 3$ and $S/K\to\log_2 3$. The block code is injective with an aligned starting date since every block contains exactly four odd dates and has a distinct gap string. Quotienting by cyclic shifts loses at most S choices. Coprimality guarantees primitivity.

One exact sample in the verifier has $n=82,\ m=45,\ S=521,\ K=328$ and original range 3169, with new range 4057, a gain $2\cdot12\cdot37=888$. It has no pair of proper physical odd shifts giving a positive gap word. The prime assumption was used only for the infinite existence proof.

## 4. What the two costs say

The input supplies a representation of the **whole** primed state sequence by fixed translated columns with coefficients in $\mathbb Z[1/3]$ after the height normalization. The return determinant removes the denominator. Independently, the same columns project to a range increase in (3), or yield the strict comparison of §2. These estimates conflict at their respective extrema. The incentive to use an auxiliary rather than physical clock is captured by (7). The decisive missing step is a reason, using the arithmetic of a genuine cycle, that it admits a relation not ruled out by the extremal comparison. An arbitrary binary word need not do so. In particular a word of K consecutive ones then $S-K$ consecutive zeros has maximal range $K(S-K)$ even among all words. The bound follows by summing only the positive increments. A universal geometric assertion without an extra hypothesis would fail on this control.
