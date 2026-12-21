# A weighted incidence determinant excludes recursively binary returns

21 December 2026. Paper theorem for **individual** cycles. There is no choice of extremal cycle. The proof uses one published real logarithm bound and a small exact integer check. [Verifier](../checks/atgd_return_incidence.py). No new Lean work or claim on the official comparator.

## 1. A necessary branching event in every extra cycle

Use the shortcut $T(2u)=u,\ T(2u+1)=3u+2$. Its word has one bit per departure, 1 for odd. Use a primitive positive cycle (one least lap). On any circular two-letter word do the following.

* If one letter occurs just once, stop at a singleton.
* Otherwise choose **either** letter A, write B for the other, and record the numbers of B's strictly between successive A's. The numbers include zeros.
* If there are exactly two distinct numbers $a<b$, regard the return blocks $AB^a$ and $AB^b$ as two new letters. Continue on that circular word. If there are at least three numbers the proposed step fails.

**Theorem.** On an extra positive cycle, no sequence of successful choices leads to a singleton. In particular, every such cycle has a two-letter coding by return blocks, reachable in this manner, where *both* choices have at least three distinct return lengths. Starting with the original bits is allowed. The same applies starting with the odd gaps if there are just two different ones, by making the odd departure the first chosen letter.

The assertion is for all periods, with no restriction on the gcd of the counts, no bound on a or b and no requirement to follow a rarer letter. The family excluded contains all words generated from a singleton among two symbols by iterating these substitutions in any orientations. One distinct return length would give an exact power in the physical word and cannot occur when A occurs at least twice. Each successful substitution reduces the number of letters, so the process terminates. Every extra cycle has both shortcut bits, because all halvings or all odd increases cannot return.

For example identifying the two odd gaps 1 and 2 with two symbols, the repeating pattern consisting of any number of copies of $1\,2^a$ and exactly one copy of $1\,2^b$ is excluded for all $0\le a<b$, and likewise interchanging either role. One can replace each of those first-level symbols by arbitrary successive pairs of the permitted form, without a bound on the depth. The theorem does not assert that every possible word permits the reduction. A seed with three spacings for each letter remains an actual obstruction to this argument.

## 2. The incidence matrix with two measurements

Let $X_t$ denote the physical states in the primitive lap, $e_t$ the bits, S the shortcut period, K the number of ones, and $J_t$ their cumulative count before t with $J_0=0$. Set
$$
 \gamma=\log_2 3,\qquad D=2^S-3^K,\qquad \delta=D/2^S.
$$
On an extra positive cycle $3^K<2^S<4^K$ by multiplying the exact growth factors. Thus $D>0$, coprime to 6. Work modulo D with units at 2 and 3, using
$$
             w_t=2^t3^{-J_t},\qquad w_{t+S}=w_t .
$$
A change of cut multiplies all aligned weights by a common unit. For a binary block U put $s_U=|U|,\ k_U=\#1$ and $r_U=2^{s_U}/3^{k_U}$. Its effect on the weights is multiplication by $r_U$.

Initially the weight sums over the letters 1 and 0 separately vanish modulo D. Indeed
$$
           w_{t+1}X_{t+1}-w_t X_t=e_t w_t/3,
$$
so the odd sum vanishes by telescoping. Also $\sum_t(w_{t+1}-w_t)=0$ gives the even sum minus one third of the odd sum. This uses the affine and homogeneous equations on exactly the same dates.

At a later stage let A and B also denote the physical blocks represented by the two current symbols. Write $V_A,V_B$ for the sums of $w_t$ over the **starts** of their occurrences. A step $C=AB^a,\ F=AB^b$ gives
$$
  \begin{pmatrix}V_A\\V_B\end{pmatrix}
  =
  \underbrace{\begin{pmatrix}
   1&1\\
   r_A[a]_{r_B}&r_A[b]_{r_B}
  \end{pmatrix}}_{M}
  \begin{pmatrix}V_C\\V_F\end{pmatrix},\qquad
     [a]_r=1+r+\cdots+r^{a-1},\quad [0]_r=0 .
$$
This is the incidence tensor of occurrences, contracting the positions inside each block against their exact arithmetic weights. It is important to retain **both** rows. With $d=b-a$ the determinant is $r_A r_B^a[d]_{r_B}$. Hence the only possible loss is the positive integer
$$
             G(B,d)=\sum_{j=0}^{d-1}2^{j s_B}3^{(d-1-j)k_B}.              \tag{1}
$$
This is 1 for consecutive lengths. If the process reaches a singleton, one of the last two coordinates is a unit modulo D. Applying the adjugate of the product (including any swaps of the two labels) proves
$$
                            D\ \bigm|\ \prod_i G(B_i,d_i).                \tag{2}
$$
The determinant is consumed only once, including repeated prime factors. In fact for a rational lap with reduced denominator c the same argument gives $D/c\mid\prod G$, since the initial sums vanish modulo $D/c$. Here c is the common denominator, dividing D and prime to 6 by the periodic formula and its rotations.

This already gives an exact obstruction for any specified chain. The rest of the proof shows (2) is always too expensive on an extra integer cycle, using the very blocks that created its factors.

## 3. Charging all the early factors to one repeated block

Write
$$
        H(U)=\max(s_U,\gamma k_U),\qquad
        L(U)=\min((\gamma-1)k_U,\ s_U-k_U).
$$
Then $H(U)+L(U)=s_U+(\gamma-1)k_U$. By (1)
$$
           \log_2 G(B,d)\le (d-1)H(B)+\log_2 d.                           \tag{3}
$$
The ordinary incidence matrices $\bigl(\begin{smallmatrix}1&1\\a&b\end{smallmatrix}\bigr)$ have determinant d. The total product of the d's is the absolute determinant of the last two physical count columns (number of zeros, number of ones). It is at most $S^2$, since both blocks occur. Thus all the $\log_2 d$ terms cost at most $2\log_2 S$.

If every $d=1$ or there were no steps, (2) would give $D=1$. For the estimates one can also handle this case by omitting all positive charges in (3). Otherwise let j be the **last** step with $d_j\ge2$. The letters A,B just before j both occur at least twice. Indeed $AB^a$ and $AB^b$ each occur, and $b\ge2$. Of the preceding pair choose W equal to the longer block, or either letter if j is the first step. In particular W has two disjoint copies and
$$
                      H(W)\le S/2,
$$
since $2s_W\le S$, $2k_W\le K$, and $\gamma K<S$.

All the terms before j obey
$$
              \sum_{i<j}(d_i-1)H(B_i)\le H(W)+L(W).                       \tag{4}
$$
For the proof, let $F(U)=s_U+(\gamma-1)k_U$, a nonnegative additive block cost dominating H. In a step, the maximum of F on the new pair is $F(A)+bF(B)$. Subtracting the preceding maximum leaves at least $(d-1)F(B)$. If any step has been made, the longer member of its output pair also maximizes F. Telescoping proves (4) including the empty prefix.

## 4. The final factor and the real height of the same word

The last expensive factor involves an actual consecutive power $B^d$ of the physical B at step j, where $d=d_j$. Put $s=s_B,\ k=k_B$. Let $Z_0,\ldots,Z_d$ be the states at its block boundaries. The map from one to the next is the same affine map of slope $3^k/2^s$. Consequently
$$
         2^{(d-1)s}(Z_d-Z_{d-1})=3^{(d-1)k}(Z_1-Z_0).
$$
The differences are nonzero by primitivity and $0<s<S$. Their absolute values are less than $X_{\max}=\max X_t$. Coprimality forces
$$
                       (d-1)H(B)<\log_2 X_{\max}.                         \tag{5}
$$
This uses the **integer states**, in contrast to (4).

Let $m=\min X_t$. Follow the cyclic arc from this minimum to the maximum. The homogeneous contribution to $\log_2(X_{\max}/m)$ gives $\gamma-1$ at each 1 and $-1$ at each 0. Relative to the bound $(\gamma-1)K$, the loss is the number of included zeros plus $\gamma-1$ times the number of omitted ones.

**The repetition in (4) forces a loss of at least $L(W)$.** An entirely included copy pays its zeros. An entirely omitted copy loses its ones. If both copies are partial, the arc meets them in a prefix and a suffix, since it has just two cut points. View these pieces on the same prototype W. If their union covers W, they include at least one copy's worth of zeros. Otherwise they are disjoint on the prototype and include at most one copy's worth of ones. Both alternatives give the claimed loss.

The total additive correction on the arc is bounded by the full-lap correction $\sum_{e_t=1}\log_2(1+1/(3X_t))=S-\gamma K$. Hence
$$
                   \log_2 X_{\max}\le \log_2 m+S-K-L(W).                 \tag{6}
$$
Combining (2)–(6) cancels the entire $L(W)$ term and gives
$$
                  S+\log_2\delta
              \le 2\log_2 S+S/2+\log_2 m+S-K .                           \tag{7}
$$
If there was no expensive step this weaker inequality holds as well from $\log_2 D=0$. Since
$$
       \delta=1-\prod_{e_t=1}\left(1-\frac1{3X_t+1}\right)
                      \le K/(3m),
$$
a necessary condition is
$$
              K-S/2 \ \le\ 3\log_2 S-2\log_2\delta.                       \tag{8}
$$
The left hand side is linear. Indeed $m\ge7$ by the small base, so $2^S\le(3+1/7)^K<2^{5K/3}$ by cubing. Thus $K-S/2>S/10$ and $2K-S>K/3$.

## 5. An effective cutoff and the finite residue

Apply the real case of Matveev's estimate as stated in [Bugeaud, Mignotte and Siksek, Theorem 9.4, p. 16](https://arxiv.org/pdf/math/0403046#page=16). Take field $\mathbb Q$, two bases 2 and 3 with exponents $-S,K$, respectively, modified bounds $\ln 2,\ln 3$, and maximum exponent S. The product minus 1 is $-\delta\ne0$. Dividing the natural log bound by $\ln 2$ gives
$$
 -\log_2\delta < 1.4\cdot30^5\cdot2^{4.5}(\ln3)(1+\ln S)
              < 2\cdot 10^9(1+\log_2 S).
$$
For $S\ge2^{50}$ the right side of (8) is below $5\cdot10^9(1+\log_2 S)< S/10$. Check the latter at $2^{50}$ and use monotonicity of $(1+\log_2 S)/S$ thereafter.

For smaller S use
$$
 \frac cd=\frac{766512153894657}{483615324366283}<\gamma
 <\frac ab-2^{-110},\qquad
 \frac ab=\frac{9115015689657667}{5750934602875680}.
$$
The [verifier](../checks/atgd_return_incidence.py) checks these inequalities by rational intervals. For $t=2,3$, use $z=(t-1)/(t+1)$ and $2\sum_{j=0}^{99}z^{2j+1}/(2j+1)$ with remainder between 0 and $2z^{201}/(201(1-z^2))$. Also $ad-bc=1$ and $b+d>2^{50}$. Any fraction strictly between these two neighbors has denominator at least $b+d$, since $K=b(dS-cK)+d(aK-bS)$ there. Consequently $S/K\ge a/b$ and $x=S-\gamma K>2^{-110}$. Concavity on $[0,1]$ and monotonicity give $\delta=1-2^{-x}\ge\min(x,1)/2>2^{-112}$. By (8),
$$
                       S/10 < 3\cdot50+2\cdot112=374.
$$
For each $1\le K\le4096$ take $s=$ bit length of $3^K$, and $D_0=2^s-3^K$. Since $s\le S$, $\delta\ge D_0/2^s$. Doubling (8), using $2K-S>K/3$ and $S<2K$, the following are necessary:
$$
       2^{\lfloor K/3\rfloor}D_0^4\le (2K)^6\,2^{4s},
       \qquad
       m\le\left\lfloor \frac{K2^s}{3D_0}\right\rfloor.
$$
The exact check retains 179 values of K. The largest bound for m is 27,155 at $K=253,s=401$. A cycle minimum is odd, since a positive even start decreases. All 13,578 odd starts through this bound reach 1, including the small base used for $m\ge7$. The maximum observed time was 194 shortcut steps from 26,623. This finishes the paper argument, subject to the published estimate and the reproducible finite check.

## 6. Scope and controls

* The trivial loop 10 has $D=1$. The argument imposing a positive height gap is reserved for extra cycles.
* An arbitrary assigned parity lap has a rational periodic solution. The cancellation is only modulo $D/c$, where c is its denominator. The checker replays 1,024 directed substitution cases (698 with positive periodic solution). In 311 the cancellation is a proper nonunit divisor of $|D|$. These examples test the adjugate formula. A finite orbit prefix in general has the extra boundary term, even for integer states.
* The word 11101100 has $S=8,K=5,D=13$, return counts $\{0,1,2\}$ after 1 and $\{0,2,3\}$ after 0, and is primitive. Its positive rational initial value is $251/13$. This is an obstruction to a **purely combinatorial** continuation, not an integer counterexample. Artificially assigning other labels to the same schedule need not preserve the affine telescoping row.

The remaining part of noNontrivialCycle includes unbounded seeds with at least three return lengths each way. One direction is to use the two terminal coordinate sums even when neither is a unit, and another is to change the parsing to obtain different incidence matrices on the same physical dates. The estimate above has no implication for nonperiodic escape.
