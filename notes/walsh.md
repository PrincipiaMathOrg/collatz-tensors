# Conditional parity information in actual Collatz bins

21 December 2026. Paper argument, conditional on the campaign inputs in §2. No claim of Lean verification or either open step.

**Objective.** For the positive shortcut, use a tensor with a high address, the low parity word and a terminal bit. Seek an arithmetic upper on the cost of one extra parity statistic after observing the address. Earlier column copying pays for every failed synchronization, which allows the critical size. Ordinary affine inverse residues at a common target impose nested conditions. Here the additional probes are mutually orthogonal on the input, and the test uses the actual distribution of two outputs. I derive its limiting Gram matrix. In particular, a strict upper on one normalized scalar below its forced value, on any unbounded subsequence, would exclude an exception. The independent arithmetic upper is missing. A bit with a planted low terminal tests whether such an upper can follow from the high dynamics alone.

## 1. A threshold with no unknown density

Write $T(2x)=x,\ T(2x+1)=3x+2$ and $\chi(x)=2(x\bmod 2)-1$. Take integers $K\to\infty$, $b/K\to\beta\in(0,1)$, $X=2^K$, $B=2^b$. Choose a bin $[v,v+B)$ with $v$ a multiple of $B$ in $[X,2X)$ with probability proportional to $1/v$. Draw $x,x'$ independently and uniformly from that bin. The result also holds for **every integer** as a possible left endpoint, with the same weighting, allowing overhang. Define

$$
 \gamma=\log_2 3,\quad d=2-\gamma,\quad \nu=d/2,\quad
 n=b/\nu,\quad a=\sqrt{\beta/(1-\beta)},\quad
 q(x)=\chi(x)\chi(Tx)=
 \begin{cases}+1&x\bmod4\in\{0,3\},\\-1&\text{otherwise}.\end{cases}
$$

Take $Y(x)$ to be one of the following bits.

* The actual finite deadline test $\mathbf1\{T^t x\notin\{1,2\}\}$ for any integer $t\ge5K$. The corresponding limiting bit $f$ indicates never reaching 1.
* Unboundedness, eventual entry into a cycle disjoint from 1, or either of their complements. Here $Y=f$.
* Exit above $L_K\ge 2^{2K}$, or hit 1 or exit above that cap. Here $f$ is the limiting bit as the cap goes to infinity. The exit query means a finite exit at any date.
* More generally, $Y=f$ for a fixed Boolean label invariant on every edge above a fixed cutoff.

Let $D=\mathbf1\{Y(x)\ne Y(x')\}$, $\rho$ the density of $f$, $P=\rho(1-\rho)$. Then

$$
 \begin{aligned}
 \mathbb E D&\longrightarrow \frac{4P}{\pi}\arctan a,\\
 n\mathbb E[q(x)D],\quad -n\mathbb E[\chi(x)\chi(x')D]
    &\longrightarrow \frac{2P}{\pi}\frac{a}{1+a^2}.       \tag{1}
 \end{aligned}
$$

If the corresponding conjecture fails then $P>0$ by positive predecessor density applied on both sides. Use the component of 1 and any odd unit on an exceptional orbit, obtained after one odd departure and stripping twos. Consequently a failure forces

$$
 n\mathbb E[q(x)\mid D=1]\longrightarrow
 \frac{a}{2(1+a^2)\arctan a}.                              \tag{2}
$$

The ratio can be defined as zero on empty samples. With $K=2\ell,\ b=\ell+o(\ell)$ this gives
$\ell\mathbb E[q(x)\mid D=1]\to d/(2\pi)$. Equivalently, among disagreeing ordered pairs the first input lies in classes 0 or 3 modulo four with probability
$1/2+d/(4\pi\ell)+o(1/\ell)$.

**Sufficient upper.** A liminf strictly less than $d/(2\pi)$ in this last scaled conditional expectation suffices for the corresponding open step, or both steps for the deadline bit. The same holds with $q(x)$ replaced by $-\chi(x)\chi(x')$. This does not require a summable sequence of gains. With the same hypothesis on $\beta$, an equivalent signed target for the deadline bit is $o(1)$ along some sequence for $n\mathbb E[qD]$. The weighted series $\sum_K\mathbb E[qD]$ has logarithmic leading coefficient $\nu(2P/\pi)a/(\beta(1+a^2))$. If $P=0$, this last assertion means growth $o(\log K)$ for the partial sums. Formula (1) does not assert convergence of that series.

The two-bit score and the independent argument using one-arm transport are in signed.md (campaign note `signed.md`). The extra inputs here give a precise leading constant, a single subsequence test and a full family of independent directions.

## 2. Inputs and controls

We use the following manuscript results. All asymptotic statements in this note are conditional on the indicated inputs.

1. The fixed-label pair law of Two starting values and their arrival times, §§3, 19–20 (campaign note `two-label.md`) ([Principia](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-94f0448673), [audit](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9426eb962d)). For $F_j(u)=f(\lfloor 2^j u\rfloor)$ on $[1,2)$ with $d\mu=du/(u\ln 2)$ and $R$ multiplication by 3 normalized by powers of two,
$$
 \langle F_j-\rho,(F_j-\rho)\circ R^h\rangle_\mu
  =P\,2\Phi(-d^{3/2}|h|/(2\sqrt j))+o(1)                 \tag{3}
$$
uniformly on every fixed compact range of $h/\sqrt j$. Here $\Phi$ is the standard normal distribution function. The factor is obtained by setting $n_{\rm pair}=\lfloor j/d\rfloor$ in §19, so $d h/(2\sqrt{n_{\rm pair}})\sim d^{3/2}h/(2\sqrt j)$ at nonzero scaled offsets. At zero use the one-step bound and the $O(1/\sqrt j)$ adjacent change estimate from synchronization. Uniformity follows by sequences. Negative shifts follow from invariance of $\mu$. For deadlines also use the one-point arrival clock law there. In particular the fraction eventually reaching 1 but missing a deadline $(1/\nu+\epsilon)j$ goes to zero on octave $j$ for any fixed $\epsilon>0$.
2. The one-step interval comparison and the comparison for any **fixed** number of trits in [local transport §2](https://github.com/antoshashakov/collatz-atg/blob/8754722/rigidity/local-transport.md), with any power of the logarithm of the physical interval length in the error. For the test at a given date the comparison retains the clock as in restart-reversal §1 (campaign note `restart-reversal.md`). For caps use [agreement in mean](https://github.com/antoshashakov/collatz-atg/blob/8754722/rigidity/cap-flux.md) and the mean-one early slope bound to remove the delay at a high cap. No error rate for agreement with the limiting bit is used.
3. To pass from a failure to $P>0$ use the [positive predecessor theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean). The shortcut never skips an odd target. Related arcsine calculations for affine merger classes are in [n-902fd6feb8](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-902fd6feb8).

The artificial bit recording a hit of 5 before 1 satisfies the fixed-cutoff version. Its 1-side includes the predecessors of 5. Its 0-side includes the predecessors of 1 through a disjoint branch, for example the predecessors of 85, which reaches 1 by a single odd departure and halvings. Thus $P>0$ there too. Any argument giving the desired strict inequality unchanged for all cutoffs fails this test. A constant label gives zero in (1). The pair law is specific to the indicated dynamics.

## 3. The array and its common law

For any fixed finite set $A$ of nonnegative dates put $w_A(x)=\prod_{i\in A}\chi(T^i x)$. Write $r=|A|$ and

$$
 C_{K,A}(v)=n^{r/2}\mathbb E_x[w_A(x)(Y(x)-\rho)\mid v].
$$

These are contractions of one tensor with entries $\mathbf1\{Y(x)=e\}$ indexed by bin, position in the bin and $e=0,1$. The input word of any fixed length $m\le b$ has all $2^m$ values equally often in each bin by parity lifting. So these probes have zero mean for nonempty $A$ and squared norm one **before** multiplication by $n^{r/2}$. The normalization is charged explicitly. The rank here is ordinary real matrix rank on these columns. No tensor functional from a different category is substituted for it.

Take one $A_r$ of each size $r=0,\ldots,m$. With independent standard normals $Z,Z'$ and probabilists' Hermite polynomials $H_r$,
$$
 \boxed{\displaystyle
 \lim_K\mathbb E_v C_{K,A_r} C_{K,A_s}
  =P\,\mathbb E\!\left[H_r(Z)H_s(Z')\,
       2\Phi\left(-a\,\frac{|Z-Z'|}{\sqrt2}\right)\right].}       \tag{4}
$$
Different choices of dates of the same fixed size give the same limit. They supply only **one** direction per degree in this comparison. In particular one must not count the $\binom mr$ copies separately. Even after projecting out all lower degrees, each next degree has a positive limiting squared distance if $P>0$.

### Proof of the approximation used in (4)

Choose continuous $u\sim\mu$ on $[1,2)$ and round $Xu$ down to the bin mesh (either $B$ or 1). The induced weights and the prescribed weights differ in relative size by $O(B/X)$, negligible even after any fixed powers of $n$. Keep this same $u$ for both columns. Take
$$
 j=K-b+\lfloor(\log_2 K)/4\rfloor,\quad
 V_i=K-i+\gamma J_i,\quad J_i=\sum_{p<i}(1+\epsilon_p)/2,
 \quad\tau=\inf\{i: V_i\le j\},
$$
where the $\epsilon_p$ are independent fair signs, independent of $u$. Thus $j-1<V_\tau\le j$ and the landed physical interval length $B2^{V_\tau-K}$ is comparable to $K^{1/4}$.

For the first part of the calculation use $j_*=K-b+\lfloor K^{1/4}\rfloor$ and $\tau_*=\inf\{i:V_i\le j_*\}$. This leaves enough physical length for a high-accuracy estimate. For every fixed $A$ and every $M>0$ the following approximation holds uniformly in the initial bin:
$$
 \mathbb E_x[w_A(x)(Y(x)-\rho)\mid v]
  =\mathbb E_\epsilon\left[\prod_{i\in A}\epsilon_i
         \left(D_{V_{\tau_*},t-\tau_*}(v)-\rho\right)\right]+O_M(K^{-M}).       \tag{5}
$$
Here $D_{s,t'}$ means the integer average of the relevant label on $2^{s-K}[v,v+B)$, at remaining deadline $t'$ if used. On invalid clocks use any bounded value. For the other labels ignore the second index.

To prove (5), first fix the entire parity word through a fixed length larger than $\max A$. Each such word is one residue modulo the corresponding power of two. Its images occupy a progression with stride $3^{J_i}$ and bounded endpoint errors for this fixed length. The fixed-trit comparison removes the offset and stride at a cost smaller than every inverse power of $K$. Each early parity sign is still recorded. Now use the one-step comparison successively until the walk stops. For fixed-cutoff invariance all the short comparisons are above the cutoff, since the minimum possible iterate for a comparison of at most half the log length is at least the input divided by the square root of the length, up to constant factors.

Truncate at $n+K^{2/3}$ and discard paths ever exceeding $K+K^{2/3}$ in log height. The latter probability is at most $2^{-K^{2/3}}$ by the mean-one martingale $2^{V_i-K}$. For either stop the probability of timeout is exponentially small in $K^{1/3}$ by a binomial tail, as is the probability of stopping before $n-K^{2/3}$. Before $\tau_*$ the log length $z=b+V_i-K$ exceeds $\lfloor K^{1/4}\rfloor$, so $O(K)$ errors of size $O_L(K^{-L/4})$ suffice. For a deadline comparison the residual time is at least half the log length throughout the retained comparisons, since
$$
 t-i-(b+V_i-K)/2
   \ge 5K-i-b/2-(V_i-K)/2
$$
is positive with a linear margin for $i\le n+K^{2/3}$ on paths with $V_i=K-\nu i+O(K^{2/3})$. The complementary probability is exponentially small in $K^{1/3}$ by a union bound. Here $5>1/\nu$. Cap errors are exponentially small. We continue from $j_*$ to $j$ **after** the following symmetrization.

Set $N=\lfloor n-K^{2/3}\rfloor$. Up to the exponentially small error for early stops, the conditional expectation of the stopped test given the first $N$ signs depends only on their sum. To see this, simply ignore stops before $N$ in the model. Conditional on the sum $S_N$ of those signs we may replace the product on $A$ by the average of products over all $r$-subsets of $[0,N)$. Call the result $U_{N,r}$. Its squared norm is exactly $1/\binom Nr$ by orthogonality. Furthermore
$$
 n^{r/2}U_{N,r}-H_r(S_N/\sqrt N)\longrightarrow0
 \quad\text{in every fixed } L^p.
$$
Indeed take the coefficient of $t^r$ in
$(1+t/\sqrt N)^{(N+S_N)/2}(1-t/\sqrt N)^{(N-S_N)/2}$ and use the generating function $\exp(tz-t^2/2)$ and the uniform moment bounds of normalized fair sums. In particular the normalized weights are uniformly integrable to all fixed powers. This justifies the $o(1)$ continuation above. For that continuation the walk visits each unit strip an expected bounded number of times, uniformly in its starting point. After a first visit, being back in the strip $s$ steps later requires a deviation from drift of at least $\nu s-1$, with exponentially decaying probability. The sum of the errors is therefore $O_L((\log K)^{1-L})$.

At the landing we may replace the integer average by $F_j(R^{J_\tau}u)$ with $o(1)$ error in integrated absolute value. First, in the deadline case the remaining time exceeds $(1/\nu+\epsilon)j$ on the good paths, for some fixed $\epsilon>0$. For the caps we use agreement in mean and for the deadline we use the one-point clock law. The landed intervals lie between $2^{j-1}$ and $2^{j+1}+O(K^{1/4})$, and each integer receives integrated weight $O(2^{-j})$ for fixed path. After replacement by $f$, double the lower half if needed. Every sample is within $O(K^{1/4})$ of the normalized center, except on a seam of measure $O(K^{1/4}2^{-j})$. A change of $f$ is needed for a discrepancy. The integrated error is $O(K^{1/4}/\sqrt j)=o(1)$ by the adjacent bound. All these errors survive the normalized weights by Cauchy–Schwarz. The resulting columns and their approximations are uniformly bounded for each fixed $r$, by the first absolute moment of the normalized product average. Hence integrated errors also tend to zero in squared mean.

For (4), take independent walks conditional on the same $u$. The scaled landing grade satisfies
$$
 \frac{d(J_\tau-(K-j)/d)}{\sqrt n}
     =\frac{S_\tau}{\sqrt n}+O(n^{-1/2})
     =\frac{S_N}{\sqrt N}+o_{\Pr}(1).
$$
The first identity is $dJ_\tau=K-V_\tau+S_\tau$. The second follows from the two stopping tails and the maximal inequality for the next $O(K^{2/3})$ increments. Thus (3) yields (4) by the central limit theorem, truncating to compact sets then using the moment bounds. The factor in the argument of $\Phi$ is $\sqrt{dn/j}/2\to a/\sqrt 2$. In particular a second path is used only for the ordinary rotation integral, with the two comparison walks independent.

## 4. What the lower bound costs

The kernel $2\Phi(-a|z-z'|/\sqrt2)$ is strictly positive definite on nonzero polynomial densities times Gaussian measure. Indeed for $s\ge0$, $k(s)=2\Phi(-as/\sqrt2)$ has $k''(s)>0$ for $s>0$ and
$$
 k(|x|)=\int_0^\infty (u-|x|)_+ k''(u)\,du.
$$
Each tent is the autocorrelation of an interval, and convolution with that interval has positive squared norm for a nonzero polynomial times Gaussian density by Fourier transformation. Thus the Gram matrix in (4) is $P$ times a strictly positive definite matrix $G_m(a)$. This argument also works for complex coefficients.

A conditional cheap representation would suffice. For any fixed $m\ge1$, it is enough to approximate the $m$ normalized columns of degrees $1,\ldots,m$ by a common real matrix of rank below $m$ with total squared error $o(1)$ in the specified row weights along any subsequence. Under failure that error has liminf at least $P$ times the least eigenvalue of the indicated principal submatrix. Centering by the unknown $\rho$ is unnecessary in every positive degree. Even allowing an arbitrary combination of all smaller degrees as side information leaves the positive Schur complement at the new degree. This only prices linear side information. It is not a lower bound against arbitrary nonlinear decoders.

For the scalar calculation let $G=(Z-Z')/\sqrt2$. Then $\mathbb E[H_2(Z)\mid G]=(G^2-1)/2$ and $\mathbb E[ZZ'\mid G]=(1-G^2)/2$. The elementary Gaussian integrals are
$$
 \mathbb E[2\Phi(a|G|)-1]=2\arctan(a)/\pi,\qquad
 \mathbb E[(G^2-1)(2\Phi(a|G|)-1)]=2a/(\pi(1+a^2)).
$$
Use a uniform polar angle for the first and integrate by parts against the normal density for the second. The uncentered positive-degree column means tend to zero by the same one-walk calculation. Now $D=Y(x)+Y(x')-2Y(x)Y(x')$ gives (1). In particular the cross-sign score is an exact nonnegative square before taking limits.

## 5. Where the manuscript analogy stops

In [Dedekind RH §2](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L1009-L1040) the auxiliary residues get explicit allowances. A hypothetical prime excess acts uniformly on the admissible tests. In [elliptic RH §1](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L451-L495) the saving is measured on joint restrictions. In the [BSD rank sketch](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L807-L856) a common choice of flags permits both summations. Here the joint Gram calculation handles the repeated parity probes and fixes both the weights and the auxiliary projection. Neither the height argument nor the interpolation theorem of those papers has been transferred. This is a real flattening of a specific readout of the Collatz tensor. The missing estimate has to use more than the common high-edge dynamics. In particular, the planted-5 control forces the same positive Gram law.
