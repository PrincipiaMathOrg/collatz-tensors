# A shift measured at the two ends of an odd orbit

21 December 2026 UTC. Paper result, with an open comparison. See [the manuscript and campaign references](reversal-residues.md) and [the restricted cycle problem](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6748fc65c6). The [exact finite checks](../checks/atgd_reversal_semigroup.py) are separate from the proofs.

## 1. Common choices

Fix a word of $p>0$ divisors $q_i=2^{g_i}$ with $g_i\ge1$. An admissible segment consists of positive odd integers satisfying
$$
 q_i x_{i+1}=3x_i+1\qquad(0\le i<p).
$$
Write $P_i=\prod_{j<i}q_j=2^{s_i}$, $M=3^p$, $L=P_p$, $D=L-M$, $W_i=P_i3^{p-1-i}$ and $B=\sum_i W_i$. Then
$$
 3W_0=M,\qquad q_i W_i=3W_{i+1}\ (i<p-1),\qquad
 q_{p-1}W_{p-1}=L,\qquad B=Lx_p-Mx_0 .
$$
For cycles use whole laps starting at the least odd value $m$, so $D>0$ and $B=mD$. For divergence take prefixes on one fixed tail with distinct states and $x_i\to\infty$. A large initial value depending on $p$ will give no such tail. We use arbitrary divisors at least two coprime to three only for controls on the algebra.

Let $\sigma(a)=\sum_i a_iW_i$. Put $S=\{\sigma(a):a_i\in\mathbb N_0\}$. Work over any field in the semigroup ring with monomial basis $t^u$ for $u\in S$. It has one multiplication tensor. In its two quotients by $t^U$, for $U=M,L$, take the slice multiplying by the **same** $t^B$. Charge $\log r_U-\log U$, where $r_U$ is its ordinary rank. The normalization counts every input coordinate in the quotient including those sent to zero. All assertions use exact equality.

## 2. Independent digits and joint restrictions

The surviving exponents $A_U=\{u\in S:u-U\notin S\}$ in the two quotients are
$$
 T=A_M=\sigma\big(\{0,1,2\}^p\big),\qquad
 Q=A_L=\sigma\big(\prod_i[0,q_i)\cap\mathbb Z^p\big).
$$
Indeed a difference of two trit strings is detected modulo $M$ by the last unequal digit using the order at 3. For two block strings use the first unequal digit after removing the earlier product, then reduce modulo $q_i$. These boxes therefore represent every residue exactly once. Carrying threes to the left expresses every member of $S$ uniquely as $t+kM$ with $t\in T$ and $k\ge0$. Carrying the $q_i$ to the right gives $u+jL$ with $u\in Q$ and $j\ge0$. These arguments also show that each integer outside $S$ has negative quotient in either expansion.

Write $F=2B-M$. Complementing all trits sends $t\mapsto2B-t$ and $k\mapsto-1-k$. Consequently
$$
 a\in S\ \Longleftrightarrow\ F-a\notin S
$$
for all integers, also when $p=1$ and $F=-1$. Another comparison, for $D>0$, follows from
$$
 \sum_{u\in Q}z^u-\sum_{t\in T}z^t=z^M(1-z^D)\sum_{a\in S}z^a .
$$
Through any integer $a$ in its residue class modulo $D$, the cumulative count of $Q$ minus that of $T$ is exactly $\mathbf 1_{a-M\in S}$. The two lists interlace after cancelling common entries. There is one more $Q$ in every class. This counts all overlaps at once.

There is also an exact simultaneous charge on the real state intervals. Apply
$$
 3k_i+b_i=q_i k_{i+1}+d_i,\qquad 0\le b_i<3,\quad 0\le d_i<q_i .
$$
The input $0\le k_i<x_i$ with its trit gives all output pairs $0\le k_{i+1}<x_{i+1}$ with their block digit except the single corner $(x_{i+1}-1,q_i-1)$. The reason is $3x_i=q_ix_{i+1}-1$. The map over all dates preserves $Mk_0+\sigma(b)=Lk_p+\sigma(d)$. In reverse, partition the failures by the first missing corner encountered. Failure at $i$ allows arbitrary earlier block digits and arbitrary later trits propagated forward from $x_{i+1}-1$. This gives exactly $W_i$ failures, disjointly. The total deficiency is $B$. In particular it cannot be counted a second time as an independent loss from the endpoint identity.

For a fixed residue modulo $L$ the possible quotients of the trit signal form an interval. To see this, process the prescribed block digits from left to right with $k_0=0$. If the current states form an interval of size $n$, adjoining a free trit yields $3n$ consecutive integers before division, hence at most $\lceil3n/q_i\rceil$ consecutive states afterwards. Residue zero attains each maximum, starting from $N_0=1$ with $N_{i+1}=\lceil3N_i/q_i\rceil$. By contrast, the residue of $B$ contains just $B$ in $T$, since a first unequal trit differs from one by $\pm1$. Equivalently, for the *signed* alphabet $-1,0,1$ and initial $x_0$, the possible integral endpoints on the same clocks are precisely $x_p-[0,N_p)$ on integers, without imposing oddness. Subtract those digits from the central ones to get the unsigned zero fibre. The signed zero fibre of the signal itself consists only of the zero string.

## 3. What survives the multiplication

For $h\in\mathbb Z$ let $\tau(h)=\#\{u\in S:h-u\in S\}$. A shift by $B$ is a partial permutation. The conditions $u\in S$ and $u+B-U\notin S$ suffice for both input and output to survive, since $B\in S$. Symmetry therefore gives
$$
 r_M=\tau(B)=2^p,\qquad r_L=\tau(B+D).
$$
In fact $B$ has only its all-ones factorization. Any other factorization would reduce to it by carrying threes to the left, with no overflow because $B\in T$. The last move would leave some digit at least $q_i\ge2$, which is impossible. Thus divisors of $B$ are exactly the binary subwords, all distinct. Likewise $B+D=\sum(q_i-2)W_i$ by telescoping. For $q_i\in\{2,4\}$ this vector is a trit string with each digit less than $q_i$ and has the same uniqueness property. Hence $r_L=3^{s_p-p}$ on that family.

For all $q$, the exact carry formula for $r_L$ counts inputs $d$ with final carry zero under
$$
 c_0=0,\qquad c_{i+1}=\lfloor(3c_i+1+d_i)/q_i\rfloor,\quad 0\le d_i<q_i.
$$
The terminal $L$-quotient is $c_p$. When $q_i\le4$ a positive carry can never disappear. When $q_i>4$ it can. In genuine segments $0\le c_i\le x_i$. Measured from the true endpoint by $y_i=x_i-c_i$, the one-step multiplicity from $y$ to $z$ is exactly
$$
 H_{q_i}(y,z)=(q_i-|3y-q_i z|)_+ .
$$
Indeed $z=\lceil(3y-d_i)/q_i\rceil$. Summing in $z$ gives $q_i$, and summing with weight $z$ gives $3y$. Thus $r_L$ is the $(x_0,x_p)$ entry of the product of these integer matrices. This description uses *all* intermediate carries.

## 4. A common restriction giving a strict gap for every exceptional word

Use the tensor of the two digit additions with specified carries at the edges. For the trit input add one to every digit, propagating each excess of three as $q_{i-1}$ to its left, with the last excess exiting as $M$. For block input use the preceding carry formula to the right. Retain the part where **every** carry is zero, in both directions. Equivalently, take a single tensor indexed by the local radix choice $a_i\in\{3,q_i\}$, input $d_i$, output $e_i$, and shift $b_i$ with entries $\prod_i\mathbf1_{0\le d_i,e_i<a_i}\mathbf1_{e_i=d_i+b_i}$. Set $b_i=1$ throughout. The two slices use all threes and all $q_i$ respectively. Keep the full input dimensions as denominators. Their normalized ranks are
$$
 A=2^p/M=(2/3)^p,\qquad C=\prod_i(q_i-1)/L=\prod_i(1-2^{-g_i}).
$$
The alphabet losses multiply on the *same* indexed dates. Here $A=r_M/M$, and $C\le r_L/L$, with equality in the restricted family. One cannot replace $C$ by a terminal-only test when deriving the upper below.

For every genuine segment avoiding the odd integers below 15,
$$
 L/M=(x_0/x_p)\prod_i(1+1/(3x_i)).
$$
Every odd integer below 15 reaches 1, as follows from the short odd chains $3,5,1$ and $7,11,17,13,5,1$ and $9,7$. For a nontrivial cycle take whole laps starting at the minimum. For an unbounded orbit take any fixed starting odd term and sufficiently long prefixes. Such an orbit repeats no integer, so $x_p\ge x_0$ eventually. In either case $L\le(46/15)^p<2^{13p/8}$ since $46^8<2^{13}15^8$. At every positive integer gap,
$$
 1-2^{-g}\le 2^{-1}(3/2)^{g-1}
$$
by equality at 1 and 2 and consecutive ratios decreasing. Consequently
$$
 C/A\le(3/4)^p(3/2)^{s_p-p}\le\lambda^p,\qquad
 \lambda=(3/4)(3/2)^{5/8}<1.
$$
This applies to all gap sizes without a frequency hypothesis. It is a geometric calculation on the word.

**Missing arithmetic upper.** On whole laps of each putative nontrivial cycle, or along an unbounded sequence of prefix lengths of each fixed escaping tail, show
$$
 A\le e^{o(p)} C .
$$
For example, an injection of the $2^p L$ pairs consisting of a surviving trit word and a free block word into copies of the $M\prod_i(q_i-1)$ pairs of a free trit word and a surviving block word would suffice, with subexponentially many copies. Any loss smaller in exponent than $-\log\lambda$ would work. It must account for every carry restriction. This would exclude the respective orbit. **There is no such injection proved here.** As a numerical inequality on exceptional orbits the claim is already as hard as exclusion. Its value as a test for a proposed construction lies in the fixed, explicit source and target with a strict budget. The two ranks alone are not a contradiction.

## 5. Controls

* The odd shortcut loop has $q_i=4$ and $C=(3/4)^p>A$. An artificial terminal mark changes neither quantity. A true finite segment from $2^{p+1}-1$ has all $q_i=2$ for $p$ steps and $C=(1/2)^p$. Any argument that works with no dependence on the initial state on all finite prefixes fails there.
* The word $(2,4,2,4,4)$ gives $(r_M,r_L)=(32,27)$ but $B\bmod13=7$. A symmetric semigroup even with $B=m(L-M)$ and $F=2B-M$ need not give the desired rank order. For $\langle3,4\rangle$, $M=9,L=10,m=B=7$ the ranks are 4 and 3.
* A positive integral odd loop with generalized even divisors is
  $31,47,71,107,161,121,91,137,103,31$ with divisors $2,2,2,2,4,4,2,4,10$. Here $M=19683,L=20480,B=31\cdot797$. The all-cuts restricted ranks are $512$ and $243$. Their normalized ratio in the wrong direction grows exponentially on repetitions. On this same loop the unrestricted block rank is 2043 at the minimum and 243 at the last rotation in a single lap. The exceptional comparison must use the powers of two or some further property that excludes this loop.

The integer program checks the formulas on 120 short words, short true odd trajectories, the stated controls and the weighted carry identities. It proves no uniform comparison. These calculations leave the two official steps open.
