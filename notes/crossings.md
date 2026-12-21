# How much must the first crossings of an escape reveal?

21 December 2026. Elementary paper argument on actual integer trajectories. No synchronization, pair law or predecessor density is assumed. The compression needed to exclude arbitrary escape is open.

**Objective.** For noDivergentOrbit we seek two incompatible bounds for **one** observation on a product of finite digit sets. Prescribe the digits independently, one per successive large rise of one orbit. Read the first odd departure times into the past and the future, after adding the observations with the prescribed multiplicities. If that aggregate observation has an inexpensive exact description, it must still determine the weighted sum of the heights. The real order at first crossings forces that sum to reveal almost the entire joint binary and ternary residue budget, even with a choice of the split made after seeing the path. The theorem below excludes a family with low rank or small range of those observations. It does not force low rank.

The earlier growing-records argument (campaign note `growing-records.md`) proves independence at consecutive starts and on certain arithmetic progressions of times. Here times can be arbitrarily far apart. They are chosen by the real heights. The inverse formula is the one from the campaign on inverse intervals (campaign note `filters-intervals.md`). Taking many predecessor words at the **same** target would give just the same residue repeatedly. The distinction here is imposed on the targets before making the auxiliary choices. The two primes correspond to the two sides of the simultaneous determinant (campaign note `cycle.md`).

## 1. Independent inputs on one orbit

Use the positive shortcut. Let $x_1$ be any positive trit unit, that is, $3\nmid x_1$. Let $D_1,\ldots,D_n\ge 2$ be integers. Select $x_{i+1}$ at the **first** time after $x_i$ that the trajectory reaches $D_i x_i$ or more, for $i<n$. The finite assertion assumes these selections exist. A divergent orbit supplies them for every list. It has a unit on the orbit because an odd departure produces one and halving preserves this property. For positive inputs the step entering the next range is odd and its predecessor is at most $D_i x_i-1$. Hence
$$
           D_i x_i\le x_{i+1}<\tfrac32 D_i x_i .
$$
Use independent uniform digits $0\le Z_i<D_i$. Put
$$
  W=\sum_i Z_i x_i,\quad R=\prod_i D_i,\quad
  P=\sum_i(D_i-1)x_i\le D_n x_n-x_1
     \le x_1((3/2)^{n-1}R-1).
$$
The $R$ values of $W$ are distinct. At the largest changed index $j$ the entire lower contribution to a difference is at most $x_j-x_1$. No assertion about parity independence of the trajectory is needed.

## 2. Two restrictions and the same digit after side information

Fix any $h,k\ge0$ and $M=2^h3^k$. Write $t_{ij}$ for the zero-based time of the $j$th odd step in the next $h$ shortcuts at $x_i$, omitting missing times. In the past use $p_{ij}$ for the positive distance to the $j$th most recent odd departure. Follow the actual past as long as desired. If earlier steps are needed, one may extend at a unit using odd predecessors. For a unit $y$ there is $1\le a\le4$ with $(2^a y-1)/3$ a positive odd unit. Of the two choices of the required parity of $a$, at most one gives $2^a y=1\bmod 9$. Each gives an odd integer after division by three. The resulting preimage leads to $y$ by the odd step and $a-1$ halvings. Thus one can use a common extended trajectory through $x_1$, or choose the extensions separately. Only the last $k$ odd departures matter.

Form the binary matrix $A$ with columns indexed by $i$ and two groups of rows
$$
    A^+_{(j,t),i}=\mathbf1_{t_{ij}=t},\qquad
    A^-_{(j,p),i}=\mathbf1_{p_{ij}=p}.
$$
An omitted date contributes zero. Use only rows occurring at least once. The auxiliary is the vector $Y=AZ$ of ordinary integer counts. Let $U=W\bmod 2^h$ and $V=W\bmod3^k$. The two readouts are exact
$$
 \begin{aligned}
 U&=-\sum_{j,t} 2^t3^{-j}Y^+_{j,t}\pmod{2^h},\\
 V&=\phantom{-}\sum_{j,p}3^{j-1}2^{-p}Y^-_{j,p}\pmod{3^k}.
 \end{aligned}                                                   \tag{1}
$$
For the first identity divide the forward affine formula at time $h$ by its odd slope numerator. For the second expand forward from the $k$th previous odd departure and discard the term divisible by $3^k$ in rationals with denominator prime to three. The nearest past odd step has coefficient $2^{-p_{i1}}$. These arguments work at zero depth with the empty readout.

If $M>P$, the same $Y$ determines $(U,V)$ and this pair determines $W$, hence **every** $Z_i$. Equivalently, for the tensor with one nonzero entry per input at its actual outputs $(Y,U,V)$, the input versus $Y$ incidence matrix has $R$ orthonormal rows. In particular with entropies in bits,
$$
 \boxed{ H(U,V\mid Y)=0,\qquad H(Y)=H(U,V)=\log_2 R.}             \tag{2}
$$
Even without $M>P$, let $L=\log_2 R-\log_2(1+\lfloor P/M\rfloor)$. Each residue pair has at most $1+\lfloor P/M\rfloor$ antecedents, so $H(U,V)\ge L$. Now allow **any** other auxiliary $C$, paying its actual information cost. Then
$$
 H(U\mid V,C)\ge L-k\log_2 3-H(C\mid V),\qquad
 H(V\mid U,C)\ge L-h-H(C\mid U).                                  \tag{3}
$$
For example, when $M>P$ is chosen within a constant factor of $P+1$, the deficit in the joint capacity $\log_2 M$ is at most $(n-1)\log_2(3/2)+\log_2 x_1+O(1)$. Revealing the trits leaves all but this many bits of the $h$ binary digits in entropy, before charging $C$. The chain rule gives the same total deficit when revealing individual binary digits successively. This conclusion would be false if the observations were repeatedly taken at a common target. Taking $C=Y^+$ in (3) shows explicitly the cost that the arithmetic description of the binary digit has to bear even **after** giving away the ternary residue.

**A rank test allowing error.** Continue with $M>P$ and a deterministic discrete auxiliary $C=C(Z)$. On each nonempty fiber $V=v,C=c$ make a matrix $F_{vc}$ whose row at input $z$ is the unit vector at $U(z)$ in dimension $2^h$. These are slices of one incidence tensor. The rows within each slice are orthonormal by injectivity. For arbitrary real matrices $G_{vc}$ of the same shapes, even chosen after knowing every digit, we have
$$
 \frac1R\sum_{v,c}\|F_{vc}-G_{vc}\|_F^2
    \ \ge\ 1-\frac1R\sum_{v,c}\operatorname{rank}G_{vc}.        \tag{3a}
$$
Indeed orthogonal projection onto a space of dimension $r$ captures at most $r$ units of squared norm from any orthonormal list. The sum over **all** auxiliary values is essential. If a code $Bz$ together with $(v,c)$ specifies $U$, a matrix constant on equal codewords in a fiber realizes that slice exactly, at a rank cost at most the number of used codewords there. Revealing the trits for free and testing one favorable fiber alone is insufficient. For example with at most $Q$ values of $C$ and rank at most $r$ per fiber, error below $\epsilon$ would require $3^k Q r>(1-\epsilon)R$. The same argument works in the opposite direction. This is an elementary slice estimate with the cost of all slices included.

## 3. Excluded family and exact budget

For $M>P$ let $B$ be any $r$ rows spanning $A$ over the rationals, with linearly independent rows. Then $BZ$ determines $Y$ exactly. In fact any integral array $B$ whose row span contains $A$ works. For every choice
$$
 \boxed{\quad
 R\le \prod_{j=1}^r\left(1+\sum_i |B_{ji}|(D_i-1)\right),\qquad
 2\log_2 R\le \log_2\det\!\left[\frac{\pi e}6
      \big(I_r+B\,\operatorname{diag}(D_i^2-1)B^\mathsf T\big)\right].\quad}     \tag{4}
$$
The first bound just counts possible values of each coordinate. For the second, add independent uniform noise on $[-1/2,1/2)^r$ to $BZ$. The resulting differential entropy is the discrete entropy $\log_2 R$ because the cubes are disjoint. Its covariance is the matrix inside parentheses divided by 12. The Gaussian with the same covariance maximizes differential entropy, by nonnegativity of relative entropy. The determinant charges overlaps among the chosen restrictions. It is taken on the same columns and with exactly the same input weights as in (2). For smaller $M$ the two claims hold with $2^L$ in place of $R$.

For instance take all $D_i=D$, and let $r$ be the rational rank of the stacked binary matrix. Then
$$
 r\ \ge\
 \frac{n\log_2 D}{\log_2(1+n(D-1))}.
$$
Taking $D=n$ forces more than $n/2$ dimensions, and Hadamard on the second bound of (4) forces at least $(2/3-o(1))n$. At $D> n^{n/2}$ all $n$ columns must be independent. Indeed any minimal rational circuit gives a nonzero integer relation with coefficients at most $n^{n/2}$ by cofactors, and its positive and negative parts are distinct allowed inputs with equal observations. For any fixed start $x_1$ the budgets can be met for every $n$ with
$$
 h+k\log_2 3\ \ge\ \log_2 x_1+n\log_2 D+(n-1)\log_2(3/2).
$$
One may instead use the exact $P$, which is smaller. Thus an escape whose first-crossing records compress below **either** price for even one admissible choice of scales and split is excluded. No bound on the total elapsed time, the number of valleys or the speed of escape occurs.

## 4. Where this stops

Finite rising trajectories also have the injectivity. The loop cannot supply arbitrarily many rises, and a planted label at 5 changes none of these calculations. The past and future can use any extensions allowed above. In particular an inverse construction has to lower the **joint** description cost for the actual collection of different targets. Sparse individual inverse words alone do not do this. Every choice with $M>P$ must have a noncolliding aggregate. This leaves an explicit task for noDivergentOrbit. Show that unbounded continuation, as opposed to one long rise, forces at least one collision of the aggregate counts, or forces a description below (4). There is no such theorem here.
