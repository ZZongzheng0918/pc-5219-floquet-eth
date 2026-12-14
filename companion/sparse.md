# From propagation to few-body charges

## 4. A long empty gap forces increasing Pauli weight

A front at $x$ means that every Pauli term of the initial operator $A$ is nonidentity at $x$ and identity on a prescribed gap immediately to its right. Suppose this gap has at least $3t$ sites, and the time direction moves the front right. At step $s\le t$ every term is nonidentity at $x+s$ and identity on the next $3t-2s$ sites. The second assertion follows by the speed bound at the opposite end of the gap and the first by the partial trace property of §3. The initial operator may include arbitrary spectators outside that gap.

For $b\ge1$ define $F_k(b)$ to be the supremum of the squared fraction of the evolved Hilbert-Schmidt norm on terms having at most $k$ nonidentity factors in the last $b$ sites ending at $y=x+t$. Take all $t\ge b$, rings, allowed starting slices and directions and nonzero inputs as above. No restriction is placed on the rest of each output term. We have $F_0(b)=0$ and $F_k(b)\le1$.

For odd $w=2r-1$ and any integer $L\ge0$ put $s=r-1+2L$. If $b\ge w+2s$, then
$$
F_{k+1}(b)\le F_k(w)+\gamma_r^{2L}.
\tag{6}
$$
Indeed, either the last $w$ sites contain at most $k$ nonidentities, or they contain $k+1$ and the preceding $b-w$ sites must all be identity. These two classes are orthogonal. Only the second needs a bound.

Test the second projection against a unit operator $B$ in its range, imposing also the known right gap of at least $t$ sites. In the trailing $w$-site strip ending at $y$, its factor is traceless by the front condition. On each side there are at least $2s$ identities. Pull $B$ back by $s$ layers. Its strip and exterior inputs evolve on disjoint cones, including in the equality case of a $2s$ gap. This remains true for sums of joint coefficients by linearity.

At time $t-s$ the forward operator is identity on sites $y-s+1$ through $y+s$. Thus in the inner product we can project the backward strip onto the portion of its cone ending at $y-s$, by normalized partial trace over exactly those $2s$ sites. This leaves a width $w$ interval shifted left by $s$. The map on the strip is the adjoint of (4), with the exterior evolving isometrically. Its norm is at most $\gamma_r^L$. Cauchy-Schwarz and squaring give (6). If $s=0$ the bound is immediate.

For every fixed $k$ this proves
$$
\lim_{b\to\infty}F_k(b)=0.
\tag{7}
$$
Inductively choose $w$ odd and sufficiently large for the first term of (6), then choose $L$ with $w$ held fixed. This order of the two choices avoids any assumption about the rate at which $\gamma_r$ approaches one. For example $F_1(5)\le1/17$ and $F_2(53)<0.239429$, using $r=1,L=1$ followed by $r=3,L=11$. See [exact.py](exact.py) for rational comparisons.

## 5. Summing over arbitrary supports

Fix $k\ge1$, an even layer count $T\ge b$, and a positive integer $p$. Suppose $N\ge k(3pT+1)$. Each nonidentity string of weight at most $k$ has at least $3pT$ consecutive identities following some occupied site. Assign the string to just one such site $x$, breaking ties deterministically. Split the assigned sites into two groups by the time direction $\sigma$ moving $x$ right. This split depends on the parity of $x$, and $T$ is even so the same period unitary can be iterated.

Let $A=\sum_x A_x$ be any vector in one of these two orthogonal subspaces, decomposed by the assigned sites. For $t=T,2T,\ldots,pT$ and any $B$ of weight at most $k$ including linear combinations,
$$
|\langle\alpha^{\sigma t/2}(A),B\rangle|
\le\sqrt{k F_k(b)}\,\|A\|_2\|B\|_2 .
\tag{8}
$$
To verify this, write $D_y$ for the Pauli projection requiring a nonidentity at site $y$. In the term for $x$ only $D_{x+t}B$ contributes. The evolved $A_x$ can be projected to weight at most $k$ in the final $b$ sites, so its projected norm is at most $\sqrt{F_k(b)}\|A_x\|_2$. The assigned components are orthogonal at the input, and
$$
\sum_x\|D_{x+t}B\|_2^2\le k\|B\|_2^2
$$
because each string is counted at most once per occupied site. Cauchy-Schwarz over the assigned sites gives (8). No factor depending on the number of candidate placements enters the bound.

Take a unit eigenoperator $Q$ as in (1). In a fixed direction let $A$ be its projection onto the corresponding assigned subspace and put $a=\|A\|_2^2$. Consider $p$ translates of $A$ at layer counts $0,T,\ldots,(p-1)T$ in that direction. Multiply each by the compensating eigenphase so its inner product with $Q$ is $a$. Each has squared norm $a$ and their distinct pairwise inner products have modulus at most $u a$ with $u=\sqrt{kF_k(b)}$ by (8). Applying Cauchy-Schwarz to the sum against $Q$ yields
$$
p^2a^2\le pa+p(p-1)ua,\qquad
\|\Pi_k Q\|_2^2\le 2/p+2\sqrt{k F_k(b)} .
\tag{9}
$$
Choose $p$, then $b$, then an even $T\ge b$ before sending $N$ to infinity. This proves (1). Subtracting the scalar part of a commuting operator preserves commutation. A nonzero traceless commuting operator made only of terms of weight at most $k$ would contradict (1) after normalization.

For exact exclusion alone, use $p=1$ for the gap size and test (8) directly with $B=Q$ when $Q$ is traceless and entirely of weight at most $k$. One of the two projections has squared norm at least $1/2$. Invariance up to phase implies $a\le\sqrt{k F_k(b)}\sqrt a$, impossible if $F_k(b)<1/(2k)$. The preceding example gives $T=54$ and $N\ge326$ at $k=2$. The next two sections remove this large threshold.

## 6. A finite-range estimate

Let $w=2r-1$ and let $T$ be the least even integer at least $r+1$. If
$$
N\ge 2w+2T-1,
\tag{10}
$$
no nonzero traceless eigenoperator of $\alpha$ can be a sum of operators each supported on a cyclic interval of length at most $w$.

Suppose otherwise. For each site $x$, project the eigenoperator $Q$ onto strings supported on $[x-w+1,x]$ and nonidentity at $x$. Take $A$ to be a projection of largest norm. Its norm is nonzero, since every allowed nonconstant string is contained in at least one such projection. Use the direction that moves $x$ to the right and evolve $T$ layers.

The evolved operator has a front at $y=x+T$, and is supported on the interval from $x-w+1-T$ to $y$. Condition (10) leaves at least $w-1$ untouched sites immediately to the right of $y$. A contributing string of $Q$ must therefore lie entirely on $[y-w+1,y]$ and touch $y$. The norm of that part of $Q$ is at most $\|A\|_2$. The projection of the evolved operator there has norm at most $\gamma_r\|A\|_2$ by (4). Since the original inner product of $A$ with $Q$ has modulus $\|A\|_2^2$ and evolution preserves that modulus, this contradicts (3).

## 7. Sharp lower size for two-body charges

Suppose first $N\ge14$ and $Q$ commutes with $U$ and has weight at most two. Consider its components supported on **both** members of a given pair at cyclic distance at least three. Choose one such component $A$ of largest norm. Order the two sites along a shortest arc. At even separation choose the time direction moving both fronts left. At odd separation choose the one moving them outwards. The former case has distance at least four. In the latter case the shorter arc grows by four steps while the complementary arc shrinks by four, leaving both at least three steps long.

During one period the two cones are disjoint. A site $x$ with direction $d=\pm1$ has cone $\{x-d,x,x+d,x+2d\}$. In the odd case of initial distance three the two inner ends of these cones are adjacent but distinct. Each cone must have a nonidentity at its new front, so the only possibly contributing component of $Q$ is the pair of new fronts. Its norm is at most $\|A\|_2$. On each cone (4) with $w=1,T=2$ gives contraction by $\gamma_1$. Tensoring the two maps is valid also for operators entangled across the pair. This yields $\|A\|_2^2\le\gamma_1^2\|A\|_2^2$, forcing $A=0$.

All remaining terms fit in intervals of width three, so (10) with $w=3,T=4$ proves the result. For smaller sizes we give an exact finite computation. Let $P_i$ range over the $3N+9\binom{N}{2}$ strings of weight one or two. Let $\alpha_0,\alpha_1$ be conjugation by the two layers. A traceless conserved operator on this list must give a null vector of the matrix
$$
M_{ij}=\delta_{ij}-\langle\alpha_1^{-1}(P_i),\alpha_0(P_j)\rangle .
\tag{11}
$$
Its entries are localized Gaussian integers with denominators invertible modulo 1009. Evaluate by $i\mapsto469$ in that field. Adjoint coefficients are conjugated **before** reduction. For the Hermitian Pauli images the pairing in (11) uses the ordinary trace of their product divided by $2^N$. The output of [pair.py](pair.py) is as follows.

| Sites | Columns | Modular rank | Modular nullity |
|---|---:|---:|---:|
| 2 | 15 | 12 | 3 |
| 4 | 66 | 66 | 0 |
| 6 | 153 | 153 | 0 |
| 8 | 276 | 276 | 0 |
| 10 | 435 | 435 | 0 |
| 12 | 630 | 630 | 0 |

Full modular rank implies full complex rank. At $N=2$ every operator already has weight at most two, and a spectral rank-one projector supplies a nonscalar charge. No conclusion about complex nullity is drawn from modular rank deficiency alone. This proves Theorem B.
