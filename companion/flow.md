# Decay on a moving strip and the absence of conserved few-body operators

Research note, 14 December 2026. Partial results for [PC-5219](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005219). We keep the same fixed two-layer gate as in the previous investigation. We use the full Hilbert space throughout. The requested strong ETH conclusion remains open.

## 1. Statement and conventions

Put $N=2m$, number the sites modulo $N$ and let $U$ first act on ordered pairs $(2i,2i+1)$ and then on $(2i+1,2i+2)$. In layer $h=0,1$ respectively the gate is
$$
G_h={\rm SWAP}(H\otimes H)\operatorname{diag}(1,v_h,u_h,u_hv_hw_h),
\qquad H=\frac{1}{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$

| $h$ | $u_h$ | $v_h$ | $w_h$ |
|---|---|---|---|
| 0 | $(3+4i)/5$ | $(-12+5i)/13$ | $(-15+8i)/17$ |
| 1 | $(5+12i)/13$ | $(8-15i)/17$ | $(-35+12i)/37$ |

Let $\alpha(A)=UAU^\dagger$ and use the normalized Hilbert-Schmidt inner product $2^{-N}\operatorname{Tr}(A^\dagger B)$, with associated norm $\|\cdot\|_2$. Pauli strings are orthonormal. Their weight counts nonidentity factors, with no restriction on their separation. Write $\Pi_k$ for orthogonal projection onto weights one through $k$.

**Theorem A.** For each fixed $k$,
$$
\lim_{N\to\infty,\ N\ {\rm even}}\ 
\sup_{\substack{\alpha(Q)=zQ,\ |z|=1\\ \|Q\|_2=1}}
\|\Pi_k Q\|_2^2=0.
\tag{1}
$$
Thus for sufficiently large rings every commuting sum of terms on at most $k$ sites each is scalar. Terms can join arbitrarily distant sites and need not repeat in space. In particular any stationary full-rank Gibbs density of such a Hamiltonian is maximally mixed.

**Theorem B.** For $k=2$ the scalar conclusion holds on **every even ring with $N\ge4$**. The two-site ring is an exception.

**Theorem C.** For a sequence of strictly positive stationary densities, uniform spatial locality of the site-dependent part of their logarithms in operator norm suffices for local convergence to infinite temperature on arbitrary bounded supports. Section 8 states the condition precisely.

The connection between finite-range charges and ballistic solitons of dual-unitary circuits was studied by [Holden-Dye, Masanes and Pal](https://arxiv.org/abs/2312.14148). Our argument uses an explicit arithmetic property of these gates. The distinction between bounded spatial range and bounded Pauli weight is important in (1). The proofs below do not assume a classification of conserved charges.

## 2. Distinguishing paths over a finite field

Set $Z(a)=\operatorname{diag}(1,a)$. A wire traversing a row of $r$ other wires picks up, conditional on their computational string $j=(j_0,\ldots,j_{r-1})$, the two by two unitary
$$
W_j=\prod_{i=0}^{r-1} H Z(\beta_{h+i} w_{h+i}^{j_i}).
\tag{2}
$$
Layer subscripts are reduced modulo two. The factor with index zero is leftmost in the product. Use $\beta=v$ for a rightward strip and $\beta=u$ for a leftward strip. We prove that distinct equal-length strings give projectively distinct matrices for both choices and both starting parities.

Reduce Gaussian integers by $i\mapsto5$ in the field of order 13. First replace $u_1=(3+2i)/(3-2i)$ and $v_0=i u_1$. All denominators in these expressions and in the remaining displayed phases are units under reduction. The residues of $w_0,w_1$ are 3 and 7. The residues of $(v_0,v_1)$ are $(0,6)$ and those of $(u_0,u_1)$ are $(2,0)$.

Discard the common Hadamard normalization. Acting on $(1,1)^t$ from the rightmost letter back to the left gives a vector whose top component is a unit under reduction. Indeed a letter with $t=\beta_h w_h^k$ changes the slope $s$ to $(1-ts)/(1+ts)$. The zero-residue layer resets the slope to 1. The other layer always receives slope 1 and gives the following two possibilities. All denominators here are nonzero in the field.

| Choice | Zero layer | Other layer, bit 0 | Other layer, bit 1 |
|---|---|---|---|
| $v$ | 0 | 3 | 6 |
| $u$ | 1 | 4 | 3 |

Suppose two output rays are equal. Cancel the common $HZ(\beta_h)$ of the first letter **over the complex numbers** before reducing. For two nonempty suffixes the possible reduced slopes after this cancellation are $w_h^k s$. If the first layer is the zero layer, the two sets for $k=0,1$ are $\{3,6\},\{9,5\}$ for $v$, or $\{4,3\},\{2,8\}$ for $u$. They are disjoint. In the other cases the suffix slope is 1 and $w_h$ is different from 1 in the field. This includes the empty suffix. Projective equality is tested by a vanishing cross product, so no reduction of an arbitrary complex scalar is required. The first bits agree. Cancelling the entire invertible first letter and iterating proves the assertion.

In particular the maximum
$$
\gamma_r=\max_{h,\beta,\ j\ne k}
\left|\tfrac12\operatorname{Tr}(W_jW_k^\dagger)\right|
\quad\text{satisfies}\quad 0\le\gamma_r<1
\tag{3}
$$
by strict Cauchy-Schwarz. The maximum is for a fixed $r\ge1$. A coarse explicit bound is $1-\gamma_r^2\ge 1/[4(2\cdot629^2)^{2r}]$. Indeed, taking both phase denominators even for bit zero, each letter is an integer Gaussian matrix divided by $\sqrt2 D_i$, with $D_i\le629$ independent of the bit. The squared normalized trace has denominator dividing $4(2^r\prod_iD_i^2)^2$.

## 3. A quantitative estimate along either edge

A single layer advances the leading edge of a rightward strip by one site when its rightmost site is the first slot of a gate. For a nonidentity Pauli there the evolved operator has zero partial trace over the new leading site. The input diagonal traceless direction is transported by the swap and an off-diagonal matrix unit stays off-diagonal on the transported wire until the final local rotation. This argument is linear and permits arbitrary coefficients behind the edge. It can be iterated while the sites ahead are identities and no other front reaches them.

Reflection exchanges $u,v$. For the reverse circuit conjugate all sites by $H$. The gate $(H\otimes H)G_h^\dagger(H\otimes H)$ is the entrywise conjugate of the forward gate with $u,v$ exchanged. The matchings occur in reverse order. This operation preserves Pauli supports and all bounds in (3). Thus the argument covers both time directions. For a chosen rightmost site at the initial slice exactly one of the two time directions starts it moving right.

**Strip estimate.** Consider an interval of odd width $w=2r-1$ whose right edge starts moving right. Initialize an arbitrary traceless operator there and identity elsewhere. Evolve for $T\ge r-1$ individual layers, then take normalized partial trace onto the original interval shifted right by $T$ sites. In the geometry of the line the norm of this linear map on traceless operators in $\|\cdot\|_2$ is at most
$$
\gamma_r^{\lfloor(T-r+1)/2\rfloor}.
\tag{4}
$$
The same estimate holds for any finite causal region with no wraparound or other input reaching the retained window. It also holds for the adjoint map. Extra registers carrying arbitrary joint coefficients are allowed by tensoring with the identity on the space of those coefficients, provided the strip factor is traceless.

### Reordering the gates

Follow the wires through the swaps. In initial coordinates with left endpoint zero, the right-going wires $R_i$ start at $2i$ and the left-going wires $L_l$ at $2l+1$. They meet in layer $t=l-i$, with $0\le t<T$. The retained strip has the same $R_0,\ldots,R_{r-1}$ at both ends. Initially the internal left-going wires have labels $0,\ldots,r-2$. Finally they have labels $T,\ldots,T+r-2$.

All interactions with $R_i$ for $i\ge r$ occur before an incident $L_l$ reaches the strip and have identity input on those exterior wires. Interactions with $i<0$ occur after departure and cancel under normalized partial trace. Equivalently, after one moving-window step the discarded site can never catch the window again, and the new site on the right has identity input. We may therefore process the remaining gates in order of increasing $l$, and for each $l$ in decreasing $i$. This preserves order on every wire. All changes of order interchange only disjoint gates.

The first $r-1$ left-going wires give a triangular circuit followed by normalized trace onto the $r$ right-going wires. Its norm is at most one. Wires $l=r-1,\ldots,T-1$ give $T-r+1$ complete columns, each starting with identity on $L_l$ and ending with its normalized trace. The remaining wires give another triangular contraction by adjoining identities and evolving. For $T=r-1$ there are no complete columns.

### Two successive columns

Within a complete column the input bits $j_i$ of the right-going wires control (2). Each right-going wire interacts just once and its output is $H Z(\eta_i)|j_i\rangle$, where $\eta_i$ is its own one-site phase. Thus the column map on an operator $A$ is
$$
\Phi(A)=V(C\circ A)V^\dagger,\quad
V=\bigotimes_i HZ(\eta_i),\qquad
C_{jk}=\tfrac12\operatorname{Tr}(W_jW_k^\dagger).
\tag{5}
$$
The circle denotes entrywise multiplication. For $D$ the projection onto diagonals, write $a=\|DA\|_2^2$ and $b=\|(1-D)A\|_2^2$. The diagonal of $C$ is one. Flatness of $V$ sends a traceless diagonal to an operator with zero diagonal. Hence
$$
\|\Phi(A)\|_2^2\le a+\gamma_r^2 b,\qquad
\|D\Phi(A)\|_2^2\le \gamma_r^2 b.
$$
For the next column the squared norm is at most $\gamma_r^2(a+\gamma_r^2 b)+(1-\gamma_r^2)\gamma_r^2 b=\gamma_r^2(a+b)$. Trace is preserved at every stage. Pairing the columns proves (4).

The bound is useful for fixed width. The constants in (3) can be close to one for wide strips, so a width-independent contraction has not been assumed.
