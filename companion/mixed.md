# Stationary mixed states and the remaining obstruction

## 8. Uniformly local logarithms

Let $\rho_N$ be any full-rank density matrix commuting with $U$, and set $K_N=-\log\rho_N$. In particular $K_N$ is conserved. For a set $S$, let $E_S$ take the normalized partial trace onto $S$ and extend by identity to the ring. Recall $D_x=1-E_{\{x\}^c}$. These projections are diagonal on Pauli strings. Write $B_L(x)$ for a ball of radius $L$ about $x$.

**Theorem C, precise version.** Suppose
$$
\lim_{L\to\infty}\limsup_{N\to\infty}\ 
\max_x\|(1-E_{B_L(x)})D_x K_N\|_{\rm op}=0 .
\tag{12}
$$
Then for every fixed $k$,
$$
\lim_{N\to\infty}\max_{|S|\le k}
\|(\rho_N)_S-2^{-|S|}I\|_1=0 .
\tag{13}
$$
There is no need to bound the norm of the entire logarithm or require translation symmetry of the state. A sufficient hypothesis for (12) is a decomposition into interaction terms for which, uniformly per site, the sum of norms of terms through that site reaching beyond radius $L$ tends to zero. Indeed the two projections subtracted from identity each cost at most two in operator norm.

**Proof.** Put $M_N=\max_x\|D_x K_N\|_{\rm op}$. Suppose along a subsequence $M_N\ge c>0$. Normalize $J_N=K_N/M_N$. Then the analogue of (12) holds for $J_N$ and $\|D_xJ_N\|_{\rm op}\le1$ everywhere.

We claim that each nonidentity Pauli coefficient of $J_N$ on a bounded-length interval tends uniformly to zero. Choose such a Pauli $P$ with rightmost site $x$ and choose the time direction moving it right. Let $T$ be even, tending to infinity with $T/N\to0$. Write $P_T$ for the result after $T$ layers and $y=x+T$. By conservation and the front condition,
$$
|\langle P,J_N\rangle|=|\langle P_T,D_y J_N\rangle|.
$$
At fixed radius $L$ replace $D_y J_N$ by its projection onto $B_L(y)$. The absolute error is at most the operator norm of the omitted tail by normalized Cauchy-Schwarz. Inside the ball only the part on $[y-L,y]$ contributes, since $P_T$ is identity to the right. Pad the input and final intervals to a common fixed odd width $w=2r-1$ covering both original supports on their respective left sides. The projected term in the pairing is bounded by (4), since the projected $D_yJ_N$ has normalized Hilbert-Schmidt norm at most one. First let $N$ tend to infinity with this fixed width, and only then let $L$ grow. This proves the claim.

For each fixed $R$ the operator $E_{B_R(x)}D_xJ_N$ has at most $4^{2R+1}$ coefficients, all covered by the claim. Its operator norm therefore tends to zero uniformly. Now take $R$ large enough that the omitted tails have limsup below $1/2$ by (12). This contradicts $\max_x\|D_xJ_N\|_{\rm op}=1$. Consequently $M_N\to0$.

For a unitary $V$ on one site, $E_{\{x\}^c}K_N$ commutes with $V$, so $\|VK_NV^\dagger-K_N\|_{\rm op}\le 2M_N$. Put $\rho=\rho_N$, $\sigma=V\rho V^\dagger$. Differentiating $\rho^{1-t}\sigma^t$ and using Schatten Hölder gives
$$
\|\rho-\sigma\|_1
\le\int_0^1 \|\rho^{1-t}(\log\rho-\log\sigma)\sigma^t\|_1\,dt
\le2M_N.
$$
Indeed the outside factors have norms one at exponents $1/(1-t)$ and $1/t$. Averaging the four Pauli conjugations depolarizes a site. Iterating on $S$ and using trace-norm contraction of these averages and partial trace bounds the left side of (13) before the limit by $2k M_N$. This proves the theorem.

## 9. Scope of the conclusions

There are two distinct mixed-state consequences. For any fixed body count, even at arbitrary spatial range, exact stationarity of $\rho=e^{-K}/\operatorname{Tr}(e^{-K})$ forces $\rho=I/2^N$ for sufficiently large $N$ if $K$ is a sum of terms of that body count or less. This follows by functional calculus and Theorem A. Theorem B gives the sharp size threshold for two-body terms. In contrast, (12) allows terms involving unbounded numbers of sites and yields an asymptotic conclusion. Neither condition is required in the official question.

A pure eigenprojector $P_\psi$ has $\|P_\psi\|_2^2=2^{-N}$. Its squared weight on the low-degree subspace, as a fraction of this norm squared, is
$$
2^{-N}\sum_{1\le{\rm wt}(P)\le k}
|\langle\psi,P\psi\rangle|^2 .
$$
It is already small by counting strings, even for a product vector. Thus the Hilbert-Schmidt estimate (1) alone cannot control individual expectation values. Similarly regularizing by $\rho=(1-a)P_\psi+a I/2^N$ with fixed $0<a<1$ produces a full-rank stationary state, but its logarithm has a term proportional to $P_\psi$ with coefficient of order $N$. The tail assumption (12) has no justification from regularization. We have not proved convergence of the stationary-window dual bounds to zero. The full-space conjecture in the [registered problem](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005219) remains open.

## 10. Conditional dependence in stationary mixed states

Here is a consequence that can be stated using only entropies of the state. For context see the connection of Markov networks with Gibbs states in [Brown and Poulin](https://arxiv.org/abs/1206.0755). We give the quantitative argument directly.

For a full-rank stationary density $\rho$ on the ring, draw an edge between $i$ and $j$ when $I(i:j\mid{\rm rest})>0$, using the quantum conditional mutual information with natural logarithms and conditioning on **all** other sites. For every fixed $k$ and all sufficiently large $N$, this graph must contain a clique of size $k+1$ unless $\rho$ is maximally mixed. For $k=2$ it must contain a triangle for all even $N\ge4$.

To see this, write $d=2^N$, $\tau=\operatorname{Tr}/d$, $K=-\log\rho$, $J=K-\tau(K)I$, $a=d\lambda_{\min}(\rho)$ and $M=\max(1,4\|J\|_{\rm op})$. For $\Delta=D_iD_j J$ we have $\|\Delta\|_{\rm op}\le M$. Perturb $\rho$ to $\rho_t=\rho+t\Delta/d$ for $0\le t\le s=a/(2M)$. Its trace is unchanged and its smallest eigenvalue is at least $a/(2d)$. The marginals obtained by removing either site do not change. In particular, of the four entropies defining the conditional mutual information only the full entropy changes.

The derivative of $S(\rho_t)$ at zero is $\tau(\Delta K)=\|\Delta\|_2^2$. Along the path the second derivative is bounded below by $-2\|\Delta\|_2^2/a$. Indeed in the eigenbasis of $\rho_t$ the negative second derivative sums the squared entries of $\Delta/d$ times the divided differences of $\log$ at the corresponding eigenvalues, at most $2d/a$ including repeated eigenvalues. Strong subadditivity at the perturbed state gives
$$
I_\rho(i:j\mid{\rm rest})\ge S(\rho_s)-S(\rho)
\ge\frac{a}{4M}\|D_iD_j J\|_2^2 .
\tag{14}
$$
For any auxiliary graph $G$ with clique number at most $k$, every string of weight greater than $k$ contains at least one nonedge. Summing (14) on nonedges therefore gives
$$
\sum_{\{i,j\}\notin E(G)} I_\rho(i:j\mid{\rm rest})
\ge\frac{a}{4M}\left(\|J\|_2^2-\|\Pi_k J\|_2^2\right).
\tag{15}
$$
The sum is over unordered distinct pairs. By (1) the parenthesis is at least $(1-o(1))\|J\|_2^2$, uniformly over such states. Taking $G$ to be the graph of positive conditional mutual information proves the clique claim. At $k=2$ vanishing of the parenthesis would make $J$ a conserved two-body operator, so Theorem B applies directly. The prefactor in (15) may be very small, and the perturbation requires full rank.

## 11. Verification map

[Decode.lean](Decode.lean) implements the reduction and induction on arbitrary bit strings. [Transfer.lean](Transfer.lean) connects the exact gate phases to projective separation. [Gram.lean](Gram.lean) proves strict normalized trace contraction (3) for every pair of unequal words. [Sparse.lean](Sparse.lean) proves the induction from a scalar form of (6) and the abstract packing bound used for (9). These files compile in Lean 4.35.0. The full circuit reordering, gap projection argument, small-ring elimination and mixed-state consequences are separate mathematical arguments. No official target proof is claimed.

[strip.py](strip.py) compares physical and reordered contractions, including entire matrix-unit bases at width one and three. [exact.py](exact.py) uses integer words and rational bounds independently of those floating tests. [checks.py](checks.py) compares (11) with full matrices up through six sites and checks pair geometry and the time-reversal convention. Only the exact modular computations in [pair.py](pair.py) enter the small-size part of Theorem B.
