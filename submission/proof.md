# Strong eigenstate thermalization in symmetry sectors of a fixed three-layer qutrit circuit

Research draft for [Physics Commons PC-5219](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5219).

## 1. Claim and scope

There is one circuit on rings of $3n$ qutrits, defined for every positive integer $n$, with the following two choices of symmetry resolution.

1. **An explicit orbit sector.** Its two defining words can be generated in polynomial time. Its dimension is $n^2 3^n$ for all sufficiently large $n$. The symmetries are translation sums of finite word indicators on the two moving registers.
2. **Sectors of full entropy density.** Put $L=\lfloor n^{1/3}\rfloor$. For each of $3^{2L}$ labels the dimension is $(1+o(1))3^{3n-2L}$, uniformly in the label. Their orthogonal sum occupies a fraction $1-o(1)$ of the Hilbert space. These sectors resolve $2L$ two-point charges and one nonlocal, classical symmetry specified in §6. In particular the all-zero two-point label works. The proof is elementary.

For **each** selected sector $S$ and each fixed $k\ge 1$, with $P_S$ its orthogonal projector, we prove

$$
\sup_{\substack{\psi\in S,\ \|\psi\|=1,\ U\psi=\lambda\psi\\
|\operatorname{supp} O|\le k,\ \|O\|_{\rm op}\le1}}
\left|\langle\psi,O\psi\rangle-
\frac{\operatorname{Tr}(P_SO)}{\dim S}\right|
=O_k((\log n)^{-1/2}).
\tag{1}
$$

The same bound holds with the normalized trace on the **whole** space as the reference for these eigenvectors. Supports can be disconnected and can change with $n$. Eigenvectors include all superpositions within degenerate eigenspaces in $S$. Section 7 gives a faster rate for typical individual orbit sectors.

The [catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) allows a specified symmetry sector of exponential dimension. These resolutions retain substantial classical structure. The first fixes two cyclic words. The second uses a nonlocal symmetry and a growing list of pair observables. No assumption of a fixed finite list of on-site symmetry generators is made. The [registered Lean problem](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005219) imposes the stronger condition of trivial symmetry resolution. This circuit **fails** that test, as shown in §8. This distinction matters for the original physical motivation in [Tsuji, §VI](https://arxiv.org/pdf/2611.22391#page=20).

## 2. The rule

At cell $i\in\mathbb Z/n$ place three successive qutrits $A_i,B_i,C_i$. Use $\mathbb F_3$ for labels, $\omega=e^{2\pi i/3}$, $X|z\rangle=|z+1\rangle$ and $Z|z\rangle=\omega^z|z\rangle$. In time order apply the following layers.

1. At every cell apply $|x,y,z\rangle\mapsto\omega^{x^2yz}|x,y,z+xy\rangle$. This acts by $D(x,y)=X^{xy}Z^{x^2y}$ on $C$ controlled by $A,B$.
2. Swap $A_i$ and $B_i$ in every cell.
3. Swap $B_i$ and $A_{i+1}$ for every $i$.

Each layer has disjoint gates even at $n=1$. The gates are monomial unitaries with entries in $\{0,1,\omega,\omega^2\}$, range at most two lattice spacings and operator norm one. The cell, gates and order of layers are independent of $n$. The moving registers (called tapes below) update by $A'_i=A_{i-1}$ and $B'_i=B_{i+1}$. Hence every diagonal function of the tapes invariant under independent cyclic shifts commutes with $U$ and spatial cell translations. Its spectral projections commute too. All our symmetry operators act as the identity on the data register $C$.

## 3. A criterion that also controls degeneracy

Consider a set $E$ of pairs of tape strings, closed under the two independent rotations. Let $S$ contain the span of exactly these computational tape labels tensored with the entire data space. Suppose the minimum Hamming distance between distinct labels in $E$ exceeds $k$, and both words of each pair have full period $n$. These conditions need only hold eventually for each fixed $k$.

Use tensor products of $X^aZ^b$ as a local operator basis. Any product with a nonzero $X$ exponent on either tape has zero compression to $S$ by distance. For the remaining products denote the $Z$ exponents on the tapes by $c_i,d_i$ and the $X,Z$ exponents on $C$ by $a_i,b_i$. Only the nonidentity products need estimates. Along an orbit starting at any $(A,B)\in E$ write

$$
\begin{aligned}
u_i(t)&=A_{i-t},\qquad v_i(t)=B_{i+t},&
\ell_t&=\sum_i(c_i u_i(t)+d_i v_i(t)),\\
P_i(x)&=b_ix-a_ix^2,&
g_t&=\sum_i P_i(u_i(t))v_i(t).
\end{aligned}
$$

The tape permutation partitions $E$ into disjoint cycles of length $n$. Write the data vector at time $t$ of a cycle as $\xi_t$. For an eigenvector of eigenvalue $\lambda$ these vectors satisfy
$\xi_{t+1}=\lambda^{-1}D_t\xi_t$ with $D_t=\bigotimes_iD(u_i(t),v_i(t))$. Thus all norms on that cycle agree. For $W=\bigotimes_i X^{a_i}Z^{b_i}$, the relation $ZX=\omega XZ$ gives $D_t^\dagger W D_t=\omega^{g_t}W$. Consequently the contribution of a nonempty cycle, divided by its weight $n\|\xi_0\|^2$, equals

$$
\frac{\langle\xi_0,W\xi_0\rangle}{\|\xi_0\|^2}
\frac1n\sum_{t=0}^{n-1}z_t,\qquad
z_t=\omega^{\ell_t+\sum_{s=0}^{t-1}g_s}.
\tag{2}
$$

If $\sum_{s=0}^{n-1}g_s\ne0$ in $\mathbb F_3$, the first factor vanishes by going around the cycle. Otherwise $z_t$ is periodic. There are no cross terms between different tape labels for these products. Therefore a uniform bound $\epsilon$ on the means in (2), allowing the vanishing case to be discarded, bounds every eigenvector expectation of a nonidentity Weyl. This argument makes no nondegeneracy assumption.

For an operator of norm at most one on $j\le k$ sites, orthonormality for the normalized Hilbert–Schmidt inner product gives squared coefficient sum at most one. Its coefficient sum in absolute value is at most $3^j$ by Cauchy–Schwarz. The identity coefficient equals the normalized full trace. The sector trace is an average over an orthonormal eigenbasis in the sector. Thus the two bounds are $3^k\epsilon$ against full trace and $2\cdot3^k\epsilon$ against sector trace.

## 4. From linear character tests to the nonlinear time average

For $M=\lfloor(\log_3 n)/4\rfloor$, assume that for every selected pair the absolute mean of every nontrivial linear character of at most $M$ **distinct** variables from

$$
A_{r-t},\quad B_{s+t},\qquad r,s\in\mathbb Z/n
\tag{3}
$$

is at most $\delta_n$ over $0\le t<n$. Here distinct means a different tape or offset. If $F$ is any modulus-at-most-one function of $m\le M$ such variables, its time average differs from its expectation on independent uniform trits by at most $3^{m/2}\delta_n$. Indeed, Fourier expand on $\mathbb F_3^m$ and use Parseval and Cauchy–Schwarz on the nonconstant coefficients. This is uniform over all choices of offsets.

The tape-only case is immediate. For a nonzero data exponent assume the winding $\sum g_s$ vanishes, as permitted by (2). Using periodicity, average the sum of $z_t$ over $H$ consecutive translates and apply Cauchy–Schwarz in $t$. Expansion gives

$$
\left|\frac1n\sum_t z_t\right|^2
\le \frac1H+\frac2H\sum_{h=1}^{H-1}(1-h/H)
\left|\frac1n\sum_t z_{t+h}\overline{z_t}\right|.
\tag{4}
$$

For any $1\le h<H<n/2$ the correlation exponent is

$$
\ell_{t+h}-\ell_t+\sum_{s=0}^{h-1}\sum_{i:P_i\ne0}
P_i(A_{i-s-t})B_{i+s+t}.
\tag{5}
$$

It involves at most $2k(h+1)$ distinct variables in (3). We first bound its character mean under the independent-trit law. Make a bipartite graph with vertices $U_r=A_{r-t}$ and $V_l=B_{l+t}$ and edges $(i-s,i+s)$ marked by $P_i$. Two equal edges force $2(s-s')=0\bmod n$. Since $|s-s'|<n/2$, they have $s=s'$ and then $i=i'$. This handles even $n$ as well. Each degree is at most $k$, and one fixed nonzero $P_i$ already yields $h$ distinct right vertices.

Integrate over the $V$ variables first. Every incident right vertex requires

$$
e_l+\sum_{r\sim l}P_{rl}(U_r)=0,
$$

where $e_l$ accounts for the linear tape factors. Greedily select right vertices with disjoint neighborhoods. Each choice removes at most $k^2$ right vertices including itself, giving at least $h/k^2$ choices. The equations selected are independent. Fixing all but one neighbor in each leaves a nonconstant polynomial of degree at most two, so each probability is at most $2/3$. The residual tape phase has modulus one. The independent character mean thus has modulus at most $(2/3)^{h/k^2}$.

Take $H=\lfloor(\log_3 n)/(64k)\rfloor$ for large $n$. Then $m\le 2kH\le M$, and the correlation error is at most $n^{1/64}\delta_n$. Summing the geometric bound in (4) gives

$$
|\operatorname{avg}z|^2
\le \frac{1+2\sum_{h\ge1}(2/3)^{h/k^2}}{H}
+ n^{1/64}\delta_n .
\tag{6}
$$

In particular $\delta_n=O(n^{-1/12})$ suffices for (1). The analysis needs no independence between different eigenvectors or successive times.

## 5. First resolution — explicit individual orbit sectors

On each tape resolve the commuting charges $N_w$, the number of occurrences of the finite word $w$ with cyclic boundary conditions, for all $1\le |w|\le n$. Each is the spatial sum of translates of a diagonal cylinder projector. The length-$n$ counts alone distinguish rotation orbits, since $N_w>0$ there exactly for rotations of the tape string. Thus the joint sector for two words contains precisely their independent rotations, with unrestricted data. The same family of conserved densities works at every size. It has unbounded range as the word length grows.

One can equivalently use a single additive charge with a fixed rapidly decaying interaction. Enumerate all pairs (tape, nonempty word) by increasing length, then by tape and lexicographic order, starting at $s=1$. Use

$$
Q_n=\sum_{s:\,|w_s|\le n}2^{-s^2}N_{w_s}(T_s).
$$

The local density has a norm tail beyond length $r$ bounded by $\sum_{s>r}2^{-s^2}$, uniformly in volume. If two pairs are in different rotation orbits, their length-$n$ counts differ somewhere. Let $s$ be the largest differing index. After clearing $2^{s^2}$ in a putative equality of charges, every earlier term is divisible by $2^{2s-1}$. But the last difference has absolute value between $1$ and $n$, and $s\ge n$ implies $2^{2s-1}>n$. Thus the charge distinguishes precisely the same sectors. Its one-parameter symmetry is $\exp(itQ_n)$. Exact resolution here encodes extensive information and can require very high precision.

### The two words

Take the least prime $p>n$ congruent to $1\bmod 3$, the least positive quadratic nonresidue $D\bmod p$ and the least integer $w>1$ below $p$ with $w^3=1\bmod p$. For nonzero $x$ define $s(x)\in\mathbb F_3$ by $x^{(p-1)/3}=w^{s(x)}\bmod p$, and set $s(0)=0$. Use

$$
A_j=s(j),\qquad B_j=s(j^2-D),\qquad 0\le j<n .
\tag{7}
$$

The [prime number theorem for arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf) gives $p\le 2n$ eventually by subtraction at $2n$ and $n$ in the fixed class $1\bmod 3$. Trial division and the displayed finite searches are polynomial time in $n$. The prime and the words specify only the sector.

### Character estimate

Split the time interval into at most $m+1$ consecutive pieces at the wrap points of the $m$ variables. On any piece, a nontrivial character, after dropping zero coefficients, is $\chi(F(t))$ except at at most $m$ arguments. Here $\chi(x)=\omega^{s(x)}$ off zero and $\chi(0)=0$. The factors of $F$ have exponents $1$ or $2$ and are linear polynomials $a-t$ or monic quadratics $(b+t)^2-D$ over $\mathbb F_p$. Within either family, different offsets give different constants modulo $p$ since the unwrapped arguments on that piece are distinct integers in $[0,n)$. The quadratics are irreducible, distinct because $p$ is odd, and coprime to the linear factors. Thus the root set over the algebraic closure has size $1\le d\le2m<p$ for large $n$, with multiplicities one or two.

Here are details for incomplete sums. Write $f(t)=\chi(F(t))$ and $\widehat f(a)=\sum_{t\bmod p}f(t)e^{2\pi iat/p}$. Squaring in modulus and grouping by differences gives

$$
|\widehat f(a)|^2\le p+\sum_{h\ne0}
\left|\sum_{t\bmod p}\chi(F(t+h)F(t)^2)\right|.
$$

A nonzero translation cannot preserve the nonempty root set of size $d<p$, as each translation orbit has size $p$. In particular the shifted polynomial has an unmatched root of multiplicity one or two. The product inside $\chi$ is not a cube and has at most $2d$ distinct roots. The [multiplicative Weil bound, Theorem 5 in Bayer, Mészáros, Rónyai and Szabó](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35) bounds each inner modulus by $(2d-1)\sqrt p$ after factoring out a leading constant. It follows that $\max_a|\widehat f(a)|\le\sqrt{2d+1}\,p^{3/4}$.

For an interval $J$ modulo $p$, the geometric series bound gives $|\widehat{1_J}(a)|\le p/(2\min(a,p-a))$ for $1\le a<p$, and the zero mode is at most $p$. Fourier inversion therefore bounds the incomplete sum by $(2+\log p)\max_a|\widehat f(a)|$. Including the exceptional zeros, summing pieces and dividing by $n$ gives, uniformly for $1\le m\le M$,

$$
\delta_n\le \max_{1\le m\le M}
\frac{m+1}{n}\left[m+(2+\log p)\sqrt{4m+1}\,p^{3/4}\right]
=O((\log n)^{5/2}n^{-1/4}).
$$

Rotations are absorbed into the offsets. Testing differences of letters at any two distinct offsets of one tape and using $1_{x=0}=(1+\omega^x+\omega^{-x})/3$ gives distance $(2/3+o(1))n$ uniformly between different shifts. This supplies full periods, dimension and separation for §3. Equation (6) proves (1) for the explicit words.

## 6. Second resolution — sectors with the entropy density of the whole space

This construction does not require the number theory of §5. It allows exponentially many pairs of cyclic words **within one sector**. We give exact symmetry labels, a distance argument and a dimension estimate.

### Symmetries

Set $L=\lfloor n^{1/3}\rfloor$ and keep $M=\lfloor(\log_3 n)/4\rfloor$. For each tape $T=A,B$ resolve the eigenvalues of the diagonal unitaries $\omega^{R_d(T)}$ with

$$
R_d(T)=\sum_{i\bmod n} T_iT_{i+d}\pmod 3,\qquad 1\le d\le L.
\tag{8}
$$

Also resolve one diagonal involution $J$, with value $+1$ when the following classical condition holds and $-1$ otherwise. For every list of $1\le m\le M$ distinct triples $(T_j,r_j,\sigma_j)$ with tape $T_j$, offset $r_j\bmod n$ and direction $\sigma_j\in\{1,-1\}$, and any $\eta_j\in\{1,2\}$, require

$$
\left|\sum_{t=0}^{L-1}\omega^{\sum_j\eta_j (T_j)_{r_j+\sigma_j t}}\right|\le L^{3/4}.
\tag{9}
$$

This test uses only linear statistics of tape letters. It does not use the controlled gate, its eigenvectors, observable time averages, or data labels. All tests are permuted by independent tape rotations. These commuting symmetries would be conserved for *any* data dynamics controlled by the same translating tapes. Condition (9) is nonlocal. It has a finite exact evaluation procedure by squaring the integer squared modulus and comparing with $L^3$.

Take $J=+1$ and **any** prescribed pair-charge vector, for example zero. For the finitely many sizes at which the selected sector is empty, take the orbit sector of §5 instead. Nonemptiness is decidable by finite enumeration. The count below proves eventual nonemptiness for every label.

### Uniformity and protection against local changes

Partition $0\le t<n$ into blocks of length $L$ and a remainder. The offset freedom in (9) gives $\delta_n\le L^{-1/4}+L/n=O(n^{-1/12})$ for (3). In particular the two tapes have full periods by the same two-letter argument as in §5.

Suppose $T'=T+e$ differs at $1\le j\le k$ places on one tape, with all charges (8) unchanged. For every $1\le d\le L$,

$$
\sum_{i:e_i\ne0}e_i(T_{i+d}+T_{i-d})=-\sum_i e_i e_{i+d}.
\tag{10}
$$

The right side vanishes except for at most $j^2$ values of $d$ when $L<n$. Thus the character sum of the left side over $d=1,\ldots,L$ has modulus at least $L-2j^2$. But its $2j$ triples, after putting $t=d-1$, are distinct and $2j\le M$ eventually. Equation (9) bounds the same modulus by $L^{3/4}$, a contradiction. This argument on either changed tape establishes the distance between **all** distinct labels of the sector, including labels on different orbits. Sections 3–4 now apply.

### Counting each sector

First take $T$ uniform on $\mathbb F_3^n$. For nonzero $\lambda\in\mathbb F_3^L$ write $Q=\sum_d\lambda_d R_d$, and let $D$ be the largest active lag. The polar form has matrix acting by
$(Kx)_i=\sum_d\lambda_d(x_{i-d}+x_{i+d})$.
For $2L<n$ its nullity is at most $2D$. Indeed, the first $2D$ entries determine the rest from the equations at $i=D,\ldots,n-1-D$ since the leading coefficient $\lambda_D$ is nonzero. For any linear form $b$, differencing its quadratic character sum gives

$$
\left|\mathbb E_T\omega^{Q(T)+b(T)}\right|^2
=\mathbb E_h\omega^{Q(h)+b(h)}\mathbb E_T\omega^{T^\top Kh}
\le 3^{-(n-2L)} .
\tag{11}
$$

For the inequality take absolute values and count the kernel. Expanding the indicators of $R(T)=a$ and of $s$ fixed coordinates $T_I=x$ in characters, the zero quadratic frequency contributes exactly $3^{-L-s}$ after summing linear frequencies. All other terms together have absolute value at most $3^{-(n-2L)/2}$ by (11). Uniformly in $a,I,x$ for $s\le ML$,

$$
\Pr(R(T)=a,T_I=x)=3^{-L-s}(1+O(3^{-n/2+2L+ML})).
\tag{12}
$$

The tapes are independent when conditioned separately on their charge labels. Consequently any event involving at most $ML$ coordinates per tape has its iid probability multiplied by $1+o(1)$ uniformly under these conditions, by summing the pointwise bounds and dividing by the corresponding marginals.

It remains to show that (9) holds with high probability. Fix one test. Under independent uniform letters, each time summand has expectation zero unless two triples on the same tape coincide in index at that time. Equal directions with distinct offsets never coincide. Opposite directions give at most two solutions modulo $n$ per pair. Thus the modulus of the expected sum is at most $m^2$. Each letter occurs in at most $m$ summands. If it occurs $a_v$ times, either real component changes by at most $2a_v$ on changing that letter, with $\sum_v(2a_v)^2\le4m^2 L$.

For completeness, expose independent letters successively. The successive conditional expectation differences for a real component are centered with conditional range lengths at most $2a_v$. A centered variable with range length $c$ has log moment generating function at most $s^2c^2/8$, since its second derivative is the variance under exponential tilting, bounded by $c^2/4$. Iteration and the exponential Markov inequality give a two-sided tail $2\exp(-2u^2/\sum_v(2a_v)^2)$ at distance $u$. Apply this to the real and imaginary parts. For large $n$, $M^2\le L^{3/4}/2$, so the failure probability is at most $4\exp(-\sqrt L/(16M^2))$. Each test reads at most $ML$ coordinates, so (12) transfers this bound up to a relative $1+o(1)$ for every pair-charge label. There are at most $\sum_{m=1}^M(8n)^m$ tests. Their union has probability $o(1)$ since $M=O(\log n)$ and $\sqrt L$ grows polynomially.

Taking $s=0$ in (12) and including the unrestricted data factor gives the claimed $(1+o(1))3^{3n-2L}$ dimension **for every label**. In particular $(3n)^{-1}\log\dim S\to\log3$. This proves the second assertion. The direct sum counts the covered dimension only. We do not infer (1) for superpositions across different charge labels.

## 7. Typical individual orbits — a faster estimate

There is a third useful perspective. Choose each initial tape letter independently and uniformly. Resolve individual tape rotation orbits as in §5. With probability tending to one, word counts of length only $\lceil6\log_3 n\rceil+1$ suffice to select exactly those orbits. For each fixed $k$ the bound in (1) now improves to

$$
O_k\left(\frac{(\log n)^{3/2}}{\sqrt n}\right)
\tag{13}
$$

with high probability. This argument uses neither character sums over primes nor the nonlocal test (9).

### Moment estimate, including even rings

Fix all offsets, the probe, and the starting rotations. Denote $S_z=n^{-1}\sum_t z_t$. Expand $\mathbb E|S_z|^{2m}$ over endpoints $t_1,\ldots,t_{2m}$ in $[0,n)$ with signs $\varepsilon_j=1$ for $j\le m$ and $-1$ otherwise. Put

$$
\sigma(s)=\sum_j\varepsilon_j1_{s<t_j}\quad\text{in }\mathbb F_3.
$$

The circular difference $\sigma(s)-\sigma(s-1)=-\sum_{j:t_j=s}\varepsilon_j$ holds even at zero because the signs sum to zero. The exponent of this moment term is a linear tape phase plus

$$
\sum_{s=0}^{n-1}\sum_i\sigma(s)P_i(A_{i-s})B_{i+s}.
\tag{14}
$$

Here starting rotations have been absorbed into the words. Let $N=n/\gcd(2,n)$ and put
$R=\max_j\min_{l\ne j}\operatorname{dist}_{\mathbb Z/N}(t_j,t_l)$, using cyclic distance on the residues of the endpoints.

Suppose some $P_i\ne0$. Combine identical edges of (14). For odd $n$ the coefficient on $(i-s,i+s)$ is $\sigma(s)P_i$. For even $n$ it is precisely

$$
\sigma(s)P_i+\sigma(s+N)P_{i+N},
\tag{15}
$$

with indices modulo $n$, because equality of two edges forces $2(s-s')=0\bmod n$. If $R>0$ choose an endpoint attaining $R$. At this time the polynomial coefficient for our fixed $i$, viewed as a sequence in $s$, jumps by $\pm P_i$. The other summand in (15) cannot jump simultaneously. No further jump occurs at positive distance less than $R$ on either side. Hence one of the two stretches of length $R$, just before the endpoint or starting there, has nonzero coefficients throughout. This supplies at least $R$ distinct incident right vertices $i+s$.

Every nonzero merged polynomial is nonconstant of degree at most two. The degree of a vertex in the graph is still at most $k$, since each data position determines at most one time at that vertex. The integration argument of §4 bounds the modulus of the moment term by $\theta^R$ with $\theta=(2/3)^{1/k^2}$. For $R=0$ this is the trivial bound. No winding assumption is needed in this proof.

For $R\le h$ give every endpoint a partner within cyclic distance $h$ modulo $N$. There are at most $(2m)^{2m}$ partner maps. In the undirected graph of a fixed map, each component has at least two vertices, so the component count $c$ is at most $m$. Pick one root time per component and extend along spanning trees. Each child has at most $B=\min(n,4(h+1))$ choices, allowing two lifts. Thus there are at most

$$
(2m)^{2m}n^c B^{2m-c}
\le (2m)^{2m}n^m[4(h+1)]^m
$$

tuples. Bound the count with $R=h$ by this cumulative count and sum over $h\ge0$. Since $(h+1)^m\le m!\binom{h+m}{m}$,

$$
\mathbb E|S_z|^{2m}
\le \frac{(2m)^{2m}4^m m!}{n^m(1-\theta)^{m+1}} .
\tag{16}
$$

For a tape-only nonidentity character, the expectation of a term vanishes if any endpoint's letters are disjoint from all the others. For a fixed partner endpoint, overlap gives at most $k^2$ possible times by equating one letter on a common tape. The same forest count bounds the moment by $(2m)^{2m}n^{-m} k^{2m}$.

In either case the $2m$-norm is at most $12k^2m^{3/2}/\sqrt n$ using $1-\theta\ge1/(3k^2)$ by concavity. Markov's inequality at twice this norm bound costs at most $4^{-m}$. There are at most $n^2(27n)^k$ choices of rotations and nonidentity Weyls of support at most $k$, by padding an ordered list with identities. Taking $m=\lceil(k+5)\log_2(27n)\rceil$ and summing the failure probabilities over $1\le k\le3n$ gives $o(1)$. The two-letter test from §5 again proves linear separation between rotations. Applying §3 proves (13) simultaneously for every fixed $k$ on these good samples.

### Range of the word counts

Set $r=\lceil6\log_3 n\rceil<n/2$ for large $n$. For two starts separated by nonzero $d$, equality of the length-$r$ windows on a tape imposes $r$ equalities $T_i=T_{i+d}$ for $i$ in a cyclic interval of length $r$. These edges form a forest. Indeed a complete orbit of addition by $d$ consists of equally spaced points with spacing $\gcd(d,n)\le n/2$ and cannot lie in that interval. This also precludes a doubled edge for a two-cycle. Thus equality has probability $3^{-r}$. The union bound over both tapes costs at most $2n^2 3^{-r}$.

When all such windows on one tape are distinct, each length-$r$ word that occurs has a unique successor, read from the length-$(r+1)$ counts. These successors form one cycle visiting the $n$ observed words. Any tape with the same counts follows that cycle and differs only by rotation. This proves the logarithmic range assertion. For the deterministic words of §5 the incomplete sum bound there applies on any subinterval, giving an $O(n^{3/4}\log n)$ upper bound on a run of equal symbols between two distinct rotations. Thus length $\lceil n^{4/5}\rceil+1$ counts already suffice eventually for those words too.

## 8. Boundary of the result

Both tapes identically zero give a fixed tape configuration and the identity on the data. The all-zero product vector is an exact eigenvector with $\langle Z_{C_0}\rangle=1$, whereas the full normalized trace is zero. The Hermitian part of this observable has the same discrepancy and norm one. Thus whole-space strong ETH is false for this circuit at **every** size. Large sector dimensions or coverage of a fraction tending to one do not repair the maximum over exceptional eigenstates.

Our conclusions concern strong diagonal ETH in the symmetry sectors of §§5–7. They do not imply decay of all dynamical correlations, absence of conservation laws, level repulsion, or an answer to the unrestricted Lean target. Whether this form of symmetry resolution is suitable for a particular physical application is a separate question.
