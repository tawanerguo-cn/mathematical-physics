# Residual entropy and thermal activation in fractional quantum Hall contact models

**Abstract.** At finite repulsion, states of strictly positive energy can contribute to the entropy of a partially filled Landau level even as the temperature tends to zero. We bound this contribution on closed surfaces that become locally planar as the magnetic flux $L$ grows. At the densest filling of the Read–Rezayi and Haffnian contact models, every mixed state of mean energy $o(L)$ has entropy $o(L)$. The proof counts locally allowed polynomial degrees in overlapping orbital subspaces and requires no spectral gap. For Laughlin interactions of pair exponent $m\ge2$, sampling holomorphic functions in real-space disks yields the exclusion-statistics entropy at every fixed $0<\nu<1/m$, both in subextensive energy windows starting at zero and for arbitrary cooling rates. For fermionic Laughlin $V_1$ on the sphere and Moore–Read on the sphere and large flat tori, we assume that zero modes exist and the filling stays bounded away from zero. Local energy reduction and sparse excitations then bound the logarithm of the ratio of the count in $(0,E]$ to the zero-mode degeneracy above and below by positive multiples of $E\log(L/E)$ for $E_*\le E\le e_*L$. The excess entropy per flux quantum obeys two-sided exponential bounds in inverse temperature, uniformly in size.

<a name="sec-1"></a>

## 1. Introduction

In a finite lowest Landau level, a positive contact Hamiltonian assigns zero energy to wave functions that vanish to prescribed orders at particle coincidences. If there are $d_N>0$ such independent states at fixed particle number $N$, the canonical entropy tends to $\log d_N$ as the temperature tends to zero. With increasing magnetic flux $L$, the same argument gives no uniform control of the positive spectrum. Even a first excited level at fixed energy would matter for the entropy per flux quantum if its multiplicity exceeded $d_N$ by an exponential factor in $L$.

The natural energy scale for the residual entropy is therefore an entire interval $[0,E_L]$ with $E_L=o(L)$. A bound on the von Neumann entropy of every state of mean energy $o(L)$ controls the logarithm of the rank of this interval by taking its normalized spectral projection. It also applies directly to the canonical state at any temperature $T_L\to0$ if the ground-state energy is subextensive. Both applications concern the entropy of the whole system in a fixed particle-number sector.

We first consider the Read–Rezayi and Haffnian interactions on closed surfaces whose local geometry and magnetic field approach those of the uniform plane. At the densest filling $\nu_0$ allowed by the collision constraints we prove that the entropy per flux quantum vanishes. Low contact energy forces the reduced state in almost every fixed window of Taylor orbitals to lie close to a space determined by the local zeros. Counting the allowed degrees bounds the entropy in each window. A covering inequality for overlapping orbital subspaces then controls the global entropy. This argument needs no gap, and the Haffnian model on a growing flat torus illustrates how many states can approach zero energy while the entropy density still vanishes.

Below $\nu_0$ the degree estimate leaves room for an extensive entropy. In the Laughlin case $\nu_0=1/m$, the zero modes already realize the exclusion-statistics entropy obtained in the hard-core limit. To bound the additional contribution at finite coupling we sample wave functions on typical configurations in large disks. Of the $m$ required zeros at a pair coincidence, $m-1$ reduce the number of sampling points needed, while the remaining zero requires distinct occupied points. The resulting binomial count gives the sharp entropy bound. Its strict concavity also constrains density fluctuations in states attaining that bound.

The leading entropy leaves a second question open. How many strictly positive eigenvalues contribute above the zero-mode degeneracy at small nonzero temperature? We answer this for the spherical fermionic Laughlin $V_1$ interaction and the fermionic Moore–Read interaction on the sphere and flat tori with diverging shortest period. An energy-lowering map bounds the partition function by comparing sectors with different particle numbers. Independently, local rotations at separated positions give a lower bound within the original sector. Both estimates retain the full factor $d_N$, which can itself grow exponentially below the densest filling. This gives uniform bounds on the thermal correction even for fillings approaching the densest value with system size.

<a name="sec-2"></a>

## 2. Entropy bounds from local collision constraints

We begin with the constraint common to all three counting problems. If the energy per flux quantum vanishes, every fixed set of local Taylor coefficients must satisfy the penalized collision relations up to an error that vanishes on average. The entropy estimate requires a quantitative bound on the number of independent coefficients left by these relations. We first give that bound in terms of the filling and two model parameters.

### 2.1 Contact Hamiltonians and the entropy bound

Let $X$ range over closed surfaces with magnetic flux $L\to\infty$, under the assumptions of [the bulk compression energy theorem](../11-Gaps-and-compression/paper.md#sec-4). In magnetic length units, neighborhoods of each fixed radius converge to the plane with a uniform magnetic field, uniformly in the center. The smoothness assumptions are given in the [local holomorphic kernel lemma](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). Examples include round spheres and flat tori whose shortest period tends to infinity. We allow arbitrary flat unitary twists. Write $d\mu=d{\rm Area}/\pi$ and denote the magnetic field in these units by $b$, with $b\to1$, $L=\int b\,d\mu$, and $V=\mu(X)\sim L$. The lowest Landau level consists of holomorphic sections. The inner product may include a size-dependent measurable weight $0<a\le w\le A<\infty$. The diagonal limit of the unweighted holomorphic projection kernel gives $D/L\to1$ for the one-particle dimension $D$. Changing the inner product leaves $D$ unchanged.

The contact Hamiltonian $H$ is the integral of a sum of squared local annihilation operators. A pair $(s,T)$ in the table specifies a penalty on every coefficient of total degree $<T$ in the relative variables of the local holomorphic part of an $s$-particle wave function, integrated over the common position against $d\mu$. Here $T$ is a degree threshold. We use $T$ for temperature only in thermodynamic formulas. Each such coefficient defines a row of the annihilation operator, with normalization $\sqrt{N!/(N-s)!}$ on the first $s$ particles. The strength of each row has a fixed positive lower bound. The integer parameters of the models are fixed. The constants $\gamma$ and $c$ enter the minimum degree and the trace bound, respectively.

| Family | Exchange sign | Penalties $(s,T)$ | Densest filling $\nu_0$ | $\gamma$ | $c$ |
|---|---|---|---|---|---|
| Read–Rezayi, $k\ge1,M\ge0$ | $(-1)^M$ | $(2,M)$ and $(k+1,M\binom{k+1}2+1)$ | $k/(kM+2)$ | $M/2+1$ | $3k/(k+2)$ |
| Haffnian, $R\ge2$ | $(-1)^R$ | $(2,R-2)$ and $(3,3R-2)$ | $1/R$ | $R/2+1$ | $2$ |

The case $k=1$ gives the Laughlin model with pair exponent $M+2$, and $k=2$ gives the Moore–Read family. For the upper bound below one may add arbitrary positive terms or use [the corresponding sum of fixed-body projections](../../supplementary/Contact-interaction-compression/复核/赝势通道与局部全纯行.md). For a fixed number of particles the norm of the unit-strength contact operator is uniformly bounded, so the sum of projections controls the contact energy. In the Read–Rezayi family one may also retain all pair rows and restrict the clustering penalty to [a single specified direction](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md). We address this modification when proving concentration of the local states.

**Theorem 2.1.** Consider any normalized $N$-particle density matrix $\rho$ and suppose that
$$
 N/L\longrightarrow \nu,\qquad
 L^{-1}{\rm Tr}\,\rho H\longrightarrow0 .
$$
Then $\nu\le\nu_0$ and, with entropy measured using natural logarithms,
$$
 \boxed{\displaystyle
 \limsup_{L\to\infty}\frac{S(\rho)}{L}
 \le \pi\sqrt{\frac{c}{3}\nu\left(1-\frac{\nu}{\nu_0}\right)} .} \tag{2.1}
$$
In particular, at $\nu=\nu_0$ we have $S(\rho)=o(L)$. The particle number and flux need not admit exact zero modes at every size, and $\rho$ need not be translation invariant.

If $E_L\ge0$ and $E_L/L\to0$, applying the theorem to the uniform mixture of states up to energy $E_L$ gives, at the densest filling,
$$
 \log\!\left(1+\operatorname{rank}\mathbf1_{[0,E_L]}(H)\right)=o(L). \tag{2.2}
$$
Equation (2.2) holds automatically for an empty window. More generally, any orthonormal family with mean energy $o(L)$ has at most $\exp(o(L))$ members.

The collision relations take a particularly simple form before orthonormalizing the Taylor orbitals. We therefore first count homogeneous polynomials in the original coordinates, and then transfer this count to the orthonormal orbitals by a triangular change of basis. A separate concentration estimate is needed because the states under consideration can have positive energy. We take $L\to\infty$ at fixed window dimension $r$ throughout these steps. Only after combining the local entropies do we let $r\to\infty$.

### 2.2 Polynomial degrees in an orbital window

At a center $x$, write the holomorphic part of the annihilation field as $\mathfrak a_x(z)=\sum_{i\ge0}a_i z^i/\sqrt{i!}$. Orthonormalize these orbital functionals in increasing order of degree to obtain canonical annihilation operators $d_i$. Let $Q_r(x)$ be the one-particle projection onto the first $r$ modes. At any fixed order the transformations $d_i=\sum_{j\le i}u_{ij}a_j$ and their inverses are uniformly bounded lower triangular matrices, as shown in [Lemma 4.2 on bulk compression energy](../11-Gaps-and-compression/paper.md#sec-4). Denote the reduced state on the window by $\rho_x$ and set
$$
 n=\sum_{i<r}d_i^*d_i,\qquad J=\sum_{i<r}i\,d_i^*d_i,\qquad
 Y_r=rn-J=d\Gamma\!\left(\sum_{j=1}^r Q_j(x)\right). \tag{2.3}
$$
Here $d\Gamma$ denotes summation of a one-particle operator over all particles. We also use $n$ for a particular value of the local particle number.

Let $\mathcal V_{n,j}$ be the space of homogeneous polynomials in $n$ variables of total degree $j$ with the prescribed exchange symmetry that satisfy all collision constraints of the model. Set $h_n(j)=\dim\mathcal V_{n,j}$. By the [graded dimension theorem](../../supplementary/Quantum-Hall-area-laws/复核/分次数的多项式维数.md), the lowest degree with a nonzero space satisfies
$$
 d_n\ge n^2/(2\nu_0)-\gamma n.
$$
Choose an integer $n_0>2\nu_0(r-1+\gamma)$. Then $d_n>(r-1)n$ for all $n\ge n_0$.

For $n<n_0$, map $\bigoplus_{j=0}^{(r-1)n}\mathcal V_{n,j}$ into the $n$-particle space on $r$ orbitals. Specifically, write a polynomial as an array of coefficients in the basis $z_1^{i_1}\cdots z_n^{i_n}/\sqrt{\prod i_\ell!}$, apply the triangular transformation above to each index, and retain only entries for which all output indices are $<r$. Combine these entries into occupation amplitudes according to the exchange symmetry. If the output indices have multiplicities $m_i$, divide the corresponding ordered coefficient by $\sqrt{\prod m_i!}$. This is precisely the factor that recovers occupation-basis amplitudes from matrix elements of products of annihilation operators. An overall constant leaves the image unchanged.

Denote the image by $W_{x,n}$, set $W_{x,n}=0$ for $n\ge n_0$, and let $P_x$ be the projection onto $\bigoplus_n W_{x,n}$. All these projections are measurable. Locally, one may write the projection onto the range of a matrix $C$ as $\lim_{t\downarrow0}C(C^*C+tI)^{-1}C^*$. By triangularity, outputs with index sum at most $j$ depend only on inputs of total degree at most $j$. Thus
$$
 {\rm rank}\,\big(\mathbf1_{\{J\le j\}}|_{W_{x,n}}\big)
 \le\sum_{l\le j}h_n(l). \tag{2.4}
$$
In particular, the right-hand side also bounds the number of eigenvalues at most the integer $j$ in the orthogonal compression of $J$ to $W_{x,n}$. More precisely, list all allowed degrees in nondecreasing order as $b_1,b_2,\ldots$, repeating each degree according to its multiplicity $h_n(l)$. The $i$th eigenvalue of the compression is at least $b_i$, since every $i$-dimensional subspace of $W_{x,n}$ contains a nonzero vector orthogonal to all coordinates with $J<b_i$. This application of the min–max principle requires no commutation assumption on $P_x$ and $J$.

For any real $\xi$, introduce
$$
 G=J+\gamma n-\xi n/\nu_0+\xi^2/(2\nu_0),\qquad G_W=P_xGP_x|_{{\rm ran}\,P_x}.
$$
The degree bound above ensures that $G_W\succeq0$. For every $\lambda>0$,
$$
 \begin{aligned}
 {\rm Tr}_{W}\exp(-\lambda G_W)
 &\le\sum_{n,j} h_n(j)\exp\!\left[-\lambda
   \left(j+\gamma n-\xi n/\nu_0+\xi^2/(2\nu_0)\right)\right]\\
 &\le \exp\!\left(\frac{\pi^2 c}{6\lambda}\right).
 \end{aligned} \tag{2.5}
$$
For the first family, the last step uses the [trace bound from affine characters](../../supplementary/Quantum-Hall-area-laws/复核/仿射特征标与熵的上界.md). For the second, it uses the partition and Gaussian sums for an arbitrary charge center in [Section 2.4 of the spherical area law](../15-Entanglement-area-laws/paper.md#sec-2). One can also prove (2.5) entirely by elementary partition estimates, taking $c=k$ for the first family.

### 2.3 Concentration of local states at low energy density

Write $\overline f=V^{-1}\int_X f(x)d\mu(x)$. Under the hypotheses of Theorem 2.1, we will show that for each fixed $r$,
$$
 \overline{\varepsilon_x}\longrightarrow0,\qquad
 \varepsilon_x={\rm Tr}\,(I-P_x)\rho_x,\qquad
 \overline{{\rm Tr}\,n^2\rho_x}=O_r(1). \tag{2.6}
$$

We start with the case in which all channels are present. For a pure state $\psi$, let $e_\psi(y)$ denote its local energy and set $u_\psi(x)=\int_{B(x,5)}e_\psi(y)d\mu(y)$. For a mixed state, average the following estimates over its pure components and denote the corresponding average by $u_\rho$. The volume bound for balls of fixed radius gives $\overline{u_\rho}=o(1)$.

**Restricting the particle number in a larger window.** Take $K\ge\max(r,1+(r-1)n_0)$ and $\Pi_B=\mathbf1_{\{n_{[K]}\le B\}}$, where $n_{[K]}$ is the total occupation of the first $K$ modes. For fermions take $B=K$. For bosons, [Lemma 4.4 on bulk compression energy](../11-Gaps-and-compression/paper.md#sec-4) gives
$$
 \langle n_{[K]}^2\rangle_\psi\le C_K(1+u_\psi(x)).
$$
This step only requires a penalty for annihilating a fixed number of particles at the same point. For the bosonic Haffnian, three coincident particles suffice when $R=2$, and two suffice when $R\ge4$. Thus the second-moment bound in (2.6) holds for both statistics, and
$\|(I-\Pi_B)\psi\|^2\le C_K(1+u_\psi(x))/B^2$.

**Recovering the linear relations among holomorphic coefficients.** For $n\le n_0$, truncate
$$
 \prod_{a=1}^n\mathfrak a_x(z_a)\,\Pi_B\psi
$$
at total degree $(r-1)n$ to obtain a polynomial $F$ with values in the Hilbert space of the remaining particles. Fixing the order of the factors gives a single consistent convention for fermionic signs. For each group of particles subject to a penalty, expand the penalized coefficients in the relative variables further in the common center of that group and the spectator variables. Each coefficient obtained this way from $F$ satisfies
$$
 \left\|\big(\text{product of spectator Taylor annihilation operators}\big)
        B_{s,\alpha,t}(x)\Pi_B\psi\right\|
 \le C_{r,K,B}\sqrt{u_\psi(x)} . \tag{2.7}
$$

Here $B_{s,\alpha,t}$ extracts the coefficient of order $t$ in the common center and of multi-index $\alpha$ in the relative variables. By [Lemma 4.3 and equation (4.12) on bulk compression energy](../11-Gaps-and-compression/paper.md#sec-4), the squared norm of this row applied to the original state is bounded by $C_Ku_\psi(x)$. The row involves only the first $K$ modes and lowers $n_{[K]}$ by exactly $s$, so inserting $\Pi_B$ on the input side cannot increase the norm. Each remaining spectator operator has norm at most $C_K\sqrt B$ on the resulting subspace, which gives (2.7).

All these coefficients result from applying a fixed finite matrix to the coefficient array of $F$. Its kernel is precisely $\bigoplus_{j\le(r-1)n}\mathcal V_{n,j}$, since the changes of variables to relative coordinates, the common center, and spectator coordinates are linear, and one can check the collision constraints degree by degree. The smallest nonzero singular value of this matrix bounds the distance from $F$ to the kernel by $C_{r,K,B}\sqrt{u_\psi(x)}$ in the Euclidean norm of the finite coefficient array. If the matrix has no rows, the distance is already zero. Tensoring with a space of remaining particles of arbitrary dimension leaves the estimate unchanged.

**Recovering window amplitudes from the coefficients.** Apply the bounded triangular change of basis defining $d_i$. For $n<n_0$, project each output amplitude further onto the vacuum of the first $r$ modes. This selects exactly the component of $\Pi_B\psi$ with $n$ particles in the window, leaving vectors in the exterior Fock space. We place the window first in the Fock ordering and annihilate its particles in a fixed order. Since the same projection acts on all remaining vectors, the distance of these components from the tensor product of $W_{x,n}$ with the exterior space is still at most $C_{r,K,B}\sqrt{u_\psi(x)}$.

For $n=n_0$ the kernel is zero, and we omit the vacuum projection. Apply all ordered products of $n_0$ window annihilation operators to $\Pi_B\psi$. The sum of their squared output norms equals the expectation of $n(n-1)\cdots(n-n_0+1)$ in this vector. The preceding estimate bounds this expectation and hence the total probability of $n\ge n_0$. Combining these bounds and removing $\Pi_B$ by the triangle inequality gives
$$
 \varepsilon_x\le C_{r,K,B}\,u_\rho(x)
                 +C_K(1+u_\rho(x))/B^2.
$$
Taking the limit along the sequence of surfaces and then letting $B\to\infty$ proves (2.6).

**Retaining a single clustering direction.** For bosons with $M\ge2$, replace $\Pi_B$ by the spectral projection onto values $\le B$ of the local number operator $\Lambda_x$ in the [single-channel estimates](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md). In its range the first $K$ modes still contain at most $B$ particles. The row decomposition and the truncation estimate in that argument recover (2.7). The probability outside the projection is now bounded by $C_K(1+u_\rho)/B$, which can still be made arbitrarily small. For fermions the spectator annihilation operators are bounded, so the row decomposition and local holomorphic estimates apply directly without truncation. Exchange symmetry or the two-body constraints handle the cases $M=0,1$ or $k=1$ directly.

### 2.4 Entropy and auxiliary energy in each window

Fix $r,\xi$ and $\lambda>0$. Within the window, discard only the off-diagonal blocks between $P_x$ and $I-P_x$. Write $P=P_x,\ Q=I-P$ and let $h_2$ denote the binary entropy. Apply the Gibbs bound to the first block using (2.5). For the second block, use the auxiliary operator $n$ at inverse temperature one. The partition function for $r$ bosonic modes is $(1-e^{-1})^{-r}$, which also bounds the fermionic partition function. Since discarding the off-diagonal blocks cannot decrease entropy,
$$
 \begin{aligned}
 S(\rho_x)\le{}&h_2(\varepsilon_x)+
 \lambda{\rm Tr}\,G P\rho_x P+
 (1-\varepsilon_x)\frac{\pi^2 c}{6\lambda}\\
 &+{\rm Tr}\, nQ\rho_x Q-\varepsilon_x r\log(1-e^{-1}).
 \end{aligned} \tag{2.8}
$$
Terms of zero weight count as zero. By Cauchy–Schwarz and (2.6), the average of the last line tends to zero. We have $|G|\le C_{r,\xi}(1+n)$, and $P$ commutes with $n$ and is supported only on sectors with particle number $<n_0$. Hence
$$
 \left|{\rm Tr}\,G(\rho_x-P\rho_xP)\right|
 \le C_{r,\xi}\left(\varepsilon_x+{\rm Tr}\,n Q\rho_xQ
                              +2\sqrt{\varepsilon_x}\right).
$$
Here we used $\|GP\|\le C_{r,\xi}$ for the cross terms between the two blocks. Averaging and using (2.6) and the concavity of binary entropy gives
$$
 \overline{S(\rho_x)}\le
 \lambda\,\overline{{\rm Tr}\,G\rho_x}+\frac{\pi^2 c}{6\lambda}+o(1),
 \qquad \overline{{\rm Tr}\,G\rho_x}\ge-o(1). \tag{2.9}
$$
The second inequality follows from $G_W\succeq0$.

Take $\xi=\nu r$. The [average of weighted disk projections](../../supplementary/Contact-interaction-compression/复核/加权圆盘投影的平均.md) satisfies
$$
 \limsup_{L\to\infty}
 \left\|j^{-1}\int_X Q_j(x)d\mu(x)-I\right\|\le C/\sqrt j. \tag{2.10}
$$
Pairing this estimate with the one-particle density matrix of trace $N$ and using (2.3), we obtain, with $L\to\infty$ taken first,
$$
 \begin{aligned}
 \overline{\langle n\rangle}&=\nu r+O(\sqrt r)+o_r(1),\\
 \overline{\langle Y_r\rangle}&=\nu r(r+1)/2+O(r^{3/2})+o_r(1),\\
 \overline{\langle G\rangle}
 &=\tfrac12\nu(1-\nu/\nu_0)r^2+O(r^{3/2})+o_r(1).
 \end{aligned} \tag{2.11}
$$
The constants in the $O$ terms are independent of $r$, and $o_r(1)$ tends to zero for each fixed $r$. The last line uses $G=(r+\gamma-\xi/\nu_0)n-Y_r+\xi^2/(2\nu_0)$. Letting $r\to\infty$ in the nonnegativity bound in (2.9) now gives $\nu\le\nu_0$.

### 2.5 From local to global entropy

The windows overlap, and their one-particle projections need not commute. To bound the global entropy we complete their weighted integral to an exact resolution of the identity. Take $\eta=C'/\sqrt r$ with $C'$ greater than the constant in (2.10) and $r$ sufficiently large. Then for all sufficiently large $L$,
$$
 0\preceq D_0=I-\int_X Q_r(x)\frac{d\mu(x)}{r(1+\eta)}
 \preceq 2\eta I .
$$
Decompose $D_0$ into projections onto unit eigenvectors $v_j$ with weights $\theta_j$. The weighted sum of these rank-one projections and the window projections is exactly the identity.

By the [entropy inequality for overlapping windows](../../supplementary/Quantum-Hall-residual-entropy/复核/重叠轨道窗口的熵不等式.md),
$$
 S(\rho)\le\frac{V}{r(1+\eta)}\overline{S(\rho_x)}
               +\sum_j\theta_j S(\rho_{v_j}). \tag{2.12}
$$
For a single mode with mean occupation $a_j$, nonnegativity of relative entropy immediately bounds its entropy by that of the geometric distribution, $g(a_j)=(1+a_j)\log(1+a_j)-a_j\log a_j$, with $g(0)=0$. By concavity, the second term is at most $2\eta D g(N/D)$ and is therefore $O(\eta)$ after division by $L$.

In (2.9) set $\lambda=t/r$ for fixed $t>0$. Combining (2.11) and (2.12) with this estimate, we take the thermodynamic limit and then let $r\to\infty$ to obtain
$$
 \limsup \frac{S(\rho)}L\le
 \frac{t}{2}\nu(1-\nu/\nu_0)+\frac{\pi^2c}{6t}.
$$
Taking the infimum over $t$ proves Theorem 2.1. $\square$

### 2.6 Gibbs entropy at the densest filling

Let $\nu=\nu_0$ and suppose in addition that the ground-state energy satisfies $E_0=o(L)$. This includes sequences of fluxes and particle numbers admitting zero modes, in particular compatible sizes on standard spheres and tori. For any sequence $T_L>0$ tending to zero, let $\rho_T=e^{-H/T_L}/Z$ and $F=-T_L\log Z$. Then
$$
 \boxed{\displaystyle
 \frac{S(\rho_T)}{L}\to0,\qquad
 \frac{E_0-F}{T_LL}\to0,\qquad
 \frac{{\rm Tr}\,H\rho_T-E_0}{T_LL}\to0.} \tag{2.13}
$$

Indeed, the dimension of the $N$-particle sector is at most $\binom{D+N-1}{N}$, so $S(\rho_T)=O(L)$. Moreover,
$$
 0\le {\rm Tr}\,H\rho_T-E_0\le T_L S(\rho_T),\quad
 0\le E_0-F\le T_L S(\rho_T)
$$
by $F\le E_0$ and the lower bound on the energy. Thus the energy density of the Gibbs state tends to zero. Theorem 2.1 gives the first limit, and substituting it back gives the other two. All three quantities in (2.13) also vanish if we first take the upper limit in system size and then the zero-temperature limit. Otherwise a diagonal sequence would give a contradiction.

The gapless Haffnian parent Hamiltonian and its [many-body deformations](../../supplementary/Haffnian-low-energy-spectrum/README.md) illustrate the distinction between a bound on the entropy density and a bound on its rate of decay. Take flat tori with a uniform field, shortest period tending to infinity, $L=RN$, no additional weight, and fixed positive definite coupling matrices for the rows. Combining the [lower bound on the number of strictly positive-energy states](../../supplementary/Haffnian-thermodynamics/README.md) with (2.2) and (2.13) gives, for $C/N\le T\to0$,
$$
 c_1T\le S(\rho_T)/N=o(1),\qquad
 c_2T^2\le -F/N=o(T).
$$
At fixed total energy cutoff $E>0$, the logarithm of the number of strictly positive-energy states is at least $c\sqrt{NE}$, while the logarithm of the total count including zero modes is still $o(N)$. These estimates leave the precise temperature powers undetermined.

<a name="sec-3"></a>

## 3. The Laughlin entropy curve at finite coupling

The orbital estimate vanishes at the densest filling, but its square-root dependence on the density deficit leaves a gap between the upper bound and the entropy of the known zero modes below that filling. For the Laughlin model we can close this gap. Pairwise zeros constrain the number of independent values of a wave function on a disk more sharply than a bound on its total degree would suggest.

### 3.1 Equality of the zero-mode, microcanonical and canonical entropy densities

Keep the [geometry and one-particle inner product specified above](#sec-2), including arbitrary flat unitary twists and the bounds on the measurable weight. In the Read–Rezayi family set $k=1$ and $M=m-2$ for an integer $m\ge2$, with Bose statistics for even $m$ and Fermi statistics for odd $m$. At every common position, $H$ penalizes all two-body channels of relative degree $<m$ with strengths bounded uniformly away from zero. We also allow the sum of the corresponding orthogonal projections, or a Hamiltonian with the same kernel bounded above and below by positive multiples of either form. The comparison constants are uniform in particle number and system size.

For $0\le v\le1/m$, define
$$
 \begin{aligned}
 d(v)&=1-(m-1)v,\qquad l(v)=1-mv,\\
 s_m(v)&=d(v)\log d(v)-v\log v-l(v)\log l(v).
 \end{aligned} \tag{3.1}
$$
We use natural logarithms and the convention $0\log0=0$.

**Theorem 3.1.** Suppose $N/L\to\nu\in[0,1/m]$. For every $N$-particle mixed state $\rho$,
$$
 \boxed{\displaystyle
 {\rm Tr}\,\rho H=o(L)
 \quad\Longrightarrow\quad
 \limsup_{L\to\infty}S(\rho)/L\le s_m(\nu).} \tag{3.2}
$$
If $0<\nu<1/m$, then for every choice of $E_L\ge0$ with $E_L/L\to0$ and $T_L>0$ with $T_L\to0$,
$$
 \boxed{\begin{aligned}
 \lim L^{-1}\log\dim\ker H
 &=\lim L^{-1}\log {\rm rank}\,\mathbf1_{[0,E_L]}(H)\\
 &=\lim S(\rho_{T_L})/L
 =\lim\frac{-F(T_L)}{T_LL}=s_m(\nu).
 \end{aligned}} \tag{3.3}
$$
Here $\rho_T$ is the canonical Gibbs state and $F(T)=-T\log{\rm Tr}\,e^{-H/T}$, with all traces taken at fixed $N$. In addition, $\operatorname{Tr}\rho_{T_L}H=o(T_L L)$. The equalities in (3.3) hold at either endpoint if zero modes exist throughout the sequence. For the canonical quantities the same result holds if we first take the upper and lower limits in system size and then send the temperature to zero.

Tevosyan and MacDonald obtained the exclusion-statistics entropy in the infinite hard-core limit in [Section III of their paper](https://arxiv.org/pdf/cond-mat/9701178#page=3). At finite coupling the zero modes still give a lower bound. The role of (3.2) is to control the contribution of all positive-energy states as well.

### 3.2 A lower bound from holomorphic zero modes

Let $g$ be the genus of the surface and $\mathcal L$ the magnetic line bundle. Since the local curvature tends to zero, the Gauss–Bonnet formula gives $g=o(L)$. Choose any holomorphic line bundle $\mathcal A$ of degree $N+g-1$. By Riemann–Roch it has at least $N$ independent sections. Form a nonzero Slater determinant $D_{\mathcal A}$ from such sections. Set $\mathcal B=\mathcal L\otimes\mathcal A^{-m}$. Then
$$
 d_B=\dim H^0(X,\mathcal B)
 \ge L-m(N+g-1)+1-g=(1-m\nu)L+o(L).
$$
This lower bound tends to infinity at interior fillings. Multiply any symmetric $N$-particle section of $\mathcal B$ by $D_{\mathcal A}^m$. The result has the required magnetic line bundle and exchange symmetry and vanishes to order at least $m$ along every pair diagonal. Multiplication is injective because one can divide on the open set where the determinant is nonzero and then use analytic continuation. Thus
$$
 \dim\ker H\ge\binom{d_B+N-1}{N},\qquad
 \liminf L^{-1}\log\dim\ker H\ge s_m(\nu). \tag{3.4}
$$
The last step uses Stirling's formula. The argument requires neither a fixed surface shape nor a choice of topological sector.

Once (3.2) is established, applying it to the uniform mixture on $[0,E_L]$ and using (3.4) gives the microcanonical conclusion at interior fillings. Write $Z={\rm Tr}\,e^{-H/T}$. Since the full space has dimension at most $\binom{D+N-1}{N}$ with $D\sim L$, we have
$$
 \log\dim\ker H\le\log Z
 =S(\rho_T)-\operatorname{Tr}(\rho_T H)/T
 \le S(\rho_T)\le O(L).
$$
Thus $\operatorname{Tr}(\rho_{T_L}H)=o(L)$. By (3.2) and (3.4), both $\log Z$ and $S(\rho_{T_L})$ equal $L s_m(\nu)+o(L)$. Their difference gives the energy estimate. At the endpoints the orbital bound already implies (3.2). We prove the sharper local estimate for $0<\nu<1/m$ first and then extend it to the endpoints to characterize the spatial distribution of particles in states that attain the entropy bound.

### 3.3 Typical position configurations in real-space disks

To prove (3.2), pass to a subsequence attaining the upper limit of $S(\rho)/L$. We now restrict the state in real space. The window size $r$ will denote the area of a coordinate disk in planar units, and $R$ its radius. Choose a center uniformly with respect to $d\mu$ and a uniformly distributed tangent direction there. In the corresponding holomorphic chart take the disk $D_R$ of coordinate radius $R\ge2$ and set $r=R^2$. The symbol $x$ denotes both the center and the direction, and an overbar denotes averaging over both. Write $\rho_x$ for the reduced state on the disk and $\rho_{x,n}$ for the block with local particle number $n$. Its trace is the probability of that particle number. The [real-space disk covering estimate](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md) gives
$$
 \frac{S(\rho)}L\le
 \frac{V}{L(r-o_R(1))}\overline{S(\rho_x)} . \tag{3.5}
$$
Here $o_R(1)$ tends to zero as $L\to\infty$ for each fixed $R$. We first take the thermodynamic limit on each fixed disk and only then let $R$ grow.

By [Random centers and typical positions](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md), we can pass to a further subsequence along which local position measurements converge to a stationary point process. Set $q=n/r$. Along this subsequence,
$$
 \lim_{L\to\infty}\overline{\langle q\rangle}=\nu,\qquad
 \limsup_{L\to\infty}\overline{\langle q^2\rangle}\le C_2 . \tag{3.6}
$$
The second bound is uniform for $R\ge2$. The limiting process need not be ergodic. A large disk may thus have a different density from another disk. The sampling argument only needs approximate uniformity within each disk after rescaling, at the density $q$ of that disk.

Let $Z$ now denote the measured particle configuration in the disk. Choose $\eta_R\downarrow0$ sufficiently slowly and use the typical set $G_{R,n}$ of [equation (2) in the sampling proposition](../../supplementary/Quantum-Hall-residual-entropy/复核/典型构型的分批取样.md). Let $T_n$ denote multiplication by its indicator. The probability $\mathbb P_L$ includes both the choice of disk and the position measurement. Then
$$
 \lim_{R\to\infty}\limsup_{L\to\infty}
 \mathbb P_L\{Z\notin G_{R,n}\}=0 . \tag{3.7}
$$
Specifically, in the limiting process choose $\eta_R$ so that the bounded Lipschitz distance on the unit disk between $r^{-1}\sum_i\delta_{z_i/R}$ and $q$ times the uniform probability measure reaches $\eta_R^3$ with vanishing probability. The bound on the second factorial moment density implies that the probability of $\sum_{i\ne j}\log_+(2\eta_R R/|z_i-z_j|)\ge\eta_R r^2$ is $O(\eta_R)$. Weak convergence transfers the two strict inequalities defining the typical set back to finite surfaces, as shown in [the point process argument](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md).

### 3.4 A finite-dimensional approximation on the typical set

On a disk there is no exact bound on the degree in any one particle coordinate. Instead, we count the linear functionals needed to approximate the wave function on the typical set. Fix $C>1$, restrict to $n\le Cr$, and fix $0<\epsilon,\delta<1$. The [sampling proposition](../../supplementary/Quantum-Hall-residual-entropy/复核/典型构型的分批取样.md) moves the coordinates to a square lattice in batches, using the zeros supplied by particles in the other batches. The letter $M$ now denotes the number of available lattice points, with
$$
 M=\max\{\epsilon,1-(m-1)n/r+\epsilon\}\,r+O_C(\sqrt r+1).
$$
For each $n$ the lattice is chosen independently of the measurement outcome. In each of $n+1$ translates, evaluate $n-h$ coordinates at distinct lattice points and take Taylor coefficients in the remaining $h\le\min(n,\lfloor\delta r\rfloor)$ variables. The zero retained at each coincidence forces the points to be distinct, and exchange symmetry allows us to count unordered subsets. The Taylor coefficients of total degree at most $\lfloor\delta r^2\rfloor$ contribute at most $\exp(C_1\sqrt\delta\,r)$ choices by a partition estimate. Thus we may take $d_{r,n}$ to be the integer part of $(n+1)\exp(C_1\sqrt\delta\,r)\sum_{h=0}^{\min(n,\lfloor\delta r\rfloor)}\binom{M}{n-h}$, as in the sampling proposition. Set $d_{r,n}=0$ for $n>Cr$.

**The role of the two radii.** In the following estimates $J$ denotes restriction from $D_{2R}^n$ to $D_R^n$, a contraction. Let $P$ project onto the holomorphic subspace on the larger disk with pairwise zeros of order at least $m$. By the [support estimate for near-zero-energy states on real-space disks](../../supplementary/Quantum-Hall-residual-entropy/复核/实空间圆盘上的近零支撑.md), there exists a positive operator $\sigma_{x,n}$ on the larger disk such that
$$
 \begin{gathered}
 0\preceq J\sigma_{x,n}J^*\preceq\rho_{x,n},\qquad
 {\rm Tr}\,\sigma_{x,n}\le\binom{n+\lceil r^2\rceil}{n},\\
 \limsup_L\sum_{n\ge0}\overline{{\rm Tr}\,(\rho_{x,n}-J\sigma_{x,n}J^*)}
                    \le C_3/r,\qquad
 \overline{{\rm Tr}\,(I-P)\sigma_{x,n}}\longrightarrow0
                       \quad(R,n\text{ fixed}).
 \end{gathered} \tag{3.8}
$$
The construction contracts only the spectator particles outside the smaller disk and allows at most $\lceil r^2\rceil$ of them within three times its radius. The trace on the larger disk can greatly exceed one, but for $n\le Cr$ it is bounded by $\exp(O_C(r\log r))$. The extra radial margin allows us to apply growth bounds for holomorphic functions even to the unsampled variables.

**Low-rank approximation on the typical set.** Within the range of $P$, let $U$ project orthogonally onto the span of the Riesz representatives of the sampling functionals. Let $Q$ project onto the range of $T_n J U$, of rank at most $d_{r,n}$. We take $Q$ in the full $n$-particle space on the smaller disk, so its range need not consist of holomorphic functions. The functionals all vanish on the range of $P-U$. For each sufficiently large fixed $R$ and then all sufficiently large $L$, the ratio of the inner product density in the holomorphic chart to $e^{-|z|^2}d^2z/\pi$ is bounded above and below by positive constants independent of $R$, by the [local holomorphic kernel lemma](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). The uniform decay estimate in the sampling proposition therefore gives
$$
 \|T_n J(P-U)\|^2\le e^{-c_0r^2}. \tag{3.9}
$$
We have decreased $c_0$ to absorb the volume and weight factors. Since $Q\preceq T_n$,
$$
 \|(I-Q)J f\|^2
 \le \|(I-T_n)J f\|^2+
      2 e^{-c_0r^2}\|f\|^2+2\|(I-P)f\|^2. \tag{3.10}
$$
To see this, separate the contributions inside and outside the typical set. Inside, write $I=U+(P-U)+(I-P)$. The contribution of the first term vanishes under $I-Q$.

Let $p_{x,n}$ be the sum of the largest $d_{r,n}$ eigenvalues of $\rho_{x,n}$, with value zero when the dimension is zero. Define
$$
 u_x=1-\sum_n p_{x,n}.
$$
By the Ky Fan variational principle, $p_{x,n}\ge {\rm Tr}\,Q\rho_{x,n}$. This formulation avoids requiring $Q$ to commute with the local auxiliary energy operator in the entropy estimate.

Take the trace of (3.10) against $\sigma_{x,n}$ and use (3.8). Even if we enlarge the contribution outside the typical set to that of $\rho_{x,n}$, its total is still controlled by (3.7). The exponential bound (3.9) absorbs both the trace on the larger disk and the $O_C(r)$ particle-number blocks. For each fixed $r$, the local contribution violating the vanishing conditions tends to zero by (3.8). Finally, (3.6) controls the probability of $n>Cr$. Thus
$$
 \limsup_{R\to\infty} U_R\le C_2/C^2,\qquad
 U_R=\limsup_{L\to\infty}\overline{u_x}. \tag{3.11}
$$
We need no sampling error bound uniform in $C,\epsilon,\delta$. We fix all three before taking these limits.

### 3.5 Local densities and strict concavity of the entropy

By [equation (11) of the disk covering estimate for mixed states](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md),
$$
 \limsup_L S(\rho)/L\le
 \limsup_L\frac1r\overline{\sum_n p_{x,n}\log(d_{r,n}\vee1)}
 +C_4\left(\frac{\log(1+r)}r+\sqrt{U_R}\right). \tag{3.12}
$$
The first error in (3.12) bounds the entropy of the distribution of weights across particle-number blocks. The discarded weight $u_x$ may still occupy infinitely many orbitals in the disk. Assign cost $1+j/r$ to orbital $j$ obtained by orthonormalizing the holomorphic monomials. The mean auxiliary energy is $O(r)$. Applying the Gibbs bound for this operator to the discarded eigenvectors yields the term proportional to $\sqrt{U_R}$.

The function $s_m$ is strictly concave. In the interior of its domain,
$$
 s_m''(v)=-\frac{1}{v(1-mv)(1-(m-1)v)}.
$$
Let $\ell_\nu(q)=s_m(\nu)+s_m'(\nu)(q-\nu)$ be the supporting line. There exists a fixed $\kappa>0$ such that $s_m(v)\le\ell_\nu(v)-\kappa(v-\nu)^2$ throughout the closed interval. For $d_{r,n}\ge1$ we have
$$
 r^{-1}\log d_{r,n}\le
    \ell_\nu(q)-\kappa(q-\nu)^2+\omega_C(\epsilon,\delta)+o(1), \tag{3.13}
$$
where $\omega_C(\epsilon,\delta)\to0$ as $\epsilon,\delta\to0$, and the term $o(1)$ refers to $R\to\infty$ with the parameters fixed.

To verify (3.13), bound the binomial sum in $d_{r,n}$ by its largest term times the number of terms. For a nonzero binomial coefficient, write $b'=M/r,\ v'=(n-h)/r$. Then $0\le v'\le b'$ and
$$
 \frac1r\log\binom{M}{n-h}
 \le b'\log b'-v'\log v'-(b'-v')\log(b'-v').
$$
This follows directly from the fact that each probability in a binomial distribution is at most one. The remaining factors add only $C_1\sqrt\delta+O_C(\log r/r)$. Along any sequence with $\epsilon,\delta\to0,\ R\to\infty$, pass to a convergent subsequence with $q\to v$. Necessarily $v'=v+o(1)$ and $b'\to\max(0,1-(m-1)v)$. Since $v'\le b'$, we have $v\le1/m$, and the right-hand side tends to $s_m(v)$. Continuity and compactness now give (3.13). This comparison takes limits only in the combinatorial counts. We always apply the sampling lemma at fixed parameters.

Let $f(q)=\min(1,(q-\nu)^2)$. Weaken the right-hand side of (3.13) by using $-\kappa f(q)$ for the quadratic penalty, and sum with weights $p_{x,n}$. Replacing $p_{x,n}$ by the full weight $\operatorname{Tr}\rho_{x,n}$ incurs an average error of at most $C_\nu(U_R+\sqrt{C_2 U_R})$ after taking the upper limit in $L$. Indeed, the differences of the weights are nonnegative and sum to $u_x$, and (3.6) controls the second moment of $q$. In (3.12), take the limits in the following order.

1. At fixed $C,\epsilon,\delta,R$, let $L\to\infty$ along the chosen subsequence.
2. Let $R\to\infty$, using (3.11) and the convergence $q\to Q_\infty$ from [equation (2) on random centers](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md). Here $Q_\infty$ is the random limiting density in large disks for the limiting stationary point process, with mean $\nu$.
3. Send $\epsilon,\delta$ to zero and then let $C\to\infty$.

We obtain
$$
 \limsup_L S(\rho)/L\le s_m(\nu)-\kappa\,\mathbb E f(Q_\infty).
 \tag{3.14}
$$
This proves (3.2) at interior fillings. Together with the zero-mode lower bound and the endpoint estimate from orbital windows, it proves Theorem 3.1. $\square$

**A stronger statement at the endpoints.** If $\nu=0$ or $1/m$, replace the point of tangency $\nu$ in (3.13) by an arbitrary interior point $v_0$. The formula for the second derivative allows a uniform choice of $\kappa$. Taking all the preceding limits at fixed $v_0$ first, we obtain
$$
 \limsup_L S(\rho)/L
 \le s_m(v_0)+s_m'(v_0)(\nu-v_0)
 -\kappa\,\mathbb E\min(1,(Q_\infty-v_0)^2).
$$
Since $s_m'$ diverges at most logarithmically at both endpoints, letting $v_0\to\nu$ again gives (3.14). In particular, at either endpoint all low-energy states satisfy $Q_\infty=\nu$ almost surely.

### 3.6 Absence of large-scale density separation at saturation

**Corollary.** Let $0\le\nu\le1/m$ and suppose that, in addition to the hypotheses of (3.2), we have $S(\rho)/L\to s_m(\nu)$. Examples include the uniform microcanonical state and the low-temperature Gibbs state in (3.3). Measure the real-space positions of all particles and denote their counting measure by $\mathcal N$. For every $\alpha_L\downarrow0$,
$$
 \mathbb E\sup_{\|g\|_\infty\le1,\ {\rm Lip}(g)\le\alpha_L}
 \frac1V\left|\int_X g\,d(\mathcal N-\nu\mu)\right|
 \longrightarrow0 . \tag{3.15}
$$
The supremum precedes the expectation. One can choose the slowly varying test function after observing the position configuration.

**Proof.** From any subsequence, extract a convergent subsequence as in the [proof for the position process](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md). By (3.14), $Q_\infty=\nu$ almost surely. Fix $R$ and write $n_x$ for the number of particles in $D_R$ in the chart at each center. Let $\chi_x(y)$ be the indicator of this region. By the [covering estimate](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md),
$$
 \int_X\chi_x(y)d\mu(x)=r+o_R(1)
$$
uniformly in $y$, and $\chi_x(y)=1$ implies $d(x,y)\le2R$. Thus replacing $\int g\,d\mathcal N$ by $\int g(x)n_x/r\,d\mu(x)$ costs at most $N(O(R\alpha_L)+o_R(1))$. The upper limit of the left-hand side of (3.15) is bounded by $\mathbb E|q-\nu|$ in the limiting point process, which tends to zero as $R\to\infty$. This argument applies to every subsequence, so the conclusion holds for the full sequence. $\square$

On spheres and flat tori, we also have a result for every sequence of growing radii $t_L\to\infty$. Choose a center $x$ independently and uniformly. Then
$$
 \mathbb E\left|\frac{\mathcal N(B(x,t_L))}{\mu(B(x,t_L))}-\nu\right|\to0.
$$
Indeed, let $A_t$ be the ball averaging operator of radius $t=t_L$. The ball volume is independent of the center, and the kernel is symmetric. The left-hand side above equals the quantity obtained by restricting $g$ in (3.15) to functions $A_t h$ with $|h|\le1$ for each configuration, then taking the supremum and the expectation. When the centers are a distance $u\le t$ apart, the volume of the symmetric difference is at most twice the volume of the shell between radii $t$ and $t+u$. Under nonnegative curvature, the ratio of this shell volume to the ball volume is at most $(1+u/t)^2-1$, so $\|A_t h\|_\infty\le1,\ {\rm Lip}(A_t h)\le 6/t$. Equation (3.15) gives the result. The conclusion averages over a random center and does not exclude local defects at a given position.

<a name="sec-4"></a>

## 4. Positive-energy state counts and thermal activation

The equality of the limiting Laughlin entropy densities allows a large multiplicative correction to the number of zero modes. At fixed $N$, write the count in $[0,E]$ as the sum of the zero-mode degeneracy and the count in $(0,E]$. To resolve the correction we estimate the ratio of the second term to the first. This normalization works both at the densest filling and below it, where an unnormalized lower bound on the total count could be exhausted by zero modes alone.

For two fermionic interactions one can bound the ratio from both sides. The upper bound requires control of the multiplicity of low-energy levels beyond the information supplied by a gap. For the lower bound, a finite collection of excitations of bounded energy would contribute vanishing entropy per unit area. We instead construct excitations at a number of independently chosen positions that grows with the energy cutoff.

### 4.1 Uniform estimates in sectors with zero modes

We now specialize to fully spin-polarized electrons in a uniform magnetic field in the lowest Landau level. Take round spheres with $L\to\infty$ or flat tori whose shortest period tends to infinity, allowing arbitrary flat unitary twists on the tori. In this setting the Laughlin exponent is $m=3$, and the Moore–Read interaction corresponds to $k=2,M=1$ in the contact model. The allowed geometries depend on the interaction.

| Model | Interaction | Condition for zero modes at sufficiently large sizes |
|---|---|---|
| Laughlin $V_1$ on the sphere | Projection onto relative angular momentum one for each pair, with unit coefficient | $L\ge3(N-1)$ |
| Moore–Read on the sphere | Three-body contact interaction at relative degree three (the lowest antisymmetric degree) or the corresponding sum of projections | $L>2N-3$, or equality with even $N$ |
| Moore–Read on the torus | The same [three-body model](../11-Gaps-and-compression/paper.md#sec-2), normalized so that the compact three-electron state on the plane has energy one | $L\ge2N$ |

We also allow deformations bounded in the quadratic form sense between two uniform positive multiples of the corresponding operator. The constants in the results then change accordingly. Fix $\nu_->0$ and consider all sectors in the table that admit zero modes and satisfy $N/L\ge\nu_-$. We need no fixed separation from the densest filling. At fixed flux, $H_n$ will denote the restriction to $n$ electrons and $d_n$ will now denote a degeneracy, independent of any local polynomial degree. Set
$$
 d_N=\dim\ker H_N,\qquad D_N^+(E)=\operatorname{rank}\mathbf1_{(0,E]}(H_N).
$$
Thus $D_N^+$ counts strictly positive eigenvalues with multiplicity. Set $k_B=1$ and $\beta=1/T$. Denote the canonical partition function by $Z_N(\beta)$, the Gibbs entropy by $S_N$, the internal energy by $U_N$, and the free energy by $F_N$. In the following estimates $c,C$ denote positive constants, which may depend on the interaction and on $\nu_-$.

**Theorem 4.1.** There are positive constants independent of $N,L$, the twist angles, and the shape of the torus such that, for all sufficiently large sizes,
$$
 \boxed{\displaystyle
 c E\log(L/E)
 \le \log\frac{D_N^+(E)}{d_N}
 \le C E\log(L/E),\qquad E_*\le E\le e_* L.} \tag{4.1}
$$
Here $E_*$ is a sufficiently large fixed constant and $e_*$ a sufficiently small fixed constant. The count of positive-energy states vanishes below the first excitation energy, so the lower threshold in (4.1) cannot be reduced arbitrarily.

Moreover, for all $\beta\ge\beta_*$,
$$
 \boxed{\displaystyle
 a e^{-A\beta}\ \le\
 \frac1L\log\frac{Z_N(\beta)}{d_N},\
 \frac{S_N-\log d_N}{L},\
 \frac{U_N}{L}
 \ \le\ B e^{-b\beta}.} \tag{4.2}
$$
Each of the three middle quantities satisfies both inequalities. The first quantity also equals $(-F_N-T\log d_N)/(TL)$. The inverse temperature $\beta$ may exceed the system size, and there is no need to take the thermodynamic limit first. The theorem establishes activated decay without identifying a single activation energy or determining the asymptotics of the specific heat.

**Example.** For the Moore–Read model on a flat torus with $L=2N$, the degeneracy is $d_N=6$ for even $N$ and $d_N=2$ for odd $N$. At a sufficiently large fixed total energy cutoff $E$, the number of strictly positive-energy states grows polynomially with system size, with the upper and lower exponents proportional to $E$. For $E=\sqrt L$ the logarithm of the count has order $\sqrt L\log L$. At a fixed positive filling strictly below $1/2$, the degeneracy $d_N$ itself grows exponentially with area. Equation (4.1) isolates the contribution of the excitations in both regimes.

### 4.2 Energy reduction and the partition function upper bound

First consider the contact interaction for Moore–Read and the unit pair projection for $V_1$. The [partition function estimate](../../supplementary/Quantum-Hall-activation/复核/跨越致密点附近的配分函数上界.md) uses a completely positive map $\mathcal J$ that removes electrons. Writing $H=\bigoplus_n H_n$, we have
$$
 \mathcal J^*(I)=H,\qquad
 \mathcal J^*(H)\preceq H^2-\lambda H,\qquad
 \mathcal J(I)\preceq C_0 L I. \tag{4.3}
$$
Each jump removes at most a fixed number $K$ of electrons. For a positive-energy eigenstate, the first relation gives the total jump weight. After normalizing these weights, the second relation gives an average energy decrease of at least $\lambda$. The third controls the total weight entering any single direction.

For the spherical $V_1$ model these properties follow from [OpenAI's energy-lowering theorem](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Uniform-Stability-of-the-Spherical-Laughlin-Gap-October-5-2026/build/sections/07-energy.tex#L295-L350). For the three-body contact interaction we use the [energy-lowering construction for three-body compression](../11-Gaps-and-compression/paper.md#sec-3). The latter relies on the [term for two distant contacts in the proof of a gap on surfaces](../11-Gaps-and-compression/paper.md#sec-2), obtained by applying [Seidel and Tang's finite certificate for the plane](https://doi.org/10.5281/zenodo.25621111) to surfaces.

Restrict to $n\le N$, since every jump stays in this space. In a joint eigenbasis of energy and particle number put $a_{ij}=\langle i|\mathcal J(|j\rangle\langle j|)|i\rangle$ and assign normalized weights $p_j\propto e^{-\beta E_j-\alpha(N-n_j)}$, with $\alpha\ge0$. Write $h=\sum_jp_j E_j$. If $h>0$, the weights $p_j a_{ij}/h$ sum to one. With these weights the mean of $E_j-E_i$ is at least $\lambda$, and $n_j-n_i\le K$. Jensen's inequality applied to $p_i/p_j$ gives $C_0L\ge\sum_{ij}p_i a_{ij}\ge h e^{\lambda\beta-K\alpha}$. The same bound holds if $h=0$.

At fixed $\alpha$, $h$ is the negative derivative in $\beta$ of the logarithm of the weighted partition function. Integrating from $\beta$ to infinity leaves only zero modes at the upper endpoint. Keeping the $N$-electron term at the lower endpoint gives
$$
 \log\frac{Z_N(\beta)}{d_N}
 \le\log\!\left(\sum_{j=0}^N\frac{d_{N-j}}{d_N}e^{-\alpha j}\right)
     +\frac{C_0 L}{\lambda}e^{-\lambda\beta+K\alpha}.
$$
The first term can be large near the densest filling, since removing a single electron at fixed flux can multiply the zero-mode count by a power of $L$. Exact counts give $d_{N-j}/d_N\le((4L)^j/j!)^\kappa$, with $\kappa=3,4$ for the two- and three-body models, respectively. For $x=4Le^{-\alpha/\kappa}$ the weighted sum is bounded by $\sum_{j\ge0}(x^j/j!)^\kappa\le e^{\kappa x}$. The last inequality follows by retaining the equal-index terms in the product of $\kappa$ exponential series. Taking $\alpha=\kappa\lambda\beta/(1+\kappa K)$ balances the two exponential rates and gives
$$
 \log(Z_N/d_N)\le C_1 L e^{-b_0\beta}. \tag{4.4}
$$
This proves the upper bound in (4.1) upon setting $\beta=b_0^{-1}\log(L/E)$ and using $D_N^+(E)e^{-\beta E}\le Z_N$. The [zero-mode comparison at fixed flux](../../supplementary/Quantum-Hall-activation/复核/跨越致密点附近的配分函数上界.md) includes the endpoint degeneracies in the table's sectors.

### 4.3 A lower bound from sparse excitations at fixed particle number

The lower bound must produce states distinguishable from one another after projection off the entire kernel. For contact interactions use the [local excitation proposition](../../supplementary/Quantum-Hall-activation/复核/保持人数的局部激发.md). Start with the uniform mixture on the kernel and take $M\ge c_0' L$ separated centers, with $M$ now denoting their number. For each choice of $j$ centers apply a particle-number-preserving unitary within the lowest Landau level with the following properties.

- The mean energy is at most $C_2j$, and the largest eigenvalue of the density matrix remains $1/d_N$.
- The detection probability at each selected site has a fixed positive lower bound. The sum of the detection effects over all sites is bounded by a constant multiple of the Hamiltonian, and no detector gives a false positive on any exact zero-energy state.

Project each trial state onto the strictly positive energy window $(0,C_3j]$. The discarded high-energy probability is at most $C_2/C_3$, so cutting off this tail changes the expectation of each detection effect by at most $2\sqrt{C_2/C_3}$. Choose $C_3$ large enough to retain a fixed positive detection probability. Each effect annihilates the kernel, so removing the zero modes leaves the unnormalized detection probability unchanged. The probability of successful projection is thus bounded below by a constant $\xi_0>0$. The normalized state has largest eigenvalue at most $1/(\xi_0d_N)$ and entropy at least $\log d_N+\log\xi_0$.

Form $j$ disjoint groups of $\lfloor M/j\rfloor$ sites. Choose one center in each group independently and uniformly, and average the normalized projected states over these choices. Conditional on a site being selected, its detection probability is at least $\xi_0$. In the average state, the detection probabilities $q_i$ sum to at most a constant times $j$ by the energy bound. A binary measurement at site $i$ therefore bounds the relative entropy of the corresponding conditional state with respect to the average state from below by $\xi_0\log(1/q_i)-\log 2$.

By independence of the group labels and strong subadditivity, the mutual information of all labels with the quantum state is at least the sum of the individual mutual informations. Averaging the binary bounds and using concavity of the logarithm gives an entropy gain of at least $c j\log(M/j)$ for $j/M$ sufficiently small. No joint measurement of the sites is required. The window thus has dimension at least $d_N\exp(c'j\log(M/j))$, with a decrease in the constant to absorb $\log\xi_0$. Taking $j=\lfloor E/C_3\rfloor$ gives the lower bound in (4.1). The [position readout argument](../../supplementary/Quantum-Hall-activation/复核/稀疏激发的位置与正谱计数.md) gives the full projection and entropy estimates.

**Relating projections to contact interactions.** On the sphere, take the center $y$ as the north pole. The exterior product of the first two orbitals is a highest-weight vector of spin $L-1$, and its rotations span that multiplet. Integrating the corresponding rank-one two-particle projection against $d\mu$ gives exactly $L/(2L-1)$ times the $V_1$ projection by Schur's lemma and a trace calculation. Lifting to $N$ particles gives the integral of the squared modulus of the local detection row, so the preceding argument applies. For the three-body problems on the sphere and torus let $T$ in the next display denote the three-particle contact map. The [positive gap theorem on surfaces](../11-Gaps-and-compression/paper.md#sec-2) gives both bounds in the three-particle sector,
$$
 c_* P_{(\ker T)^\perp}\preceq T^*T
                   \preceq(1+o(1))P_{(\ker T)^\perp},
 \qquad c_*=0.021973974496 .
$$
Summing over all unordered triples preserves the equality of the kernels. Comparing eigenvalues one by one via the min–max principle transfers (4.1) and (4.4) between the two normalizations. The same argument applies to any deformation bounded above and below by fixed positive multiples of the original operator.

### 4.4 From state counts to bounds uniform at low temperatures

To pass from the count to an activated lower bound one must account for temperatures so low that the relevant energy scale falls below $E_*$. Write $\phi(\beta)=\log(Z_N(\beta)/d_N)$. By (4.1) and the contribution of the zero modes,
$$
 \phi(\beta)\ge
 \log\!\left(1+\exp\{c E\log(L/E)-\beta E\}\right)
 \qquad(E_*\le E\le e_*L). \tag{4.5}
$$
Choose $A_0\ge 2/c$ and first set $E=L e^{-A_0\beta}$. For sufficiently large $\beta\ge1$, this choice satisfies the upper cutoff in (4.5). If $E\ge E_*$, then $\phi(\beta)\ge\beta L e^{-A_0\beta}$.

Otherwise $L<E_* e^{A_0\beta}$. Applying (4.5) at the fixed energy $E_*$ gives
$$
 \phi(\beta)\ge\tfrac12 e^{-\beta E_*}
       \ge (2E_*)^{-1} L e^{-(A_0+E_*)\beta}.
$$
Thus $\phi(\beta)/L$ has an exponential lower bound uniform in all low temperatures and system sizes under consideration. This argument uses only the lower bound in (4.1).

Write the resulting two-sided bounds as $a_1e^{-A_1\beta}\le\phi(\beta)/L\le B_1e^{-b_1\beta}$. The function $\phi$ is decreasing and convex, and $U_N=-\phi'(\beta)$. Fix $D>1$ such that $b_1D>A_1$. Then
$$
 \frac{\phi(\beta)-\phi(D\beta)}{(D-1)\beta}
 \le U_N\le
 \frac{\phi(\beta/2)-\phi(\beta)}{\beta/2}.
$$
At sufficiently low temperatures the numerator on the left is at least $\phi(\beta)/2$. Absorbing polynomial factors into the exponential bounds gives the internal energy estimate in (4.2). The entropy estimate now follows from
$S_N-\log d_N=\phi(\beta)+\beta U_N$. $\square$

### 4.5 The scope of the lower bound and the gapless case

The [local excitation argument](../../supplementary/Quantum-Hall-activation/复核/保持人数的局部激发.md) gives the lower bound in (4.1), and hence the partition function lower bound, also for bosonic and fermionic Read–Rezayi and Haffnian contact models on closed surfaces that become locally planar. We require one-particle weights $0<a\le w\le A$, uniform positive lower and finite upper bounds on the strengths of the penalized rows, zero modes in the sector considered, and a positive lower bound on the filling.

The energy-lowering estimate (4.3) need not hold in this class. Return to the [standard Haffnian model](../../supplementary/Haffnian-thermodynamics/README.md) on a flat torus at $L=RN$, with $R$ the interaction parameter. It already has strictly positive energies at or below $C/N$. If (4.4) held uniformly at all low temperatures and all sufficiently large sizes, sending $\beta\to\infty$ at fixed size would force the lowest positive energy to be at least $b_0$, contradicting this bound.

<a name="sec-5"></a>

## 5. Conclusions

At the densest filling, local collision constraints alone suffice to make the entropy of every state of subextensive mean energy subextensive. For the Laughlin interaction at fixed $0<\nu<1/m$, the constraints give the sharper result that the entire low-energy window and the exact zero modes have the same entropy per flux quantum. The canonical result holds along every cooling sequence and also with the thermodynamic limit taken first. The general bound for the other contact families below their densest fillings does not determine a full entropy curve.

The temperature dependence requires information about the multiplicities of positive energies. For the specified fermionic Laughlin and Moore–Read Hamiltonians the excess entropy and internal energy per flux quantum lie between two exponential functions of inverse temperature. The exponents need not coincide, so these bounds determine neither a unique activation energy nor a specific-heat asymptotic. The Haffnian example separates the two conclusions physically. Its residual entropy density vanishes on growing two-dimensional tori, yet positive levels at energies of order $1/N$ or smaller rule out a uniform activated upper bound.
