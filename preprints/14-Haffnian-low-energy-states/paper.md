# Low-energy states and thermal bounds for the Haffnian model and its many-body deformations

**Abstract.** We study the positive spectrum of the $N$-particle Haffnian parent Hamiltonian $H_R$ and its $2(t+1)$-body deformations $K_t$ at filling $1/R$ on flat tori. The boundary twists are arbitrary and the shortest period is bounded away from zero. At the Laughlin momentum, the $m$th strictly positive eigenvalue of $K_t$ is at most $C_m N^{-t}$ for fixed $m$ and $t\ge1$. We obtain this bound by estimating the norm of a map that removes a pair from the pole expansion of a zero mode of $H_R$. When the shortest period diverges, normalized trial states orthogonal to the kernel at fixed residue cutoff have energy at least $c g_{\rm L}^{t+1}N^{-t}$, where $g_{\rm L}$ is the two-body Laughlin gap. For both Hamiltonians a quartic lower bound on the guiding-center structure factor gives an excitation energy at most $C|k|^2$ at small nonzero momentum. For $H=H_R$ or $K_t$, separate measurements of local shears yield $\log\operatorname{rank}\mathbf1_{(0,E]}(H)\ge c\sqrt{NE}$ for $C/N\le E\le c_0N$. In the range $C_1/N\le T\le T_0$, the canonical free energy and entropy obey $F_N/N\le-c_1T^2$ and $S_N/N\ge c_1T$. These spectral upper bounds and thermal estimates require no assumption of a uniform Laughlin gap.

<a name="sec-1"></a>

## 1. Introduction

On a torus, a low-energy trial state can have a large overlap with the zero modes of a fractional quantum Hall Hamiltonian. Choosing a different momentum sector can exclude this overlap, but it leaves open the spectrum at the ground-state momentum itself. A second difficulty arises in passing from gap closure to thermodynamics. Even a polynomial number of orthogonal states of arbitrarily small energy contributes at most $O(\log N)$ to the logarithm of the partition function if one counts only those states. An extensive contribution requires control of many excitations in the same system.

We address both questions for $N$ particles in the lowest Landau level at flux $L=RN$. The Haffnian parent Hamiltonian $H_R$ and its deformations $K_t$ share a useful feature. When two particles approach one another, the relative holomorphic expansion of a Laughlin state starts at degree $R$. The channel of degree $R-2$ is absent from this state but costs no two-body contact energy in either Hamiltonian. Moreover, every penalized contact lies at least three degrees below the corresponding Laughlin vanishing order. A perturbation can therefore produce a measurable pair amplitude before it produces a comparable energy cost.

We call the sector with the same magnetic translation eigenvalues as the Laughlin states the momentum origin. To study its positive spectrum we use Jo's classification of the zero modes of $H_R$. Dividing out the Laughlin pair factor turns the loss of two orders of vanishing into a double pole. The spaces $V_j$ allow simultaneous double poles on at most $j$ disjoint pairs. The full kernel of the deformed Hamiltonian $K_t$ is $V_t$ when the added interaction acts on $2(t+1)$ particles. We bound the energy of every superposition in $V_j\ominus V_t$ by controlling the physical norm after successively removing $t+1$ pair factors from the pole expansion. The resulting estimate gives a sequence of strictly positive eigenvalues bounded by $C_m N^{-t}$ at each fixed index $m$. When the shortest period diverges, a reverse comparison on the same trial space retains an explicit power of the two-body Laughlin gap.

The key estimate shared by the other two constructions is that the integrated weight of the degree-$R$ pair channel in any normalized Laughlin state is at least $cN$. For the guiding-center density mode at wave vector $k$, a single magnetic translation transfers amplitude from this channel to degree $R-2$ at order $|k|^2$. This yields a lower bound of order $N|k|^4$ on the squared norm of the trial state. Combined with Jo's bound of order $N|k|^6$ on the energy numerator, it gives a quadratic upper bound on the lowest excitation energy in each sufficiently small nonzero momentum sector, down to the first reciprocal lattice step.

For the state count we use the same pair channel as a local probe. We select $m$ disjoint regions with $m$ of order $N/r^2$ and turn a weak shear on or off in each region. A measurement in any one region detects that choice with a fixed advantage, uniformly in the choices elsewhere, while the total energy is bounded by $CN/r^4$. The information retained under spectral projection bounds the dimension of the low-energy subspace. A difference of magnetic translates removes all zero modes while preserving the local signals. Taking $r$ of order $(N/E)^{1/4}$ yields at least $\exp(c\sqrt{NE})$ positive-energy states up to energy $E$, now counting all momenta at fixed $N$. Optimizing the energy and entropy of the corresponding mixture gives one-sided bounds on the canonical free energy and entropy.

<a name="sec-2"></a>

## 2. Positive levels at the Laughlin momentum

In [Myunglae Jo's analysis of the Haffnian model](https://doi.org/10.5281/zenodo.25756578), trial states with small nonzero momenta establish neutral gap closure. In the numerical examples with six and seven bosons, the lowest positive energy occurs at the momentum shared by the ground states. At that momentum, a variational estimate must exclude every zero mode within the sector. We do this by constructing a nested family of subspaces and identifying the exact kernel of the deformation within it.

### 2.1 Contact interactions and the momentum origin

On the flat torus $X=\mathbb C/\Lambda$, use $z=(x_{\rm phys}+i y_{\rm phys})/\sqrt2$ and set the conventional magnetic length to one. In these coordinates the area is $\pi L$ and $d\mu=d^2z/\pi$. Fix integers $R\ge2$ and $t\ge1$, with particle number $N$ and flux $L=RN$. We take bosons for even $R$ and fermions for odd $R$. We allow arbitrary flat unitary twists. The shortest nonzero period $a$ satisfies $a\ge a_0>0$, so the circumference may remain finite.

For $s$ particles, expand the holomorphic coefficient in a local frame normalized at the center, splitting the variables orthogonally into the normalized center of mass and $s-1$ relative coordinates. An $s$-body contact term is the integral over the common position of the squared norm of the normalized Taylor coefficients at the selected homogeneous relative degrees. We use ordered products of annihilation operators, which carry a factor of $\sqrt{N!/(N-s)!}$ when applied to the first $s$ variables of an $N$-particle wave function. Dividing by $s!$ in Jo's convention or by $(s-1)!$ in the convention for planar relative projections changes only the fixed positive weights. See [Normalization of the pseudopotentials](../../supplementary/Contact-interaction-compression/复核/赝势通道与局部全纯行.md).

Let $D_s=R\binom{s}{2}$, $q=t+1$, and $b=2q$. The Hamiltonian is

$$
 K_t=H_R+W_t .
$$

$H_R$ penalizes all two-body channels of relative degree $d<R-2$ and all three-body channels of degree $d<3R-2$. The deformation $W_t$ penalizes all $b$-body channels of degree $d\le D_b-b$. At each degree one may use any fixed positive definite matrix, and the constants may depend on these matrices. In the half-filled bosonic model $R=2,t=1$, $H_R$ penalizes three-body degrees $0,2,3$ and $W_1$ includes four-body degrees through eight.

Following Jo and the usual torus convention, we translate all particles magnetically by $1/N$ of each of the two fundamental periods. We call the joint sector in which both translations have the same eigenvalues as on the Laughlin space the **origin**. This definition accommodates nonzero twist angles. Order the strictly positive eigenvalues at the origin, counting multiplicity, as $\lambda_1\le\lambda_2\le\cdots$.

**Theorem 2.1.** For fixed $R,t,a_0$, there exist $\delta,C>0$ such that for all sufficiently large $N$ and all tori as above,

$$
 \boxed{\displaystyle
 \lambda_{R(j-t)}
 \le C\frac{j^{\,t+1}}{N^t},
 \qquad t<j\le\frac{\delta N}{(1+\log(1+a))^2}.} \tag{2.1}
$$

Consequently, $0<\lambda_m\le C_m N^{-t}$ for every fixed $m$. For $C_1N^{-t}\le E\le1$, the origin sector also satisfies

$$
 \#\{0<\lambda\le E\}\ \ge\
 c(E N^t)^{1/(t+1)}. \tag{2.2}
$$

For the four-, six- and eight-body deformations the fixed-index bounds thus scale as $N^{-1}$, $N^{-2}$ and $N^{-3}$, respectively. The count includes multiplicities and makes no comparison between different momenta. To deduce (2.2) from (2.1), take $j$ to be the integer part of $(EN^t/C)^{1/(t+1)}$ and choose $C_1$ so that $j\ge2t+2$. Since the shortest period satisfies $a\le C_R\sqrt N$, this choice of $j$ eventually lies in the allowed range.

### 2.2 Two estimates for particle pairs

By [Sections II and VIII of Jo's supplement](https://doi.org/10.5281/zenodo.25756578), dividing a zero mode of $H_R$ by the full Laughlin pair factor $J_R$ gives a function whose only possible poles are of order at most two at pair collisions. Let $V_j$ be the subspace in which the simultaneous double-pole coefficient vanishes for every choice of $j+1$ disjoint pairs. Jo's [classification of the residue filtration](../../supplementary/Haffnian-low-energy-spectrum/复核/留数层和碰撞系数.md) gives

$$
 \ker K_t=V_t,\qquad
 V_j\ \text{lies in the origin sector},\quad
 \dim V_j=R(j+1)\quad(2j<N).
 \tag{2.3}
$$

In particular, $V_0$ is the Laughlin space. For $j>t$ in this range, the orthogonal complement of $V_t$ in $V_j$ has the required dimension. The remaining task is to control the energy uniformly over this complement. Since different terms in a residue expansion need not be orthogonal, estimates for individual terms would not suffice.

Write $B_m(x)$ for the ordered two-particle annihilation row of relative degree $m$, and set $U_m[v]=\int_X\|B_m(x)v\|^2 d\mu(x)$. For $v\in V_j$ we have an upper bound in one channel and a lower bound in the other,

$$
 U_{R-2}[v]\le C_0j\|v\|^2,\qquad
 U_R[v]\ge (c_0N-C_0j)\|v\|^2. \tag{2.4}
$$

The first follows from the [pair estimate for finitely many levels of the residue filtration](../../supplementary/Haffnian-low-energy-spectrum/复核/有限留数层的粒子对估计.md). Square the operator associated with $U_{R-2}$ and move the creation operators to the left. The uncontracted term reduces the problem to the vanishing condition one level lower, the one satisfied by $V_{j-1}$. The remaining terms have spatially integrable kernels and cost at most a fixed multiple of $U_{R-2}$.

The second estimate follows from the strictly positive bulk lower bound valid for all zero modes of $H_R$,

$$
 \sum_{m<R+2}U_m[v]\ge c_0N\|v\|^2 . \tag{2.5}
$$

Indeed, the terms with $m<R-2$ already vanish and parity eliminates two more. Combining (2.5) with the first estimate then gives the second. The proof of (2.5) splits into two geometric regimes.

1. If $a\to\infty$, apply [Theorem 4.1 on many-body compression energy](../11-Gaps-and-compression/paper.md#sec-4) with $k=1,M=R$. Penalizing one additional pair degree lowers the critical filling from $1/R$ to $1/(R+2)$ while leaving the particle number unchanged. This gives (2.5) even without the assumption $H_R v=0$.
2. If $a$ stays in a fixed bounded interval away from zero, use the [pair energy cost at finite circumference](../../supplementary/Haffnian-low-energy-spectrum/复核/有限周长下的粒子对代价.md). The proof takes a local limit on long cylindrical segments and uses the fact that a single pair zero generates an entire row of periodic images in the covering plane. The growth bound on the holomorphic function precludes accommodating all these zeros at excessive density.

If no uniform $c_0>0$ existed for $a\ge a_0$, we could choose a sequence along which the left-hand side divided by $N\|v\|^2$ tends to zero. Passing to a subsequence in either regime above gives a contradiction. Thus (2.4) covers all the geometries under consideration.

### 2.3 The norm of the residue-lowering map

For any $v\in V_j$ with $2j<N$, write

$$
 v=J_R\sum_{l=0}^j\Theta_l P_l,\qquad
 \mathcal L v=J_R\sum_{l=1}^j\Theta_l P_{l-1}.
$$

The map $\mathcal L$ lowers the matching order by one and preserves the particle number. Here $\Theta_l$ is a center-of-mass section and $P_l$ is the sum of weights over all matchings with $l$ disjoint edges. For each edge we use the elliptic function with principal part $1/z^2$ fixed in [equation (3) of the lowering estimate](../../supplementary/Haffnian-low-energy-spectrum/复核/留数降阶的范数.md). Fix $s$ variables, include the ordered-field normalization $\sqrt{N!/(N-s)!}$, and exclude the corresponding $s$ particles from the matchings. Denote the resulting vector-valued field by $F_s(v)$.

By the [proposition on the norm of the residue-lowering map](../../supplementary/Haffnian-low-energy-spectrum/复核/留数降阶的范数.md), (2.4) implies

$$
 \|\mathcal L v\|\le C\sqrt{j/N}\|v\|,\qquad
 \sup_{x_1,\ldots,x_s}\|F_s(v;x_1,\ldots,x_s)\|\le C^s\|v\| . \tag{2.6}
$$

Here $j$ lies in the range of (2.1). To estimate the marked field, mark one particle at a time. In each matching at most one edge meets the newly marked particle. The subtraction of terms containing that edge involves the field of $\mathcal L v$ with both endpoints marked, integrated over the second endpoint with the edge weight. Once the singularity of the principal part has been removed, the integral of the absolute value of the edge weight is at most $C(1+\log(1+a))$. Absorbing this error using (2.4) gives (2.6) for all linear combinations of terms from lower levels. In particular,

$$
 \|\mathcal L^q v\|^2\le
 C^{2q}\frac{j(j-1)\cdots(j-q+1)}{N^q}\|v\|^2 .
 \tag{2.7}
$$

### 2.4 The collision coefficient and the min–max bound

Since $b=2q$, lowering the degree at a $b$-particle collision to $D_b-b$ requires all $q$ edges among those $b$ particles, with each edge contributing only the principal part of its double pole. Thus on $V_j$ all degrees below $D_b-b$ in $W_t$ vanish. The only relative polynomial direction that can survive is

$$
 \prod_{i<l\le b}(u_i-u_l)^R
 \sum_{\text{perfect matchings }M}
 \prod_{\{i,l\}\in M}(u_i-u_l)^{-2},\qquad
 \sum_{i=1}^b u_i=0 .
$$

By the [collision coefficient formula](../../supplementary/Haffnian-low-energy-spectrum/复核/留数层和碰撞系数.md), its coefficient comes from the relative coefficient of degree $D_b$ in $F_b(\mathcal L^q v)$. Denote this coefficient along the normalized polynomial $\prod_{i<l\le b}(u_i-u_l)^R$ by $T_b(\mathcal L^q v;x)$. Then

$$
 \langle v,K_t v\rangle
 =\langle v,W_t v\rangle
 =c_{R,t,W}\int_X\|T_b(\mathcal L^q v;x)\|^2d\mu(x) ,
 \qquad c_{R,t,W}>0 . \tag{2.8}
$$

All the directions involved belong to a fixed $b$-body relative space, so the constant is independent of $N$. Applying Cauchy estimates on a fixed radius in the $b$ variables and using (2.6) bounds the integrand at each $x$ by $C\|\mathcal L^q v\|^2$. Since $\mu(X)=RN$, (2.7) gives

$$
 \langle v,K_t v\rangle
 \le C N\|\mathcal L^q v\|^2
 \le C j^{t+1}N^{-t}\|v\|^2 .
 \tag{2.9}
$$

Now take $V_j\ominus V_t$. By (2.3) it lies in the origin sector, has dimension $R(j-t)$, and is orthogonal to the entire null space. Since (2.9) holds for every vector in this subspace, the min–max principle immediately gives (2.1). $\square$

The proof does not assume that $K_t$ preserves $V_j$. Multiplying $W_t$ by any $g>0$ simply multiplies the right-hand side of (2.1) by $g$, since $H_R$ vanishes identically on the trial space. Setting $g=0$ changes the null space that must be excluded, so the argument gives no conclusion about the positive spectrum of the undeformed $H_R$ at the origin.

<a name="sec-3"></a>

## 3. Energy comparison on the residue trial space

The [variational bound at the origin](#sec-2) leaves open how much one could gain by changing the superposition of states within $V_j\ominus V_t$. To quantify this freedom, we compare the energy on that space with the gap of the two-body Laughlin parent Hamiltonian. Only in this comparison do we require the shortest period to satisfy $a\to\infty$.

Let

$$
 D_{\rm L}=\sum_{m<R}\int_X B_m(x)^* B_m(x)d\mu(x)
$$

be the two-body Laughlin Hamiltonian, and let $g_{\rm L}$ be its lowest positive eigenvalue at the same particle number, flux, torus shape and boundary twists. The pair vanishing orders give $\ker D_{\rm L}=V_0$. Recall that $q=t+1$. After decreasing the constant $\delta$ in the variational bound if necessary, we obtain

$$
 \boxed{\displaystyle
 c\,g_{\rm L}^{\,q} N^{-t}\|v\|^2
 \le\langle v,K_t v\rangle
 \le C j^q N^{-t}\|v\|^2,\qquad
 v\in V_j\ominus V_t,\quad
 q\le j\le\frac{\delta N}{(1+\log(1+a))^2}.}
 \tag{3.1}
$$

In particular, if the reference gap is uniformly positive on these tori, the upper and lower bounds on the quadratic form restricted to $V_j\ominus V_t$ have the same power of $N$ for every fixed $j>t$. The comparison with $g_{\rm L}$ retained holds even if the reference gap shrinks with $N$. The lower bound controls a restricted quadratic form and supplies no lower bound on the positive spectrum of the entire momentum sector.

### 3.1 A right inverse for repeated lowering

Applying the [collision formula and the marked-field bound](#sec-2) to a single pair, with $b=2$ in those identities, gives for $v\in V_j$

$$
 \langle v,D_{\rm L}v\rangle=\int\|B_{R-2}(x)v\|^2d\mu
 \le C N\|\mathcal L v\|^2 .
$$

The map $\mathcal L:V_l\to V_{l-1}$ is surjective with kernel $V_0$. The inverse $S_l$ of its restriction to $V_l\ominus V_0$ therefore satisfies $\|S_l\|\le(C N/g_{\rm L})^{1/2}$. The composition $S_j\cdots S_{j-q+1}$ is a right inverse of $\mathcal L^q$ on $V_{j-q}$. Its image need not lie in $V_j\ominus V_t$, but orthogonal projection onto that space can only decrease the norm. Since $\ker(\mathcal L^q|_{V_j})=V_t$, we obtain for $v\in V_j\ominus V_t$

$$
 \|\mathcal L^q v\|\ge(g_{\rm L}/(C N))^{q/2}\|v\| . \tag{3.2}
$$

### 3.2 Ordinary and marked clustering channels

We now return to $b=2q$ and set $w=\mathcal L^qv\in V_{j-q}$. To turn (3.2) into an energy lower bound, we must show that the marked collision coefficient carries weight bounded below by a constant times $N\|w\|^2$. Write $\Delta_b(u)=\prod_{1\le i<l\le b}(u_i-u_l)$. Denote by $C_b(x)$ the degree-$D_b$ coefficient of the ordinary $b$-particle field along the relative polynomial $\Delta_b^R/\|\Delta_b^R\|$. Apply the [compression energy estimate for a single clustering channel](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md) to $w$ with $M=R,k=b-1$. The contribution from pair degrees below $R$ is precisely $D_{\rm L}$. The critical filling of this model,

$$
 \nu_*=\frac{b-1}{R(b-1)+2}<\frac1R
$$

lies a fixed positive distance below the present filling. Hence, sufficiently far along the sequence of surfaces,

$$
 \int\|C_b(x)w\|^2d\mu+\langle w,D_{\rm L}w\rangle\ge c_1 N\|w\|^2 .
$$

By the [pair estimate](../../supplementary/Haffnian-low-energy-spectrum/复核/有限留数层的粒子对估计.md), the second term is at most $C j\|w\|^2$. Choosing $\delta$ small enough makes the first term at least $(c_1/2)N\|w\|^2$.

The marked field omits all pairings involving any of the selected $b$ particles. By the fixed-degree coefficient estimate in the [proposition on the norm of the residue-lowering map](../../supplementary/Haffnian-low-energy-spectrum/复核/留数降阶的范数.md),

$$
 \sup_x \|T_b(w;x)-C_b(x)w\|
 \le C (1+\log(1+a))\sqrt{j/N}\|w\|\le C\sqrt\delta\,\|w\| .
$$

Decreasing $\delta$ further and applying the triangle inequality in the square-integrable norm over $x$ gives
$\int\|T_b(w;x)\|^2d\mu\ge c_2 N\|w\|^2$.
Substitution into the exact collision identity for $\langle v,K_t v\rangle$ gives a lower bound of $cN\|\mathcal L^qv\|^2$. Equation (3.2) now gives the lower bound in (3.1), since $1-q=-t$. The upper bound is the variational estimate at the origin. $\square$

<a name="sec-4"></a>

## 4. Structure factor and long-wavelength excitations

At nonzero momentum a density fluctuation can be orthogonal to the entire zero space even for the undeformed Hamiltonian $H_R$. We return to the general assumption $a\ge a_0>0$, which allows fixed circumference. To estimate the Rayleigh quotient we need a lower bound on the norm of the density mode. The extensive weight of the degree-$R$ pair channel supplies this bound directly.

The wave vector $k$ is a nonzero reciprocal lattice vector in physical coordinates. Let $\rho_k$ be the guiding-center density, with the projected one-particle plane wave equal to $e^{-|k|^2/4}$ times the corresponding unitary magnetic translation. For any normalized Laughlin zero mode $\psi$, set $\varphi=\rho_k\psi$ and write $S(k)=\|\varphi\|^2/N$ for the guiding-center structure factor at the nonzero momenta considered below.

**Theorem.** There exist $k_0,c,C>0$ such that for all sufficiently large $N$ and $0<|k|\le k_0$,

$$
 \boxed{\displaystyle
 \frac{\|\rho_k\psi\|^2}{N}\ge c|k|^4,\qquad
 0<E_H(k)\le C|k|^2,\qquad H=H_R\ \text{or}\ K_t .} \tag{4.1}
$$

Here $E_H(k)$ is the lowest energy in the sector displaced by $k$ from the Laughlin momentum. The constants may depend on $R$, the lower bound on the shortest period, and the fixed interaction, including the fixed value of $t$. Both bounds hold down to the first nonzero reciprocal lattice step on a finite torus. They require no assumption about a small-momentum expansion, the existence of a thermodynamic limit, or a positive lower bound on the two-body Laughlin gap.

[Jo's single-mode bounds, Eqs. (1)–(3)](https://doi.org/10.5281/zenodo.25756578) establish $E_H(k)\le C|k|$ and $E_H(k)d_{\rm L}(k)\le C'|k|^2$, where $d_{\rm L}$ is the Laughlin reference energy at the same momentum. We use Jo's single-mode trial state, exclusion of zero modes by momentum, and estimate of the energy numerator. The additional step is a direct lower bound on the norm of the trial state.

[Haldane's bound on the long-wavelength coefficient](https://arxiv.org/pdf/0906.1854#page=4) and [work on the conditions for saturation](https://arxiv.org/pdf/2304.14991#page=5) discuss the structure factor and viscosity coefficients of incompressible fluids. Equation (4.1) leaves the exact quartic coefficient undetermined. It gives a positive lower bound uniform in the shape of the finite torus, the discrete momentum, and the particle number.

### 4.1 Pair zeros under a single-particle translation

Write $a(x)$ for the point-evaluation field and $B_m(x)$ for the coefficient of $u^m/\sqrt{m!}$ in the ordered two-particle field in the relative oscillator coordinate $u=(z_1-z_2)/\sqrt2$. Set $A=B_{R-2}$ and $D=\int A^*A\,d\mu$. Then $\varphi$ satisfies

$$
 a(x)^3\varphi=0,\qquad A(x)A(y)\varphi=0 \quad\text{for all }x,y .
$$

Each term of $\rho_k$ translates just one particle. In any triple, at least two particles remain fixed and retain their order-$R$ zero. Of any two disjoint pairs, at least one is entirely unaffected, so its coefficient of degree $R-2$ vanishes. These holomorphic identities, with the remaining variables held fixed, also hold when the centers coincide. Thus $\varphi$ belongs to [the space $\mathcal E_1$ in the pair estimate](../../supplementary/Haffnian-low-energy-spectrum/复核/有限留数层的粒子对估计.md), even if it lies outside the kernel of $H_R$. The normal-ordering estimate there gives

$$
 \int_X\|A(x)\varphi\|^2d\mu(x)\le C\|\varphi\|^2. \tag{4.2}
$$

For the input state, [the pair-channel estimate at the origin](#sec-2) with $j=0$ gives

$$
 \int_X\|B_R(x)\psi\|^2d\mu(x)\ge c_0 N . \tag{4.3}
$$

Requiring two additional zeros for each pair would lower the critical filling from $1/R$ to $1/(R+2)$. At the present filling, this single unpenalized pair channel must therefore carry extensive weight.

### 4.2 Leading contribution of the density operator to the two-body row

Identify $k$ with the complex number $k_x+i k_y$. In this calculation $\delta=-i k/\sqrt2$ denotes the displacement of a single particle. In the symmetric gauge, the one-particle translation acts on the holomorphic coefficient by

$$
 T_\delta f(z)=e^{z\bar\delta-|\delta|^2/2} f(z-\delta).
$$

For a physical reciprocal lattice vector, this translation preserves the twists and $\rho_k=\sum_i T_\delta^{(i)}$. Expand in the relative coordinate about the pair center $x$ and write $p=x-\delta/2$ and $\zeta=\delta/\sqrt2$. Let $G_p(u)$ be the relative holomorphic function of the ordered two-particle field of $\psi$ at the common position $p$, including the metric factor at the common center. It satisfies

$$
 G_p(u)=\sum_{m\ge R,\ m\equiv R\ (2)}
    B_m(p)\psi\ \frac{u^m}{\sqrt{m!}} .
$$

This function takes values in the Hilbert space of the remaining particles. In $A(x)\varphi$, all terms that translate a spectator vanish. Translating either the first or the second particle shifts the normalized center of mass by $\delta/\sqrt2$ and the relative oscillator by $\pm\zeta$, respectively. Factoring out the common center-of-mass phase $e^{i\theta}$, with $\theta=\operatorname{Im}(x\bar\delta)$, gives

$$
 A(x)\varphi=e^{i\theta-|\zeta|^2/2}\sqrt{(R-2)!}\,
 [u^{R-2}]\left(e^{u\bar\zeta}G_p(u-\zeta)+
                      e^{-u\bar\zeta}G_p(u+\zeta)\right).
$$

This local identity on the covering plane follows directly by substituting $x\pm u/\sqrt2$ for the two original variables. The shift to $p$ need not preserve the twists.

Reaching the target degree from the $u^R$ term requires at least two factors of $\zeta$. All other terms contribute only at fourth order or higher. Hence

$$
 A(x)\varphi=e^{i\theta}\sqrt{R(R-1)}\,\zeta^2 B_R(p)\psi+
 O_{\|\cdot\|}(|k|^4). \tag{4.4}
$$

The pointwise remainder is uniform in $N$. Indeed, on any fixed disk in $u$, the norm of $G_p(u)$ is controlled by the bound on two point-evaluation annihilation operators times a bounded Gaussian factor. See [equation (7) for the local fields](../../supplementary/Haffnian-low-energy-spectrum/复核/有限留数层的粒子对估计.md). Cauchy estimates on a slightly larger disk control the fourth-order remainder. The leading coefficient is $2\binom R2\sqrt{(R-2)!/R!}$.

Apply the triangle inequality in $L^2(d\mu)$ to (4.4). The map $x\mapsto p$ preserves measure, $\mu(X)=RN$, and $|\zeta|=|k|/2$. By (4.3),

$$
 \left(\int_X\|A(x)\varphi\|^2d\mu\right)^{1/2}
 \ge (c_1|k|^2-C_1|k|^4)\sqrt N .
$$

Choosing $k_0$ small enough and applying (4.2) gives the first part of (4.1).

### 4.3 Energy numerator and orthogonality

We recall two facts used in [Jo's single-mode estimate](https://doi.org/10.5281/zenodo.25756578). For any $s$-body contact row, the relative holomorphic function of the $s$ particles in $\psi$ starts at degree $D_s=R\binom{s}{2}$ or higher. Terms in $\rho_k$ that translate a spectator make no contribution to any penalized row. When one particle in the group moves, factoring out the common center-of-mass translation leaves an oscillator translation with parameter $O(|k|)$ acting on the relative function. Thus the amplitude projected onto degree $d<D_s$ is at most $C|k|^{D_s-d}$. The argument is the same as for the two-body coefficient above. The exponential multiplier in the translation can only raise the degree. Only the shift of the argument can lower it. A fixed number of point-evaluation fields obeys uniform bounds on compact disks, so the remainder can again be estimated at each fixed order.

Every row of $H_R,K_t$ satisfies $D_s-d\ge3$. Integration gives

$$
 \langle\varphi,H\varphi\rangle\le C N|k|^6. \tag{4.5}
$$

For orthogonality, choose a reduced basis of physical periods $\ell_1,\ell_2$ and set $m_i=k\cdot\ell_i/(2\pi)$. Under the magnetic pullback $T_{-\ell_i/(\sqrt2 N)}$ on all particles, with the physical periods written as complex numbers, $\rho_k$ introduces a phase shift of $e^{2\pi i m_i/N}$. Since $|\ell_i|\le C L/a$, choosing $k_0$ sufficiently small makes both ratios $|m_i|/N$ less than $1/2$, and at least one $m_i$ is nonzero. By the [classification of residues](../../supplementary/Haffnian-low-energy-spectrum/复核/留数层和碰撞系数.md), the translation eigenvalues of any zero mode of $H_R$ can differ from the Laughlin eigenvalues only by signs. Hence the sector containing $\varphi$ has no zero modes of either $H_R$ or $K_t$. In particular, the structure factor requires no separate subtraction of the ground-state expectation.

Dividing (4.5) by the lower bound on the squared norm in (4.1) gives the second part of (4.1). $\square$

**Corollary.** Write $a_{\rm phys}=\sqrt2 a$ for the shortest physical period and take the first momentum step perpendicular to it, of magnitude $|k|=a_{\rm phys}/L$. For either model the smallest strictly positive energy $\Delta_N$, minimized over all momentum sectors, satisfies

$$
 \Delta_N\le C(a_{\rm phys}/L)^2 .
$$

The right-hand side is $O(N^{-1})$ at fixed shape and $O(N^{-2})$ at fixed finite circumference. For $K_t$ one can take the smaller of this estimate and the [bound at the origin](#sec-2). The latter also controls multiple positive levels at one momentum.

<a name="sec-5"></a>

## 5. Local shears, positive-energy state counts and thermal bounds

Selecting one state for each small reciprocal lattice vector and adjoining the levels controlled at the origin guarantees only a polynomial number of states in a fixed energy window. The actual number of states may be much larger. To obtain an extensive entropy at fixed positive energy density, we excite many disjoint regions in each trial state and use the pair channel of degree $R-2$ to distinguish the resulting states.

### 5.1 Spectral and canonical bounds

We keep the [contact interactions and torus conventions](#sec-2) introduced at the origin, including $L=RN$, arbitrary flat unitary twists and $a\ge a_0>0$. We now count states across all momentum sectors at fixed particle number.

**Theorem 5.1.** Take $H=H_R$ or $K_t$. All traces, spectral projections, and state counts refer to the lowest Landau level of these $N$ particles. For all sufficiently large $N$, the following bound holds with positive constants depending only on the fixed model and $a_0$,

$$
 \boxed{\displaystyle
 \log\operatorname{rank}\mathbf1_{[0,E]}(H)\ \ge\ c\sqrt{NE},
 \qquad C/N\le E\le c_0 N .} \tag{5.1}
$$

For both models one may replace the window in (5.1) by $(0,E]$, removing all genuine zero-energy states. The energy range is unchanged, although the positive constants may be adjusted.

Let $T$ denote temperature and set Boltzmann's constant to one. The free energy and entropy in the canonical ensemble satisfy

$$
 \boxed{\displaystyle
 F_N(T)=-T\log\operatorname{Tr} e^{-H/T}\le-c_1 N T^2,
 \qquad S_N(T)\ge c_1NT,\qquad C_1/N\le T\le T_0 .} \tag{5.2}
$$

The free energy bound is one-sided. It does not establish that the leading low-temperature term is exactly quadratic, and repeated differentiation of this inequality cannot determine the power law for the specific heat.

#### The energy cost of a detectable shear

Start from any normalized Laughlin state $\psi$. Choose $m$ disjoint regions of area comparable to $r^2$ each, with $m$ of order $N/r^2$. In each region we decide independently whether to apply a weak shear. The shear produces a two-body amplitude of degree $R-2$ with root mean square of order $1/r$ in an active region. Integration over the region gives an order-one signal. A second-moment estimate converts it into a detection probability bounded below by a positive constant. Every amplitude penalized by the model is at most $C/r^2$, since its degree lies at least three below the minimum allowed for the Laughlin state. Operating on all the regions together costs at most $CN/r^4$ in energy.

Each choice of regions gives an $N$-particle state. A separate measurement for each region reads the corresponding bit with a fixed advantage. The measurements need not commute. A lower bound on the information forces the corresponding low-energy subspace to have dimension at least $\exp(cm)$. The proof uses neither a positive two-body Laughlin gap nor factorization of long-distance correlations.

### 5.2 Shears generated by projected scalar potentials

Let $P$ denote the one-particle holomorphic projection and $u_n(p)$ the representing vector of the normalized Taylor functional of order $n$ centered at $p$. For a real function $f$, define

$$
 U_f=\exp(iP f P|_{\operatorname{Ran}P}),\qquad
 \psi_f=\Gamma(U_f)\psi .
$$

The operator $\Gamma(U_f)$ applies the same one-particle unitary to every particle simultaneously. It preserves the norm, the particle number, and the magnetic boundary conditions. Pulling a field acting on $\psi_f$ back to $\psi$ replaces the vector in the annihilation operator $c(u)$ by $U_f^*u$, where $c$ is antilinear in its argument.

We use two classes of functions. Both have second derivatives uniformly of order $O(1/r)$ and third derivatives of order $O(1/r^2)$. Functions in the first class have uniformly bounded first derivatives. Those in the second depend only on the coordinate along the long axis and may have large first derivatives. By the [two-dimensional shear lemma](../../supplementary/Haffnian-thermodynamics/复核/二维缓变势的单粒子剪切.md) and the [shear lemma for thin tori](../../supplementary/Haffnian-thermodynamics/复核/细长环面的单粒子剪切.md), both satisfy

$$
 \begin{split}
 U_f^*u_n(p)&=e^{i\theta(p)}\left(\mathcal P D_{p'}(e_n-i T_{q_p}e_n)+R_n(p)\right),\\
 \|R_n(p)\|_{L^1(d\mu)}&\le C_n/r^2,\qquad q_p(w)=\tfrac12D^2 f(p)[w,w].
 \end{split} \tag{5.3}
$$

Here $e_n(w)=w^n/\sqrt{n!}$ is a planar holomorphic oscillator state, $D$ is magnetic translation, $\mathcal P$ is twisted periodization, and $T_{q_p}$ is the planar Toeplitz operator. The fiber norm includes the Gaussian. The map $p\mapsto p'$ is the area-preserving time-one flow of $\dot p_s=i\partial_{\bar z} f(p_s)$. Both the phase and the center are independent of $n$.

#### 5.2.1 Termwise control of the remainder for bosons and fermions

Two annihilations at the same point vanish on every descendant $\xi$ obtained from the Laughlin state by annihilation operators alone. Thus for either statistics the point-evaluation field satisfies $\|c(u_0(p))\xi\|\le C\|\xi\|$. The resolution of the identity by point evaluations gives, for any lowest-Landau-level orbital $v$,

$$
 \|c(v)\xi\|\le C\|v\|_{L^1(d\mu)}\|\xi\| .
 \tag{5.4}
$$

For each fixed order, $u_n(p)$ has a uniform $L^1$ bound directly from the periodized Gaussian expansion. Equation (5.4) still applies after any such annihilation. Consider a product of fixed length containing a remainder from (5.3), with each other factor either a bounded row of fixed order or another remainder. The norm of this product acting on $\psi$ is at most $C/r^2$. The argument does not require bosonic annihilation operators to be bounded on the full space.

#### 5.2.2 Relative degrees appearing at first order

Let $C_{s,d,\gamma}(p)$ be the coefficient of the ordered $s$-particle field at $p$ along a unit polynomial direction $\gamma$ of relative degree $d$, with the center of mass in the oscillator vacuum. Write $\widehat C$ for the operator pulled back by $\Gamma(U_f)$. Its row vector is a linear combination of tensor products of $u_n(p)$ of fixed orders. Substitute (5.3) into every tensor factor and retain the zeroth- and first-order terms. Up to an overall phase, the planar relative test vector $v$ becomes

$$
 v-i\sum_{i=1}^s T_{q_p}^{(i)}v .
$$

This identity between finite polynomials holds before periodization and requires no orthogonality of the torus orbitals. Writing $Z$ for multiplication by the oscillator variable, we have

$$
 T_{q_p}=\tfrac12 f_{zz}(p) Z^2+
 f_{z\bar z}(p)(Z\partial+1)+
 \tfrac12 f_{\bar z\bar z}(p)\partial^2 .
$$

The transformation from individual coordinates to the center of mass and relative coordinates is real orthogonal, so the sum of the quadratic terms has the same form in the new coordinates. The relative degree can therefore increase by at most two. The Laughlin state $\psi$ has relative degree at least $D_s$, even after any fixed number of center-of-mass derivatives. The same holds for all its descendants obtained by annihilations alone. Hence for $d\le D_s-3$, both the zeroth- and first-order terms vanish. The remaining terms contain at least two first-order corrections or at least one remainder. By (5.4) they give

$$
 \|\widehat C_{s,d,\gamma}(p)\psi\|\le C/r^2 .
$$

All penalized degrees of $H_R$ and $K_t$ lie in this range, so

$$
 \langle\psi_f,H\psi_f\rangle\le C N/r^4 . \tag{5.5}
$$

The pair row $A=B_{R-2}$ behaves differently, since its degree differs from $R$ by only two. Multiplying $e_{R-2}$ by the square of the relative coordinate gives $\sqrt{R(R-1)}e_R$. By antilinearity of the annihilation operators,

$$
 \widehat A(p)\xi=
 e^{-2i\theta(p)}\,\frac{i\sqrt{R(R-1)}}2
 f_{\bar z\bar z}(p)\, B_R(p')\xi+\mathcal E_p\xi,\qquad
 \|\mathcal E_p\xi\|\le C r^{-2}\|\xi\| .
 \tag{5.6}
$$

Equation (5.6) holds for every descendant $\xi$ as above, and $\widehat A(q)\psi$ is itself such a descendant. Thus

$$
 \|\widehat A(p)\psi\|\le C/r,\qquad
 \|\widehat A(p)\widehat A(q)\psi\|\le C/r^2 . \tag{5.7}
$$

These bounds control the first two moments of a local pair measurement.

### 5.3 Detection regions on wide and narrow tori

Write $b(p)=\|B_R(p)\psi\|^2$ for the intensity of the pair channel, distinguishing this function from the integer $b=2(t+1)$. The [pair estimate at the origin](#sec-2) with $j=0$ and the point-evaluation bound imply

$$
 0\le b(p)\le C,\qquad \int_X b(p)d\mu(p)\ge c N. \tag{5.8}
$$

Take $r_*\le r\le c_*\sqrt N$ with $r_*$ sufficiently large and $c_*>0$ sufficiently small. We select $m\ge cN/r^2$ detection regions $D_i$, each of area comparable to $r^2$, and real functions $f_i$ with pairwise disjoint supports. For any bit string $\sigma\in\{0,1\}^m$, let

$$
 f=\sum_i\sigma_i f_i .
$$

On every inactive region $D_i$ we have $f=0$. On each active $D_i$ we require both

$$
 |f_{\bar z\bar z}|=1/r,\qquad
 \int_{D_i} b(p')d\mu(p)\ge c r^2 . \tag{5.9}
$$

#### 5.3.1 Shortest period $a\ge8r$

For each center $z_0$ consider the integral of $b$ over the inner disk $B(z_0,r/2)$. By (5.8) its average over centers is at least $c r^2$, while each value is at most $C r^2$. A fixed positive fraction of the centers therefore satisfy the lower bound with the constant halved. Among these centers choose a maximal set of points separated by at least $4r$. The disks of radius $4r$ about them cover all qualifying centers, so there are at least $cN/r^2$ points.

Take $D_i=B(z_i,r)$ as the detection regions. In local coordinates $w=z-z_i$, choose a fixed smooth cutoff $\chi$ equal to one on the unit disk and supported inside the disk of radius two. Set

$$
 f_i(z)=\frac{\operatorname{Re}(w^2)}r\,\chi(w/r).
$$

The supports are pairwise disjoint, and the two-dimensional shear lemma applies to every bit string. The displacement under the flow in unit time is bounded by a fixed constant, so the image of each $D_i$ contains the concentric disk of radius $r/2$. Area preservation and the choice of the inner disks give (5.9).

#### 5.3.2 Shortest period $a<8r$

After rotation take the fundamental periods to be $a$ and $\beta+i h$, with $a h=\pi RN$. Use the longitudinal coordinate $y=\operatorname{Im}z$ modulo $h$ and set $w=r^2/a>r/8$. Choose $c_*$ small enough that $8w<h$. For detection regions we now take strips that wrap once around the short period and satisfy $|y-y_i|<w$ in the longitudinal direction. Each has measure $2r^2/\pi$ with respect to $d\mu$. Average (5.8) over $y_i$, then choose a maximal set of qualifying centers at longitudinal distances at least $4w$ apart. As before this yields at least $cN/r^2$ detection regions, each with integral of $b$ at least $c r^2$.

With a similar cutoff $\chi$ on the real line, take

$$
 f_i(z)=2(y-y_i)^2\chi((y-y_i)/w)/r .
$$

Use the shortest lift of $y-y_i$ on the support. The second derivatives are $O(1/r)$ and the third derivatives are $O(1/(rw))=O(1/r^2)$. Although the first derivative can be large, the flow now changes only the transverse coordinate, leaving each full strip invariant. The shear lemma for thin tori applies, and $|f_{\bar z\bar z}|=1/r$ throughout each active detection region. This again gives (5.9).

### 5.4 A lower bound on the detection probability in one region

In each region we use the same form of positive operator,

$$
 X_i=\int_{D_i} A(p)^*A(p)d\mu(p) .
$$

This is a two-body contact term restricted by the common position of the pair. Write $\langle\cdot\rangle_\sigma$ for expectation in the state $\psi_f$. If $\sigma_i=0$, only the remainder in (5.6) survives. If $\sigma_i=1$, apply the triangle inequality in $L^2(D_i)$ using (5.6) and (5.9). The norm of the leading term is bounded below by a positive constant, and the norm of the remainder is at most $C/r$. Thus for $r_*$ sufficiently large,

$$
 \langle X_i\rangle_\sigma\le C/r^2\quad(\sigma_i=0),\qquad
 \langle X_i\rangle_\sigma\ge c_2>0\quad(\sigma_i=1). \tag{5.10}
$$

Both estimates are uniform in all choices of the other bits.

The second moment also has a uniform bound. Expand $X_i^2$ with creation operators ordered to the left. By (5.7), the uncontracted term gives

$$
 \int_{D_i^2}\|A(q)A(p)\psi_f\|^2d\mu(p)d\mu(q)
 \le C\mu(D_i)^2/r^4\le C ,
$$

where we used the area bound on the detection region. The remaining terms are

$$
 \int_{D_i^2}\langle A(p)\psi_f,[A(p),A(q)^*]A(q)\psi_f\rangle\,
 d\mu(p)d\mu(q).
$$

By Sections 2 and 3 of the [contraction formulas for local fields](../../supplementary/Haffnian-low-energy-spectrum/复核/有限留数层的粒子对估计.md), each term contains one or two contraction kernels bounded by
$C G(p-q)=C\sum_{\lambda\in\Lambda} e^{-|p-q+\lambda|^2/4}$,
with at most one fixed-order annihilation operator left on either side. Pull these operators back to $\psi$ as well. By (5.3) and (5.4), acting on descendants such as $\widehat A(p)\psi$ costs at most a fixed multiple of the norm of the descendant.

By (5.7), the absolute value of the integrand is at most $C G(p-q)/r^2$, where we also used $\sup G\le C(a_0)$. The kernel has integral four, so the contracted terms contribute at most $C\mu(D_i)/r^2\le C$. Together these bounds give $\langle X_i^2\rangle_\sigma\le C_2$.

Take the binary measurement $M_i=\mathbf1_{[c_2/2,\infty)}(X_i)$. If $\sigma_i=1$, Cauchy–Schwarz gives

$$
 c_2\le\langle X_i\rangle_\sigma
 \le c_2/2+\sqrt{C_2\langle M_i\rangle_\sigma}.
$$

Hence $\langle M_i\rangle_\sigma\ge p_*=c_2^2/(4C_2)>0$. If $\sigma_i=0$, Markov's inequality gives $\langle M_i\rangle_\sigma\le 2C/(c_2 r^2)\le p_*/2$, where the last inequality only requires a further increase in the fixed value of $r_*$. This yields a measurement advantage independent of $N,r$.

### 5.5 Entropy, state counts, and free energy

Let $\bar\omega$ be the uniform mixture over all bit strings. Use the detection projections $M_i$ as the effects in the [lemma on individual bit measurements](../../supplementary/Haffnian-thermodynamics/复核/逐位测量与态数下界.md), take $p=p_*$, and combine the result with (5.5) to obtain

$$
 \begin{aligned}
 \operatorname{Tr}(H\bar\omega)&\le C N/r^4,\qquad
 S(\bar\omega)\ge p_*^2m/8\ge c' N/r^2,\\
 \log\operatorname{rank}\mathbf1_{[0,C'N/r^4]}(H)&\ge p_*^2m/32\ge c'' N/r^2 .
 \end{aligned}
$$

To see how the two bounds differ, let $E_0=CN/r^4$ be the uniform bound on the energy expectation. For each uniformly distributed bit the probability of a correct guess is at least $1/2+p_*/4$. Applying the Holevo bound to the two conditional mixtures associated with each bit, and summing over prefixes, gives $S(\bar\omega)\ge 2m(p_*/4)^2$. This argument uses one measurement at a time. It requires no joint measurement of the string.

For the spectral count, project each trial state onto energies at most $E_{\rm cut}=64E_0/p_*^2$ and normalize the projection. The discarded probability is at most $E_0/E_{\rm cut}$. The trace distance from the original pure state is at most $\sqrt{E_0/E_{\rm cut}}=p_*/8$, so the advantage of each measurement remains at least $p_*/8$ on average. The same entropy estimate for the projected ensemble, now bounded above by the logarithm of the rank of the projector, gives the second inequality. Taking $r=(C'N/E)^{1/4}$ with $r_*\le r\le c_*\sqrt N$ gives the range in (5.1).

#### Removing the zero modes

At the lower end of this energy range, subtracting the dimension of the kernel from a rank bound can lose the entire estimate. We instead use a [difference of magnetic translates](../../supplementary/Haffnian-thermodynamics/文献核对.md). With reduced periods $a$ and $\ell=\beta+ih$, let $U$ translate all particles by $\ell/N$, and let $\lambda$ be its eigenvalue on the Laughlin space. By the momentum classification used above, the only possible eigenvalues on $\ker H_R$ are $\pm\lambda$. Choose an even integer $j$ with $|j-N/2|\le1$. Then $V=\lambda^{-j}U^j$ acts as the identity on both kernels and commutes with either Hamiltonian.

Since $ah=\pi RN$ and $a\le C_R\sqrt N$, decreasing $c_*$ ensures that the longitudinal half-width of each support, $2r$ for disks or $2r^2/a$ for strips, is less than $h/32$. Divide the longitudinal period into four equal intervals and keep the interval containing the most centers. Translating any retained detection region by $\pm jh/N$ in the longitudinal direction moves it clear of all retained supports. Fix one region to be active. The remaining number of freely chosen bits is still at least $cN/r^2$ after a further decrease of $c_*$.

For $\phi_\sigma=\psi_f$ the difference $v_\sigma=(I-V)\phi_\sigma$ is orthogonal to $\ker H_R$ and hence to $\ker K_t$. Translation covariance and the inactive-region bound give $\|M_iV\phi_\sigma\|\le C/r$. Consequently $\|M_i v_\sigma\|\ge\sqrt{p_*}-C/r$ for an active bit and $\|M_i v_\sigma\|\le 2C/r$ for an inactive bit. The permanently active region ensures $\sqrt{p_*}/2\le\|v_\sigma\|\le2$ for sufficiently large $r_*$. After normalization the measurements retain a fixed advantage. Commutation with $H$ gives $\|H^{1/2}v_\sigma\|^2\le4\|H^{1/2}\phi_\sigma\|^2\le CN/r^4$. The same argument in $(\ker H)^\perp$, with the measurement effects compressed to this subspace, proves (5.1) for the window $(0,E]$.

#### Canonical free energy and entropy

Finally, the Gibbs variational principle gives

$$
 F_N(T)\le C N/r^4-c'T N/r^2 .
$$

Choose $r^2=2C/(c'T)$. Throughout the temperature range in (5.2), we can ensure that $r$ lies in the allowed range, giving the claimed bound on the free energy. The energy of the thermal state is nonnegative, so $TS_N(T)=\langle H\rangle_T-F_N(T)\ge-F_N(T)$. This proves the theorem. $\square$

<a name="sec-6"></a>

## 6. Conclusions

A pair amplitude can appear at lower order than any of the amplitudes penalized by the Hamiltonian. We have used this separation of orders to obtain two spectral estimates. At the Laughlin momentum, a $2(t+1)$-body deformation admits positive levels with upper bounds of order $N^{-t}$ at fixed index. If the shortest period diverges and the Laughlin gap remains uniformly positive, this power is sharp for fixed levels of the residue filtration after removal of the kernel. The comparison leaves the lower edge of the full positive spectrum undetermined. At nonzero momentum the quadratic upper bound applies also to the undeformed parent Hamiltonian.

The number of states with strictly positive energy at most $E$ includes multiplicities across all momenta. At fixed small positive energy density $e=E/N$, the logarithm of this count is at least $cN\sqrt e$. The same shear construction yields $F_N(T)/N\le-c_1T^2$ and $S_N(T)/N\ge c_1T$ in the stated finite-size temperature window. Matching bounds would be needed to determine the leading low-temperature behavior. Neither the exact dispersion nor a specific-heat exponent follows from these inequalities.
