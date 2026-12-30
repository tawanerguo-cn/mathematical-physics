# Charged spin textures in a quantum Hall ferromagnet at weak Zeeman splitting

**Abstract.** We study a quantum Hall ferromagnet near filling one in a layer of zero thickness with unscreened Coulomb repulsion projected onto the lowest Landau level. We measure energies in units of $g=e^2/(\epsilon\ell_B)$ and take the Zeeman splitting $\tau g$ to zero on the plane and on spheres with $M\tau^{2/3}\to\infty$, where $M$ is the orbital degeneracy per spin. For each fixed charge magnitude $k\ge2$, a variational problem over rational maps gives the exact coefficient of the $\tau^{1/3}$ correction to the spectral minimum. At charge two the unique minimizing shape is a double pole, with coefficient $2.868899484129\ldots$. For a single charge the long spin tail changes the energy scale. On the plane the excess $e_1$ above $\sqrt{\pi/2}/4+\tau/2$ in the filled-band vacuum satisfies $e_1^3/(C_1^3\tau)=\ell+2\log\ell-3.4415224628\ldots+o(1)$, where $\ell=\log(1/\tau)$ and $C_1=(3\pi)^{4/3}/32$. Microscopic lower bounds determine the exchange cost of truncating the tail, the crossover on finite spheres, and the first two terms of the binding energy of two like charges. For charge-two states within $o(g\tau^{1/3})$ of the minimum, smooth charge probes centered using the measured spin-down positions have a Gaussian limit with an annular mean and protocol-dependent covariance.

<a name="sec-1"></a>

## 1. Introduction

At filling one, a fully polarized Landau level has one electron per orbital. Removing an electron leaves room for a spin texture whose spatial extent can be much larger than the magnetic length. Spreading the charge reduces its Coulomb self-energy, while each reversed spin costs Zeeman energy. Two missing electrons can share a texture. To decide whether this is energetically favorable, one needs the cost of a texture carrying two units of charge and the cost of two separate textures carrying one unit each. The distinction is already visible in how the spins approach full polarization far from the core.

We treat a layer of zero thickness, retain both spin components of the lowest Landau level, and use the unscreened Coulomb interaction. Let $g=e^2/(\epsilon\ell_B)$ and let $\tau g$ be the energy of a spin flip. On a sphere threaded by $m$ flux quanta there are $M=m+1$ orbitals per spin and $N=M\pm k$ electrons. We keep $k$ fixed as $\tau\downarrow0$ and $M\tau^{2/3}\to\infty$. The correction $e_{m,k}$ is the minimum energy in units of $g$ after subtracting the affine Coulomb reference, the exchange term linear in $k$, and the Zeeman energy at maximal polarization. These subtractions cancel in the comparison of two singly charged systems with a doubly charged system and a neutral one. The same comparison on the infinite plane uses a filled spin component as the vacuum.

For $k\ge2$, a rational spin texture can approach full polarization fast enough for its integrated spin deficit to be finite in units of the core area. Balancing the two costs then suggests a length proportional to $\ell_B\tau^{-1/3}$. A Slater determinant with this texture gives an upper bound. To obtain the matching bound for correlated states, we select local spin fields at negligible energy cost and use integer occupation numbers in spherical caps to show that the fields account for all $k$ units of charge. This yields $e_{m,k}\sim\mathfrak e_k\tau^{1/3}$ and an optimal spin-flip count asymptotic to $(\mathfrak e_k/3)\tau^{-2/3}$. The variational problem defining $\mathfrak e_k$ allows several centers to separate.

At charge two, almost every nonconstant sample of the limiting local spin field in a near-minimizer carries the entire charge. Once scale and symmetry are factored out, the shape depends only on the separation of the two poles. A positive series for the Coulomb integral gives a strict inequality at every nonzero separation. The resulting double pole has spin-flip density decaying as $|z|^{-4}$ and an annular charge density. Its optimized energy coefficient is $\mathfrak e_2=2.868899484129\ldots$. The shape theorem concerns a limiting field. A rotationally invariant many-electron state can have uniform mean charge density.

For one charge the spin-flip density of the ideal texture decays only as $|z|^{-2}$. Each doubling of the radius therefore adds approximately the same number of spin flips until the sphere or the Zeeman energy cuts off the tail. We first bound the energy through the double logarithm. This accuracy suffices to resolve the two leading terms of the planar binding energy in units of $g$, namely $2C_1(\tau\ell)^{1/3}-\mathfrak e_2\tau^{1/3}+o(\tau^{1/3})$, with $\ell=\log(1/\tau)$ and $C_1=(3\pi)^{4/3}/32$. To obtain the constant inside the single-charge logarithmic expansion we track the exchange energy through the cumulative occupancies of successive orbitals. The resulting one-dimensional minimization describes the crossover between the two cutoffs, both at prescribed splitting and at prescribed longitudinal spin.

We then ask which features of the double pole survive in the original quantum state. Two-point transitions and the projected charge structure factor retain its scale and profile without a choice of center. In a single position measurement, the spin-down electrons and the spin-up holes have the same leading spatial distribution after a common translation. Their difference carries just two units of charge. At this finer scale the projection onto the Landau level matters. We derive the joint limiting law of smooth charge probes centered from the same data and compare the covariance for electron–hole positions with that for the positions of all physical electrons.

<a name="sec-2"></a>

## 2. The leading energy at charge two and above

A texture carrying several units of charge may spread over one region or split into regions far apart on the scale of its core. To keep both possibilities in the variational problem, we fix only the total charge magnitude $k\ge2$. The energy reference below also applies to $k=1$, for which the scale of the core will change.

### 2.1 Hamiltonian and energy scales

The sphere carries $m$ flux quanta and has radius $\sqrt{m/2}\,\ell_B$. Each spin component has $M=m+1$ orbitals in the lowest Landau level. We retain only this Landau level and take the layer thickness to be zero. The operator $H_m(N)$ is the compression to this space of the Coulomb repulsion between $N$ electrons, with distances given by chord lengths in three dimensions. The energy unit is $g=e^2/(\epsilon\ell_B)$. Let $S^z$ be the longitudinal component of total spin and $\tau$ the positive dimensionless Zeeman splitting. Define

$$
 \begin{gathered}
 E_m(N,\tau)=\min\operatorname{spec}(H_m(N)-\tau g S^z),\qquad
 C_m=\frac M{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\quad
 \gamma_m=\sqrt{2/m},\\
 a_m(N)=\frac{\gamma_m M^2-C_mM}{2}
                   +(\gamma_m M-C_m/2)(N-M),\\
 N=M\pm k,\qquad K=(M-k)/2-S^z,\qquad
 \mathcal V_{m,k}=H_m(N)/g-a_m(N)-k C_m/4.
 \end{gathered}
$$

On the electron-deficient side, $K$ counts spin-down electrons. The pair $(\mathcal V_{m,k},K)$ has the same joint spectrum for both choices of sign, and both operators are nonnegative. See Eqs. (5.5)–(5.7) in [Reference energy and symmetry](../05-Skyrmion-binding/paper.md#sec-5). Set

$$
 \begin{aligned}
 e_{m,k}(\tau)&=\min\operatorname{spec}(\mathcal V_{m,k}+\tau K),\\
 E_m(M\pm k,\tau)/g
 &=a_m(M\pm k)+k C_m/4-\tau(M-k)/2+e_{m,k}(\tau).
 \end{aligned}\tag{2.1}
$$

The electrostatic energy of the uniformly distributed net charge on the sphere is included in (2.1). It does not contribute at leading order in the limit considered here.

#### 2.1.1 A finite-dimensional variational problem

Let $\mathcal R_k^0$ be the set of rational functions of degree exactly $k$ with a zero of order at least two at infinity. For coprime numerator and denominator $P,Q$, the equivalent conditions are $\deg Q=k$ and $\deg P\le k-2$. For $f\in\mathcal R_k^0$, define

$$
 \begin{gathered}
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 \int_{\mathbb C} q_f\,d^2z=k,\\
 U(f)=\frac1{2\sqrt2}\iint_{\mathbb C^2}
                 \frac{q_f(z)q_f(v)}{|z-v|}\,d^2z\,d^2v,\qquad
 I(f)=\frac1\pi\int_{\mathbb C}\frac{|f(z)|^2}{1+|f(z)|^2}\,d^2z,\\
 \boxed{\displaystyle
 \mathfrak e_k=\inf_{f\in\mathcal R_k^0}\{U(f)+I(f)\},\qquad
 \mathfrak d_k=\inf_{f\in\mathcal R_k^0}U(f)\sqrt{I(f)}
              =2(\mathfrak e_k/3)^{3/2}.}
 \end{gathered}\tag{2.2}
$$

At poles, extend the density using $1/f$. The functional $U$ is the electrostatic cost, and $I$ is the limiting number of spin flips divided by the area scale of the texture. Replacing $f(z)$ by $f(z/r)$ multiplies the two terms by $r^{-1}$ and $r^2$, respectively. At the optimal scale $U=2I$, which gives the stated relation between the two constants. Both are finite and strictly positive.

#### 2.1.2 Minimum energy and number of spin flips

**Theorem 2.1.** Suppose that

$$
 A=\tau^{-2/3}\to\infty,\qquad T=M/A\to\infty .
 \tag{2.3}
$$

We impose no further restriction on the relative rates of the two limits. For every fixed $k\ge2$,

$$
 \boxed{\displaystyle
 e_{m,k}(\tau)=(\mathfrak e_k+o(1))\tau^{1/3}.}
 \tag{2.4}
$$

For any pure or mixed state satisfying $\langle\mathcal V_{m,k}+\tau K\rangle=e_{m,k}(\tau)+o(\tau^{1/3})$, we have

$$
 \boxed{\displaystyle
 \frac{\langle K\rangle}{A}\longrightarrow\frac{\mathfrak e_k}{3},
 \qquad
 \sqrt A\,\langle\mathcal V_{m,k}\rangle\longrightarrow\frac{2\mathfrak e_k}{3}.}
 \tag{2.5}
$$

Under the joint spectral distribution, each of the two rescaled quantities also converges in $L^1$ to the corresponding constant. This allows for degeneracy and mixtures of sectors.

**Theorem 2.2.** For a prescribed number of spin flips $K=j$ with $j\to\infty$ and $j/M\to0$,

$$
 \boxed{\displaystyle
 \min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 =\frac{\mathfrak d_k+o(1)}{\sqrt j}.}
 \tag{2.6}
$$

The constraint here fixes $S^z$. Requiring the total spin quantum number to be exactly $(M-k)/2-j$ would impose an additional highest-weight condition.

[Early field-theoretic and Hartree–Fock studies](https://arxiv.org/pdf/cond-mat/9704121#page=2) proposed the $\tau^{1/3}$ scaling and evaluated the coefficients for axisymmetric textures. [Numerical work on charge two](https://arxiv.org/pdf/cond-mat/9703159#page=2) also varied the pole separation. To establish (2.4) we must both identify the admissible limiting fields for arbitrary many-electron states and exclude any loss of charge outside the regions described by those fields.

### 2.2 Trial states and separation of textures

In what follows, take $N=M-k$. Choose any $f=P/Q\in\mathcal R_k^0$. Represent $P,Q$ by homogeneous polynomials and use stereographic coordinates on the sphere to specify the spin direction as

$$
 X(f(\bar z)),\qquad X(\zeta)=
 \frac{(2\operatorname{Re}\zeta,2\operatorname{Im}\zeta,1-|\zeta|^2)}{1+|\zeta|^2}.
$$

Here $z$ is the coordinate obtained by magnifying a neighborhood of the north pole by a factor of $\sqrt{m/A}$. Multiply all orbital amplitudes at a flux reduced by $k$ quanta by the corresponding two-component polynomial $(Q,P)$. Filling the image space gives a Slater determinant of $M-k$ electrons. By Eqs. (10)–(14) of the [calculation of the exchange and direct energies of shrinking textures](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md), for each fixed $f$,

$$
 \sqrt A\,\langle\mathcal V_{m,k}\rangle\to U(f),\qquad
 \langle K\rangle/A\to I(f).
 \tag{2.7}
$$

The exchange energy is $kC_m/4+O_f(A^{-1})$. Since $\sqrt A\,\tau=1/A$, taking the infimum yields the upper bound in (2.4).

Suppose $a_i\ge2$, $\sum_i a_i=k$, and $f_i\in\mathcal R_{a_i}^0$. Move the centers of the $f_i$ far apart and add the functions to obtain an element of $\mathcal R_k^0$. The principal part at each pole is unchanged. In each chart the charge density converges on compact sets, and the limiting masses sum to exactly $k$. Uniform boundedness of the densities implies that the cross terms in the electrostatic energy tend to zero. The second-order decay of each $f_i$ at infinity controls the tails of the spin-flip integral. Hence

$$
 \mathfrak e_k\le\sum_i\mathfrak e_{a_i}
        \le\sum_i\{U(f_i)+I(f_i)\}.
 \tag{2.8}
$$

The [proof for the planar variational problem](../../supplementary/Quantum-Hall-ferromagnets/复核/平面多电荷变分常数与分裂.md) also gives a converse compactness result. For any minimizing sequence of classical fields, pass to a subsequence and group together poles whose mutual distances remain bounded. The electrostatic energy rules out concentration on small scales with unbounded derivatives, so translating to each group gives a smooth limit along a subsequence. Each group contains at least two poles counted with multiplicity. The limiting fields retain all the charge and all the spin flips, and each minimizes the energy at its own degree. In particular, **each of $\mathfrak e_2,\mathfrak e_3$ is attained by a single rational function**. Under a uniform energy bound alone, spin flips can disperse beyond every fixed window. Section 4 of the same work gives a degree-four example.

### 2.3 Lower bound in the full many-electron space

Choose a subsequence along which $\sqrt A\,e_{m,k}$ approaches its lower limit, and take a ground-state vector on each sphere. Since $\mathcal V_{m,k}\ge0$, its spectral support in $K$ lies in $K\le C_k A$. Write $H'=\mathcal V_{m,k}+\tau K$. We use the [proposition on selecting textures one at a time](../../supplementary/Quantum-Hall-ferromagnets/复核/在最低能量尺度逐个选出纹理.md) to replace the original vectors by vectors that still satisfy

$$
 \|(H'-e_{m,k})\psi_m\|=o(A^{-1/2}),\qquad
 \|\psi_m\|=1,\qquad K\le (C_k+o(1))A
 \tag{2.9}
$$

For a lower bound on the spectral minimum, it suffices to estimate the energy of these new vectors. The distinction between the selected vectors and the original states will matter when we turn to spatial observables.

#### 2.3.1 The local limit at a single center

Let $d\sigma$ be the normalized area measure on the unit sphere and $d\mu=M\,d\sigma$. For any spatial rotation $R$, use coordinates $x_R(z)=R X(z/\sqrt T)$. Then $d\mu=A(1+|z|^2/T)^{-2}d^2z/\pi$. A fixed window contains on the order of $A$ orbitals, and the corresponding physical length scale is $\sqrt{2A}\,\ell_B$. For a coherent orbital $u_x$, let $p_j(x)$ project onto the subspace in which that orbital contains exactly $j$ electrons, and let $\mathbf s(x)$ be its Pauli spin. By Eq. (3) of the [resolvent lower bound for charge](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md),

$$
 \delta_m:=\int\langle p_2\rangle d\mu=O(A^{-1/2}),\qquad
 \int\langle p_0\rangle d\mu=k+\delta_m .
 \tag{2.10}
$$

Transfer test functions $g,F$ to the sphere by $g_R(x_R(z))=g(z)$ and the analogous rule for the vector field. Write

$$
 Y_R(g)=A^{-1}\int g_R n_{x\downarrow}\,d\mu,\qquad
 Z_R(F)=A^{-1}\int F_R\cdot\mathbf s(x)\,d\mu .
$$

The [local spin limit](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md) gives the limit of the joint moments of $Z_R$. Its samples are either the constant north-pole field or fields of the form $w(z)=X(f(\bar z))$, with $f\in\mathcal R_a^0$ and $2\le a\le k$.

We briefly explain the source of this rigidity. The inner product of the local spins at two points in a window can be expressed in terms of orbital transition strengths. After subdividing the window, the transition integral for nearby points is small, so almost every limiting sample has unit length. By (2.10), the orbitals are singly occupied almost everywhere in the limit. When taking a complex derivative of a coherent orbital, only one direction then remains for transitions that add an electron to an occupied orbital. Conditioning on a single field and writing $z=s+it$ gives

$$
 \partial_t w=-w\times\partial_s w,\qquad
 \nu\ge\frac{|\nabla w|^2}{8\pi}\,d^2z .
 \tag{2.11}
$$

Here $\nu$ is the local limit of the mean charge $\langle p_0-p_2\rangle\,d\mu$ at the chosen center. Finite gradient energy allows the map to extend across the point at infinity, and the anticonformal equation makes it an antiholomorphic rational map. Finiteness of $\langle K\rangle/A$ further requires $I(f)<\infty$, ruling out first-order decay. The right-hand side of the inequality in (2.11) is precisely $q_f(\bar z)d^2z$.

#### 2.3.2 Selecting a field at negligible energy cost

In a rotationally symmetric state, the local limit at any prescribed point may always be the north pole. To address this, suppose that $T\int\|Y_R(g)\psi_m\|^2\,dR$ over the region yet to be selected does not tend to zero. Choose a center with weight proportional to the integrand and take the normalized $Y_R(g)\psi_m$ as the new vector. For vectors satisfying (2.9), the [local measurement estimate](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md) gives

$$
 T\int\langle Y_R(g)\psi_m,(H'-e_{m,k})Y_R(g)\psi_m\rangle\,dR
   =o(A^{-1/2}).
$$

This estimate covers the entire rotation group and includes the total weight $T$. Inequalities for the first three moments give a fixed positive probability that the local spin-flip density of the new vector at that center is bounded away from zero. Among these centers, choose one with sufficiently low energy and truncate to a narrow spectral window to recover (2.9). Then use polynomials in $Z_R$ to select a single nonconstant sample. We insert a spectral projection before each further measurement, since a small vector norm alone does not guarantee a small energy error. Asymptotic commutativity preserves the local fields at previously selected centers.

Each center accounts for at least two units of charge. By (2.10) and (2.11), the degrees of centers whose pairwise distances diverge in units of $\sqrt{2A}\ell_B$ sum to at most $k$. Thus selection stops after finitely many steps, and all the second moments above tend to zero in the remaining region.

#### 2.3.3 Accounting for all the charge

Let $F_m(y)$ be the squared norm of the vector obtained by applying the spin-independent transition from coherent orbital $u_{x'}$ to $u_x$ after subtracting the filled-band trace, averaged over simultaneous rotations of the two points, where $y=(1-x\cdot x')/2$. The [estimate for fluctuations far from the selected textures](../../supplementary/Quantum-Hall-ferromagnets/复核/已知纹理之外的涨落消失.md) shows that under the stopping condition above, the remaining region makes no contribution in the limit to two-point transitions at any fixed scale. The estimate uses complex derivatives of the transverse spin and same-spin contraction identities for spin-down electrons and spin-up holes. The first moment of the spin-down electron number alone is insufficient for this conclusion.

Thus, if the selected fields are $w_i=X(f_i(\bar z))$ with $a_i=\deg f_i$, then, in the sense of measures on compact sets,

$$
 \begin{aligned}
 T F_m(t/T)\,dt&\rightharpoonup \mathscr F(t)\,dt,\\
 \mathscr F(t)&=\sum_i\frac14\int_{\mathbb C}\int_0^{2\pi}
 |w_i(z+\sqrt t e^{i\theta})-w_i(z)|^2\,\frac{d\theta}{2\pi}\frac{d^2z}\pi
 \ \le t\sum_i a_i .
 \end{aligned}\tag{2.12}
$$

The last inequality follows by integrating along line segments, averaging over directions, and using $\int|\nabla w_i|^2d^2z=8\pi a_i$.

The reverse estimate requires a lower bound with **the same coefficient** as in (2.12). Fix any axis and take a group of orbitals with the highest angular momentum projections along that axis. The charge in this group has integer spectrum, so its square is at least the charge itself. Average over rotations and then take a weighted sum over groups of different sizes. The [degree lower bound for shrinking spherical caps](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩球冠的精确次数下界.md) shows in this way that for every fixed $D\ge1$,

$$
 k\le \frac{C}{\sqrt D}
       +\sqrt{\frac D\pi}\int_0^\infty e^{-Dt}t^{-3/2}\mathscr F(t)\,dt .
$$

The order $n=\lceil DT\rceil$ of the weighted moment of the orbital groups must also tend to infinity. Expressing the angular momentum recurrence as a sum over closed paths and bounding the maximum displacement of a random walk bridge of length $2n$ gives an additive error of $O(n/m)$ on the scale of the central binomial coefficient. The estimate therefore remains valid even when $n$ is much larger than $\sqrt m$. Substituting (2.12) bounds the integral term by $\sum_i a_i$. Letting $D\to\infty$ now gives

$$
 \sum_i a_i=k .
 \tag{2.13}
$$

By (2.10) and (2.11), the local mean charge at each center must be exactly $q_{f_i}(\bar z)d^2z$.

#### 2.3.4 Matching the upper bound

Keep a window of fixed size at each center, take the limit, and then enlarge the windows. Equation (2.10) and local spin convergence give $\liminf\langle K\rangle/A\ge\sum_i I(f_i)$. The [electrostatic lower bound for separated windows](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md) gives $\liminf\sqrt A\,\langle\mathcal V_{m,k}\rangle\ge\sum_i U(f_i)$. Starting from the full many-body electrostatic energy, the argument first retains the second moments of the low-order charge modes, then discards the variances and uses a positive Abel kernel to retain the interactions within each window separately. Simply subtracting $kC_m/4$ from the many-body energy does not yield the electrostatic energy of the mean density.

Consequently, by (2.8), (2.9), and (2.13),

$$
 \liminf\sqrt A\,e_{m,k}
 \ge \sum_i\{U(f_i)+I(f_i)\}
 \ge\sum_i\mathfrak e_{a_i}\ge\mathfrak e_k .
 \tag{2.14}
$$

This proves (2.4). Equality holds throughout. In particular, for these reselected vectors the field at each center minimizes the energy at its own degree, and no spin flips are lost at leading order. The latter conclusion uses minimality.

### 2.4 The original states and sectors with a prescribed spin-flip number

#### 2.4.1 Spin-flip numbers in all near-minimizing states

This step involves no local selection. On the joint spectrum of $\mathcal V_{m,k},K$, write

$$
 u=\sqrt A\,\mathcal V_{m,k},\qquad v=K/A,\qquad
 R_m=u+v-\sqrt A\, e_{m,k}(\tau)\ge0.
$$

For every fixed $0<h<1$, we have at each spectral point

$$
 \frac{\sqrt A[e_{m,k}((1+h)\tau)-e_{m,k}(\tau)]-R_m}{h}
 \le v\le
 \frac{\sqrt A[e_{m,k}(\tau)-e_{m,k}((1-h)\tau)]+R_m}{h}.
 \tag{2.15}
$$

For the original states in (2.5), $\langle R_m\rangle\to0$. At fixed $h$, (2.4) shows that the difference quotients on the two sides, with the $R_m$ terms omitted, converge respectively to $\mathfrak e_k[(1+h)^{1/3}-1]/h$ and $\mathfrak e_k[1-(1-h)^{1/3}]/h$. Bounding the positive and negative parts of $v-\mathfrak e_k/3$ separately and letting $h\downarrow0$ gives convergence of $v$ in $L^1$. The identity $u=\sqrt A\, e_{m,k}(\tau)+R_m-v$ then gives the result for $u$, proving (2.5). In particular, all optimal spin-flip numbers in the ground eigenspace have this same leading term.

#### 2.4.2 Prescribing $K=j$

Choose any $s>0$ and set $\tau=s j^{-3/2}$. Then (2.3) holds. On the subspace $K=j$ we have

$$
 \liminf\sqrt j\,\min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 \ \ge\ \mathfrak e_k s^{1/3}-s .
$$

At $s_0=(\mathfrak e_k/3)^{3/2}$ the right-hand side attains its maximum $\mathfrak d_k$. For the upper bound, fix $s>s_0$ and take a ground-state vector at this $\tau$ with definite spin-flip number $j'$, choosing it also to be an eigenvector of the square of the total spin. By (2.5),

$$
 j'/j\to(\mathfrak e_k/3)s^{-2/3}<1 .
$$

Thus eventually $j'<j<(M-k)/2$. Applying the spin-lowering operator $j-j'$ times gives a nonzero vector because the magnetic quantum number stays positive throughout. This operation preserves the Coulomb eigenvalue, so

$$
 \limsup\sqrt j\,\min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 \ \le\ (2\mathfrak e_k/3)s^{1/3}.
$$

Letting $s\downarrow s_0$ gives (2.6). This argument requires no assumption that every integer $j$ is optimal at some external field.

#### 2.4.3 Local spin fields in the original states

Given original states satisfying the energy condition in (2.5), take a limit of the joint moments of the local spin along any sequence of centers. Then **almost every nonconstant sample can occur as a member of some optimal decomposition in (2.14)**. In particular, for $k=2,3$, each such sample already accounts for all $k$ units of charge, and its $f$ attains $\mathfrak e_k$.

Indeed, for a mixed state we may first purify it, tensoring each operator with the identity on an auxiliary space. The vector norms, operator inequalities, and double-commutator bounds in the preceding proof are unchanged by this extension. Since $\langle R_m\rangle\to0$, we may project the original state onto $R_m\le r_m$ and normalize, taking $r_m\to0$ sufficiently slowly that the loss in vector norm is only $o(1)$. The truncated vectors satisfy (2.9) and preserve the limiting moments of all bounded spin tests. We may now start Section 3 of the [texture selection argument](../../supplementary/Quantum-Hall-ferromagnets/复核/在最低能量尺度逐个选出纹理.md) with the prescribed sample and apply the equality conditions in (2.14). This conclusion allows the original states to have constant limits at every fixed location.

#### 2.4.4 Vanishing local charge variance once all centers are determined

Consider vectors attaining equality in (2.14) for which the full collection of limiting fields is deterministic. For any fixed real-valued, smooth, compactly supported function $g$, write $Q(g_R)=\int g_R(p_0-p_2)\,d\mu$. Then

$$
 \sup_R\operatorname{Var} Q(g_R)\longrightarrow0 .
 \tag{2.16}
$$

In particular, at each center the smoothed charge measurement converges in mean square to the corresponding integral against $q_{f_i}(\bar z)$. The measurement covers the charge in the entire window, without division by $A$.

To prove this, use the notation of the [electrostatic bound for separated windows](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md). The quantities $q_{m,\ell}$ and $a_{m,\ell}$ are respectively the second moments and the squared means of the spherical harmonic coefficients of the charge, each averaged over the $2\ell+1$ basis vectors of the given degree. Write $v_{m,\ell}=q_{m,\ell}-a_{m,\ell}\ge0$ and $J_m=\lfloor A^{1/8}\sqrt T\rfloor$. The passage from (6) to (7) in that work discards $T^{-1/2}\sum_{\ell\le J_m} v_{m,\ell}$. Retaining this term still permits the same Abel kernel comparison for the remaining mean charge. Since the electrostatic lower bound in (2.14) is saturated, we must have

$$
 \sum_{\ell\le J_m} v_{m,\ell}=o(\sqrt T).
$$

For any set of degrees $B$, let $\Pi_B$ be the corresponding spherical harmonic projection. Applying Cauchy–Schwarz to the vectors obtained by acting on the state with the centered charge operators gives

$$
 \operatorname{Var} Q(\Pi_B g_R)
 \le\left(\sum_{\ell\in B}v_{m,\ell}\right)
       \sum_{\ell\in B}(2\ell+1)\|\Pi_{\{\ell\}}g_R\|_{L^2(d\sigma)}^2 .
$$

By Section 4 of the same work, the squared norm of the projection at each degree is at most $C_g(2\ell+1)T^{-2}(1+\ell(\ell+1)/T)^{-4}$. Hence for $B=[0,J_m]$ the second factor is $O_g(T^{-1/2})$, and the product tends to zero. For $B=(H,2H]$ with $H=2^jJ_m$, set $b=H/\sqrt T$. By (5) of the same work, the first factor is at most $C\sqrt T(1+b^3 T/m)$, and the second is at most $C_g T^{-1/2} b^{-5}$. Summing the standard deviations over these intervals gives a quantity that also tends to zero because $J_m/\sqrt T\to\infty$. All the estimates are uniform in the center, proving (2.16).

### 2.5 The infinite plane and the spherical variational curve

#### 2.5.1 Results for the planar direct sum

In the [infinite-plane formulation](../05-Skyrmion-binding/paper.md#sec-6), the filled spin-up band serves as the vacuum. With $a$ spin-down electrons and $b$ spin-up holes, write $V_{a,b}$ for the projected Coulomb potential, $q=b-a$, and $k=|q|$. Set $C_\infty=\sqrt{\pi/2}$. Taking the direct sum over all sectors with $b-a=q$ gives

$$
 \boxed{\displaystyle
 \mathcal E_q(\tau):=\inf\sigma\!\left(
 \bigoplus_{b-a=q}\left[\frac{C_\infty+\tau}{2}(a+b)+V_{a,b}\right]\right)
 = k(C_\infty/4+\tau/2)+(\mathfrak e_k+o(1))\tau^{1/3}.}
 \tag{2.17}
$$

Here $\tau\downarrow0$ with $k\ge2$ fixed. In every sector whose spectral infimum equals that of the direct sum, $j=\min(a,b)$ satisfies $\tau^{2/3}j\to\mathfrak e_k/3$, even if the infimum itself is not an eigenvalue. Prescribing $j$ on the plane gives

$$
 \frac{C_\infty}{2}(2j+k)+\inf\sigma(V_{j,j+k})-\frac{k C_\infty}4
 =\frac{\mathfrak d_k+o(1)}{\sqrt j}\qquad(j\to\infty).
 \tag{2.18}
$$

Indeed, for each fixed $\tau>0$, Eqs. (6.9)–(6.12) of the cited planar result show that $e_{m,k}(\tau)$ converges to $\mathcal E_q(\tau)-k(C_\infty/4+\tau/2)$. Given any $\tau_n\downarrow0$, choose a sphere for each term large enough that the convergence error is less than $\tau_n^{1/3}/n$ and $T\ge n$. Equation (2.4) then gives (2.17). Since the sum of self-energy and interaction energy is at least $k C_\infty/4$, at fixed $\tau>0$ only finitely many spin-flip numbers need to be considered to find the lowest sector infimum. Taking the lower envelope of the affine functions given by the sector infima and using the difference quotients in (2.15) gives the optimal $j$. For (2.18), apply convergence of the spectral infima at fixed particle number separately for each $j$, requiring an error below $1/j$ and $M\ge j^2$, and then use (2.6). Neither argument requires a uniform rate of convergence in the parameters held fixed in the planar limit.

#### 2.5.2 Increasing the external field after taking the spherical variational limit

Let $\Psi_k(h)$ be the function in Eq. (4.4) of the [spherical variational theorem](../05-Skyrmion-binding/paper.md#sec-4). For every fixed $k\ge2$,

$$
 \boxed{\displaystyle \Psi_k(h)\sim 2^{2/3}\mathfrak e_k h^{1/3}
                               \quad(h\to\infty).}
 \tag{2.19}
$$

Given $h$, set $\tau=2h/(M\sqrt{2m})$. Equation (4.6) of that work and (2.1) here give $\sqrt{2m}\,e_{m,k}(\tau)+hk/M\to\Psi_k(h)$. For any $h_n\to\infty$, choose $m_n$ large enough that both the error in this limit and $h_n k/M$ are below $1/n$, with $\tau<1/n$. Then $T^{3/2}=h_n\sqrt{2M/m}\to\infty$ and $\sqrt{2m}\,\tau^{1/3}=(4h_n m/M)^{1/3}$. Substitution into (2.4) gives (2.19).

### 2.6 Axisymmetric textures and the competition with separated centers

Translations, rotations, dilations, and changes of spin phase reduce any $f\in\mathcal R_2^0$ to $f_b(z)=1/(z^2+b)$ with $b\ge0$. The charge-two problem therefore requires optimization over only one real parameter. The [explicit integral](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md) for $b=0$ gives

$$
 \mathfrak e_2\le 3\left(\frac{\pi D_0^2}{64}\right)^{1/3}
  =2.86889948\ldots,\qquad
 D_0=\frac\pi2\left(\frac{\Gamma(1/4)^2}{4\sqrt\pi}
                       +\frac{3\pi}{8\sqrt2}\right).
$$

To turn this upper bound into an equality one must compare all pole separations. For $k\ge4$ the [strict comparison of radial coefficients](../../supplementary/Quantum-Hall-ferromagnets/多电荷弱劈裂首项查新.md), Eq. (4), gives a different outcome. Even after optimizing the scale, the single map $z^{-k}$ costs strictly more than a collection of widely separated maps of degrees two and three. This comparison leaves open whether $\mathfrak e_4=2\mathfrak e_2$.

The asymptotic value in (2.17) by itself does not imply the existence of an eigenstate. For $k=2,3$, the [planar binding theorem](../05-Skyrmion-binding/paper.md#sec-6) separately establishes an isolated eigenvalue at the bottom of the internal spectrum for sufficiently small fixed positive splitting. For $k=1$, $\mathcal R_1^0$ is empty and the [single-charge lower bound](../05-Skyrmion-binding/paper.md#sec-5) gives $e_{m,1}/\tau^{1/3}\to\infty$. We first determine the finite coefficient at charge two, which will enter the comparison with two isolated single charges.

<a name="sec-3"></a>

## 3. The unique minimizing shape at charge two

Separating the two poles lowers the spin-flip integral at fixed scale. The issue is whether the Coulomb self-energy increases enough to outweigh this gain after the scale is optimized. The product of the squared Coulomb integral and the spin-flip integral is scale invariant and gives a direct comparison.

[Nazarov and Khaetskii](https://arxiv.org/pdf/cond-mat/9703159#page=2) found numerically that the optimal poles coincide. We prove a quantitative bound for all separations by expanding the Coulomb integral in positive terms. Thirteen finite comparisons in rational arithmetic and a monotonicity argument suffice to control the entire series.

### 3.1 A lower bound in terms of the pole separation

For degree two we write $D(f)=2\sqrt2\,U(f)$ for the full Coulomb double integral. With the previous normalizations we have

$$
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 D(f)=\iint_{\mathbb C^2}\frac{q_f(z)q_f(w)}{|z-w|}\,d^2z\,d^2w,\qquad
 I(f)=\frac1\pi\int_{\mathbb C}\frac{|f|^2}{1+|f|^2}\,d^2z .
$$

The condition $I<\infty$ requires a zero of order at least two at infinity. Write

$$
 f_b(z)=\frac1{z^2+b},\qquad
 D_b=D(f_b),\qquad I_b=I(f_b),\qquad b\ge0 .
$$

Translations, spatial rotations, changes of spin phase, and positive dilations reduce every admissible $f$ to this family. Indeed, the numerator is a nonzero constant and the denominator is quadratic. After completing the square, use a dilation to absorb the modulus of the numerator and a rotation to move the constant term of the denominator onto the nonnegative real axis. The product $D^2 I$ is invariant under all four transformations.

**Theorem.** Write $p=b^2/(1+b^2)$. Then

$$
 \boxed{\displaystyle
 \frac{D_b^2 I_b}{D_0^2 I_0}
    \ \ge\ (1+p/500)^2 .}
 \tag{3.1}
$$

Thus only $b=0$ attains the global minimum. If the left-hand side is $1+\epsilon$, then $p\le250\epsilon$. In particular, once the scale is fixed, the pole separation $2\sqrt b$ must tend to zero along any minimizing sequence.

To prove (3.1), we first use the [two-pole integral transformation](../../supplementary/Quantum-Hall-ferromagnets/复核/双极点库仑积分的正系数展开.md) to obtain

$$
 I_b=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1+b^2\sin^2\theta}}
 \ge I_0(1+b^2/2)^{-1/2},\qquad I_0=\pi/2 .
 \tag{3.2}
$$

The inequality is Jensen’s inequality for $(1+x)^{-1/2}$. It remains to prove that the increase in the Coulomb term at least offsets the decrease in (3.2).

### 3.2 A common sequence of moments for all shapes

For $n\ge0$, use the rising factorial $(x)_n=x(x+1)\cdots(x+n-1)$ with $(x)_0=1$, and set

$$
 c_n=\frac{(7/4)_n(9/4)_n}{(n!)^2},\qquad
 M_n=2\int_0^1 (1-u^2)^n H(u)\,du .
$$

The key representation is

$$
 \frac{D_b}{D_0}=(1-p)^{9/4}\sum_{n=0}^\infty c_n\,\frac{M_n}{M_0}p^n,
 \qquad
 M_0=\frac{16D_0}{15\pi}.
 \tag{3.3}
$$

where $H$ is independent of $b$. Write

$$
 \alpha=\mathrm B(5/4,5/4),\qquad \beta=\sqrt2\,\mathrm B(3/2,3/2).
$$

For $0\le u\le1$ we have

$$
 H(u)\ \ge\
 \max\left\{\alpha\sqrt{2u},\
       \sqrt{\alpha^2 u+\beta^2\sqrt{1-u^2}}\right\}.
 \tag{3.4}
$$

To derive these formulas, set $s=z^2+b$ and $t=w^2+b$. Summing over both square roots for each variable and writing $g(s)=1/[\pi(1+|s|^2)^2]$ gives

$$
 D_b=2\sqrt2\iint g(s)g(t)
 \frac{\sqrt{|s-b|+|t-b|+|s-t|}}{|s-t|}\,d^2s\,d^2t .
$$

Divide both $s-b,t-b$ by $\sqrt{1+b^2}$, combine the two denominators using a parameter $a\in(0,1)$, and change to weighted mean and relative coordinates. The parameter $b$ now appears only in the overall prefactor and in a linear term in the denominator. Averaging over the overall orientation eliminates the odd powers. The remaining even-order terms are all positive, and the radial integrals are beta integrals, giving (3.3).

In the remaining average over the relative angle, the distances from two points to a third can be written as $|r e^{i\phi}-a|$ and $|r e^{i\phi}+1-a|$. Their sum is at least 1. The circular mean of the logarithm and the convexity of $(x,y)\mapsto(1+e^x+e^y)^{1/2}$ also show that the average of the square root involving these two distances is at least $\sqrt{1+2r}$. Applying the triangle inequality for two-dimensional vectors when integrating over $a$ gives (3.4). The [detailed derivation](../../supplementary/Quantum-Hall-ferromagnets/复核/双极点库仑积分的正系数展开.md) includes the Jacobians for each measure, the order of summation of the series, and an integral formula for $H$.

### 3.3 Global lower bound

#### 3.3.1 Bounding the required moments with three line segments

The [calculation of the double-pole constants](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md) gives

$$
 \begin{gathered}
 L=\frac{\Gamma(1/4)^2}{4\sqrt\pi},\qquad
 D_0=\frac\pi2\left(L+\frac{3\pi}{8\sqrt2}\right),\qquad
 \alpha=L/3,\quad\beta=\sqrt2\,\pi/8,\\
 \alpha>0.618,\qquad \beta>0.555,\qquad M_0<1.434 .
 \end{gathered}\tag{3.5}
$$

All terminating decimals below denote exact rational numbers. Let $h$ be the piecewise linear interpolant through the four successive points

$$
 (0,0.555),\qquad(1/3,0.646),\qquad(5/8,0.690),\qquad(1,0.873).
$$

Then

$$
 H(u)\ge h(u)\ge0.555+0.21u .
 \tag{3.6}
$$

Indeed, the two functions on the right of (3.4) are each concave. Use the second function at the first three nodes and the first function at the last two, using both at $5/8$. To compare values at the nodes, it suffices to substitute the rational lower bounds from (3.5) and square. On each segment, use the chord of the corresponding concave function. The second inequality holds directly at the nodes.

Write $T_0=1$ and $T_n=\int_0^1(1-u^2)^n\,du=2n T_{n-1}/(2n+1)$. By (3.6),

$$
 \begin{aligned}
 M_1&\ge2\int_0^1(1-u^2)h(u)\,du=\frac{23974567}{27648000},\\
 M_n&\ge 1.110\,T_n+\frac{0.21}{n+1}\qquad(n\ge0).
 \end{aligned}\tag{3.7}
$$

The first moment requires all three segments of the piecewise linear bound. A single line suffices for the other orders.

#### 3.3.2 Coefficientwise comparison

Let

$$
 B(p)=(1-p)^{-5/2}(1-p/2)^{1/4}=\sum_{n\ge0} b_n p^n,\qquad
 d_n=(5/2)_n/n! .
$$

We will prove that

$$
 \boxed{\displaystyle c_n\,M_n/M_0>\frac{501}{500}\,b_n
                     \qquad(n\ge1).}
 \tag{3.8}
$$

At order zero both sides equal one when the factor $501/500$ is omitted. The logarithmic derivative of $B$ gives

$$
 b_{-1}=0,\quad b_0=1,\qquad
 b_n=\frac{(12n+7)b_{n-1}-(4n+1)b_{n-2}}{8n}.
 \tag{3.9}
$$

Moreover, $b_n/d_n$ is positive and decreasing. Indeed, write $(1-p/2)^{1/4}=1-\sum_{j\ge1}v_jp^j$. Then $v_j>0$ and $\sum v_j=1-2^{-1/4}<1$. We have

$$
 \frac{b_n}{d_n}=1-\sum_{j=1}^n v_j\frac{d_{n-j}}{d_n},\qquad
 \frac{d_{n-j}}{d_n}=\prod_{r=0}^{j-1}\frac{n-r}{n-r+3/2},
$$

Each product increases with $n$ and is less than one, proving the claim.

The tables give the values of $10^6[c_n\underline M_n/(1.434\, b_n)-1]$ rounded down to integers. For $\underline M_n$, use the first line of (3.7) at $n=1$ and the second line for $2\le n\le12$. At $n=13$ use only $1.110\,T_n$. Apart from (3.7) and (3.9), the only recurrence needed is $c_n/c_{n-1}=(4n+3)(4n+5)/(16n^2)$.

| $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Lower bound | 2524 | 5552 | 22366 | 33127 | 40426 | 45589 | 49360 |

| $n$ | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lower bound | 52184 | 54340 | 56012 | 57326 | 58367 | 2509 |

Every entry exceeds $2000$. The [rational arithmetic verification script](../../supplementary/Quantum-Hall-ferromagnets/checks/two_poles/verify.py) checks these comparisons individually. For $n\ge13$,

$$
 \frac{c_{n+1}T_{n+1}/d_{n+1}}{c_nT_n/d_n}
 =\frac{(n+7/4)(n+9/4)}{(n+3/2)(n+5/2)}>1 .
$$

Since $b_n/d_n$ decreases, it follows that $c_n T_n/b_n$ increases. The comparison at order 13 therefore covers all subsequent terms. This proves (3.8).

#### 3.3.3 Summation

For $0\le p<1$, (3.3) and (3.8) give

$$
 \begin{aligned}
 \frac{D_b}{D_0}
 &\ge (1-p)^{9/4}\left[B(p)+\frac{B(p)-1}{500}\right]\\
 &= (1+b^2/2)^{1/4}\left(1+\frac{1-B(p)^{-1}}{500}\right)
 \ \ge\ (1+b^2/2)^{1/4}(1+p/500).
 \end{aligned}
$$

The last step uses $B(p)\ge(1-p)^{-1}$. Squaring and multiplying by (3.2) gives (3.1). The comparison holds over the entire range of $p$, with no additional assumptions for nearly coincident or widely separated poles.

### 3.4 Energy, spin-flip count and core radius

For $N=M\pm2$ we have $K=(M-2)/2-S^z$. In the [common energy convention](#sec-2), Eq. (2.1), the subtractions defining $e_{m,2}$ are the affine reference energy, $C_m/2$, and the Zeeman energy at maximal magnetization, all in units of $g$.

Write

$$
 s_*=\left(\frac{D_0}{2\sqrt2\,\pi}\right)^{1/3},\qquad
 \kappa_*=\frac{\pi s_*^2}2=\left(\frac{\pi D_0^2}{64}\right)^{1/3}.
$$

For the shape determined by (3.1), minimizing $D_0/(2\sqrt2\,s)+\pi s^2/2$ gives the unique scale $s_*$. Thus, as $\tau\downarrow0$ and $M\tau^{2/3}\to\infty$,

$$
 \boxed{\begin{aligned}
 e_{m,2}(\tau)&=(3\kappa_*+o(1))\tau^{1/3},
 & 3\kappa_*&=2.868899484129\ldots,\\
 \langle K\rangle&=(\kappa_*+o(1))\tau^{-2/3},
 &\kappa_*&=0.956299828043\ldots .
 \end{aligned}}\tag{3.10}
$$

The spin-flip result includes all pure and mixed states whose energy exceeds the minimum by only $o(g\tau^{1/3})$. For a prescribed spin-flip number $K=j$ with $j\to\infty$ and $j/M\to0$,

$$
 \min\operatorname{spec}(\mathcal V_{m,2}|_{K=j})
  =\frac{D_0\sqrt\pi/4+o(1)}{\sqrt j},\qquad
 D_0\sqrt\pi/4=1.870342369491\ldots .
$$

On the [infinite plane](../05-Skyrmion-binding/paper.md#sec-6), take the filled spin-up band as the vacuum and form the Hilbert direct sum over all sectors of net charge $\pm2$ with finitely many spin flips. After factoring out simultaneous magnetic translations, the isolated internal ground state at sufficiently small positive splitting has energy

$$
 g\,\mathcal E_{\pm2}(\tau)
  =g\left[\tfrac12\sqrt{\pi/2}+\tau+
                  (3\kappa_*+o(1))\tau^{1/3}\right].
$$

All these formulas refer to the doubly charged complex as a whole. The spin-flip number on the infinite plane also has the coefficient in (3.10).

#### 3.4.1 Characteristic radii of the texture

Take $N=M-2$ and impose the near-minimal energy condition above. By the equality conditions for the many-body lower bound in Section 2.4.3, almost every nonconstant sample in the local spin limit minimizes the charge-two functional. In units of $\sqrt2\,\ell_B\tau^{-1/3}$, translating the center to the origin leaves, up to a spin phase, the field

$$
 w(z)=X(s_*^2/\bar z^2),\qquad
 X(\zeta)=\frac{(2\operatorname{Re}\zeta,2\operatorname{Im}\zeta,1-|\zeta|^2)}
                  {1+|\zeta|^2}.
$$

For a deterministic limiting field, Section 2.3.3 identifies the mean of the smoothed projected charge, and Section 2.4.4 shows that its variance vanishes when the electrostatic lower bound is saturated. The longitudinal spin component and the corresponding electron deficit density are

$$
 w_3(z)=\frac{|z|^4-s_*^4}{|z|^4+s_*^4},\qquad
 q_*(z)=\frac{4s_*^4|z|^2}{\pi(|z|^4+s_*^4)^2}.
$$

The longitudinal component changes sign at the physical radius $\sqrt2\,s_*\,\ell_B\tau^{-1/3}=1.103448575008\ldots\,\ell_B\tau^{-1/3}$. The charge density peaks at $3^{-1/4}$ times this radius and integrates to two units. The scale parameter is $s_*=0.780255970079\ldots$. The coefficient of the spin-flip number requires a further integration, giving $\pi s_*^2/2$. The two quantities are distinct.

These profiles describe nonconstant samples of the macroscopic local spin field and sequences with a definite limiting texture. Symmetry may obscure them in the first moments of an unconditioned quantum state. The variational inequality (3.1) does not imply that a finite-splitting ground state is a Slater determinant with this profile.

#### 3.4.2 Cost of departing from the double pole and the optimal scale

For a general $f_b(z/s)$, set $s_b=[D_b/(4\sqrt2\,I_b)]^{1/3}$ and $r=s/s_b$. The ratio of its limiting cost to the optimal value is

$$
 \left(\frac{D_b^2 I_b}{D_0^2 I_0}\right)^{1/3}
 \frac{2/r+r^2}{3}
 \ \ge\ (1+p/500)^{2/3}\left(1+\frac{(r-1)^2(r+2)}{3r}\right).
$$

The bound penalizes both a nonzero separation and an error in the scale. It concerns the limiting functional and gives no rate of convergence at finite flux. For the binding energy we need only its minimum. The other term in that comparison comes from a texture for which the integral $I$ diverges.

<a name="sec-4"></a>

## 4. The single-charge tail and the binding energy of two like charges

A degree-one rational map that vanishes at infinity has a simple zero there. Its spin-flip density decays as the inverse square of the radius, so each doubling of the radius adds approximately the same number of spin flips. The tail ends either because the sphere has finite area or because the Zeeman energy makes continued spin reversal too costly. A lower bound for arbitrary correlated states must quantify the energy needed to suppress this tail.

We first resolve the logarithm and the double logarithm in the single-charge energy. On the plane the leading coefficient agrees with the [effective field theory prediction of Lejnell, Karlhede, and Sondhi](https://arxiv.org/pdf/cond-mat/9809267#page=5). At this accuracy, the error in the single-charge energy is already smaller than the leading correction for charge two, so both terms of the binding energy can be determined.

### 4.1 The two cutoffs and the binding energy

We specialize the common Coulomb Hamiltonian to one missing electron. In the comparison of different particle numbers it is useful to keep the subtractions explicit. With $E_m(N,\tau)=\min\operatorname{spec}(H_m(N)-g\tau S^z)$, write
$$
 \begin{gathered}
 C_m=\frac M{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\qquad
 \gamma_m=\sqrt{2/m},\qquad
 a_m(N)=\frac{\gamma_m M^2-C_m M}{2}+(\gamma_m M-C_m/2)(N-M),\\
 N=M-1,\qquad K=N_\downarrow=\frac{M-1}2-S^z,\qquad
 \mathcal V_{m,1}=H_m(N)/g-a_m(N)-C_m/4,\\
 H'=\mathcal V_{m,1}+\tau K,\qquad e_{m,1}(\tau)=\min\operatorname{spec} H'.
 \end{gathered}\tag{4.1}
$$
The [charge lower bound](../04-Charge-and-neutral-spectra/paper.md#sec-3) gives $\mathcal V_{m,1}\ge0$. We retain the electrostatic energy of the uniform net charge. By [particle–hole symmetry](../05-Skyrmion-binding/paper.md#sec-5), Eq. (5.7), for $d=\pm1$ we have
$$
 E_m(M+d,\tau)/g=a_m(M+d)+C_m/4-\tau(M-1)/2+e_{m,1}(\tau).
$$
The results below therefore apply to a single charge of either sign. With one extra electron, $K$ counts the steps down from the maximum allowed magnetization.

In the joint limit $\tau\downarrow0$, $T_0=M\tau^{2/3}\to\infty$, the logarithm changes the core area. We now use $A$ for the single-charge core area scale and $T=M/A$ for the corresponding ratio of areas. Thus $T_0$ is the quantity previously denoted by $T$. Set
$$
 \begin{gathered}
 L=\log\min\{T_0,\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\qquad T=M/A,\qquad
 L_1=\log\min\{T,\sqrt A\,L\}=L+\tfrac23\log L,\\
 U_1=\frac{3\pi^2}{64\sqrt2},\qquad
 \lambda_*=(U_1/2)^{1/3}.
 \end{gathered}\tag{4.2}
$$
All logarithms are natural. The area scale $A$ counts orbitals in the core. Both $A$ and $T$ grow faster than any fixed power of $L$.

**Theorem 4.1 (Energy of a single charge).** In the joint limit above,
$$
 \boxed{\displaystyle
 \frac{e_{m,1}(\tau)^3}{27\lambda_*^6\,\tau}
      =L+\frac23\log L+O(1).}
 \tag{4.3}
$$
The error is uniform in the relative sizes of the two cutoffs. Equivalently,
$$
 \sqrt A\,e_{m,1}(\tau)
 =3\lambda_*^2\left(\frac{L_1}{L}\right)^{1/3}+O(1/L)
 =3\lambda_*^2+\frac{2\lambda_*^2}{3}\frac{\log L}{L}+O(1/L).
 \tag{4.4}
$$

**Theorem 4.2 (Spin-flip count).** For any pure or mixed state, let $\Delta=\sqrt A\,\langle H'-e_{m,1}(\tau)\rangle$. If $\Delta=o(1)$, then
$$
 \boxed{\displaystyle
 \left\langle\left|\frac K{AL}-\lambda_*^2\right|\right\rangle+
 \left\langle\left|\sqrt A\,\mathcal V_{m,1}-2\lambda_*^2\right|\right\rangle
 \le C\sqrt{\Delta+1/L}.}
 \tag{4.5}
$$
Thus every optimal ground-state spin-flip count is $(\lambda_*^2+O(L^{-1/2}))\tau^{-2/3}L^{1/3}$. Conversely, prescribe $K=j$ and let $j\to\infty$ with $j/M\to0$. Write
$$
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}),\quad
 H=\log\min\{M/j,\sqrt j\},\quad
 D=\log\min\{(M/j)H,\sqrt{jH}\}.
$$
Then
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}=D+O(1).}
 \tag{4.6}
$$
Here we fix the longitudinal spin. The two cutoffs give different coefficients of the double logarithm in (4.6). Taking the smaller of the two expressions also covers the crossover region.

**Corollary (Binding energy).** For $d=\pm1$, the excess energy of two singly charged systems over that of one doubly charged system and one neutral system is
$$
 \boxed{\begin{aligned}
 &\frac{2E_m(M+d,\tau)-E_m(M+2d,\tau)-E_m(M,\tau)}g\\
 &\qquad=6\lambda_*^2(\tau L)^{1/3}
       -\mathfrak e_2\tau^{1/3}+o(\tau^{1/3}),\qquad
 \mathfrak e_2=2.868899484129\ldots .
 \end{aligned}}\tag{4.7}
$$
Since $L\to\infty$, the leading term is positive and dominates the negative term from the doubly charged texture. The latter term is larger in magnitude than the double-logarithmic correction to the energy of the two single charges.

### 4.2 A trial state and detection of the core

We first explain the form of the two cutoffs in the logarithm. If the core of a degree-one texture spans $\lambda^2 A$ orbitals, the spin-flip probability in orbital $l\gg\lambda^2 A$ is approximately $\lambda^2 A/l$. A smooth cutoff when $l$ reaches $1/\tau$ costs an additional $O(\tau A)$ in exchange energy. If the sphere runs out of orbitals earlier, the spin-flip count is summed only up to $m$. By Eq. (1) of the [Slater determinant construction with two cutoff scales](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md), uniformly for $\lambda$ bounded above and bounded away from zero,
$$
 \sqrt A\,e_{m,1}(\tau)
 \le \frac{U_1}{\lambda}+\lambda^2\frac{L_1}{L}+O(1/L).
 \tag{4.8}
$$
The first term is the Coulomb self-energy of the core charge. Taking $\lambda=\lambda_*(L/L_1)^{1/3}$ gives the upper bound in (4.4).

For the lower bound, choose a common eigenstate of $H'$ and $K$. Denote it by $\psi$ and require $H'\psi=e\psi$, where $e=e_{m,1}(\tau)$. By (4.8) and the nonnegativity of both terms,
$$
 K\le CAL,\qquad \sqrt A\,\langle\mathcal V_{m,1}\rangle_\psi\le C.
 \tag{4.9}
$$
This state need not have a well-defined texture center. We first find a center and a new state whose energy exceeds $e$ by only $o(1/(L\sqrt A))$. The local spin averages at this center are sufficiently well determined in the new state to allow a geometric argument.

Use probability measures $d\sigma,dR$ on the sphere and the rotation group, respectively, and write $d\mu=M\,d\sigma$ and $\mathcal I=T\int dR$. Let
$$
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \qquad x_R(z)=R X(z/\sqrt T),\qquad h_R(x_R(z))=h(z).
$$
Take a smooth radial function $0\le\chi\le1$ equal to one on the unit disk and zero outside radius two, and set $\chi_L=\chi(\,\cdot\,/L^2)$. Denote the number of spin-down electrons in the coherent orbital $u_x$ by $n_{x\downarrow}$ and let
$$
 Y=Y_R=\frac1A\int(\chi_L)_R n_{x\downarrow}\,d\mu,\qquad
 M_i=\mathcal I\langle Y^i\rangle_\psi .
$$
Using $d\mu(x_R(z))=A(1+|z|^2/T)^{-2}d^2z/\pi$ and averaging over rotations gives
$$
 0\le Y\le4L^4,\qquad M_1\le4L^4\langle K\rangle_\psi/A\le C L^5.
$$
The [proposition on detecting the core in a window](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷核心窗口的检出.md) gives $M_2\ge L^{-9}$. Its key input is a [lower bound on transitions in a spherical cap that requires no bound on the spin-flip count divided by $A$](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷核心尺度的跃迁下界.md). Together with a local charge fluctuation estimate, this bound rules out a spin-flip density that is too small in every window simultaneously.

Sample rotations according to $T\|Y_R\psi\|^2dR/M_2$ and write $\phi_R=Y_R\psi/\|Y_R\psi\|$. By Cauchy–Schwarz,
$$
 \mathbb E\langle Y\rangle_{\phi_R}=M_3/M_2
 \ge M_2/M_1\ge cL^{-14}.
$$
The upper bound on $Y$ gives $\mathbb P(\langle Y\rangle_{\phi_R}\ge L^{-20})\ge c' L^{-18}$. We must also ensure that this small set of samples contains a state of sufficiently low energy.

To this end, reexpress the window scale as $A'=AL^4,\ T'=T/L^4$. Then $Y=L^4 Y'_R(\chi)$ and $\mathcal I=L^4\mathcal I'$. By Eqs. (7)–(15) of the [double-commutator estimates for local measurements](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md),
$$
 \mathcal I\langle Y\psi,(H'-e)Y\psi\rangle
 \le C L^{12}(A')^{-3/2}=C L^6 A^{-3/2}.
 \tag{4.10}
$$
We use the finite-dimensional calculation there directly. The operator $Y'_R$ commutes with $\tau K$, the term $kC_m/4$ is a scalar, Eq. (6) there requires only $e=O(1)$, and (4.9) supplies the spectral support $K\le C A'$ needed in Eqs. (12) and (15) there. Hence we may take $k=1$ without requiring $\tau=(A')^{-3/2}$. The probability that the sampled state has energy above $e+A^{-1}$ is at most $C L^{15}A^{-1/2}=o(L^{-18})$. Thus for the same $R$ we have
$$
 \langle Y\rangle_{\phi_R}\ge L^{-20},\qquad
 \langle H'-e\rangle_{\phi_R}\le A^{-1}.
 \tag{4.11}
$$

### 4.3 A lower bound from the degree and the far field of the core

Fix the center in (4.11). Using the Pauli matrices, define $\mathbf s(x)=\mathrm d\Gamma(|u_x\rangle\langle u_x|\otimes\boldsymbol\sigma)$ and set $Z_R(F)=A^{-1}\int F_R\cdot\mathbf s\,d\mu$. We need many observables $Z_R(F)$ to have small variances in a single state. They need not commute, but commutator estimates control the effect of each measurement on earlier readings.

We choose the following parameters, with the exponents chosen for convenience in combining the estimates. Set $d_0=21,\ P=50,\ b=L^P$. In [the passage from directional spin averages to an almost anticonformal field](../../supplementary/Quantum-Hall-ferromagnets/复核/从定向自旋平均到近反共形场.md), take
$$
 P_s=41P,\quad B_s=201P,\quad D_s=8(P_s+B_s+1),\quad C'=2D_s+2P_s .
$$
The number of tests, their support radii, and their first-order norms there all have fixed polynomial bounds. Apply [repeated spin measurements preserving the energy](../../supplementary/Quantum-Hall-ferromagnets/复核/保持能量的多次自旋测量.md) to $\phi_R$ from (4.11) with $c=1/2,\ D=20,\ \kappa=1/8,\ B=C'$, using all these tests. The resulting state $\psi'$ satisfies
$$
 \begin{gathered}
 \sqrt A\,\langle H'-e\rangle_{\psi'}\le A^{-1/8},\qquad
 \langle Y\rangle_{\psi'}\ge\tfrac12 L^{-20}\ge L^{-d_0},\\
 \operatorname{Var}_{\psi'}Z_R(F)\le L^{-C'}\qquad\text{for every selected }F .
 \end{gathered}\tag{4.12}
$$
By the first line and (4.8), both expectation bounds in (4.9) still hold. On $|z|\le4b^{40}$, the smoothing proposition cited above gives a sphere-valued approximation $w$. The smoothing radius, the integrated squared approximation error, the integrated squared error in the anticonformality equation, and the remainder in the upper bound on the energy measure all satisfy Eq. (3) of [the analysis of the core degree, scale, and far-field residue](../../supplementary/Quantum-Hall-ferromagnets/复核/核心的次数尺度和远场留数.md). Equation (2) there follows from $0\le\chi_L\le\mathbf1_{|z|\le2L^2}$ and (4.12).

We outline the remaining key estimates. At each of two radii, extend $w$ to a field pointing up at infinity. The bound on the spin-flip count keeps the cost of extension sufficiently small, and the local signal in (4.12) rules out degree zero. The total vacancy count is close to one, so both extensions have degree $-1$. [Rigidity for sphere maps of degree one](../../supplementary/Quantum-Hall-ferromagnets/复核/一次纹理的定量球面刚性.md) compares the field with an antirational map of degree one. A single scale $\lambda$ determines both its charge density and the first angular harmonic of the transverse spin in the far field. The former determines the electrostatic energy, and the latter sets a lower bound on the number of spin flips in the long tail.

Let $p_2(x)$ be the projector onto double occupancy of the coherent orbital and set $\delta=\int\langle p_2(x)\rangle_{\psi'}d\mu(x)$. By Eq. (4) of the [proposition on the core](../../supplementary/Quantum-Hall-ferromagnets/复核/核心的次数尺度和远场留数.md), for some $\lambda$ bounded above and bounded away from zero,
$$
 \begin{aligned}
 \sqrt A\,\langle\mathcal V_{m,1}\rangle_{\psi'}&
       \ge U_1/\lambda+c\sqrt A\,\delta-O(L^{-2}),\\
 \langle K\rangle_{\psi'}/A&
       \ge \lambda^2 L_1-C(1+\sqrt{L\sqrt A\,\delta}).
 \end{aligned}\tag{4.13}
$$
The logarithm in the second line comes from integrating out to $\min(\sqrt T,A^{1/4}\sqrt L)$ in units of the core length. If the field decays appreciably before reaching this radius, the double-occupancy cost in the first line must compensate for the loss allowed in the second. Divide the second line by $L$, add it to the first, and complete the square to absorb the square root. This gives
$$
 \begin{aligned}
 \sqrt A\, e
 &\ge \frac{U_1}{\lambda}+\frac{L_1}{L}\lambda^2
       +\frac c2\sqrt A\,\delta-O(1/L)-A^{-1/8}\\
 &\ge 3\lambda_*^2(L_1/L)^{1/3}-O(1/L).
 \end{aligned}\tag{4.14}
$$
The result matches the minimum in (4.8), proving (4.4). Cubing both sides and multiplying by $L$ gives (4.3). These estimates require only the growth conditions on $A,T$ relative to fixed powers and the identities in (4.2). If the error constants were not uniform, we could choose a sequence of parameters violating the stated bound with diverging normalized error. Applying the same proof step by step along this sequence would give a contradiction.

For the selected state in (4.12), (4.8) and (4.14) give $\sqrt A\,\delta=O(1/L)$ and $\lambda=\lambda_*+O(L^{-1/2})$. These estimates concern a state with a selected center. To control the spin-flip count in the original state we use the dependence of the spectral minimum on the splitting.

### 4.4 Spin-flip count and binding energy from the ground-state energy

Since $\mathcal V_{m,1}$ and $K$ commute, we can estimate them pointwise on their joint spectrum. Write $r=\sqrt A(H'-e)$. For $0<h\le1/2$,
$$
 \frac{\sqrt A[e_{m,1}((1+h)\tau)-e]-r}{h}
 \le\frac K{AL}\le
 \frac{\sqrt A[e-e_{m,1}((1-h)\tau)]+r}{h}.
 \tag{4.15}
$$
Indeed, the left inequality uses only the fact that the original spectral point still gives a variational upper bound when the splitting increases. The right inequality follows similarly. Replacing $\tau$ by $(1\pm h)\tau$ changes each of the two logarithms in (4.2) by $O(h)$, so their minimum also changes by $O(h)$. By (4.3),
$$
 \sqrt A\,e_{m,1}((1\pm h)\tau)
 =3\lambda_*^2(1\pm h)^{1/3}(L_1/L)^{1/3}+O(1/L).
$$
After removing $r$, both difference quotients in (4.15) equal $\lambda_*^2+O(h+1/(Lh)+\log L/L)$. Take $h=\sqrt{\Delta+1/L}$ and take the expectation of the absolute deviation to obtain the bound for the first term of (4.5). The identity $\sqrt A\,\mathcal V_{m,1}=\sqrt A\,e+r-K/(AL)$ gives the bound for the second term. No extra spectral support assumption is needed, even if a small high-energy component contributes to the error.

We now prove (4.6). The [upper bound at fixed spin-flip count](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md), Eq. (12), was obtained using the variance of the spin-flip count in the trial state and the total spin lowering operator. For the lower bound, take
$$
 \tau=\frac{U_1\sqrt D}{2j^{3/2}},\qquad
 T_0=\lambda_*^2(M/j)D^{1/3},\qquad
 \tau^{-1/3}=\lambda_*^{-1}\sqrt j\,D^{-1/6}.
$$
Since $H+\tfrac12\log H\le D\le H+\log H$, we have $L=H+O(\log H)$. Multiplying the last two quantities in the display by $L^{2/3}$ gives quantities comparable to $(M/j)H,\sqrt{jH}$, respectively, up to factors bounded above and bounded away from zero. Hence $L_1=D+O(1)$. Substitution into (4.3) and subtraction of $\tau j$ give
$$
 v_{m,j}\ge e_{m,1}(\tau)-\tau j
 =\frac{3U_1}2\sqrt{D/j}\,(1+O(1/H))-\frac{U_1}2\sqrt{D/j}
 =U_1\sqrt{D/j}\,(1+O(1/H)).
$$
Squaring and multiplying by $j$ proves the other side of (4.6).

Finally, the left-hand side of (4.7) equals $2e_{m,1}-e_{m,2}$ exactly, where $e_{m,2}$ is the charge-two correction relative to the same reference energy in the [energy decomposition for like charges](../05-Skyrmion-binding/paper.md#sec-5). The [limit theorem for multiple charges](#sec-2) and the [global minimum for charge two](#sec-3) give $e_{m,2}=(\mathfrak e_2+o(1))\tau^{1/3}$. For a single charge, the terms beyond the leading term in (4.4) sum to $O(\tau^{1/3}L^{-2/3}\log L)=o(\tau^{1/3})$ in the unscaled energy. This proves (4.7).

### 4.5 Formulas on the infinite plane

Use the notation of the [planar model](../05-Skyrmion-binding/paper.md#sec-6). Take one filled spin component as the vacuum. Let $\mathcal E_q(\tau)$ be the bottom of the spectrum at net charge $q$, and let $V_{j,j+1}$ be the sum of the signed projected Coulomb pair potentials among $j$ spin-down electrons and $j+1$ spin-up holes. Write
$$
 C_\infty=\sqrt{\pi/2},\qquad e_1(\tau)=\mathcal E_1(\tau)-C_\infty/4-\tau/2,\qquad
 \ell=\log(1/\tau),\qquad C_1=\frac{(3\pi)^{4/3}}{32}=0.6221257704\ldots .
$$
Then as $\tau\downarrow0$,
$$
 \boxed{\begin{aligned}
 e_1(\tau)&=C_1\{\tau[\ell+2\log\ell+O(1)]\}^{1/3},\\
 j_{\rm opt}&=(C_1/3+O(\ell^{-1/2}))\tau^{-2/3}\ell^{1/3},\\
 2\mathcal E_1(\tau)-\mathcal E_2(\tau)
   &=2C_1(\tau\ell)^{1/3}-\mathfrak e_2\,\tau^{1/3}+o(\tau^{1/3}).
 \end{aligned}}\tag{4.16}
$$
Here $j_{\rm opt}$ may be any spin-flip count attaining the minimum energy. For a prescribed $j\to\infty$, we have
$$
 \frac j{U_1^2}\left[\frac{(2j+1)C_\infty}2+
       \inf\sigma(V_{j,j+1})-\frac{C_\infty}4\right]^2
   =\tfrac12\log j+\tfrac12\log\log j+O(1).
 \tag{4.17}
$$

By Eqs. (6.9)–(6.12) on [convergence of the spectral minimum from the sphere to the plane](../05-Skyrmion-binding/paper.md#sec-6), for fixed $\tau>0$ we have $e_{m,1}\to e_1$. Along any sequence $\tau_n\downarrow0$, choose a sufficiently large sphere at each step so that $T_0>\tau^{-1/3}$ and replacing the left-hand side of (4.3) by its planar value incurs an error less than $1/n$. Then $L=\ell/3$, and $C_1^3=9\lambda_*^6$ gives the first formula in (4.16). Applying the difference quotient argument of (4.15) to the spectral minima of the planar sectors gives the second formula. The [planar limit for multiple charges](#sec-2) gives the third. For (4.17), choose another diagonal sequence so that for each $j$ we have $M>j^2$ and replacing the left-hand side of (4.6) by its planar value incurs an error less than $1/j$.

The physical charge gap also follows directly. Add the total energy changes for adding one electron and for removing one electron, then divide by $g$. The resulting planar value is $\sqrt{\pi/8}+\tau+2e_1(\tau)$. This gap and the binding energy of like charges in (4.16) are distinct experimental observables.

No additional relation between the rates of growth of the sphere and decay of the splitting was used beyond $M\tau^{2/3}\to\infty$. The estimate leaves the pairing threshold at intermediate splitting open. At weak splitting, the remaining $O(1)$ inside the logarithmic expansions (4.3) and (4.16) depends on the cost of bending the tail away from its degree-one form.

<a name="sec-5"></a>

## 5. Far-field exchange and the constant in the single-charge energy

Truncating the tail saves Zeeman energy at the expense of exchange energy. The double-occupancy estimate used for the logarithms controls the size of this expense but does not give its coefficient. Counting the occupation of successive groups of orbitals supplies the missing coefficient. Its contribution is particularly simple on the plane, where it shifts the constant in the normalized cube of the energy correction by exactly $3$.

### 5.1 The planar constants for energy and spin-flip count

In the one-hole sector of the [planar Hamiltonian](../05-Skyrmion-binding/paper.md#sec-6), Eqs. (6.1)–(6.2), the number of additional electron–hole pairs is unrestricted. Denote the bottom of this spectrum in units of $g$ by $\mathcal E_1$. In the single-charge calculation $\beta$ denotes the exchange coefficient. We use the constants
$$
 \begin{gathered}
 \beta=\sqrt{\pi/8},\quad U_1=\frac{3\pi^2}{64\sqrt2},\quad
 \lambda_*=(U_1/2)^{1/3},\quad C_1=\frac{(3\pi)^{4/3}}{32},\\
 e_1(\tau)=\mathcal E_1(\tau)-\frac{\sqrt{\pi/2}}4-\frac{\tau}2,\qquad
 \ell=\log(1/\tau),\qquad
 c_0=3(\log\beta-2\gamma_{\rm E}-2\log\lambda_*)-2\log3 .
 \end{gathered}\tag{5.1}
$$
Here $\gamma_{\rm E}$ is Euler’s constant, $C_1=0.6221257704\ldots$, and $c_0=-3.4415224628\ldots$.

**Theorem 5.1.** As $\tau\downarrow0$, we have
$$
 \boxed{\begin{aligned}
 \frac{e_1(\tau)^3}{C_1^3\tau}
     &=\ell+2\log\ell+c_0+O(\log\ell/\ell),\\
 \frac{\tau^2 j^3}{(C_1/3)^3}
     &=\ell+2\log\ell+c_0-3+O(\log\ell/\ell)
        \qquad(j\text{ any optimal number of spin flips}).
 \end{aligned}}\tag{5.2}
$$
The [planar binding theorem](../05-Skyrmion-binding/paper.md#sec-6) ensures that the spectral minimum is an eigenvalue for sufficiently small fixed positive $\tau$. Substitution into the charge gap $\sqrt{\pi/8}+\tau+2e_1(\tau)$ gives the corresponding refinement for the sum of the electron addition and removal energies in units of $g$.

### 5.2 Crossover between the spherical and Zeeman cutoffs

Return to $N=M-1$, $K=N_\downarrow$ and the [single-charge energy reference](#sec-4) in Eq. (4.1),
$$
 \mathcal V_{m,1}=H_m(N)/g-a_m(N)-C_m/4,\quad
 H'=\mathcal V_{m,1}+\tau K,\quad e_{m,1}(\tau)=\min\operatorname{spec}H'.
$$
The uniform electrostatic term on the sphere is retained. Particle–hole symmetry gives the same result at $N=M+1$, with $K=N_\downarrow-1$.

Keep $\tau\downarrow0$ and $M\tau^{2/3}\to\infty$. To resolve the crossover we retain the ratio $u=M\tau$ and write
$$
 \begin{gathered}
 L=\log\min\{M\tau^{2/3},\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\quad T=M/A,\quad \Omega=\min(T,\sqrt A L),\\
 u=M\tau,\qquad \mu=u/\beta,\qquad
 G(\mu)=-1-\sum_{k=1}^\infty
 \frac{(2k+1)\mu}{k(k+1)[k(k+1)+\mu]},\\
 h(u)=\log\max(1,u)+G(u/\beta),\quad
 D(u)=-\mu G'(\mu).
 \end{gathered}\tag{5.3}
$$
The parameter $u$ measures the ratio of the area of the sphere to the square of the Zeeman decay length. The two limiting regimes give
$$
 \begin{array}{c|cc}
       & u\to0 & u\to\infty\\ \hline
 h(u)  & -1 & \log\beta-2\gamma_{\rm E}\\
 D(u)  & 0 & 1 .
 \end{array}
$$
The [one-dimensional far-field variational problem](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md) yields equivalent closed forms for the functions, establishes their continuity, and gives $0<D(u)<1$.

**Theorem 5.2.** In every joint limit specified above,
$$
 \boxed{\displaystyle
 \frac{e_{m,1}(\tau)^3}{27\lambda_*^6\tau}
 = L+\frac23\log L-2\log\lambda_*+h(u)
          +O(\log L/L).}
 \tag{5.4}
$$
Here $L+\tfrac23\log L=\log\Omega$ and $\log\Omega+h(u)=\log T+G(\mu)$. The kinks in the two terms cancel when the two cutoffs exchange roles at $u=1$.

An implicit parametrization gives accuracy to any fixed order in inverse powers of the logarithm. Here $s$ is a logarithmic variable for a single charge, defined as the solution with $s>1$ of
$$
 s-\tfrac23\log s=L+h(u)-2\log\lambda_*-1
 \tag{5.5}
$$
Then set
$$
 B=\lambda_*^2(\tau s)^{-2/3},\qquad
 \mathcal F=\tau B(3s+1),\qquad
 \mathcal J=B(s+1-D(u)).
 \tag{5.6}
$$
For sufficiently large $L$, the solution exists, is unique, and satisfies $s=L+O(\log L)$. For every fixed $p>0$,
$$
 \boxed{\begin{aligned}
 e_{m,1}(\tau)&=\mathcal F+O_p(\tau B L^{-p}),\\
 K_{\rm opt}&=\mathcal J+O_p(B L^{-p}).
 \end{aligned}}\tag{5.7}
$$
Here $K_{\rm opt}$ can be the number of spin flips in any ground-state sector. The corresponding Coulomb energy correction is $\tau B(2s+D(u))+O_p(\tau B L^{-p})$. The error in the number of spin flips is measured on the divergent scale $B$ and does not determine a particular integer.

The planar version of (5.5)–(5.7) uses $L=\ell/3$, $h=h(\infty)$, $D=1$, and $e_{m,1}=e_1$. For $K=j$ with $1\ll j\ll M$, Section 5.6 inverts the parametrization to the same accuracy. At the level of the [constant term for fixed spin-flip number](#sec-6) the inversion can be avoided.

### 5.3 Exchange energy of the tail in a many-electron state

The [single-charge lower bound](#sec-4) provided a low-energy state with a detected core and controlled local spin averages. In the rescaled chart, the core is approximated by an antirational map of degree one with scale $\lambda$ and center $z_0$. Its area in orbital units has scale $B_{\lambda}=\lambda^2 A$.

Outside the core but short of the end of the tail, the first angular harmonic of the transverse spin expectation is approximately $\lambda/r$, where $r=|z-z_0|$. Set $y=r^2/\Omega$ and denote the first angular harmonic multiplied by $r$ by $J(y)$. Choose a constant phase so that this quantity is close to the positive value $\lambda$ at the inner endpoint. An ideal degree-one texture has spin-flip density $\lambda^2/(r^2+\lambda^2)$. Take $\epsilon\to0$ with $\epsilon\Omega\to\infty$, for instance $\epsilon=L^{-8(n+2)}$ for a prescribed positive integer $n$. Integrating from the core out to $r^2=\epsilon\Omega$ gives a contribution of $\lambda^2(\log\Omega-2\log\lambda+\log\epsilon)+o(1)$ to $\langle K\rangle/A$. Farther out, the Cauchy–Schwarz inequality on each circle yields a lower bound on the number of spin flips in terms of $|J|^2$.

The difficulty is to determine the exchange cost of truncating the tail. The probability of double occupancy of a single coherent orbital bounds the variation of $J$, but the resulting coefficient is too small. Instead, take the first $i+1$ orbitals with $x$ as the north pole and let $Z_i(x)$ be their total occupation minus $i+1$. Integrality gives $Z_i^2+Z_i\ge2\mathbf1_{\{Z_i>0\}}$. Moving an electron into this subspace from outside increases $Z_i$ by one. The probability of a positive deviation thus controls the part of the spin-transition matrix element originating in $Z_i\ge0$. The part originating in $Z_i<0$ is bounded by the square root of the product of two probabilities, that of a spin-down electron in orbital $i$ and that of an electron deficit in the subspace. The estimate on the electron deficit outside the core makes the far-field integral of this part small. When we differentiate the transverse spin of the first $i+1$ orbitals, the interior terms cancel exactly, leaving just this transition across the boundary.

The [lower bound from cumulative occupations](../../supplementary/Quantum-Hall-ferromagnets/复核/累计占据数给出的远场交换能.md) incorporates these observations into the decomposition of the original Coulomb operator into nonnegative terms. When paired with slowly varying functions, the boundary derivatives for different values of $i$ all yield the same $J'$. The sum of the corresponding weights tends to $\beta$. Crucially, we can retain these weights together with the electrostatic lower bound for the core. Writing $a=\min(1,1/u),\ d=\max(1,1/u)$ and combining the estimates gives the one-dimensional variational formula
$$
 h(u)=\min_{f(0)=1}\left\{
 \beta d\int_0^\infty |f'(y)|^2dy
 +\int_0^\infty\left(\frac{|f(y)|^2}{(1+ay)^2}-\mathbf1_{y<1}\right)\frac{dy}{y}
 \right\}.
 \tag{5.8}
$$
The first term evaluated on the minimizing profile is $D(u)$. Here $f$ represents the target profile for $J/\lambda$. The lower bound uses the minimizing profile as a dual test function, so it requires no assumption that the quantum state itself has a definite radial profile. The [microscopic upper bound](../../supplementary/Quantum-Hall-ferromagnets/复核/按远场最优衰减截尾的微观上界.md) realizes both terms in a single Slater determinant. An identity for squares of angular momentum commutators cancels the constant at the core exactly.

To state the matching result, define for $B'>0$
$$
 \mathscr E(B';\tau)=
 \frac{U_1}{\sqrt{B'}}+\tau B'\left(\log\frac M{B'}+G(M\tau/\beta)\right).
 \tag{5.9}
$$
Given $0<\lambda_-<\lambda_*<\lambda_+<\infty$, Eq. (2) of [Precise matching between the core and the far field](../../supplementary/Quantum-Hall-ferromagnets/复核/核心与远场之间的精确匹配.md) and the accompanying upper-bound argument give, for every fixed integer $n>0$,
$$
 e_{m,1}(\tau)=
  \min_{\lambda_-^2 A\le B'\le\lambda_+^2 A}\mathscr E(B';\tau)
    + O_n(\tau A L^{-n}).
 \tag{5.10}
$$
Indeed, it suffices to set $B'=\lambda^2 A$ in the cited equation and use $\tau\sqrt A L=1/A$ and $\log\Omega+h(u)=\log T+G(\mu)$. The value of $\lambda$ furnished by the lower bound tends to $\lambda_*$. We use (5.9) only on the interval specified in (5.10). Extrapolating to arbitrarily large $B'$ would destroy the lower bound.

### 5.4 Minimization and the spin-flip count in the original state

Throughout the interval in (5.10), $\partial_{B'}^2\mathscr E=3U_1/(4{B'}^{5/2})-\tau/B'>0$ for sufficiently large $L$ because $\tau A^{3/2}=1/L$. With $s=\log(M/B)+G(\mu)-1$, the stationarity condition reads
$$
 \frac{U_1}{2B^{3/2}}=\tau s .
$$
Eliminating $B$ and using $\log(M\tau^{2/3})+G(\mu)=L+h(u)$ gives (5.5). Its left-hand side is strictly increasing for $s>1$, and its right-hand side is $L+O(1)$. Hence $s=L+O(\log L)$ and $B/A\to\lambda_*^2$. The stationary point belongs to the specified interval, and the minimum is $\mathcal F$. This proves the first line of (5.7).

Equation (5.5) also gives
$$
 \begin{aligned}
 s&=L+\tfrac23\log L+h(u)-2\log\lambda_*-1+O(\log L/L),\\
 \frac{\mathcal F^3}{27\lambda_*^6\tau}
     &=\frac{(3s+1)^3}{27s^2}
       =s+1+\frac1{3s}+\frac1{27s^2}.
 \end{aligned}\tag{5.11}
$$
Including the error in the first line of (5.7) now yields (5.4).

Next consider the slope of the exact spectral minimum as a function of $\tau$. In what follows, the logarithmic derivative $\dot X$ denotes $\tau\partial_\tau X$ at fixed $M$. The smooth expression $\log(M\tau^{2/3})+G(\mu)$ is valid even at $u=1$. By (5.5)–(5.6),
$$
 (1-2/(3s))\dot s=2/3-D(u),\qquad
 \frac{\dot B}B=-\frac23\left(1+\frac{\dot s}s\right).
$$
By Eq. (4) of the [solution of the one-dimensional variational problem](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md), the absolute value of the derivative of each term in the series for $D$ with respect to $\log u$ is bounded by the original term. Thus $|\dot D|\le D\le1$. By stationarity, to differentiate the minimum we need only differentiate the explicit dependence on $\tau$ in (5.9). Consequently,
$$
 \mathcal F'(\tau)=\mathcal J,\qquad
 \frac{\dot{\mathcal J}}{\mathcal J}=-\frac23+O(1/L),\qquad
 |\tau\mathcal F''(\tau)|\le C B L .
 \tag{5.12}
$$
These estimates hold uniformly on $[\tau/2,2\tau]$, where $L$ changes by at most an additive constant and the ratio of any two values of $B$ stays bounded above and away from zero.

For $0<t<1/2$, a variational comparison in any ground-state sector with $K=j$ gives
$$
 \frac{e_{m,1}((1+t)\tau)-e_{m,1}(\tau)}{t\tau}
 \le j\le
 \frac{e_{m,1}(\tau)-e_{m,1}((1-t)\tau)}{t\tau}.
$$
First use (5.10) to replace the spectral minima by $\mathcal F$, then estimate the difference quotients by (5.12). This yields
$$
 |j-\mathcal J|\le C B L t + C_n B L^{-n}/t .
$$
Taking $t=L^{-p-2}$ and an integer $n>2p+2$ proves the second line of (5.7). The proof does not require differentiability of the spectral minimum. For any pure or mixed state, the same estimate holds if we add $\langle H'-e_{m,1}\rangle/(t\tau)$ to the right-hand side and replace the left-hand side by $\langle |K-\mathcal J|\rangle$. To see this, apply the same difference quotients pointwise on the joint spectrum of $\mathcal V_{m,1},K$ and then take expectations. The error bound thus accommodates degeneracy and mixtures of several sectors.

### 5.5 Planar limit and comparison with field theory

At fixed $\tau$, convergence of the spectral minimum on the sphere gives $e_{m,1}(\tau)\to e_1(\tau)$. Along any sequence $\tau\downarrow0$, choose a sphere at each step large enough that $L=\ell/3$ and that both the difference between $h(u)$ and $h(\infty)$ and the error in replacing the spectral minimum by its planar limit fall below the desired tolerance. We may choose a separate diagonal sequence for each fixed $n$. Since the derivative of the left-hand side of (5.5) is bounded away from zero, we obtain the planar version of the first line of (5.7). Applying the difference quotients of Section 5.4 to each planar spin-flip sector gives the second line. On the plane, $D=1$ and $\mathcal J=Bs$, so
$$
 \frac{\tau^2\mathcal J^3}{(C_1/3)^3}=3s,\qquad
 \frac{\mathcal F^3}{C_1^3\tau}=3s+3+\frac1s+\frac1{9s^2},
$$
where we used $C_1^3=9\lambda_*^6$. Substituting (5.11) proves Theorem 5.1.

To compare with field theory, write $R=\sqrt{2B}$ for the planar core radius in units of the magnetic length. By (5.9) and $G(M\tau/\beta)=\log(\beta/(M\tau))-2\gamma_{\rm E}+o(1)$, the radius-dependent part of the energy is
$$
 \frac{3\pi^2}{64R}+
 \frac{\tau R^2}{2}\log\frac{2\beta e^{-2\gamma_{\rm E}}}{\tau R^2}.
 \tag{5.13}
$$
The Zeeman integral in [Lejnell, Karlhede, and Sondhi, p. 4, Eq. (20)](https://arxiv.org/pdf/cond-mat/9809267#page=4) gives the same logarithm minus one. Our $R$ corresponds to their $2\lambda$. The integral agrees with $Z(\infty)$ in Eq. (4) of the [one-dimensional variational solution](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md). Adding it directly to the core self-energy gives their Eq. (21). Consequently, their [Eq. (24), p. 5](https://arxiv.org/pdf/cond-mat/9809267#page=5), expressed in the normalization of the first line of (5.2), gives the constant $c_0-3$. We must also add $\tau R^2/2$ from $D(\infty)=1$, which yields (5.13).

[Fal’ko and Iordanski, p. 4, following Eq. (7)](https://arxiv.org/pdf/cond-mat/0003224#page=4) optimized the exchange and Zeeman energies jointly and obtained the factor $2e^{-2\gamma_{\rm E}}$ in (5.13). Their activation process and assumptions on Landau-level mixing differ from ours, as detailed in the [comparison of radii, units, and coefficients](../../supplementary/Quantum-Hall-ferromagnets/单电荷常数项查新.md). The cumulative-occupation estimate establishes this coefficient for the bottom of the full projected many-body spectrum. It also yields the finite-$u$ correction and the errors in (5.7).

### 5.6 Inversion at a fixed number of spin flips

Suppose $j\to\infty,\ j/M\to0$ and set
$$
 H=\log\min\{M/j,\sqrt j\},\qquad
 \tau_0=\lambda_*^3\sqrt H/j^{3/2},\qquad
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}).
$$
Let $\tau_j$ solve $\mathcal J(\tau_j)=j$ in $[\tau_0/2,2\tau_0]$. A subscript $j$ denotes evaluation at this parameter. Then for every fixed $p>0$,
$$
 \boxed{\begin{aligned}
 v_{m,j}&=\tau_j B_j(2s_j+D_j)+O_p(\tau_j B_j H^{-p}),\\
 \frac{j\,v_{m,j}^2}{U_1^2}
  &=(s_j+1-D_j)\left(1+\frac{D_j}{2s_j}\right)^2+O_p(H^{-p}).
 \end{aligned}}\tag{5.14}
$$

Since $M\tau_0^{2/3}=\lambda_*^2(M/j)H^{1/3}$ and $\tau_0^{-1/3}=\lambda_*^{-1}\sqrt j\,H^{-1/6}$, we have $L=H+O(\log H)$ throughout this interval and $\mathcal J(\tau_0)=j(1+O(\log H/H))$. Thus (5.12) guarantees that the solution eventually exists and is unique, with $\tau_j/\tau_0\to1$.

For the lower bound, use $v_{m,j}\ge e_{m,1}(\tau_j)-\tau_j j$. For the upper bound, increase the splitting slightly to $\tau'=\tau_j(1+t)$, where $t=H^{-p-3}$. By (5.12), $\mathcal J(\tau')$ falls short of $j$ by an amount between $cjt$ and $Cjt$. Taking the order of the error in (5.7) higher than $p+4$, we can choose a ground state at this splitting with spin-flip number $j'<j$ and $j-j'\le Cjt$. Every ground-state sector at $\tau_j$ also satisfies $K_{\rm opt}\le2j$. Using a ground state in any such sector as a trial state gives $e_{m,1}(\tau')-e_{m,1}(\tau_j)\le 2jt\tau_j$. Since $j<N/2$, [monotonicity under total-spin lowering](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md) gives
$$
 v_{m,j}\le v_{m,j'}=e_{m,1}(\tau')-\tau' j'
      \le e_{m,1}(\tau_j)-\tau_j j+C\tau_j jt .
$$
Substituting (5.6) and (5.7) and using $j=O(B_j H)$ yields the first line of (5.14). The second follows from $U_1=2\tau_j B_j^{3/2}s_j$. Thus we retain accuracy to any fixed order in inverse powers of the logarithm even for a prescribed integer $j$.

On the plane, take $D_j=1$ and choose the solution $s_j>1$ of the equation below. If $v_{\infty,j}$ denotes the quantity in square brackets in Eq. (6.10) for the [planar Coulomb cost in a fixed sector](#sec-6), then
$$
 s_j-\frac12\log s_j
   =\frac12\log j+\log(\beta/\lambda_*^3)-2\gamma_{\rm E}-1,\qquad
 \frac{j\,v_{\infty,j}^2}{U_1^2}=s_j+1+\frac1{4s_j}+O_p((\log j)^{-p}).
 \tag{5.15}
$$
This follows by setting $j=B_js_j$ and eliminating $\tau_j$. Since the spectral minimum on the sphere converges to its planar limit at fixed $j$, we can choose $M$ in (5.14) separately for each $j$, large enough that $H=\tfrac12\log j$ and that the errors in replacing $D_j,h(M\tau_j)$ and the spectral minimum by their planar values are all below the desired tolerance. By the derivative bounds in (5.5) and (5.12), the solutions for the parameters also converge to the corresponding planar values. This avoids applying the total-spin lowering operator directly to infinitely many electrons on the plane.

<a name="sec-6"></a>

## 6. The crossover at fixed longitudinal spin

The parametrization at prescribed spin-flip number determines the energy to every fixed inverse-logarithmic order. To display the constant term directly as a function of $j$ and $M$, we can evaluate the crossover function at a single auxiliary splitting. A direct upper bound also explains why fluctuations of the spin-flip count in a trial determinant do not change that constant.

### 6.1 The crossover as a function of the spin-flip count

Use the [single-charge convention](#sec-4) of Eq. (4.1) with $N=M-1$, retaining the uniform electrostatic term. The constrained Coulomb minimum in units of $g$ is defined by
$$
 K=N_\downarrow=N/2-S^z,\qquad
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}).
$$
Only the longitudinal component $S^z$ is fixed. The total spin $S$ may vary. In this calculation $u$ is the product of $M$ and the auxiliary splitting $\tau_0$ used to invert the spin-flip count. Thus
$$
 \begin{gathered}
 U_1=\frac{3\pi^2}{64\sqrt2},\qquad
 \lambda_*=(U_1/2)^{1/3},\qquad
 \beta=\frac12\sqrt{\pi/2},\\
 H=\log\min\{M/j,\sqrt j\},\qquad
 u=\frac{\lambda_*^3 M\sqrt H}{j^{3/2}} .
 \end{gathered}
$$

**Theorem.** For every sequence of integers satisfying $j\to\infty$ and $j/M\to0$,
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}
   =\log\!\left(\frac Mj H\right)+G(u/\beta)+o(1).}
 \tag{6.1}
$$
The same [far-field variational minimum](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md) $h$ enters through $G(u/\beta)=h(u)-\log\max\{1,u\}$. Isolating $G(0)$ in the series in Eq. (8) of that calculation gives
$$
 G(\mu)=-1-\sum_{n=1}^\infty
 \frac{(2n+1)\mu}{n(n+1)[n(n+1)+\mu]} .
 \tag{6.2}
$$
Thus, starting at the spherical limit, the far-field correction decreases smoothly from $-1$ as $u$ increases. The kink at $u=1$ that arises when comparing the two cutoff scales disappears in (6.2).

Let $D=\log\min\{(M/j)H,\sqrt{jH}\}$ denote the cutoff logarithm in [Eq. (4.6)](#sec-4). It differs from the exchange term $D(u)$. The identity $(M/j)H/\sqrt{jH}=u/\lambda_*^3$ lets us rewrite Eq. (6.1) as
$$
 \frac{j\,v_{m,j}^2}{U_1^2}
   =D+h(u)+\log\frac{\min\{u,1\}}{\min\{u,\lambda_*^3\}}+o(1).
 \tag{6.3}
$$
The function added to $D$ has a bounded continuous extension to $[0,\infty]$. Using $h(0)=-1$ and $h(\infty)=\log\beta-2\gamma_{\rm E}$ at the respective endpoints gives
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}=
 \begin{cases}
 \log(M/j)+\log\log(M/j)-1+o(1), & u\to0,\\[2pt]
 \tfrac12\log j+\tfrac12\log\log j+c_{\rm pl}+o(1), & u\to\infty ,
 \end{cases}}
 \tag{6.4}
$$
where
$$
 c_{\rm pl}=\log\frac{\beta}{\sqrt2\,\lambda_*^3}-2\gamma_{\rm E}
           =-0.1578289541\ldots .
$$
Indeed, if $u\to0$, then eventually $M/j<\sqrt j$. Whenever $u$ is bounded away from zero, we have $M/j\ge c\sqrt{j/H}$ and hence $H=\tfrac12\log j+O(\log H)$. The term $-\tfrac12\log2$ in the planar constant comes precisely from $\tfrac12\log H$.

For a sphere of a given size, the crossover occurs when the number of spin flips is of order
$$
 j_\times(M)=\lambda_*^2 M^{2/3}\left(\frac{\log M}{3}\right)^{1/3}
$$
If $j/j_\times(M)\to r\in(0,\infty)$, then $H\sim(\log M)/3$ and $u\to r^{-3/2}$. At fixed $M$, both candidate branches of $H/j^3$ are strictly decreasing for $j\ge2$ and $j<M$. Comparison with arbitrary fixed multiples of $j_\times$ therefore shows that $j/j_\times\to0$ corresponds to the planar limit and $j/j_\times\to\infty$ to the spherical limit.

In the crossover regime one must add $\Delta(r^{-3/2})$ to the planar expansion in (6.4), where
$$
 \Delta(u)=G(u/\beta)+\log u-h(\infty).
$$
By [Eqs. (4) and (7) of the one-dimensional problem](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md), for $0<u<\infty$ the parameter $\mu=u/\beta$ satisfies $0<-\mu G'(\mu)<1$. Hence $d\Delta/d\log u=1+\mu G'(\mu)>0$. Since $\Delta(\infty)=0$, the constant term throughout the crossover lies below the planar value and approaches it continuously as the sphere grows.

### 6.2 A lower bound from an auxiliary splitting

Take $\tau=\lambda_*^3\sqrt H/j^{3/2}$, so $M\tau=u$. Then $\tau\downarrow0$ and $M\tau^{2/3}=\lambda_*^2(M/j)H^{1/3}\to\infty$, allowing us to apply the [formula for the constant term in the energy of a single charge](#sec-5). Write
$$
 \begin{gathered}
 L=\log\min\{M\tau^{2/3},\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\qquad
 \Omega=\min\{M/A,\sqrt A\,L\},\\
 Q=\log\Omega-2\log\lambda_* .
 \end{gathered}
$$
From $\tau^{-1/3}=\lambda_*^{-1}\sqrt j\,H^{-1/6}$ we obtain $L=H+O(\log H)$. Using $\tau A^{3/2}L=1$ gives
$$
 \frac jA=\lambda_*^2 H^{1/3}L^{2/3},\qquad
 \Omega=\frac{M/A}{\max\{1,u\}},\qquad
 Q=\log\!\left(\frac Mj H\right)-\log\max\{1,u\}
      +\frac23\log\frac LH .
 \tag{6.5}
$$
The last term tends to zero, so the target expression in (6.1) is $Q+h(u)+o(1)$. We also have $Q=L+\tfrac23\log L-2\log\lambda_*=H+O(\log H)$.

Let $e=\min\operatorname{spec}(\mathcal V_{m,1}+\tau K)$. By the theorem at fixed splitting,
$$
 W=\frac{e^3}{27\lambda_*^6\tau}=Q+h(u)+o(1)=H+O(\log H).
$$
In the subspace $K=j$, the auxiliary splitting simply raises all energies by $\tau j$. Hence
$$
 \frac{v_{m,j}}{U_1\sqrt{H/j}}
 \ \ge\ \frac{e-\tau j}{U_1\sqrt{H/j}}
 =\frac32(W/H)^{1/3}-\frac12
 =1+\frac{W-H}{2H}+O\!\left(\frac{(\log H)^2}{H^2}\right).
$$
The right-hand side is eventually positive. Squaring and multiplying by $H$ leaves a remainder of $O((\log H)^2/H)=o(1)$, giving
$$
 \frac{j\,v_{m,j}^2}{U_1^2}\ge Q+h(u)+o(1).
 \tag{6.6}
$$
This argument uses just one variational inequality. It requires no assumption that some splitting makes $K=j$ a ground-state sector.

### 6.3 An upper bound in the exact spin sector

Take any subsequence along which $u\to u_0\in[0,\infty]$. First suppose $u_0>0$ and set $a_0=\min\{1,1/u_0\}$ and $d_0=\max\{1,1/u_0\}$. Choose a smooth, nonincreasing, compactly supported function $0\le f\le1$ that equals one near zero. Write
$$
 X=\beta d_0\int_0^\infty |f'(y)|^2dy,\qquad
 Z=\int_0^\infty
 \left(\frac{f(y)^2}{(1+a_0 y)^2}-\mathbf1_{y<1}\right)\frac{dy}{y}.
$$
By the [approximation result for the one-dimensional variational problem](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md), we can make $X+Z$ arbitrarily close to $h(u_0)$. If $u_0=0$, use the untruncated profile $f=1$ and take $X=0$ and $Z=-1$. This again gives $X+Z=h(0)$.

For this fixed $f$, the [microscopic upper bound for a Slater determinant on the sphere](../../supplementary/Quantum-Hall-ferromagnets/复核/按远场最优衰减截尾的微观上界.md) gives, uniformly for $\lambda$ in any compact subinterval of the positive real axis,
$$
 \begin{aligned}
 \sqrt A\,\langle\mathcal V_{m,1}\rangle
   &\le U_1/\lambda+\lambda^2 X/L+o(L^{-1}),\\
 \langle K\rangle/A
   &=\lambda^2\big[Q-2\log(\lambda/\lambda_*)+Z\big]+o(1),
 \qquad \operatorname{Var}K\le\langle K\rangle .
 \end{aligned}
 \tag{6.7}
$$
Given any $\eta>0$, choose
$$
 \lambda^2=\frac{j/A}{Q+Z+\eta}.
$$
By (6.5), $\lambda\to\lambda_*$, so the mean in (6.7) satisfies
$$
 (j-\langle K\rangle)/A=\lambda_*^2\eta+o(1).
$$
Before taking the limit, the mean falls short of $j$ by approximately $\lambda_*^2\eta A$ spin flips. This deficit is much larger than the standard deviation. By Chebyshev’s inequality,
$$
 \mathbb P(K>j)\le C_\eta\,j/A^2=O_\eta(L^2/j)=o(L^{-1}),
 \tag{6.8}
$$
where $j\ge e^{2H}$. Sending $\eta$ to zero at the end removes the effect of the deficit.

To apply (6.8) to the bottom of the spectrum at fixed $K$, we use the [total-spin lowering argument](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md). For $i\le j\le N/2$, choose an eigenvector of the total spin squared in the lowest-energy eigenspace of the sector $K=i$. Its spin satisfies $S\ge N/2-i$, so applying the total-spin lowering operator $j-i$ times gives a nonzero vector with the same Coulomb energy. Hence $v_{m,i}\ge v_{m,j}$. Since $\mathcal V_{m,1}\ge0$ and the Coulomb operator commutes with $K$,
$$
 v_{m,j}\,\mathbb P(K\le j)\le \langle\mathcal V_{m,1}\rangle .
$$
The upper bound on the energy in (6.7) therefore still holds for $\sqrt A\,v_{m,j}$, since dividing by $\mathbb P(K\le j)$ increases the bound by only $o(L^{-1})$. Squaring gives
$$
 \begin{aligned}
 \frac{j\,v_{m,j}^2}{U_1^2}
  &\le \frac{j}{A\lambda^2}
       +\frac{2\lambda}{U_1}\frac{j}{AL} X+o(1)\\
  &=Q+Z+\eta+X+o(1).
 \end{aligned}
 \tag{6.9}
$$
In the second line we used $j/(AL)\to\lambda_*^2$ and $2\lambda_*^3=U_1$. This explains why the same far-field functional appears at fixed splitting and at a fixed number of spin flips. The small adjustment of the core scale contributes $Z$, and the cross term between the exchange energy and the electrostatic energy of the core contributes exactly $X$.

First take the upper limit at fixed $f,\eta$, then take the infimum over $f$ and let $\eta\downarrow0$. This gives $\limsup(jv_{m,j}^2/U_1^2-Q)\le h(u_0)$. Every sequence has a subsequence along which $u$ converges in $[0,\infty]$. By continuity of $h$ and (6.6), we have $jv_{m,j}^2/U_1^2-Q-h(u)\to0$ along every such subsequence. Thus (6.1) holds for the full sequence.

### 6.4 Planar Coulomb energy at fixed spin-flip count

In the [planar electron–hole model](../05-Skyrmion-binding/paper.md#sec-6), $j$ spin flips and one net hole correspond to $j$ spin-down electrons and $j+1$ spin-up holes. Let $V_{j,j+1}$ be the sum of the signed projected Coulomb pair potentials between these particles, and set $C_\infty=\sqrt{\pi/2}$. Then
$$
 \boxed{\displaystyle
 \frac j{U_1^2}
 \left[\frac{(2j+1)C_\infty}2+\inf\sigma(V_{j,j+1})-\frac{C_\infty}4\right]^2
 =\frac12\log j+\frac12\log\log j+c_{\rm pl}+o(1).}
 \tag{6.10}
$$
Equations (6.9)–(6.10) of the planar model give convergence of $v_{m,j}$ to the quantity in square brackets for each fixed $j$. Choose a sphere for each $j$ so large that $M>j^2$ and the normalized squared energies differ by less than $1/j$. Then $u\to\infty$, and (6.4) gives (6.10) without requiring a rate of convergence uniform in $j$.

<a name="sec-7"></a>

## 7. Two-point correlations and the charge-two profile

The binding energy compares spectral minima and is insensitive to the position of the charge. To test the shape of the bound pair we must return to the quantum state before the local selections used in the energy bound. Even when its mean charge density is uniform, a two-point measurement can resolve the relative positions of spins. A second way to remove the unknown center is to locate both carrier distributions in a single position measurement.

### 7.1 Observables in a charge-two near-minimizer

Return to $N=M-2$ in the [spherical Coulomb model](#sec-2). A particle–hole transformation followed by a spin flip gives the opposite charge. Restore the charge-two area scale $A$ and the corresponding ratio $T$, with no logarithmic factor. The rescaled Hamiltonian $H$ is now
$$
 A=\tau^{-2/3}\to\infty,\qquad T=M/A\to\infty,\qquad
 H=\sqrt A\,\mathcal V_{m,2}+K/A,\qquad K=N_\downarrow .
$$
Take any pure or mixed state $\omega_m$ satisfying
$$
 \omega_m(H)-\min\operatorname{spec}H\longrightarrow0 .
 \tag{7.1}
$$
Equivalently, the excess energy at the same particle number is $o(g\tau^{1/3})$. The three limits below concern this state, with no prior choice of center or postselection by a local measurement.

Measure length in units of $\sqrt{2A}\,\ell_B$, put $d\lambda(z)=d^2z/\pi$, and write $s$ for the optimal double-pole scale $s_*$. The profiles entering the three observables are
$$
 \begin{gathered}
 s=0.780255970079\ldots,\qquad
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},\\
 w_*(z)=X(s^2/\bar z^2),\qquad
 n_*(z)=\frac{s^4}{s^4+|z|^4},\qquad
 q_*(z)=\frac{4s^4|z|^2}{\pi(s^4+|z|^4)^2}.
 \end{gathered}\tag{7.2}
$$
The [double-pole integral](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md) fixes $s$. Here $w_*$ is the Pauli spin field, $n_*d\lambda$ the limiting measure of spin flips divided by $A$, and $q_*d^2z$ the electron deficit. The two measures have masses $\kappa_*=\pi s^2/2=0.956299828043\ldots$ and $2$, respectively. We write $\widehat q_*(v)=\int e^{-iv\cdot z}q_*(z)d^2z$ or, by radial symmetry, $\widehat q_*(|v|)$.

#### 7.1.1 Two-point transition intensity

With normalized area measure $d\sigma$ on the unit sphere, set $d\mu=M\,d\sigma$. For a coherent orbital $u_x$ let $P_x=|u_x\rangle\langle u_x|$, and let $dR$ denote Haar probability measure on the rotation group. We write $H_m(x,x')$ for a transition intensity, reserving $H_m(N)$ for the Coulomb Hamiltonian. Specifically, set
$$
 \begin{gathered}
 \mathscr D(B)=\mathrm d\Gamma(B\otimes I_2)-\operatorname{tr}(B)I,\qquad
 E_{xx'}=|u_x\rangle\langle u_{x'}|,\qquad
 H_m(x,x')=\omega_m(\mathscr D(E_{xx'})^\dagger\mathscr D(E_{xx'})),\\
 F_m(y)=\int H_m(Rx,Rx')\,dR,\qquad y=|x-x'|^2/4 .
 \end{gathered}
$$
The operator $\mathscr D(E_{xx'})$ transfers an electron between the two orbitals, with the filled-band trace subtracted. The quantity $Ty$ is exactly the squared chordal distance on the sphere in the chosen length units, multiplied by $M/m$.

**Theorem 7.1.** The following limit holds uniformly over all distances.
$$
 \boxed{\displaystyle
 \sup_{0\le t\le T}|T F_m(t/T)-\mathcal F_*(t)|\longrightarrow0,\qquad
 \mathcal F_*(t)=\frac14\int_{\mathbb C}\int_0^{2\pi}
 |w_*(z+\sqrt t\,e^{i\theta})-w_*(z)|^2
                      \frac{d\theta}{2\pi}\,d\lambda(z).}
 \tag{7.3}
$$
The limiting function satisfies $\mathcal F_*(0)=0$, $\mathcal F_*'(0+)=2$, and $\mathcal F_*(+\infty)=2\kappa_*$. Within the known family of optimal shapes, this determines $s=\sqrt{\mathcal F_*(+\infty)/\pi}$. No Fourier phase retrieval for a general density is involved.

#### 7.1.2 Structure factor of the net charge

Let $Y_{\ell a}$ be real spherical harmonics orthonormal in $L^2(d\sigma)$ and define
$$
 Q(f)=-\int f(x)\mathscr D(P_x)\,d\mu(x),\qquad
 q_{m,\ell}=\frac1{2\ell+1}\sum_a\omega_m(Q(Y_{\ell a})^2).
$$
We have $q_{m,0}=4$. This definition uses the charge projected onto the lowest Landau level and retains both the squared mean and the variance.

**Theorem 7.2.** Let $J_m=\lfloor A^{1/8}\sqrt T\rfloor$. Then
$$
 \boxed{\displaystyle
 \frac1{\sqrt T}\sum_{\ell=0}^{J_m}
 \left|q_{m,\ell}-|\widehat q_*(2\ell/\sqrt T)|^2\right|
 \longrightarrow0 .}
 \tag{7.4}
$$
The absolute error is integrated over a wavenumber interval that grows with $m$. This statement does not require the error to converge to zero term by term at any prescribed degree.

#### 7.1.3 A common center for the two carrier distributions

Take the filled spin-up component as the vacuum. First measure $K=j$ and then, in the electron–hole representation, sample the positions of the $j$ spin-down electrons and $j+2$ spin-up holes according to the squared modulus of the wave function. For a mixed state, use the corresponding diagonal distribution. Assign mass $1/A$ to each position and denote the empirical measures of the two species by $\xi_\downarrow,\xi_{\rm h}$, respectively. Use the metric $d_T(x,x')=\sqrt T|x-x'|/2$ to define the bounded Lipschitz distance $d_{\rm BL}$ between measures, with both the supremum norm and the Lipschitz constant of each test function bounded by one. For $R\in SO(3)$, let
$$
 x_R(z)=R X(z/\sqrt T),\qquad \nu_{R,m}=(x_R)_*(n_*d\lambda).
$$

**Theorem 7.3.** Under the probability law of measurements in the original state,
$$
 \boxed{\displaystyle
 \inf_R\left[d_{\rm BL}(\xi_\downarrow,\nu_{R,m})
              +d_{\rm BL}(\xi_{\rm h},\nu_{R,m})\right]
           \ \xrightarrow{\ \mathbb P\ }\ 0 .}
 \tag{7.5}
$$
The infimum is over a single rotation for both species. Convergence in the bounded Lipschitz metric controls all tests in its defining class simultaneously. Since the measures assign mass $1/A$ per carrier, (7.5) leaves open the fluctuations of the unscaled difference $A(\xi_{\rm h}-\xi_\downarrow)$, considered in Section 7.6.

### 7.2 Transferring observable bounds to the original state

All three proofs use [small perturbations to probe the original near-minimizer](../../supplementary/Quantum-Hall-ferromagnets/复核/用微小扰动检验原始近极小态.md). Represent the observable of interest by a self-adjoint operator $O_m$ and consider
$$
 H+\epsilon\alpha_m O_m,\qquad
 \epsilon=\pm1,\quad \alpha_m\to0,\quad
 A^{-1}+\omega_m(H)-\min\operatorname{spec}H=o(\alpha_m).
$$
Take a ground-state vector of the perturbed problem. A local measurement selects a sample with a definite center while keeping the energy error at $o(\alpha_m)$. Use the original state as a trial state for the perturbed problem and divide the resulting inequality by $\alpha_m$. The two choices of sign then transfer the limit of the observable from the selected sample back to the original state. This argument requires small double commutators with the local measurement operators. Direct substitution of the postmeasurement expectation for the original expectation could introduce a bias.

Specifically, the [double-commutator estimates](../../supplementary/Quantum-Hall-ferromagnets/复核/保留观测量的双交换子估计.md) show that the method applies to the following three observables. We write $\mathcal I_R=T\int dR$.

- For any $t_m\in[0,T]$, the operator with expectation $T F_m(t_m/T)$.
- For any fixed $B>0$ and any $0\le\eta_{m,\ell}\le1$, the operator with expectation $\sum_{\ell\le B\sqrt T}\eta_{m,\ell}q_{m,\ell}/\sqrt T$. The weights at each degree may vary along the sequence.
- For a fixed nonnegative, smooth, compactly supported function $h$, the observable
$$
 B_h=\mathcal I_R Y_R(h)^2,\qquad
 Y_R(h)=A^{-1}\int h_R(x)n_{x\downarrow}\,d\mu(x),
 \qquad h_R(x_R(z))=h(z).
$$
Here $n_{x\downarrow}$ counts spin-down electrons in the orbital $u_x$.

It therefore suffices to study these observables on near-minimizing vectors with a deterministic charge-two field. Rotate the selected center to the north pole and take $x_I(z)=X(z/\sqrt T)$. The limiting field may differ from $w_*$ by a translation and a spin rotation about the third axis, neither of which affects the integrals below. For a translation by $a$, one can move the center to $x_I(a)$. By the change of charts in Section 7.3, the coordinate difference tends to this translation on compact sets. For simplicity, we write the field as $w_*$. Set
$$
 n_x=n_{x\downarrow},\qquad h_x=1-n_{x\uparrow},\qquad
 D_x=\mathscr D(P_x)=n_x-h_x=p_2(x)-p_0(x).
$$
Here $p_i(x)$ projects onto states with exactly $i$ electrons in the coherent orbital. Pulling the measures back to the north-pole chart and using the [equality conditions for the multiple-charge energy bound](#sec-2) from Sections 2.3 and 2.4 gives
$$
 \begin{aligned}
 \langle n_x\rangle\,d\mu/A,\quad
 \langle h_x\rangle\,d\mu/A &\ \rightharpoonup\ n_*(z)\,d\lambda(z),\\
 \langle p_0(x)\rangle\,d\mu &\ \rightharpoonup\ q_*(z)\,d^2z,\qquad
 \int\langle p_2(x)\rangle d\mu\to0 .
 \end{aligned}\tag{7.6}
$$
The convergence includes convergence of total masses. Locally, the first two limits follow from $2n_x=1+D_x-s_3(x)$ and $\int\langle D_x^2\rangle d\mu=2+o(1)$. The respective masses $\langle K\rangle/A$ and $(\langle K\rangle+2)/A$ both tend to $\kappa_*$. The limit of the vacancy measure follows because the deterministic field has degree two and the total mass tends to two. Thus all three positive measures are tight.

### 7.3 The profile in a position measurement

For any $h$ as above, we first prove
$$
 \boxed{\displaystyle
 \omega_m(B_h)\longrightarrow
 b_h:=\int_{\mathbb C}\left|\int_{\mathbb C}
                h(v)n_*(a+v)\,d\lambda(v)\right|^2 d\lambda(a).}
 \tag{7.7}
$$
It suffices to consider vectors with a deterministic field as in (7.6). Write $o=X(0)$. Among rotations satisfying $Ro=x_I(a)$, the remaining freedom is a uniformly distributed angle $\theta$. We may take
$$
 x_R(v)=x_I\left(\frac{a+e^{i\theta}v}
                               {1-\bar a e^{i\theta}v/T}\right),\qquad
 T\,dR=(1+|a|^2/T)^{-2}d\lambda(a)\,\frac{d\theta}{2\pi}.
$$
For fixed $a,\theta$, the test function in the chart converges to $h(e^{-i\theta}(z-a))$, and its support stays in a fixed compact set. Using $2n_x=1+D_x-s_3(x)$ to expand $Y_R(h)$, we find that the term involving $D_x$ has norm $O_h(A^{-1/2})$ when applied to the vector. This follows from Cauchy–Schwarz and $\int\langle D_x^2\rangle d\mu=2+o(1)$. Convergence of moments to those of the deterministic spin field therefore gives
$$
 \langle Y_R(h)^2\rangle\to
 \left|\int h(v)n_*(a+e^{i\theta}v)\,d\lambda(v)\right|^2 .
$$
First apply bounded convergence on a fixed disk. If the support of $h$ lies in a disk of radius $d$, then for centers with $d_T(Ro,o)>L+d$ the entire window lies in $d_T(x,o)>L$. By $Y_R(h)^2\le\|h\|_{L^1(\lambda)}Y_R(h)$ and $\mathcal I_R h_R(x)\le\|h\|_1$, this part of the integral is at most $\|h\|_1^2\int_{d_T(x,o)>L}\langle n_x\rangle\,d\mu/A$, which can be made arbitrarily small by (7.6). Finally, the radial symmetry of $n_*$ and the invariance of $d\lambda$ under translations and rotations give (7.7). Section 7.2 transfers this result to the original state.

The [proof for a single position measurement](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md) derives Theorem 7.3 from (7.7). We explain here how to remove the bias introduced by selecting a center. Choose $h$ nonnegative and nonzero, so that $b_h>0$. For each observed configuration, assign center $R$ the weight $\xi_\downarrow(h_R)^2$. Compare the action of the multiplication operator in position space with that of its lowest-Landau-level compression $Y_R(h)$ on the same vector. The squared norm of the difference of the resulting vectors, integrated against $\mathcal I_R$, is at most $\|h\|_2^2\langle K\rangle/A^2$. Thus we can study weighted sampling through the quantum state obtained by applying $Y_R(h)$. In coordinates centered at the selected point, the postmeasurement state is still near-minimizing, and the local spin law assigns zero probability to constant fields. Each remaining sample accounts for the entire rescaled spin-flip count $\kappa_*$. This proves (7.5) under the weighted law.

To return to the original state, consider the total weight $W=\mathcal I_R \xi_\downarrow(h_R)^2$ of each configuration. For configurations close to the template, $W$ is close to $b_h$ regardless of the center. On the other hand, (7.7) and the compression error above show that $\mathbb E W$ under the original measurement law also tends to $b_h$. Under the cutoff $K\le C A$, agreement of these two limits forces the probability of being close to the template under the original law to tend to one. Finally, (7.1) allows us to make the probability lost to the cutoff $o(1)$. Thus the argument requires no prior assumption of a large signal somewhere in the original state.

### 7.4 Uniform limit of the two-point transition intensity over all distances

First consider an arbitrary $t=t_m\in[0,T]$ for vectors satisfying (7.6). Bounded total energy gives the [path bound for coherent transitions](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩球冠的精确次数下界.md), Eq. (10), namely $T F_m(t/T)\le C(t+T/m)$. This proves the claim when $t\to0$.

If $t\to t_0\in(0,\infty)$, begin by restricting the first point to a bounded disk in the rescaled chart at the north pole. The second point is uniformly distributed on the circle centered at the first point with $d_T$ radius $\sqrt t$. Equation (15) of [the circular average for a deterministic field](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md) and the coordinate formulas that follow it give the local limit in (7.3) with displacement length $\sqrt{t_0}$. The convergence of the Jacobian and the decay of the orbital overlap $(1-t/T)^{m/2}\to0$ used there hold equally for sequences tending to any positive $t_0$. By the bound
$$
 H_m(x,x')\le 2\langle n_{x'}+h_x\rangle
$$
and the bounded separation of the two points, (7.6) implies that the exterior contribution tends uniformly to zero as the disk expands.

Finally, suppose $t\to\infty$. Let $s_x^+=c_{x\uparrow}^\dagger c_{x\downarrow}$. The [transverse spin identity](../../supplementary/Quantum-Hall-ferromagnets/复核/已知纹理之外的涨落消失.md), Eq. (10), gives
$$
 \begin{aligned}
 H_m(x,x')={}&
 \|(s_x^+-s_{x'}^+)\psi_m\|^2+\langle p_0(x)+p_2(x')\rangle\\
 &-\|c_{x\downarrow}c_{x'\downarrow}\psi_m\|^2
  -\|c^\dagger_{x'\uparrow}c^\dagger_{x\uparrow}\psi_m\|^2 .
 \end{aligned}
$$
The absolute values of the last two terms are bounded by the smaller of the two endpoint values of $\langle n\rangle$ and of $\langle h\rangle$, respectively, since interchanging two creation or two annihilation operators of the same species only changes the sign. At least one endpoint lies in the region $d_T(x,o)\ge\sqrt t/2$. By (7.6), the rotational average of each subtracted term multiplied by $T$ therefore tends to zero. The transverse spin cross term also vanishes. Split the integral according to which endpoint is distant and use Cauchy–Schwarz and $\|s_x^+\psi_m\|^2=\langle n_x-p_2(x)\rangle$ on each part. Vacancies and double occupancies contribute $(2+o(1))/A$, and the two remaining terms sum to a quantity tending to $2\kappa_*$.

The continuous function $\mathcal F_*$ also tends to $2\kappa_*$ at infinity, since $w_*-o$ has squared $L^2(d\lambda)$ norm $4\kappa_*$ and its inner product with a distant translate tends to zero. The right derivative at zero equals two by Section 6 of [the displacement integral formula](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md). These three subsequence limits cover all distances. If (7.3) failed in the original state, we could choose a sequence $t_m$ along which the discrepancy stayed bounded away from zero. Applying the first class of observables in Section 7.2 would then contradict the result for vectors with a deterministic field.

### 7.5 Absolute error in the charge structure factor

#### 7.5.1 A bound on the deficit at bounded wavenumbers

For a vector with a deterministic field, write $d\nu_m=\langle p_0-p_2\rangle\,d\mu$. The spherical harmonic addition theorem and nonnegativity of the variance give
$$
 q_{m,\ell}\ge\iint P_\ell(x\cdot y)\,d\nu_m(x)d\nu_m(y)
 \tag{7.8}
$$
where $P_\ell$ is the Legendre polynomial. If $\ell/\sqrt T\to u$ with $u$ finite, then uniformly on compact sets in the rescaled chart,
$$
 P_\ell(x_I(z)\cdot x_I(v))\longrightarrow J_0(2u|z-v|).
$$
Indeed, if $\gamma$ denotes the angle between the two points on the sphere, then $\sqrt T\,\gamma\to 2|z-v|$. In the identity $P_\ell(\cos\gamma)=\int_0^{2\pi}(\cos\gamma+i\sin\gamma\cos\theta)^\ell\,d\theta/(2\pi)$, the power of the parenthesized expression tends to $\exp(2iu|z-v|\cos\theta)$ and has modulus at most one. Its limiting average is the Bessel function of order zero. One can also verify the circular integral identity by multiplying each degree by $r^\ell$, summing, and integrating the geometric series to recover the Legendre generating function.

By (7.6) and $|P_\ell|\le1$, the right-hand side of (7.8) converges to
$$
 \iint J_0(2u|z-v|)q_*(z)q_*(v)\,d^2z\,d^2v
 =|\widehat q_*(2u)|^2=:a(u).
$$
The equality again uses a circular average and radial symmetry. For fixed $B$, the error in this comparison tends uniformly to zero over all degrees $0\le\ell\le B\sqrt T$. Otherwise we could extract a counterexample subsequence along which $\ell/\sqrt T$ converges.

In the original state, choose $\eta_{m,\ell}=\mathbf1_{\{q_{m,\ell}<a(\ell/\sqrt T)\}}$. Use these as fixed weights for the second class of observables in Section 7.2, keeping the weights unchanged for the new vectors. The lower bound (7.8) and the perturbation with positive sign give
$$
 \frac1{\sqrt T}\sum_{\ell\le B\sqrt T}
       \big(a(\ell/\sqrt T)-q_{m,\ell}\big)_+\longrightarrow0 .
 \tag{7.9}
$$
Here $q_{m,\ell}$ again refers to the original state. This controls the integrated deficit on compact intervals even if the corresponding harmonic coefficients of the mean density in the original state vanish.

#### 7.5.2 Controlling the excess by the total energy

Equation (6) of [the electrostatic bound for separated windows](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md) and Eq. (2.5) of [the decomposition of the optimal energy](#sec-2) give, for the original state,
$$
 \limsup_m\frac1{\sqrt T}\sum_{\ell=0}^{J_m}q_{m,\ell}
 \le \sqrt2\,\lim_m\sqrt A\,\omega_m(\mathcal V_{m,2})
 =\frac12\iint\frac{q_*(z)q_*(v)}{|z-v|}\,d^2z\,d^2v
 =\int_0^\infty a(u)\,du .
 \tag{7.10}
$$
The final normalization can be checked using [the radial projection formula](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷束缚的显式充分条件.md), Eq. (7). Project $q_*$ onto one axis to obtain $P(s)$. The full Coulomb double integral equals $\pi\int P(s)^2ds$, and the one-dimensional Plancherel formula gives the result. Since $q_*$ is smooth with integrable partial derivatives of all orders, $\widehat q_*$ decays faster than any inverse power at infinity. Thus $\sum_{\ell=0}^{J_m}a(\ell/\sqrt T)/\sqrt T$ tends to the integral on the right-hand side of (7.10). This also extends (7.9) to $J_m$, since the deficit is bounded by $a$. Using (7.10) to control the sum of the signed errors now gives the absolute error estimate (7.4).

#### 7.5.3 Probing the net charge with real-space windows

For every fixed smooth, compactly supported $h$, including complex-valued functions, (7.4) implies
$$
 \boxed{\displaystyle
 T\int \omega_m(Q(h_R)^\dagger Q(h_R))\,dR
 \longrightarrow\int_{\mathbb C}
       \left|\int_{\mathbb C} h(z)q_*(z-a)\,d^2z\right|^2 d\lambda(a).}
 \tag{7.11}
$$
Let $\Pi_\ell$ be the spherical harmonic projection. Orthogonality under rotations gives $T\sum_\ell q_{m,\ell}\|\Pi_\ell h_I\|_2^2$ for the left-hand side. By Section 4 of [the estimates for smooth windows](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md), the contribution from $\ell>B\sqrt T$ tends uniformly to zero as $B\to\infty$, and $T^{3/2}\|\Pi_\ell h_I\|_2^2$ is uniformly bounded. For $\ell/\sqrt T\to u$ we have
$$
 T^{3/2}\|\Pi_\ell h_I\|_2^2
 \longrightarrow 2u\iint\overline{h(z)}h(v)J_0(2u|z-v|)
                                \,d\lambda(z)d\lambda(v).
$$
This follows from the addition theorem and the kernel limit in Section 7.5.1. By (7.4), we can substitute $a(u)$ for $q_{m,\ell}$ in the sum for the second moment on the left of (7.11) and pass to the limiting integral. Writing $J_0$ as a directional average and taking the magnitude of the planar wave vector to be $2u$, we obtain (7.11) by the two-dimensional Plancherel formula.

### 7.6 Charge measured from positions and projected charge

Evaluate the spherical harmonics directly on the positions measured in a single trial, using
$$
 Q_{\rm pos}(f)=\sum_{\rm h} f(x_i)-\sum_{\downarrow} f(x_i).
$$
The difference between its second moment and that in Theorem 7.2 is given exactly by
$$
 \frac1{2\ell+1}\sum_a\mathbb E\,Q_{\rm pos}(Y_{\ell a})^2
   = q_{m,\ell}+(2\omega_m(K)+2)(1-\lambda_{m,\ell}),\qquad
 \lambda_{m,\ell}=\prod_{r=1}^\ell\frac{M-r}{M+r}
 \quad(0\le\ell\le m).
 \tag{7.12}
$$
This term has the same origin as the [projection correction in the spherical structure factor](https://arxiv.org/pdf/2410.00165#page=4). Distinct-particle terms agree. For a single particle, compressing the square of the multiplication operator and averaging over the harmonics at fixed degree gives the identity by the addition theorem. Squaring the compressed operator before averaging gives a scalar by rotation invariance. Its trace, evaluated with the spherical harmonic coefficients of the coherent-state overlap kernel, yields $\lambda_{m,\ell}$. The electron and hole counts add because both squared charges equal one. See the [comparison of normalizations](../../supplementary/Quantum-Hall-ferromagnets/双电荷的可观测轮廓查新.md) for details.

If $\ell/\sqrt T\to u<\infty$, then $A(1-\lambda_{m,\ell})\to u^2$, since the logarithm has leading term $-\ell(\ell+1)/M$ and remainder $O(\ell^4/M^3)$. The extra term in (7.12) therefore tends to $2\kappa_*u^2$. It vanishes on the scale of (7.5) but remains visible on the scale of the net charge. The measurement here is specified in the electron–hole representation. A direct position measurement of all physical electrons would change the particle count in the same-particle terms accordingly.

### 7.7 Observables on the infinite plane

Use the direct sum and energy units of the [planar Hamiltonian](../05-Skyrmion-binding/paper.md#sec-6). In the sector of net charge $+2$, the following three conclusions hold simultaneously for any state $\rho_\tau$ satisfying $\langle H_2(\tau)\rangle_{\rho_\tau}-\mathcal E_2(\tau)=o(\tau^{1/3})$. In particular, they apply to all normalized ground states and their mixtures for sufficiently small positive $\tau$.

- Integrate the coherent transition intensity over the first point with area element $d\lambda$ in texture coordinates and average uniformly over the direction of displacement of the second point. The resulting function converges uniformly on $0\le t<\infty$ to $\mathcal F_*(t)$ in (7.3).
- At wavenumber $2u$ in texture coordinates, average the squared modulus of the projected net charge over wave vector directions. The resulting $S_A^\rho(u)$ satisfies $\int_0^{A^{1/8}}\big|S_A^\rho(u)-|\widehat q_*(2u)|^2\big|\,du\to0$. The second moment of the uncompressed charge obtained from positions has the additional term $(2\langle K\rangle+2)(1-e^{-u^2/A})$. For a general finite-energy state in the direct sum, the identity holds for almost every radial wavenumber.
- In the same texture coordinates, (7.5) holds for the empirical position measures with the Euclidean metric and the template $n_*(z-a)d\lambda(z)$, with a common translation $a$ for both species. Arbitrary superpositions of global magnetic translates are allowed.

The [proof of the planar limit](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷观测量的平面极限.md) transfers the given planar state and the observables together to a large sphere. Finite energy guarantees a finite mean particle number, but the second moment of that number may be infinite. To control the tail of the direct sum, the proof uses the identity equating the radial wavenumber integral of the projected charge second moment to the Coulomb energy times a known factor. Thus the proof requires no assumption that the overall position of the ground state is localized.

<a name="sec-8"></a>

## 8. Gaussian fluctuations of the measured net charge

The total charge in the electron–hole position measurement is exactly two. In a local window, however, the difference between the two carrier counts can fluctuate. The extra term in the structure factor detects these fluctuations without determining their full law. We now derive the joint law for smooth probes and allow the center of every probe to be estimated from the same spin-down electron positions. This also lets us compare two ways of measuring the net charge.

### 8.1 Two position measurements and their limiting laws

For $N=M-2$ in the [projected Coulomb model](#sec-2) we keep the charge-two scaling
$$
 A=\tau^{-2/3}\to\infty,\qquad T=M/A\to\infty .
$$
As before, the state may be pure or mixed and its energy exceeds the minimum at the same $m,N,\tau$ by $o(g\tau^{1/3})$. First measure $K=N_\downarrow$, then sample positions according to the squared modulus of the wave function in that sector, with the corresponding mixture for a mixed state. We consider the following two protocols separately.

- **All electrons.** Record the positions of the $K$ spin-down electrons and $M-2-K$ spin-up electrons. Subtract both species of physical electrons from the uniform background of one filled spin component.
- **Electrons and holes.** Take the filled spin-up band as the vacuum and record the positions of the $K$ spin-down electrons and $K+2$ spin-up holes. Subtract the spin-down electrons from the holes. Hole positions are defined by the position measurement for the conjugate lowest-Landau-level projection. They cannot be obtained by taking a pointwise complement of the continuous position data from the first measurement.

The marginal law of the spin-down electron positions is the same on both probability spaces. We take the limit separately for each measurement.

#### 8.1.1 Locating the center from the position data

Use $\sqrt{2A}\,\ell_B$ as the unit of length. Write $o=(0,0,1)$ and, for $R\in SO(3)$, use the chart
$$
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \qquad x_R(z)=R X(z/\sqrt T),\qquad f_R(x_R(z))=f(z).
$$
At the center of this chart, one coordinate unit corresponds to the physical length $\sqrt{2A}\ell_B\sqrt{m/M}$, whose last factor tends to one. Extend compactly supported test functions by zero at the antipode. Choose the specific radial window
$$
 h(z)=\begin{cases}
 \exp[-1/(1-|z|^2)] & |z|<1,\\
 0 & |z|\ge1 .
 \end{cases}
$$
Maximize $\sum_{i\in\downarrow}h_R(x_i)$ over centers $\widehat c=Ro$. The maximizer is unique with probability tending to one. In case of ties, any measurable selection is allowed. For nonradial tests, given this center, draw an independent uniform orientation about it to obtain the rotation $\widehat R$. All tests in one trial use the same orientation. If, with probability tending to one, the estimated center lies in a region a fixed positive distance from the south pole, one may instead use the shortest-arc rotation from the north pole to the center without randomizing the orientation.

Write $d\sigma$ for normalized area measure on the sphere, $d\mu=M\,d\sigma$, and $d\lambda=d^2z/\pi$ on the plane. For any real, smooth, compactly supported $f$, set
$$
 \begin{aligned}
 \Xi^{\rm el}(f)&=\int f_{\widehat R}\,d\mu
                      -\sum_{\text{all electrons}} f_{\widehat R}(x_i),\\
 \Xi^{\rm eh}(f)&=\sum_{\text{spin-up holes}} f_{\widehat R}(x_i)
                      -\sum_{\text{spin-down electrons}}f_{\widehat R}(x_i).
 \end{aligned}\tag{8.1}
$$
The exact background term in the first line is $A\int f(z)(1+|z|^2/T)^{-2}d\lambda(z)$. Substituting the planar background directly can introduce a discrepancy of order $A/T$, which need not vanish in the joint limit allowed here. Both lines give charge in units of the magnitude of the electron charge, without division by $A$.

#### 8.1.2 The limiting field

With the [optimal double-pole scale](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md) $s=0.780255970079\ldots$, the two densities entering the law are
$$
 n_*(z)=\frac{s^4}{s^4+|z|^4},\qquad
 q_*(z)=\frac{4s^4|z|^2}{\pi(s^4+|z|^4)^2}.
$$
Here $\int n_*\,d\lambda=\kappa_*=\pi s^2/2$ and $\int q_*\,d^2z=2$.

**Theorem.** For each measurement in (8.1) and any finite collection of test functions, the joint law converges to that of
$$
 \boxed{\displaystyle \Xi(f)=\int_{\mathbb C} f(z)q_*(z)\,d^2z+\mathcal G(f) .}
 \tag{8.2}
$$
Here $\mathcal G$ is a centered Gaussian random distribution. The covariances for the two measurements are, respectively,
$$
 \boxed{\begin{aligned}
 \mathbb E[\mathcal G^{\rm el}(f)\mathcal G^{\rm el}(v)]
      &=\frac1{4\pi}\int_{\mathbb C}\nabla f\cdot\nabla v\,d^2z ,\\
 \mathbb E[\mathcal G^{\rm eh}(f)\mathcal G^{\rm eh}(v)]
      &=\frac1{2\pi}\int_{\mathbb C}n_*(z)\,\nabla f\cdot\nabla v\,d^2z .
 \end{aligned}}\tag{8.3}
$$
On the infinite plane, this conclusion holds for every normalized state of the full planar system whose [internal state is a bound ground state](../05-Skyrmion-binding/paper.md#sec-6), for mixtures of such states, and for planar near-minimizers with the same energy accuracy. The overall magnetic translation degree of freedom is unrestricted. On the plane, one need only translate by the measured center and can keep the coordinate axes fixed.

Equation (8.3) gives the covariance of the limiting law. For general near-minimizers, convergence in distribution after centering from the data does not guarantee convergence of all unbounded moments. Indicators of disks with sharp boundaries are outside the test class. We do not assume that the particle positions form a determinantal point process.

The Dirichlet integral in the first line of (8.3) also occurs in the [limit theorem for the determinantal point process of a filled band](https://arxiv.org/pdf/1106.4902#page=1). Here the state may be correlated, the spin texture carries charge, and the center is inferred from the positions. The proof separates the variance of the projected charge from the additional fluctuations due to the position measurement by expanding the characteristic function.

### 8.2 A fixed chart containing the texture

In the north-pole chart, let $\mu_{\rm d}$ be the position measure of the spin-down electrons divided by $A$. Temporarily replace $\widehat R$ in (8.1) by the identity rotation and compute the net charge $\Xi_m$ in this fixed chart.

**Fixed-chart result.** Suppose the limiting local spin moments of a near-minimizing sequence assign zero probability to the constant north-pole field. For either measurement, we then have, along a subsequence,
$$
 (\mu_{\rm d},\Xi_m)\ \Longrightarrow\
 \left(n_*(z-a)d\lambda(z),\ q_*(z-a)d^2z+\mathcal G_a\right).
 \tag{8.4}
$$
Here $a$ is a finite random displacement. Conditional on $a$, the covariance of the Gaussian term is given by (8.3) with $n_*(z)$ replaced by $n_*(z-a)$. The covariance of the first measurement is independent of $a$. The first coordinate converges in the weak topology of finite positive measures and the second in $H^{-7}_{\rm loc}$. We choose the latter weak topology solely for convenience in translating smooth tests.

The proof of (8.4) has three steps.

1. Fix a real, smooth, compactly supported $f$ and let $\mathcal T_m$ denote one-particle compression to the lowest Landau level. The [trace norm expansion for a local phase](../../supplementary/Quantum-Hall-ferromagnets/复核/局部相位乘法的迹范数展开.md) gives
$$
 \mathcal T_m(e^{if_I})=
     e^{i\mathcal T_m(f_I)}
       \exp\!\left[-\frac1{8A}\mathcal T_m((|\nabla f|^2)_I)\right]
      +o_{\rm tr}(1).
 \tag{8.5}
$$
The trace norm of the error is $O(A^{-1/2}+T^{-1})$. The first exponential yields the projected charge. The damping factor arises because multiplication in position space moves part of the vector outside the retained Landau level. Its coefficient follows from the coordinate variance identity $\mathcal T_m(x_i^2)-\mathcal T_m(x_i)^2=\mathcal T_m(1-x_i^2)/(m+2)$. For two contractions, the operator norm of the difference of their exterior powers is at most the trace norm of their one-particle difference. Thus no additional factor of the particle number enters the error.

2. The [many-electron characteristic operator](../../supplementary/Quantum-Hall-ferromagnets/复核/位置统计的多电子特征算符.md) applies (8.5) to position statistics. For a deterministic nonconstant spin field, [uniqueness for charge two](#sec-3) determines the shape and scale, and [vanishing local charge variance](#sec-2) ensures that the projected net charge converges in mean square to the charge given by this field. For the all-electron measurement, the damping exponent in (8.5) involves the sum of the spin-up and spin-down electron densities, which after division by $A$ tends to $d\lambda$. For the electron–hole measurement, the corresponding sum of the spin-down electron and spin-up hole densities has rescaled limit $2n_*(z-a)d\lambda$. Thus the coefficient $1/8$ in the exponent gives the two different variances in (8.3).

3. The [joint law of random local configurations](../../supplementary/Quantum-Hall-ferromagnets/复核/从确定场的特征函数到随机局部图像.md) extends the deterministic-field result to probability mixtures. The commutator of the characteristic operator with the local spin tends to zero, allowing us to identify the conditional characteristic function for each realization of the limiting field. The same analysis proves $\mathbb E|\Xi_m(f)|^2\le C\|f\|_{C^4}^2$ for tests supported in a given compact set, yielding local tightness of the random distributions. This step allows us to translate the net charge tests even when the only bound on the centering error is $o(1)$. Simply multiplying the error by the number of particles in the chart would be insufficient.

### 8.3 Selecting an auxiliary window from the position data

The local spin moments of the original state may have a limit supported entirely on the constant north-pole field. We therefore cannot apply (8.4) directly to that state. The auxiliary window introduced below is used only in the proof. The final measurement procedure does not require it.

Following Section 2 of [the analysis of a single position measurement](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md), first purify the state and impose a narrow spectral cutoff on the rescaled energy. This changes the law of the entire position measurement by only $o(1)$ in total variation. The truncated vector $\psi$ is supported on $K\le C A$ and satisfies $\|(H-e)\psi\|=o(1)$, where $H=\sqrt A\,\mathcal V_{m,2}+K/A$ and $e=\min\operatorname{spec}H$. We prove convergence in distribution for this state and return to the original state at the end.

#### 8.3.1 Weighting preserves the limiting law of the original configuration

Let $\mathbb P$ be the position law of the truncated state. For any position configuration and auxiliary center $c=Ro$, set
$$
 C_R=A^{-1}\sum_{i\in\downarrow}h_R(x_i),\qquad
 W=T\int C_R^2dR,\qquad Z=\mathbb E_{\mathbb P}W .
$$
Since $h$ is radial, $C_R$ depends only on $c$. Use normalized area measure for $c$ and initially choose the orientation independently and uniformly. Introduce the joint probability measure
$$
 d\mathbb Q=Z^{-1}C_R^2\,T\,dR\,d\mathbb P .
 \tag{8.6}
$$
By Eqs. (1), (15), and (16) of [the analysis of a single position measurement](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md), the empirical measure of the spin-down electrons in the original configuration approaches a translated template in probability. Hence
$$
 W\ \xrightarrow{\mathbb P}\
 b_h=\int\left|\int h(v)n_*(a+v)d\lambda(v)\right|^2 d\lambda(a)>0 .
$$
This holds for both measurements because their spin-down electron marginals agree. Moreover, $0\le W\le \|h\|_\infty\|h\|_{L^1(\lambda)}(K/A)^2$ gives a uniform bound after truncation. Thus $Z\to b_h$ and $\mathbb E_{\mathbb P}|W/Z-1|\to0$. Consequently, the marginal law under $\mathbb Q$ of the **entire configuration**, obtained by integrating out $R$, approaches $\mathbb P$ in total variation. This comparison of probabilities remains valid even for an observable of order one obtained by subtracting the two sets of position data.

#### 8.3.2 Applying the fixed-chart result in the auxiliary window

Let $P$ be the product of the lowest-Landau-level projections for the individual labeled particles, let $Y_R=P C_R P$, and let $U_R$ denote the unitary that rotates only the orbital degrees of freedom. After rotation, $Y_R$ represents the same averaged spin-down number operator in both position representations. By [Eqs. (4) and (5) for a single position measurement](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md),
$$
 T\int\|(C_R-Y_R)\psi\|^2 dR
 \le \frac{\langle K\rangle}{A^2}\int h^2d\lambda=O(A^{-1}).
 \tag{8.7}
$$
This also holds when all physical electrons are measured, since the multiplication operator acts only on spin-down electrons and the other coordinates remain in the lowest Landau level.

Thus sampling positions under $\mathbb Q$ and rotating the entire configuration by $R^{-1}$ gives a law within $o(1)$ in total variation of the position measurement law of the mixed state
$$
 \rho_h=\frac{T\int U_R^\dagger Y_R|\psi\rangle\langle\psi|Y_R U_R\,dR}
                   {T\int\|Y_R\psi\|^2dR}.
$$
This follows from the squared norm estimate (8.7), normalization, and Cauchy–Schwarz. The denominator tends to $b_h$. By [the energy estimate for a local measurement](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md), Eq. (1), the pairing of the numerator with $H-e$ tends to zero, so $\rho_h$ is a near-minimizer. It remains supported on $K\le CA$.

On the other hand, (8.6) gives
$$
 \mathbb Q\{C_R\le\delta\}
 \le\frac{\delta T}Z\int\mathbb E_{\mathbb P} C_R\,dR\le C_h\delta .
$$
In the chart rotated back to the north pole, $C_R$ equals $\mu_{\rm d}(h)$. By Section 4 of [the comparison of position measurements with longitudinal spin](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md), this quantity converges in distribution to $\int h(1-w_3)d\lambda/2$. Hence no subsequential limit can assign positive mass to the constant north-pole field. We may therefore apply (8.4) to the joint configuration after rotation back to the north pole.

This proof also allows the orientation to be determined by the auxiliary center $c$ in place of an independent uniform choice. It suffices to replace the rotation measure in (8.6) and in $\rho_h$ by the area average using this orientation. In (8.7) and in the rotational integral for the energy, the integrands depend only on the center because $h$ is radial and $U_R$ commutes with $H$.

### 8.4 Centering the probes on the measured texture

In the chart rotated back to the north pole, take a representation of the joint convergence (8.4) in which convergence holds almost surely. From each subsequence, first extract a further subsequence with the required limiting local spin law. Then apply the Skorokhod representation theorem to the random elements in the space of positive measures and the local Sobolev space of negative order. We work sample by sample on the event of convergence and denote the displacement by $a$.

#### 8.4.1 Location of the maximum

Let $S_{T,b}$ be the shortest-arc rotation from $o$ to $x_I(b)$. In north-pole coordinates it acts by
$$
 z\longmapsto\frac{z+b}{1-\bar b z/T}.
$$
For the candidate center $x_I(b)$, the empirical score divided by $A$ is
$$
 J_m(b)=\int h\left(\frac{z-b}{1+\bar b z/T}\right)\,d\mu_{\rm d}(z).
$$
For $b$ in a fixed bounded set, the integrands as functions of $z$ have support in a common compact set, since on their support the distance $d_T=\sqrt T\,|x-y|/2$ to the candidate center is at most one. Extend the integrand by zero where the denominator vanishes. By $\mu_{\rm d}\rightharpoonup n_a d\lambda$, on every compact set of $b$ we have convergence in $C^2$,
$$
 J_m(b)\to J(b)=\int h(z-b)n_*(z-a)d\lambda(z).
$$
Indeed, the tests appearing in the first two derivatives converge uniformly on the common compact set to the corresponding translated tests. The family of limiting tests is compact, so a finite net gives simultaneous control. If a sequence of candidate centers has $d_T$ distance from the north pole tending to infinity, tightness of the measures forces its score to tend to zero. This also covers the antipode.

The function $J$ has a unique maximum at $b=a$. Express $h$ by its level sets as an integral of disk indicators. For every disk of positive radius, the integral of the strictly radially decreasing $n_*$ is uniquely maximized when their centers coincide. The Hessian at the maximum is negative definite, since for any unit vector $v$,
$$
 v^\mathsf{T}(\nabla^2 J)(a)v
   =-\int(\partial_v h)(z)(\partial_v n_*)(z)d\lambda(z)<0 .
$$
The inequality is strict because both radial derivatives are negative on $0<|z|<1$. Thus every maximizer tends to $a$, and eventually all maximizers lie in the same neighborhood of strict concavity. The maximizer is then unique. Denote it by $\widehat b_m$. This proves uniqueness with probability tending to one and gives $\widehat b_m\to a$ in the representation above.

#### 8.4.2 Moving the net charge probe

Within the auxiliary chart, rotate further along the shortest arc to $x_I(\widehat b_m)$. For any $f$, the function to be tested in the auxiliary chart becomes
$$
 f_m(z)=f\left(\frac{z-\widehat b_m}{1+\overline{\widehat b_m}z/T}\right).
$$
For each of the samples above, $f_m$ eventually has support in a fixed compact set and converges in $C^7$ to $f(z-a)$. Rotations preserve the background measure, so no extra constant term appears. By (8.4), for these random tests,
$$
 \Xi_m(f_m)\longrightarrow
 \int f(z-a)q_*(z-a)\,d^2z+\mathcal G_a(f(\cdot-a)).
$$
Conditional on $a$, a translation of variables shows that the joint law on the right is exactly (8.2)–(8.3) and is independent of $a$. This explains why estimating the center from the same positions adds no variance in the limit.

#### 8.4.3 Final orientation

When (8.6) uses a uniform orientation, the rotation in the original chart is $R S_{T,\widehat b_m}$. Fix the original configuration and the auxiliary center, and replace $R$ by $R U$, where $U$ is a rotation about the north pole. By uniqueness, the maximizer in the chart rotated back to the north pole rotates by $U^{-1}$, and the corresponding shortest-arc rotation becomes $U^{-1} S_{T,\widehat b_m} U$. Thus the composite rotation becomes $R S_{T,\widehat b_m}U$. This gives precisely a uniform orientation at the estimated center conditional on the original configuration. The probability of encountering the antipode or a nonunique maximizer tends to zero. The total variation comparison in Section 8.3.1 removes the weighting and recovers the original measurement protocol.

If the estimated center stays a fixed positive distance from the south pole with high probability, take $R$ in (8.6) to be the shortest-arc rotation from the north pole to the auxiliary center. The $d_T$ distance between the estimated and auxiliary centers is bounded in probability, so their actual spherical distance tends to zero in probability. As a function of its target, the shortest-arc rotation is uniformly continuous on compact sets away from the south pole. Consequently, $R S_{T,\widehat b_m}$ differs from the direct shortest-arc rotation from the north pole to the estimated center only by an azimuthal rotation tending to the identity in probability. On the event that $\widehat b_m$ stays bounded, the difference between the corresponding tests tends to zero in probability in the $C^7$ norm on a fixed compact set. By local tightness in (8.4), the difference between the net charge pairings also tends to zero in probability. Taking the probability of this bounded event arbitrarily close to one proves the claim for the deterministic orientation rule.

For each measurement, the resulting limit is independent of the subsequence. Returning to the state before the truncation in Section 8.3 proves the theorem on the sphere.

### 8.5 Measurements on the infinite plane

In the [planar direct sum model](../05-Skyrmion-binding/paper.md#sec-6), take net charge $+2$ and use the filled spin-up lowest Landau level as the vacuum. Rescale the physical coordinates by $\sqrt{2A}\ell_B$. For a given configuration, maximize $\sum_{i\in\downarrow} h(z_i-b)$ to obtain $\widehat b$ and use $f(z-\widehat b)$ as the test function. The first measurement uses the uniform background $A\,d\lambda$ and counts all physical electrons in the compact support of the test. The second still takes the difference of two finite sums over positions. In energy units of $g$, we require
$$
 \langle H_2(\tau)\rangle-\mathcal E_2(\tau)=o(\tau^{1/3}).
$$
The [analysis of position measurements in the filled-band vacuum and planar fluctuations](../../supplementary/Quantum-Hall-ferromagnets/复核/满带真空的位置测量与平面涨落.md) constructs the locally finite point process for the first measurement and embeds the given planar state and both position statistics into successively larger spheres. For each term of the sequence, fixing the planar state and the desired approximation accuracy allows us to keep the maximizer near the north pole of the sphere with high probability. The shortest-arc rule of Section 8.4.3 then allows the original planar coordinate axes to be retained in the limit. The proof uses only statistics in bounded position windows and a sphere chosen separately for each term. It makes no assumption that the infinite filled-band vacuum contains finitely many physical electrons.

### 8.6 Recovery of the total charge with smooth windows

The two covariance functionals differ on the diagonal by
$$
 \operatorname{Var}\mathcal G^{\rm eh}(f)-\operatorname{Var}\mathcal G^{\rm el}(f)
 =\frac1{4\pi}\int (2n_*-1)|\nabla f|^2d^2z .
$$
If the gradient is nonzero only inside radius $s$, the second measurement has the larger limiting variance. If it is nonzero only outside radius $s$, the first has the larger variance. Here we assume that the test function is not identically zero.

For either measurement, one can recover the total charge using expanding smooth windows. Take a smooth function $\chi:\mathbb R\to[0,1]$ equal to one for $t\le0$ and zero for $t\ge1$. Set $f_R(z)=\chi(\log(|z|/R)/\log R)$ for $R>1$ and extend it by one at the origin. Here the subscript $R$ denotes a radius. The function equals one inside radius $R$ and vanishes outside radius $R^2$. Direct calculation gives
$$
 \int|\nabla f_R|^2d^2z
 =\frac{2\pi}{\log R}\int_0^1|\chi'(t)|^2dt .
$$
For the electron–hole measurement we also have $n_*(z)\le s^4/R^4$ on the support of the gradient. Both limiting variances therefore tend to zero, while the mean tends to two by dominated convergence in the integral defining it. Thus for any $\epsilon>0$,
$$
 \lim_{R\to\infty}\limsup_{\text{weak splitting limit}}
      \mathbb P\{|\Xi(f_R)-2|>\epsilon\}=0 .
$$
Here $\Xi$ denotes the actual measurement in (8.1). We first take the weak splitting limit for each fixed smooth window and then expand the window. Uniform convergence over arbitrary windows varying with the flux or the splitting is unnecessary.

<a name="sec-9"></a>

## 9. Conclusions

The spin deficit of a degree-one texture accumulates over a logarithmic range of radii. At charge two, the admissible maps decay at least quadratically at infinity, so their spin deficit is integrable even when the poles are separated. The resulting separation of energy scales makes the binding energy positive at sufficiently small splitting, and the optimized double pole fixes its first correction. The exchange cost at the outer end of the single-charge tail enters at a finer order. On the plane it adds exactly $3$ to the constant in the normalized cube of the energy correction compared with retaining only the core self-energy and the optimized Zeeman integral.

The charge-two profile has different signatures at different measurement scales. The two rescaled carrier distributions concentrate about a common center, while their unscaled difference has Gaussian fluctuations for smooth local probes. The annular mean survives both position protocols. The variance vanishes for the expanding smooth windows considered here when the weak-splitting limit is taken first.

These results determine neither an exact many-electron wave function at finite splitting nor the splitting at which pairing ceases. At higher charge the variational problem also distinguishes shape from binding. For $k\ge4$ the single radial map $z^{-k}$ is suboptimal, but the comparison with separated textures leaves open whether $\mathfrak e_4=2\mathfrak e_2$.
