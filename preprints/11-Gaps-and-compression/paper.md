# The Moore–Read gap and compression energy in the lowest Landau level on closed surfaces

**Abstract.** We study contact interactions in the lowest Landau level on closed surfaces that become locally flat on the magnetic length scale as the magnetic field converges smoothly and uniformly to one. We transfer Seidel and Tang’s planar matrix inequalities for the fermionic Moore–Read Hamiltonian to these surfaces. In units where a compact planar triple has energy one, the positive spectrum is bounded below by $0.021973974496$ for both the contact form and the sum of three-body projections, uniformly in particle number and flat unitary twist. The estimate on the squared Hamiltonian retains the contribution of widely separated contacts. Let $N_*$ be the largest electron number admitting a zero mode. Local removal of electrons and a variational construction for adding them bound the ground energy at $N=N_*+m$ between $8\times10^{-12}m$ and $(6+o(1))m$ for every allowed $m\ge0$. For bosonic and fermionic Laughlin and Read–Rezayi contact models with bounded, uniformly positive one-particle weights, an independent argument gives a positive lower bound on the energy per flux quantum at any fixed excess filling above $k/(kM+2)$. It uses local orbital occupations and requires no spectral gap.

<a name="sec-1"></a>

## 1. Introduction

On a large flat torus with an even number $L$ of flux quanta, the fermionic Moore–Read interaction admits zero-energy states up to $N=L/2$ electrons. At half filling, one can ask how much energy it costs to excite the system out of the zero-mode space. At fixed flux, one can instead add one electron, or add a number proportional to $L$, and ask for the least possible total energy. Excluding further zero modes at finite size gives no quantitative answer to any of these questions in the thermodynamic limit.

The local constraint comes from antisymmetry. At a triple coincidence the holomorphic wave function contains the product of the three pair differences as a factor. The Moore–Read interaction measures the squared amplitude of this leading cubic term. In units where the most compact three-electron state on the plane has energy one, Seidel and Tang proved a planar positive-spectrum bound $c_0=0.021973974496$. On the round sphere they obtained a uniform positive gap and a lower limit of at least $c_0$ as the flux tends to infinity. We use their finite planar matrix inequalities to obtain the same bound on closed surfaces whose geometry and magnetic field approach the unit-field plane uniformly on each fixed disk. This includes flat tori of unbounded aspect ratio provided their shortest period diverges.

The main difficulty in transferring a spectral estimate is that local convergence of the interaction kernels gives no lower bound on the energy of a state nearly annihilated by every contact. We expand the square of the Hamiltonian according to the overlap of two triples and control the errors relative to the expectation of the Hamiltonian itself. In the term involving six distinct electrons, we keep a positive operator that measures the contribution from separated contacts. Dropping this term gives the spectral bound. Retaining it allows us to compare energies at different particle numbers.

Let $N_*$ be the largest electron number admitting a zero mode on a given surface. Starting from a ground state at $N>N_*$, we remove a triple at a contact and attenuate the nearby orbitals. The energy remaining far from the contact enters the comparison with coefficient one, so the decrease in mean energy is bounded below by a positive constant even for a large initial energy. Controlling the electron loss in the same operation gives a lower bound linear in $(N-N_*)_+$. A variational construction starting from a zero mode at $N_*$ gives the upper bound, whose coefficient $6$ is optimal if the estimate extends to full occupancy. The exact value of $N_*$ incorporates the genus and a parity correction on the sphere.

At a fixed excess filling one can obtain an extensive lower bound by a different argument. In the Laughlin and Read–Rezayi families, a zero mode has a pair factor of order $M$ and the symmetric quotient vanishes when $k+1$ particles coincide. The corresponding threshold is $\nu_0=k/(kM+2)$, with $(k,M)=(2,1)$ for the fermionic Moore–Read constraint. Following the finite orbital window method of Liang and Yao, we turn these orders of vanishing into a bound on local occupations, with an error controlled by the nearby contact energy. A moment estimate treats unbounded bosonic occupations. Averaging the local projections in operator norm allows the one-particle inner product to carry a measurable weight bounded above and away from zero.

The resulting inequality controls the particle density on large regions as well as the total particle number. For each fixed $\delta>0$, it bounds the energy per flux quantum away from zero when $N/L\ge\nu_0+\delta$. A single added particle changes the filling by $1/L$, a scale at which this argument does not control the constants.

<a name="sec-2"></a>

## 2. The positive spectrum of the Moore–Read interaction

For three spin-polarized electrons the antisymmetric polynomial of least relative degree is proportional to $\prod_{i<j}(z_j-z_i)$. We normalize the contact that extracts its coefficient so that a planar triple in this relative state has energy one. The three-body contact form and the orthogonal projection onto the penalized subspace then agree on the plane. On a curved surface their comparison requires a uniform estimate on the contact map.

Write $g$ for the bottom of the strictly positive spectrum. For either many-electron operator in a unit field, the bound on flat tori with diverging shortest period and on dilations of any fixed smooth closed surface is
$$
 \liminf g\ \ge\ 0.021973974496 .
$$
The bound is uniform in particle number and twist angles. The argument below also covers general sequences of locally flattening surfaces. A change of metric will give the corresponding energy scale for nonuniform fields that vary slowly on the magnetic length scale.

[Seidel and Tang](https://doi.org/10.5281/zenodo.25621111) proved the planar bound. In their [spherical estimate](https://github.com/aseidelusa/fermionic-moore-read-gap/blob/v0.2/sphere/Moore-Read-Spherical-Gap.tex#L61-L74) the explicit coefficient of the Hamiltonian at finite flux $L$ is $c_0-10^{19}/L$. This gives a lower limit of at least $c_0$ uniformly in particle number. We use their planar finite-matrix inequalities as external inputs. To verify their hypotheses without global symmetries, we compare local holomorphic projection kernels, drawing on [Goel’s analysis of the two-body Laughlin operator](https://hexagonmath.org/pdf/2612.06458v1#page=5).

### 2.1 Contact map and uniform spectral bound

Let $X$ be a smooth closed oriented surface with the complex structure determined by its metric and orientation. In a local holomorphic coordinate and a holomorphic frame $e$ of the line bundle $\mathcal L$, write
$$
 ds^2=\rho |dz|^2,\qquad d\mu=\rho\,d^2z/\pi,\qquad
 |e|^2=e^{-\phi},\qquad \phi_{z\bar z}=b\rho,\qquad |dz|_K^2=\rho^{-1}.
$$
Here $K$ is the canonical bundle. The number of magnetic flux quanta is $\deg\mathcal L=\int_X b\,d\mu$. For a uniform field we take $b=1$. In this convention the holomorphic coefficient of a one-electron state on the plane carries the weight $e^{-|z|^2}$, and one coordinate unit equals $\sqrt2$ conventional magnetic lengths. Each surface may carry an arbitrary flat unitary twist.

The one-electron space $U=H^0(X,\mathcal L)$ and the three-electron center-of-mass space $V=H^0(X,\mathcal L^3\otimes K^3)$ have inner products defined using $d\mu,3d\mu$, respectively. Define $T:\bigwedge^3U\to V$ by
$$
 T((f_1e)\wedge(f_2e)\wedge(f_3e))
 =\det\left(\frac{f_j^{(i)}(z)}{\sqrt{i!}}\right)_{0\le i\le2,\ 1\le j\le3}\,e^3(dz)^3 .
 \tag{2.1}
$$
A change of coordinate or frame acts on the rows by a triangular transformation. The target frame cancels the product of its diagonal entries. Up to a fixed normalization, the determinant extracts the leading coefficient of $\prod_{i<j}(z_j-z_i)$ in the wave function. See [Section 4 of the local holomorphic kernel analysis](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md) for the normalization.

For $0\le N\le\dim U$, let
$$
 H_N=(T^*T)^{[N]},\qquad
 \Pi_N=(P_{(\ker T)^\perp})^{[N]}
 \quad\text{act on }\bigwedge^N U .
$$
The superscript denotes summation over all unordered triples, as defined in [Exterior products and lifts](../../supplementary/Three-body-gaps/复核/三体平方和两种交换核.md). Set $g(A)=\min(\operatorname{spec}A\setminus\{0\})$, with the minimum of the empty set taken to be $+\infty$.

**Hypotheses on the surfaces.** For every fixed $R$, eventually every point of every surface in the sequence admits a centered, embedded holomorphic chart containing the disk of radius $R$, with $\rho(0)=1$. On each fixed disk, $\rho\to1$ uniformly with derivatives of every fixed order. Initially we assume that $b\to1$ and that its derivatives of each fixed positive order tend uniformly to zero. All convergence is uniform in the center. [Section 1 of the local geometry analysis](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md) verifies these hypotheses for the flat tori and dilated surfaces specified above and proves the required bounds on the volumes of balls. No additional assumption on the growth rate of the total area or upper bound on the genus is needed.

**Theorem 2.1.** Under these hypotheses, set $c_0=0.021973974496$. On all sufficiently late surfaces in the sequence, simultaneously for every $N$ and every twist, we have
$$
 \boxed{H_N^2\succeq c_0 H_N+D_{\rm far},\qquad D_{\rm far}\succeq0.}
 \tag{2.2}
$$
Moreover,
$$
 \ker H_N=\ker\Pi_N,\qquad
 \min\{g(H_N),g(\Pi_N)\}\ge c_0 .
 \tag{2.3}
$$
We define $D_{\rm far}$ below. Its positivity suffices for (2.3), whereas its size will be essential for the compression bound. In particular, one may use the simpler constant $1/50$ in (2.2) and (2.3). The hypotheses give no explicit minimum size. In a sector with no zero modes, (2.3) bounds the ground energy from below. In a sector containing zero modes, it applies to their entire orthogonal complement, including states with the same quantum numbers as a zero mode.

### 2.2 Overlapping triples and the contribution of distant contacts

Suppress the subscript $N$. Each application of the contact map extracts a triple and records its center of mass in $V$. We call this degree of freedom a marker. With $t=T^*$, define
$$
 \begin{aligned}
 W_r(v\otimes z)&=t v\wedge z,\qquad
  E_r(B)=(W_r B W_r^*)^{[N]},\quad z\in\bigwedge^rU,\\
 \mathcal W(v\otimes w)&=t v\wedge t w,\qquad
  \mathcal D(B)=(\mathcal W B\mathcal W^*)^{[N]} .
 \end{aligned}
$$
For two markers we use the ordinary tensor product $V\otimes V$. The [three-body square identity (3)](../../supplementary/Three-body-gaps/复核/三体平方和两种交换核.md) gives the exact decomposition
$$
 H^2=E_0(t^*t)+E_1(C_1)+E_2(C_2)+\mathcal D(I).
 \tag{2.4}
$$
The four terms correspond, in order, to unions of two triples containing three, four, five, and six electrons. We have $C_r=(-1)^r3(t^*\otimes I)\sigma_r(t\otimes I)$, where $\sigma_r$ swaps the last $r$ electrons of the compact triple with the $r$ external electrons in the ordinary tensor product, for $r=1,2$. The last term includes both orderings. Equation (2.4) does not require $T^*T$ itself to be a projection.

At each point choose the coordinates and frames of [Lemma 1 on local holomorphic kernels](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). The map $\iota_x$ replaces each normalized planar monomial by the vector representing the corresponding Taylor coefficient. We denote these vectors by $u_j(x)$ for an electron and $v_a(x)$ for a marker. An orthogonal transformation splits the oscillators of two planar markers into a common center of mass and a relative coordinate. Let $P$ project onto the center-of-mass vacuum with relative degrees $0,\ldots,33$. Set
$$
 P_X=6\int_X\iota_xP\iota_x^*d\mu(x),\qquad
 P_X'=\frac{P_X}{\max(1,\|P_X\|)},\qquad
 D_{\rm far}=\mathcal D(I-P_X').
 \tag{2.5}
$$
Exchanging the two markers changes the sign of $\mathcal W$, so only odd relative degrees contribute. The operator $D_{\rm far}$ is positive semidefinite. The local wave functions determine the distinction between near and far. In the planar limit the far term retains relative degrees at least 35. On a general surface we neither require exact conservation of relative angular momentum nor impose a hard distance cutoff. The choice of local charts may affect $P_X$.

### 2.3 Relative error bounds in the surface limit

Consider an arbitrary sequence of surfaces, twists, particle numbers $N$, and unit vectors $\psi$ with $h=\langle H\rangle_\psi>0$. To prove (2.2) we study the quotient
$$
 q_X=\frac{\langle H^2-D_{\rm far}\rangle_\psi}{h}
$$
along a common subsequence. Since $N$ may diverge and $h$ may approach zero arbitrarily fast, all approximation errors in the numerator must be $o(h)$.

**Step 1. Bound the errors by a vanishing fraction of the contact energy.** [Lemmas 2–4 on the holomorphic projection kernel](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md) give the local planar limit at every fixed derivative order, exponential decay, and $\|TT^*-I\|=o(1)$. Hence the expectation of the first term of (2.4), divided by $h$, tends to one. Crucially, we have the exact identities
$$
 3\int_X\|c(t v_0(x))\psi\|^2d\mu(x)=h,\qquad
 t v_0(x)=u_0(x)\wedge u_1(x)\wedge u_2(x).
$$
Here $c$ is the adjoint of exterior multiplication. Insert the resolution used in the first identity on both sides of $E_r$. Each of the $r$ additional one-electron annihilation operators has uniformly bounded norm. The [marker kernel estimate (1)](../../supplementary/Three-body-gaps/复核/三电子标记与中心迹.md) thus converts integral errors in the operator kernel into errors of order $o(h)$, with no factor of the particle number. Both exchange kernels satisfy the connectivity hypothesis of this estimate.

**Step 2. Extract a common family of occupation matrices.** Orthogonally separate the center of mass of the marker and electron system, whose total mass is $3+r$. For a finite polynomial matrix, replace all factors at the same point and integrate against $(3+r)d\mu$. In the planar limit this operation is exactly the partial trace over the center of mass followed by tensoring with the identity on that factor. Averaging over rotations of the coordinate axes separates the relative degrees. By the [center-of-mass trace formulas (7)–(9)](../../supplementary/Three-body-gaps/复核/三电子标记与中心迹.md), along a common subsequence, positive semidefinite matrices $Y_{r,n}$ represent the limiting expectations on the relative-degree blocks after removal of the common center of mass. Write $s_p=Y_{1,p}$ and $Y_n=Y_{2,n}$. Then
$$
 s_p\le4(p+1)/3,\qquad\operatorname{tr}Y_n\le5(n+1)^2/12 .
$$
The relative-coordinate matrices for single and double exchange on the plane are $-k_p,K_n$, respectively, and their norms decay exponentially. [Section 3 of the marker kernel analysis](../../supplementary/Three-body-gaps/复核/三电子标记与中心迹.md) first fixes a cutoff and then removes it in the integral norm of the planar kernel to obtain both full exchange series. Convergence at each fixed degree alone would not justify interchanging the infinite sum and the limit along the surfaces.

**Step 3. Treat two contacts on disjoint triples.** After subtracting $D_{\rm far}$ from (2.4), the only term still to be estimated is $\mathcal D(P_X')$. The [two-marker calculation (12)–(14)](../../supplementary/Three-body-gaps/复核/三电子标记与中心迹.md) proves $\|P_X\|\le1+o(1)$ and expresses $\mathcal D(P_X)$ exactly as an average of $E_3$ applied to a finite matrix. Thus $\langle\mathcal D(P_X)\rangle/h$ has a finite limit $d_{\rm near}$, and replacing the argument by $P_X'$ gives the same limit. We obtain
$$
 q=\lim q_X=1-\sum_{p\ge0}k_p s_p+
           \sum_{n\ge7}\operatorname{tr}(K_nY_n)+d_{\rm near}.
 \tag{2.6}
$$
Existence of this limit does not require boundedness of $\langle\mathcal D(I)\rangle/h$.

### 2.4 Transfer of the planar matrix inequalities

Parts A, B, and C of the [finite planar certificate](../../supplementary/Three-body-gaps/复核/平面有限证书的输入与定价.md) specify the inputs from Seidel and Tang. Part A gives a positive operator on eighteen orbitals and the center-of-mass partial traces of three electronic matrices. Parts B and C give matrix inequalities in the relative degrees and rational coefficients. The exchange terms, the near contribution and the positivity tests must all refer to the same limiting matrices in (2.6). We give the three steps of this identification, with the detailed [positivity and creation-operator calculations on surfaces](../../supplementary/Three-body-gaps/复核/有限正性与产生算符的曲面检验.md).

1. **Positivity on eighteen orbitals.** Directly replacing each orbital by $u_j(x)$ can give nonorthogonal vectors. First multiply the replacement map by $1+o(1)$ to make it a contraction, then dilate it to an isometry and compress to the vacuum of the auxiliary modes. This gives exactly the positive operator obtained by replacing each leg of the normally ordered operator. Each term contains a three-electron contact on both the creation and annihilation sides, so undoing the rescaling incurs an integrated error of at most $o(h)$. This step uses the exact higher-order expansion in [equation (13) for the local holomorphic kernel](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). In the center-of-mass trace, the extra columns of the finite window cancel the boundary commutator terms. The remaining Ward commutators have zero trace separately at each particle order. By [compatibility of the electron and marker center-of-mass traces](../../supplementary/Three-body-gaps/复核/三电子标记与中心迹.md), we obtain
   $$
   q\ge\gamma-d+\sum_{p=0}^{32}v_p s_p-\sum_{p\ge33}k_p s_p+
                    \sum_{n\ge35}\operatorname{tr}(K_nY_n).
   \tag{2.7}
   $$
   Here $\gamma,d,v_p$ are fixed numbers from the finite certificate. The six-body matrix in the positive operator already accounts for $d_{\rm near}$.

2. **One-electron creation test.** We apply the nonnegativity of the squared norm after creating one electron in a state with a marker. Replacing the inner products in the anticommutation relations by Kronecker deltas incurs an integrated error of only $o(h)$. Applying this test first to the marker of mass three and then to the marker of mass four obtained by extracting one electron gives [equation (10) of the tests on surfaces](../../supplementary/Three-body-gaps/复核/有限正性与产生算符的曲面检验.md). The [lemma on infinite occupation sequences](../../supplementary/Three-body-gaps/复核/无限占据列的单电子容量.md) implies (2a)–(2c) of Section 4 of the finite certificate. The lemma allows the sum of the occupations to diverge and retains every term of the signed polynomial part.

3. **Cross terms between different orders of extraction.** Apply the positive semidefinite matrix test to each family of creation operators in the finite certificate, using the same matrices $Y_n$ throughout. Extracting two electrons in succession and extracting an unordered pair in one step give amplitudes differing by a factor of $\sqrt2$. The off-diagonal terms must also be multiplied by two. The total coefficient is therefore $(4/3)(3/5)\cdot2=8/5$, giving (3) of the finite certificate. All the required zeros and support restrictions in the lemma follow from the minimum degrees of antisymmetric polynomials in four and five electron coordinates and the absence of a translation-invariant symmetric factor of degree one for four electrons.

We may now set the two parameters in Section 4 of the finite certificate to $(q,0)$. Bounding the exchange tails by geometric series alone gives $q>0.0219716$. With [local two-electron wave packets](../../supplementary/Three-body-gaps/复核/两电子波包与尾项.md), we first truncate each electron separately and retain only complete degree blocks. This recovers the refined tail bound of the planar certificate at levels 77 through 120 and yields
$$
 q>0.021973974496234 .
$$

Choose any $c_1$ strictly between $c_0$ and the right-hand side above. Suppose that infinitely many surfaces in the sequence violate the stronger version of (2.2) with $c_1$ in place of $c_0$ for some choice of twist, particle number, and state. Since all marker annihilation operators annihilate the state when $h=0$, we can take $h>0$ and $q_X<c_1$. Applying the subsequence argument above gives a subsequential limit contradicting the preceding bound. Thus the stronger inequality eventually holds.

Dropping the nonnegative term and applying the spectral theorem gives $g(H_N)\ge c_1$. Since $\|TT^*-I\|=o(1)$, the eigenvalues of $T^*T$ on the orthogonal complement of its three-body kernel lie in $[1-\varepsilon_X,1+\varepsilon_X]$, where $\varepsilon_X\to0$. Lifting preserves the inequalities
$$
 (1-\varepsilon_X)\Pi_N\preceq H_N\preceq(1+\varepsilon_X)\Pi_N .
$$
The two operators have the same kernel. On its orthogonal complement we eventually have $g(\Pi_N)\ge c_1/(1+\varepsilon_X)\ge c_0$. This proves the theorem. $\square$

### 2.5 Slowly varying nonuniform magnetic fields

**Theorem 2.2.** Retain the local geometric hypotheses of Section 2.1. Suppose that $0<b_-\le b\le b_+<\infty$ and that the covariant derivatives of the field in the physical metric tend uniformly to zero at each fixed positive order. The field $b$ itself need not converge to a constant. With $b_{\min}=\min_X b$, we eventually have
$$
 g(\Pi_N)\ge c_0,\qquad g(H_N)\ge b_{\min}^{\,5}c_0 .
 \tag{2.8}
$$
In particular, the theorem applies when all lengths on a fixed smooth closed surface are scaled up with any fixed smooth positive field profile, along a sequence of scales giving integral flux.

**Proof.** Keeping the same complex structure and holomorphic line bundle, change the metrics to
$$
 d\widetilde s^2=b\,ds^2,\qquad
 |\cdot|_{\widetilde{\mathcal L}}^2=b^{-1}|\cdot|_{\mathcal L}^2 .
$$
The area element acquires a factor of $b$, so the one-electron Hilbert space and all its exterior powers remain exactly the same. Multiply the centered chart coordinate by $\sqrt{b(x)}$. The positive lower and upper bounds and the derivative hypotheses ensure that the new local metric satisfies the conditions of Section 2.1. The new magnetic field is
$$
 \widetilde b=1+\frac{\partial_z\partial_{\bar z}\log b}{b\rho},
$$
which satisfies the hypotheses of Theorem 2.1. The holomorphic map in (2.1) is unchanged, hence $\widetilde\Pi_N=\Pi_N$. In the integrand of the target inner product, the three copies of the line bundle, the three copies of the canonical bundle, and the area element contribute factors of $b^{-3},b^{-3},b$, respectively, for a net factor of $b^{-5}$. Thus
$$
 b_{\min}^5\widetilde H_N\preceq H_N
                \preceq(\max_X b)^5\widetilde H_N .
$$
The two operators have the same kernel. Applying Theorem 2.1 on its orthogonal complement gives (2.8). $\square$

If a measurable weight $\omega$ multiplies the contact energy density and $0<\omega_-\le\omega\le\omega_+<\infty$, the same comparison gives the lower bound $\omega_- b_{\min}^5 c_0$. The weight leaves the zero modes unchanged. These arguments do not cover general two-body perturbations that change the kernel, regions with boundary, or thin tori whose shortest period stays bounded.

<a name="sec-3"></a>

## 3. Compression above the largest zero-mode sector

For $b\to1$, the spectral estimate gives the same lower bound $c_0$ in every sector without zero modes, whether the excess is one electron or a macroscopic fraction of the system. To obtain a bound that grows with the excess, we return to $D_{\rm far}$. We convert its definition in terms of the relative degree of two triple centers into an estimate involving their intrinsic distance. The energy far from a contact then allows us to compare a state with states containing fewer electrons.

### 3.1 The zero-mode threshold and the energy bounds

Keep the [three-body operators and energy units defined above](#sec-2). Take $X$ connected, of genus $g$ and flux $L=\deg\mathcal L$, and put $D=\dim U$. Let $H$ and $\Pi$ denote the direct sums of $H_N$ and $\Pi_N$ on fermionic Fock space, and let $\mathcal N$ be the number operator. We allow arbitrary flat unitary twists. The common zero-mode threshold and the excess electron number $k$ are defined by
$$
 E_B(N)=\min\operatorname{spec}(B|_{\wedge^N U}),\quad
 N_*=\max\{N:E_H(N)=0\},\quad k=(N-N_*)_+ .
$$

**Theorem 3.1.** Suppose that the magnetic field satisfies $b\to1$ and the surface becomes locally flat on the scale of the magnetic length. There is an absolute constant $\alpha>0$ such that, sufficiently far along any such sequence, the following bounds hold simultaneously for all twists and $0\le N\le D$,
$$
 \boxed{\alpha k\le E_B(N)\le(6+o(1))k,\qquad B=H,\Pi .} \tag{3.1}
$$
The error in the upper bound tends to zero uniformly, and the coefficient $6$ is optimal for a bound valid up to full occupancy. Set $M=\lfloor (L-3(g-1))/2\rfloor$. Then
$$
 N_*=\begin{cases}
 M-1,&g=0,\quad L\equiv3\pmod4,\\
 M,&\text{otherwise}.
 \end{cases} \tag{3.2}
$$
For a slowly varying positive magnetic field bounded uniformly above and away from zero, with physical derivatives of every positive order tending to zero, both bounds for $\Pi$ remain unchanged. For $H$, multiply the lower bound by $\min_X(b)^5$ and the upper bound by $\int_X b^6d\mu/\int_X b\,d\mu$. Here $d\mu$ is the physical area element divided by $\pi$.

The [zero-mode count and variational upper bound](../../supplementary/Three-body-compression/复核/最大零能粒子数与逐人上界.md) give (3.2) and all the upper estimates. To see the origin of the coefficient $6$, begin with a zero mode at $N_*$. At each particle number $n<D$, sum the density matrices obtained by creating an electron in each member of an orthonormal basis and divide by $D-n$. A local contact projects, up to a scalar, onto full occupation of a three-dimensional one-particle subspace. Adding one electron can complete this occupation only if exactly two of the three modes were occupied. The mean contact energies $h_n$ therefore obey $h_{n+1}\le h_n+(W-h_n)/(D-n)$, with $W=E_H(D)$. Iteration gives $h_N\le W(N-N_*)/(D-N_*)$ for $N\ge N_*$. For $b\to1$, the kernel estimates give $W=(3+o(1))L$, while $D-N_*=L/2+o(L)$. Comparison of $H$ and $\Pi$ transfers the coefficient to the projection model.

The lower bound uses only the definition of $N_*$. Equation (3.1) bounds the total compression energy. It neither bounds every successive energy difference from below by $\alpha$ nor determines the limiting slope at vanishing excess filling.

#### Corollary. A particle-number plateau

Suppose $b\to1$, and let $\eta$ be the chemical potential. If $0<\eta<\alpha$, the ground space of $B-\eta\mathcal N$ on the full fermionic Fock space with variable particle number is exactly the $N_*$-particle zero-mode space. The spectral gap above it is at least
$$
 \min\{\eta,\ \alpha-\eta,\ c_0\},\qquad c_0=0.021973974496.
$$
The three terms follow from the cases $N<N_*$, $N>N_*$, and $N=N_*$, respectively, using the [three-body spectral gap](#sec-2) in the last case. For example, on a torus with even flux, the particle number is fixed at $L/2$ throughout the interval.

### 3.2 Retaining the energy far from a contact

First take $b\to1$ and work with $H$. In this construction $P$ denotes the one-electron orthogonal projection from $L^2(X,\mathcal L)$ onto $U$. As before, $c(u)$ is the adjoint of left exterior multiplication by $u$, and $u_j(z)$ represents the normalized holomorphic Taylor coefficient of degree $j$. With $d\nu=3d\mu$, define
$$
 A_z=c(u_2(z))c(u_1(z))c(u_0(z)),\qquad
 H=\int_X A_z^* A_z\,d\nu(z),\qquad
 H_{\rm out}(x,R)=\int_{d(x,z)\ge R} A_z^*A_z\,d\nu(z).
$$
Here $d$ is the surface distance. By [Lemmas 1–4 on local holomorphic kernels](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md), there are absolute constants $C,\beta>0$ such that
$$
 \|u_j(z)\|\le C,\qquad |u_j(z)(y)|_{\mathcal L}\le C e^{-\beta d(z,y)} .
 \tag{3.3}
$$
Below, $C$ may change from line to line. For every fixed $\sigma>0$, the bound $\sup_z\int e^{-\sigma d(z,y)}d\mu(y)\le C_\sigma$ holds eventually. For any fixed $S\ge1$, sufficiently far along the sequence we also have $\mu(B(x,r))\le 2r^2$ for $r\le 4S$. These volume bounds are established in the same reference.

Recall that the [square estimate](#sec-2) obtained from the [planar certificate of Seidel and Tang](https://doi.org/10.5281/zenodo.25621111) retains $D_{\rm far}=\mathcal D(I-P'_X)$. For the [comparison with intrinsic distance](../../supplementary/Three-body-compression/复核/从双标记到真实距离.md), represent the two markers by their positions. The expectation of $D_{\rm far}$ is the squared norm of the amplitude $A_yA_x\psi$ minus the quadratic form of the positive contraction representing $P'_X$ on this amplitude. After restricting the amplitude to $d(x,y)<R$, the subtracted form is bounded by the squared norm of the restriction. The discarded terms in its kernel have separation at least $R$ on at least one side, so their total contribution is bounded in magnitude by $C e^{-\beta'R}\langle H\rangle_\psi$ for some $\beta'>0$. Thus for each $\epsilon>0$ we can fix $R\ge1$ such that
$$
 H^2\succeq(c_0-\epsilon)H+
 \int_X A_x^* H_{\rm out}(x,R) A_x\,d\nu(x). \tag{3.4}
$$
The coefficient one in front of the integral is crucial. After removing a triple, we will estimate the remaining energy by the distant contribution plus a small error. A bound of the form $(1+\epsilon)H^2-cH$ on the integrated remaining energy would no longer guarantee an energy decrease at high energies.

[Section 7 of OpenAI’s two-body proof on the sphere](https://github.com/openai/math/blob/main/preprints/Uniform-Stability-of-the-Spherical-Laughlin-Gap-October-5-2026/build/sections/07-energy.tex) proposed removing particles at a contact and then partially emptying nearby orbitals. To implement this step without rotational symmetry, we use a logarithmic cutoff in position space followed by holomorphic projection. We will control the projection error while keeping the coefficient of $H_{\rm out}$ equal to one.

### 3.3 Local particle removal with a logarithmic cutoff

**Lemma 3.2.** Fix $R\ge1$ and $\epsilon>0$. There is an integer $K$ independent of the size of the surface such that, sufficiently far along the sequence, each $x$ admits a completely positive trace-preserving map $\Phi_x$ that sends an $n$-particle state to a state supported in particle-number sectors from $\max(0,n-K)$ through $n$ and satisfies
$$
 \Phi_x^*(H)\preceq H_{\rm out}(x,R)+\epsilon I .
 \tag{3.5}
$$
These maps are measurable in $x$.

**Proof.** The symbol $T$ will now denote a one-electron contraction for the removal operation. Fix $S\ge eR$, let $\ell=\log(S/R)$, and write $r=d(x,z)$. Set
$$
 h(z)=
 \begin{cases}1,&r\le R,\\
 \log(S/r)/\ell,&R<r<S,\\
 0,&r\ge S ,
 \end{cases}
 \qquad f=1-h^2,\qquad T=P f P\big|_U .
$$
Then $0\preceq T\preceq I$. Map $u\in U$ isometrically to $(Tu,\sqrt{I-T^2}\,u)$ in $U\oplus U$. Take the exterior power in each particle-number sector and trace out the second copy to obtain a channel $\Phi_T$. Here we identify the Fock space of the direct sum with the tensor product of the two Fock spaces, placing the first copy first. Intertwining an annihilation operator on the first copy with the isometric embedding replaces its vector by $Tu$. Thus for
$$
 A'_z=c(Tu_2(z))c(Tu_1(z))c(Tu_0(z))
$$
we have the exact identity $\Phi_T^*(A_z^* A_z)=(A'_z)^*A'_z$. One can also obtain this identity by contracting decomposable exterior products term by term and then taking squared norms.

#### 3.3.1 Projection error

Write $D_z(y)=d(z,y)$ and define
$$
 a(z)^2=\int_X e^{-\beta D_z(y)}|h(y)-h(z)|^2\,d\mu(y),\qquad
 b_4(z)^2=\int_X e^{-\beta D_z(y)}|h(y)-h(z)|^4\,d\mu(y).
$$
Combining (3.3) and $\|P\|\le1$ with the identity $h(y)^2-h(z)^2=2h(z)(h(y)-h(z))+(h(y)-h(z))^2$ gives
$$
 \|(T-f(z))u_j(z)\|\le C(h(z)a(z)+b_4(z)).
$$
Replacing the three factors one at a time and using $\|c(u)\|\le\|u\|$ gives
$$
 A'_z=f(z)^3 A_z+E_z,\qquad
 \|E_z\|\le C(h(z)a(z)+b_4(z)).
$$

For $r\ge R$, we have $1-f^6\ge h^2$. Expand $\|A'_z\xi\|^2$ and absorb the cross term involving $h a$ into $h^2\|A_z\xi\|^2+C a^2\|\xi\|^2$. For the cross term involving $b_4$, use $\|A_z\|\le C$ directly. Also, $b_4$ is uniformly bounded. For $r<R$, we have $f=0$, leaving only the squared error. Together the two cases give
$$
 (A'_z)^* A'_z\preceq
 \mathbf1_{\{r\ge R\}} A_z^*A_z+C(a(z)^2+b_4(z))I .
 \tag{3.6}
$$
Using the operator norm directly for the $h a$ term as well would introduce the absolute value of a first derivative into the integral, precluding the estimate below.

#### 3.3.2 Integrating the error

Let $s=d(x,y)$ and $D'=D_z(y)$. Clamping the argument of the logarithm to the interval $[R,S]$ and using $|s-r|\le D'$ gives
$$
 |h(y)-h(z)|\le\frac{D'}{\ell\max(R,\min(r,s))}
 \le\frac{2D'(1+D')}{\ell(R+r)} .
$$
The last step uses $R\ge1$. The exponential kernel has uniformly bounded moments of every fixed order, so
$$
 a(z)^2+b_4(z)\le \frac{C}{\ell^2(R+r)^2}.
$$
When $r>2S$, a nonzero difference also requires $D'\ge r/2$, so we may multiply the right-hand side by an additional factor $C e^{-\beta r/8}$. Divide the region $r\le2S$ into the inner disk $r\le R$ and successive annuli with doubling radii. By the volume bound given above, the integral over each region is at most $C/\ell^2$, and there are at most $C(1+\ell)$ regions. Use the exponential integral bound on the exterior. Thus
$$
 \int_X(a^2+b_4)d\nu\le C/\ell . \tag{3.7}
$$
First fix $S$ so that the integrated error in (3.6) is at most $\epsilon/2$, then take the surface sufficiently large. From this point on, $S$ is independent of the surface.

#### 3.3.3 Bounding the number of particles removed in each operation

We already have $\operatorname{Tr}(I-T^2)\le 2\operatorname{Tr}(P h^2 P)\le C S^2$, which controls the mean loss. To bound the loss in each individual operation as well, set
$$
 B_x=I-T,\qquad T_\delta=I-B_x\mathbf1_{[\delta,1]}(B_x),\qquad 0<\delta<1 .
$$
Then $0\preceq T_\delta-T\preceq\delta I$, and the difference operator is $B_x$ times its spectral projection onto the small eigenvalues. Hence
$$
 \|(T_\delta-T)u_j(z)\|
 \le\min\{C\delta,\|B_x u_j(z)\|\}
 \le\min\{C\delta,C e^{-\beta (r-S)_+/2}\}.
$$
The second estimate uses $B_x=P h^2 P$, the support of $h$, and (3.3). Replacing the three factors as before bounds $\|\Phi_{T_\delta}^*(H)-\Phi_T^*(H)\|$ by an absolute constant times the integral of the right-hand side against $d\nu$. First choose a fixed large ball so that the exponential tail outside it is sufficiently small. Then choose $\delta$ small enough to control the interior, giving the required bound $\epsilon/2$.

The point evaluation kernel is uniformly bounded on the diagonal, so
$$
 \operatorname{rank}(I-T_\delta)\le\delta^{-1}\operatorname{Tr}B_x
 =\delta^{-1}\int_X h^2(z)\|u_0(z)\|^2d\mu(z)
 \le C S^2/\delta .
$$
Take $K$ to be the ceiling of the right-hand side. Only these modes can be occupied in the second copy, so Fermi statistics bound the loss in each operation. The map $\Phi_x=\Phi_{T_\delta}$ is measurable because $B_x$ depends continuously on the center, the spectral cutoff is a Borel function, and constructing the channel requires no choice of eigenbasis. This proves the lemma. $\square$

### 3.4 From energy reduction to a linear lower bound

Take $\epsilon=c_0/4$, then fix $R$ in (3.4) and $K$ in Lemma 3.2, in that order. Define a completely positive map on the full Fock space by
$$
 \mathscr J(\rho)=\int_X\Phi_x(A_x\rho A_x^*)\,d\nu(x).
$$
Equations (3.4) and (3.5) give
$$
 \mathscr J^*(I)=H,\qquad
 \mathscr J^*(H)\preceq H^2-\lambda H,\qquad \lambda=c_0/2 .
 \tag{3.8}
$$
Each operation removes at least three and at most $K+3$ particles.

Set $\alpha_H=\lambda/(K+3)$. We prove $E_H(N)\ge\alpha_H(N-N_*)_+$ by induction on $N$. For $N\le N_*$ the claim follows from positivity. For $N>N_*$, take a normalized $N$-particle ground state $\psi$ with energy $E>0$. Then
$$
 \rho'=\mathscr J(|\psi\rangle\langle\psi|)/E,\qquad
 \operatorname{Tr}\rho'=1,\qquad
 \operatorname{Tr}(\rho'H)\le E-\lambda .
$$
On the other hand, $\rho'$ is supported only in sectors with fewer particles. Applying the induction hypothesis in each sector gives
$$
 E-\lambda\ge\operatorname{Tr}(\rho'H)
 \ge\alpha_H\operatorname{Tr}(\rho'(\mathcal N-N_*)_+)
 \ge\alpha_H(N-3-K-N_*).
$$
This completes the induction. Since $H\preceq(1+o(1))\Pi$, we may take $\alpha=\alpha_H/2$ for both models. The [isometry for slowly varying fields](#sec-2) preserves $\Pi$ and the zero-mode space, while comparison of the contact forms yields the factor $\min_X(b)^5$. This proves Theorem 3.1. $\square$

**An explicit lower slope.** The logarithmic cutoff gives no useful numerical estimate of $K$. For the induction alone, it suffices to bound the mean loss, since the last line of the induction is affine in the remaining particle number. A separate [integration by parts using the contact density](../../supplementary/Three-body-compression/复核/分部积分的显式下界.md) makes this bound explicit. The first-order cross term from projecting the cutoff is a derivative of the contact density. Moving that derivative onto the cutoff bounds the extra energy by $0.007$ with mean additional loss at most $1\,810\,000\,000$ electrons. At $R=20$ the distance comparison costs at most $10^{-4}H$. Since $8.1\times10^{-12}(3+1\,810\,000\,000)<c_0-10^{-4}-0.007$, the induction gives slope $8.1\times10^{-12}$ for $H$. The comparison $H\preceq(1+o(1))\Pi$ then permits $\alpha=8\times10^{-12}$ for both models. The minimum surface size remains unspecified. The spectral bound $c_0$ itself is not an estimate of the cost per excess electron.

### 3.5 Evolution toward the zero-mode space

Return to the logarithmic cutoff, for which the loss in every operation is bounded. The map $\mathscr J$ then defines a dissipative evolution for $H$ when $b\to1$. On each sufficiently large surface let
$$
 \dot\rho_t=\mathscr J(\rho_t)-\tfrac12\{H,\rho_t\}.
$$
By (3.8), this is a trace-preserving Lindblad evolution. For any initial state, write $h(t)=\operatorname{Tr}(\rho_t H)$. Equation (3.8) and the bounds on the loss in each operation give
$$
 h(t)\le e^{-\lambda t}h(0),\qquad
 3h(t)\le-\frac{d}{dt}\operatorname{Tr}(\rho_t\mathcal N)\le (K+3)h(t).
$$
For the second inequality, first compute in each particle-number sector. Covariance of the channel under the phase rotations generated by particle number then ensures that coherences between distinct sectors make no contribution. The total mean loss is at most $h(0)/\alpha_H$.

Let $P_0$ project onto the full zero-mode space. Then $\operatorname{Tr}((I-P_0)\rho_t)\le h(t)/c_0$, and the derivative of $P_0\rho_t P_0$ is $P_0\mathscr J(\rho_t)P_0\succeq0$. The trace of this derivative is integrable in time. Positivity and Cauchy–Schwarz bound the trace norm of each off-diagonal block by $\sqrt{h(t)/c_0}$. Thus $\rho_t$ converges in trace norm to a zero-energy state. This evolution allows the particle number to decrease and does not establish that a prescribed topological state can be prepared while maintaining half filling.

<a name="sec-4"></a>

## 4. Bulk compression from local occupation bounds

For the Moore–Read interaction, resolving one excess electron required information about the square of the Hamiltonian. If the filling exceeds a prescribed threshold by a fixed amount, we can allow an error proportional to the flux, with an arbitrarily small prefactor. This change in precision makes it possible to work directly with the orders of vanishing at particle coincidences. The argument applies to Laughlin and Read–Rezayi contact interactions for both statistics, without a gap assumption or any translation symmetry of the state.

The threshold depends on the penalized channels. For example, penalizing pair relative angular momenta $1$ and $3$ gives a threshold of $1/5$. Penalizing only the lowest antisymmetric degree at a coincidence of four spin-polarized electrons gives $3/5$. Penalizing only the coincidence of four bosons gives $3/2$.

[Liang and Yao (pp. 15 and 21)](https://arxiv.org/pdf/2612.12659#page=15) introduced a finite orbital window method for fermionic contacts of minimal degree and proved related results on the uniform plane, on spheres of increasing radius, and on the plane with a periodic weight. We use their local degree constraint and triangular change of basis to address the large-torus and multichannel cases of their [Question 1 on p. 40](https://arxiv.org/pdf/2612.12659#page=40). For bosons we bound a higher moment of the occupation number by the local energy and a constant. To treat general bounded, uniformly positive weights on surfaces, we estimate the average projection onto the entire local orbital subspace in operator norm.

### 4.1 Contact channels and the filling threshold

Return to the [local geometric hypotheses for the holomorphic projection kernel](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md) with $b\to1$ and all derivatives of positive order tending uniformly to zero. We keep $d\mu$, $L=\int_X b\,d\mu$ and arbitrary flat unitary twists. We take $X$ connected, applying the estimates separately on each component otherwise. For flat tori the shortest nonzero period must diverge. We now allow a weight in the one-particle inner product,

$$
 U_w=H^0(X,\mathcal L),\qquad
 \|v\|_w^2=\int_X |v(z)|_{\mathcal L}^2 w(z)\,d\mu(z),
 \qquad 0<a\le w(z)\le A<\infty .
$$

The weight is measurable and may vary with the surface. It enters the physical particle density through the inner product, whereas all derivatives act on the holomorphic part. This freedom to change the norm is distinct from multiplying the contact energy density by a weight.

In this family $k\ge1$ and $M\ge0$ are fixed integers specifying the interaction. In particular, $k$ no longer denotes an excess particle number and $M$ no longer depends on the flux or genus. Exchange acts by $\operatorname{sgn}^M$, giving bosons for even $M$ and fermions for odd $M$.

For $s$ particles, use the standard centered holomorphic chart and frame at each $z$, with $|e_z(z)|=1$. Split the $s$ local variables orthogonally into the common center $u=(z_1+\cdots+z_s)/\sqrt s$ and $s-1$ relative variables $v$. Let $A_{s,\alpha}(z)$ denote the annihilation operator that sets $u=0$ and extracts the coefficient of $v^\alpha$. One may use the normalized monomials $v^\alpha/\sqrt{\alpha!}$. Specifically, perform this operation on the first $s$ variables of an $N$-particle wave function, multiply by $\sqrt{N!/(N-s)!}$, and retain the remaining variables. Set the result to zero for $N<s$. Switching to the convention of summing over unordered subsets changes the normalization by the fixed factor $s!$.

Let $T$ denote a cutoff in relative degree for a contact involving $s$ particles. Use the two choices

$$
 (2,M),\qquad \left(k+1,M\binom{k+1}{2}+1\right).
$$

For $(k,M)=(2,1)$ the pair rows vanish by antisymmetry and the three-body rows select the cubic term of the Moore–Read interaction. The normalization of the rows below can differ by a fixed factor from the unit energy used for the spectral bound. For the general family write $h(z)$ and $H$ for the local energy density and its integral,

$$
 h(z)=\sum_{(s,T)}\sum_{|\alpha|<T} A_{s,\alpha}(z)^* A_{s,\alpha}(z),
 \qquad H=\int_X h(z)\,d\mu(z). \tag{4.1}
$$

Rows that vanish identically by exchange symmetry may be omitted. For $k=1$, take the union of the two sets of rows. The threshold is then $M+1$, equivalent to requiring pair zeros of order $M+2$. In each group, the squared norm of the rows may be replaced by a uniformly positive definite quadratic form with measurable coefficients integrable on each surface. As shown in [A single clustering channel](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md), if the two-body terms are retained, it suffices to keep only the direction of the normalized $\Delta_{k+1}^M$ in the clustering term. The holomorphic charts above must satisfy uniform bounds at each fixed order on changes of coordinates and frames. See [Lemma 1 on local geometry](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). Different choices may yield different operators. The following result holds for each such choice.

**Theorem 4.1.** Let $\nu_0=k/(kM+2)$. For any $\epsilon>0$ there exists a constant $C_\epsilon<\infty$ such that, sufficiently far along the sequence, the following inequality holds in all particle-number sectors,

$$
 \boxed{\ \mathcal N\preceq(\nu_0+\epsilon)L I+C_\epsilon H.\ } \tag{4.2}
$$

The constant may depend on $k,M,a,A$ and the uniform lower bound on contact strengths. It is independent of the particle number, the twist angles, and the detailed form of the weight. Let $E_0(N)$ denote the lowest energy in the $N$-particle sector of this Hamiltonian. If $N/L\ge\nu_0+\delta$, taking $\epsilon=\delta/2$ gives $E_0(N)/L\ge \delta/(2C_{\delta/2})>0$. No uniform bound on $C_\epsilon$ as $\epsilon\downarrow0$ is required or obtained.

To localize (4.2), we test the density against a positive function whose logarithm varies slowly. Let $\varrho_\psi(z)d\mu(z)$ be the expected particle-number measure in a normalized state $\psi$ and set $e_\psi(z)=\langle h(z)\rangle_\psi$. There exists $\tau_\epsilon>0$ such that every test function satisfying

$$
 F>0,\qquad |\log F(x)-\log F(y)|\le\tau_\epsilon d(x,y)
$$

obeys

$$
 \boxed{\ \int_X F\varrho_\psi\,d\mu
 \le(\nu_0+\epsilon)\int_X F b\,d\mu+
 C_\epsilon\int_X F e_\psi\,d\mu .\ } \tag{4.3}
$$

In particular, we may take $F=e^{-\tau_\epsilon d(\,\cdot\,,\Omega)}$ to probe a given region. Equation (4.2) is the case $F=1$. The comparison with sums of orthogonal projections requires only (4.2). See [Pseudopotential channels and local holomorphic rows](../../supplementary/Contact-interaction-compression/复核/赝势通道与局部全纯行.md).

The constant $\nu_0$ cannot be lowered uniformly. On an unweighted flat torus take $N$ to be a multiple of $k$ and set $L=(M+2/k)N$. For $k\ge2$, the [full zero-mode theorem](../12-Zero-modes-and-transport/paper.md#sec-6) gives a nontrivial kernel. For $k=1$, take the Slater determinant of a basis of $N$ sections of any line bundle of degree $N$. Raising it to the power $M+2$ gives a nonzero state at the required flux. A prescribed magnetic line bundle admits a root of order $M+2$ because the multiplication map on degree-zero line bundles on a torus is surjective. Changing the weight leaves these vanishing conditions unchanged.

### 4.2 From orders of vanishing to local occupation constraints

A finite set of Taylor coefficients at $x$ describes the local orbitals. Orthogonalizing in order of increasing degree preserves the span of the coefficient functionals up to each degree. In the standard centered chart write the holomorphic field before orthogonalization as

$$
 \mathfrak a_x(z)=\sum_{i\ge0} a_i(x) z^i/\sqrt{i!}.
$$

If $f_\ell$ are the local coefficients of any orthonormal basis for the weighted inner product, the field is $\sum_\ell f_\ell(z)c_\ell$. Orthonormalize the representing vectors of the first $r$ Taylor functionals in increasing order of degree. Denote the corresponding annihilation operators by $d_0,\ldots,d_{r-1}$ and their number operators by $n_i=d_i^*d_i$. Set

$$
 n_r^{\rm in}=\sum_{i<r} n_i,\qquad
 J_r=\sum_{i<r} i n_i,\qquad
 Y_r=r n_r^{\rm in}-J_r . \tag{4.4}
$$

All these operators depend on $x$. The weighted count $Y_r$ gives occupation of orbital $i<r$ the weight $r-i$. A lower bound on the total degree $J_r$ therefore gives an upper bound on $Y_r$. We first show that any product of annihilation operators violating the degree bound is a linear combination of terms containing a penalized contact or one of its center derivatives.

#### Lemma 4.2. Penalized rows generate the monomials of low total degree

Set

$$
 D(n)=M\binom n2+2\sum_{i=0}^{n-1}\left\lfloor i/k\right\rfloor
 =\frac{n^2}{2\nu_0}-\gamma n+\frac{b_n(k-b_n)}{k},
 \qquad \gamma=M/2+1,\quad b_n=n\bmod k .
 \tag{4.5}
$$

Any product $d_{i_1}\cdots d_{i_n}$ of $n$ local annihilation operators with $J=\sum i_\ell<D(n)$ can be written as a finite sum

$$
 \sum C\,d_{j_1}\cdots d_{j_{n-s}} B_{s,\alpha,t}(x),
 \qquad |\alpha|<T,\quad t+|\alpha|\le J. \tag{4.6}
$$

Here $B_{s,\alpha,t}(x)$ extracts the coefficient of $u^t v^\alpha$ after the orthogonal change of variables in $\prod_{a=1}^s\mathfrak a_x(z_a)$ to $(u,v)$. The order of the variables affects only a fixed sign. All indices used are at most $J$. If necessary, continue the orthonormalization through degree $J$ on sufficiently large surfaces. For fixed ranges of $n,J$, the coefficients are uniformly bounded in $x,w$ and over all sufficiently large surfaces.

**Proof.** First consider a homogeneous polynomial in $n$ particle coordinates with the prescribed exchange symmetry. Suppose that no group of particles has any penalized relative terms, for arbitrary common center and spectator variables. The polynomial is divisible by $\Delta_n^M=\prod_{i<j}(z_i-z_j)^M$. The quotient $G$ is symmetric and vanishes whenever any $k+1$ particles coincide. To see the latter assertion, first take the spectators distinct and away from the coincidence point, then use the polynomial identity principle. For $k=1$ the same assertion follows from the penalized coefficient of degree $M$.

If $G\ne0$, let $l$ be the largest integer for which the restriction obtained by setting the first $l$ variables equal is still nonzero. Then $1\le l\le\min(n,k)$. Denote the common position by $z$. As each remaining variable tends to $z$, the restriction vanishes to at least second order. Indeed, the value at a coincidence of $l+1$ particles vanishes identically. Differentiating along the common coordinate shows that the sum of the $l+1$ equal partial derivatives vanishes. Divide out all the factors $(z_j-z)^2$ and fix a value of $z$ for which the quotient is nonzero. The remaining $n-l$ particles still satisfy the same clustering condition. Induction now gives

$$
 \deg G\ge 2(n-l)+2\sum_{i=0}^{n-l-1}\lfloor i/k\rfloor
 \ge2\sum_{i=0}^{n-1}\lfloor i/k\rfloor .
$$

The last inequality uses $\sum_{i=n-l}^{n-1}\lfloor i/k\rfloor\le\sum_{i=n-l}^{n-1}\lfloor i/l\rfloor=n-l$. This proves the required degree bound.

Now fix $J'<D(n)$. On the finite-dimensional space of homogeneous polynomials of degree exactly $J'$ with the prescribed exchange symmetry, expand all penalized relative coefficients in the common center and spectator variables. The argument above shows that the resulting linear functionals have trivial common kernel, so they span the dual space. Apply this identity to the homogeneous part of $\prod_{a=1}^n\mathfrak a_x(z_a)$. Every product of the $a_i$ with total index $J'$ is then a linear combination of the rows on the right of (4.6) multiplied by spectator operators $a_j$. The argument applies to operator-valued polynomials one matrix element at a time.

By the [planar limit of the local holomorphic kernel](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md), the Gram matrix of any fixed number of unweighted Taylor functionals tends to the identity. The squared weighted dual norm lies between $1/A$ and $1/a$ times the squared unweighted dual norm. Thus in a fixed window the lower triangular transformation between $a_i$ and $d_i$ is uniformly bounded in both directions. First replace $d$ by $a$ on the left, which cannot increase the total degree. Apply the preceding argument to each resulting $J'\le J$, then change the spectator operators from $a$ back to $d$. This gives (4.6). $\square$

#### Lemma 4.3. Energy bounds on derivatives in the common center

For every fixed $J$,

$$
 \sum_{s,\alpha,t:\ |\alpha|<T,\ t+|\alpha|\le J}
 \|B_{s,\alpha,t}(x)\psi\|^2
 \le C_J\int_{B(x,2)} e_\psi(y)\,d\mu(y) . \tag{4.7}
$$

Here and below we first take $\psi$ in a single sector of finite particle number. We do not require $\psi$ to be an eigenstate.

**Proof.** In the unit coordinate disk about $x$, expand the product of the first $s$ fields in relative variables at the common point $\xi$. Let $b_\alpha(\xi)$ be the vector obtained by applying the relative coefficient to $\psi$. It is holomorphic in $\xi$. Its derivative of order $t$ at zero, multiplied by a fixed factor, gives one row in (4.7).

Change to the chart centered at $y$ itself, where $\xi=z_x(y)$. In terms of the new relative variables $v'$, the old relative variables equal a nonzero scalar times $v'$ plus terms of order two and higher, and the old common position is $\xi+O(|v'|^2)$. The change of frame contributes a nonvanishing holomorphic factor. Thus the new relative coefficients of order $m$ are an invertible linear transformation of the old coefficients of order $m$, plus linear combinations of $b_\beta$ with $|\beta|<m$ and their derivatives of order at most $m$ in the common position. By the change-of-charts lemma, at each fixed order these coefficients and the inverses of the diagonal blocks are uniformly bounded.

Proceed by induction from $m=0$. The energy controls the integral of the squared norm at order zero. At each step shrink the preceding coordinate disk slightly, use vector-valued Cauchy estimates to control the necessary derivatives, and solve for a bound on the integral of the squared norm at the current order. The threshold is fixed, so we can retain a disk of radius $1/2$ at the last step. Another Cauchy estimate at the origin gives (4.7). Coordinate area is uniformly comparable to $d\mu$, and the original unit disk lies inside the disk of physical radius two. $\square$

### 4.3 Controlling high bosonic occupation numbers

The expansion (4.6) contains spectator annihilation operators, so we must control the number of particles on which they act. Set $n_{[K]}=\sum_{i<K}n_i$. For fermions, $n_{[K]}\le K$. For bosons, take $p=2$ if $M\ge2$ and $p=k+1$ otherwise. In either bosonic case (4.1) contains a row proportional to $p$ annihilations at the same point.

**Lemma 4.4.** In the bosonic case, for fixed $K$,

$$
 \langle n_{[K]}^p\rangle_\psi
 \le C_K\left(1+\int_{B(x,2)}e_\psi\,d\mu\right). \tag{4.8}
$$

The constant is independent of $N$.

**Proof.** Use normalized bosonic coherent states over the finite-dimensional space $U_w$,

$$
 |z\rangle=e^{-\|z\|_w^2/2}\bigoplus_{n\ge0}z^{\otimes n}/\sqrt{n!},
 \qquad d\mathbb P_\psi(z)=|\langle z|\psi\rangle|^2\,d^{2D}z/\pi^D,
 \quad D=\dim U_w .
$$

Here $z$ is also a holomorphic section in the one-particle space. For a unit vector $v$, Gaussian integration in each coordinate gives

$$
 \mathbb E_\psi|\langle v,z\rangle_w|^{2p}
 =\langle(n_v+1)\cdots(n_v+p)\rangle_\psi .
 \tag{4.9}
$$

Indeed, take $v$ as the first coordinate vector. Angular integration in each coordinate eliminates cross terms between distinct occupation numbers, and radial integration gives the ratio of factorials. Taking $p=0$ also verifies the normalization of the probability measure. For general $v$ include a further factor of $\|v\|_w^{2p}$.

The representing vectors of point-evaluation functionals have uniformly bounded norms. For integers $m\ge0$,
$(m+1)\cdots(m+p)\le C_p(1+m(m-1)\cdots(m-p+1))$.
Thus the penalized row at coincidence gives, for every $y$,

$$
 \mathbb E_\psi |z(y)|_{\mathcal L}^{2p}\le C_p'(1+e_\psi(y)).
 \tag{4.10}
$$

The first $K$ orthonormalized functionals are linear combinations of the first $K$ Taylor functionals with bounded coefficients. Apply the Cauchy estimates and the submean inequality on the unit disk to each holomorphic section. The absolute value of each such functional raised to the power $2p$ is at most $C_K\int_{B(x,2)}|z(y)|_{\mathcal L}^{2p}d\mu(y)$. Taking expectations and using (4.9), (4.10), and $n_{[K]}^p\le K^{p-1}\sum_{i<K} n_i^p$ gives (4.8). $\square$

### 4.4 Energy cost of violating the degree constraint

Fix $r$. Call an occupation configuration a violation of the degree constraint if $J_r<D(n_r^{\rm in})$. For configurations satisfying the constraint, (4.5) gives

$$
 Y_r\le(r+\gamma)n_r^{\rm in}-(n_r^{\rm in})^2/(2\nu_0)
 \le \tfrac{\nu_0}{2}(r+\gamma)^2. \tag{4.11}
$$

To bound the contribution of the remaining configurations we identify a finite subset of occupied modes whose total degree already violates the constraint. Lemma 4.2 expresses its annihilation operator in terms of the rows controlled by Lemma 4.3. For bosons, Lemma 4.4 allows a cutoff on the number of particles in the modes used in this expansion.

First fix $n_0$ such that $D(n_0)>(r-1)n_0$, then take
$K\ge\max(r,1+(r-1)n_0)$.
Every violating configuration contains a witness, a collection of at most $n_0$ particles in the inner window whose indices sum to less than the corresponding value of $D$. If the inner window contains fewer than $n_0$ particles, take them all. If it contains at least $n_0$, take any $n_0$ of them. Repeated indices are allowed for bosons. There are only finitely many possible witnesses. For each witness $I$ write $D_I=\prod_{i\in I}d_i$. On every occupation basis vector containing that witness, $D_I^*D_I$ has eigenvalue at least one.

Let $P_B=\mathbf1_{\{n_{[K]}\le B\}}$. Every term in the expansion of a witness given by Lemma 4.2 uses only the first $K$ modes, and the row $B_{s,\alpha,t}$ lowers the occupation of these modes by exactly $s$. Hence

$$
 \|B_{s,\alpha,t}P_B\psi\|
 =\|\mathbf1_{\{n_{[K]}\le B-s\}}B_{s,\alpha,t}\psi\|
 \le\|B_{s,\alpha,t}\psi\|.
$$

Each subsequent spectator annihilation operator has norm at most $\sqrt B$ on the relevant subspace. Equations (4.6) and (4.7) give

$$
 \sum_I\|D_I P_B\psi\|^2\le C_{r,B}\int_{B(x,2)}e_\psi\,d\mu . \tag{4.12}
$$

On the range of $P_B$, use $Y_r\le rB$ to bound the contribution of violations by multiplying (4.12) by this upper bound. On its orthogonal complement use $Y_r\le r n_{[K]}$. For fermions take $B=K$, so the complement is trivial. For bosons, Lemma 4.4 bounds the contribution from the complement by
$r C_K B^{1-p}(1+\int_{B(x,2)}e_\psi\,d\mu)$.
Recall that $K$ is already fixed independently of $B$. Choose $B$ large enough that the constant term is at most one. Combining this with (4.11) gives, for every state and every center,

$$
 \boxed{\ \langle Y_r(x)\rangle_\psi
 \le \tfrac{\nu_0}{2}(r+\gamma)^2+1+
 C_r\int_{B(x,2)}e_\psi\,d\mu .\ } \tag{4.13}
$$

The constant $C_r$ may grow rapidly with the window size. We will select one finite $r$ for each prescribed error $\epsilon$ in the filling, before taking the large-surface limit.

### 4.5 Orbital averaging and the physical density

Each of the first $r$ orbitals occurs in a nested family of subspaces. Write $Q_j(x)$ for the orthogonal projection in $U_w$ onto the span of the representing vectors of the first $j$ Taylor functionals. Orbital $i<r$ occurs in exactly $r-i$ of these projections, so $Y_r(x)$ is the sum over particles of $S_r(x)=\sum_{j=1}^r Q_j(x)$. The [averaging estimate for weighted disk projections](../../supplementary/Contact-interaction-compression/复核/加权圆盘投影的平均.md) gives

$$
 \limsup_{X\to\infty}
 \left\|j^{-1}\int_X Q_j(x)d\mu(x)-I\right\|_{\rm op}
 \le C A/(a\sqrt j). \tag{4.14}
$$

Here we hold $j$ fixed first. This operator norm estimate allows arbitrarily many bosons to occupy the same one-particle state. Summing over $j\le r$, we obtain, for any small $\eta>0$, first fixing $r$ sufficiently large and then taking the surface sufficiently large,

$$
 \int_X\langle v,S_r(x)v\rangle_w\,d\mu(x)
 \ge (1-\eta)\tfrac{r(r+1)}2\|v\|_w^2 . \tag{4.15}
$$

To prove (4.3), we also need to weight the left-hand side of (4.15) by $F(x)$ at the center and the right-hand side by $F$ at the particle position. Write $g=\sqrt F$. We show that once $r$ is fixed, it suffices to replace $\eta$ by $2\eta$ and take $\tau_\epsilon$ sufficiently small.

Let $P$ denote the unweighted holomorphic projection, let $G=P w P+I-P$ act on the full unweighted $L^2$ space, and let $P_w=G^{-1}P w$ be the weighted holomorphic projection. For every real 1-Lipschitz function $\chi$, exponential decay of $P$, the volume bound for balls, and the Schur test give

$$
 \|e^{t\chi}P e^{-t\chi}-P\|\le C|t|\qquad(|t|\le t_0).
$$

Indeed, the difference of the kernels is bounded by $C|t|d(y,z)e^{-(\beta-|t|)d(y,z)}$. Since $G\succeq\min(a,1)I$, expanding the conjugated expression for $G$ and taking inverses gives the same estimate for $G^{-1}$ and $P_w$, after decreasing $t_0$ if necessary. The weighted and unweighted operator norms are uniformly comparable. Taking $\chi=\tau_\epsilon^{-1}\log F$ and $t=\tau_\epsilon/2$, we obtain for holomorphic $v$

$$
 \|P_w(gv)-gv\|_w\le C\tau_\epsilon\|gv\|_w. \tag{4.16}
$$

Extend $Q_j(x)$ to the full weighted $L^2$ space by setting it to zero on the orthogonal complement of the holomorphic subspace. The first $j$ weighted representing vectors are the images of the unweighted ones under $G^{-1}$. Apply the preceding estimate with $\chi=d(x,\cdot)$ and use the exponential tails of the unweighted representing vectors. For fixed $j\le r$, each vector $u$ obtained after orthonormalization satisfies
$\|e^{t_0 d(x,\cdot)}u\|_w\le C_r$.
It follows that

$$
 \int_X\|Q_j(x)((g-g(x))v)\|_w^2d\mu(x)
 \le C_r\tau_\epsilon^2\|gv\|_w^2. \tag{4.17}
$$

Indeed, apply Cauchy–Schwarz to each $u$, placing the growing exponential weight on the side containing $u$ and using on the other side the estimate
$|1-g(x)/g(y)|\le(\tau_\epsilon/2)d(x,y)e^{\tau_\epsilon d(x,y)/2}$.
Only an integrable exponential kernel remains in the integral over $x$.

Apply (4.15) to $P_w(gv)$. Using $Q_j(x)P_w=Q_j(x)$, equations (4.16) and (4.17), and the triangle inequality for the joint square norm in $(j,x)$, we can arrange that

$$
 \int_X F(x)\langle v,S_r(x)v\rangle_w\,d\mu(x)
 \ge (1-2\eta)\tfrac{r(r+1)}2\int_X F|v|_{\mathcal L}^2w\,d\mu .
$$

Sum over particles, then multiply (4.13) by $F(x)$ and integrate. Since $F(x)\le e^{2\tau_\epsilon}F(y)$ for $d(x,y)\le2$, we obtain

$$
 (1-2\eta)\tfrac{r(r+1)}2\int F\varrho_\psi\,d\mu
 \le\left(\tfrac{\nu_0}2(r+\gamma)^2+1\right)\int Fd\mu+
 C'_r\int F e_\psi\,d\mu .
$$

First choose $\eta$ small, then $r$ large and $\tau_\epsilon$ small, and finally use $b\to1$. This gives (4.3) and proves the theorem. $\square$

**Local corollary.** For zero-energy states, the limsup of the expected particle number in a physical ball divided by its enclosed flux is at most $\nu_0$, for arbitrary centers and any radii $R\to\infty$. The balls need not embed in the plane. Indeed, suppose the Gaussian curvature is bounded below by $-\kappa^2$ with $\kappa\to0$. In geodesic polar coordinates, the ratio of the radial area density $J(s)$ to $\sinh(\kappa s)/\kappa$ is nonincreasing along each ray, with the density set to zero beyond the cut point. This follows by Wronskian comparison for the Jacobi equation in [Section 1 on local geometry](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md). Taking the ratio of the radial integrals then gives

$$
 \frac{\mu(B(x,R+t))}{\mu(B(x,R))}
 \le\frac{\sinh^2(\kappa(R+t)/2)}{\sinh^2(\kappa R/2)}
 \le(1+t/R)^2 e^{\kappa t}.
$$

Interpret the case $\kappa=0$ by continuity. For each fixed $\epsilon$, take $\Omega=B(x,R)$ in (4.3). Write $F$ as the integral of the indicators $\mathbf1_{B(x,R+t)}$ against $\tau_\epsilon e^{-\tau_\epsilon t}dt$. The preceding bound and dominated convergence imply $\int F\,d\mu/\mu(B(x,R))\to1$. Now use $b\to1$ and let $\epsilon$ tend to zero.

<a name="sec-5"></a>

## 5. Conclusions

For the fermionic Moore–Read interaction, retaining the contribution of separated contacts in the squared Hamiltonian links the spectral estimate within a particle-number sector to the cost of compression across sectors. The two bounds together select precisely the zero modes at $N_*$ for chemical potentials in a nonzero interval. The linear bounds concern the total energy above $N_*$ and leave the successive addition energies undetermined.

For the wider class of contact interactions, the error $\epsilon L$ in the particle-number bound can be absorbed at fixed excess filling. The same estimate limits the mean density of zero modes in geodesic balls of diverging radius, even when the balls cannot be embedded in the plane. The dependence of $C_\epsilon$ on $\epsilon$ prevents this argument from resolving a single excess particle, and it yields no estimate on excitations orthogonal to the zero modes at the threshold.
