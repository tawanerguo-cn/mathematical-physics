# Superfluid stiffness, pair breaking, and flux periodicity on the dimerized Lieb lattice

**Abstract.** We study the attractive Hubbard model on the two-dimensional Lieb lattice at zero temperature, retaining all three bands. The intracell and intercell hoppings are $t$ and $rt$, with $0<r<1$ fixed and $U/t>0$ sufficiently small. At balanced filling $0<\nu<1$ of the middle band, the stiffness for an electron twist equals $4\nu(1-\nu)$ times the zero-momentum Hessian of the exact one-magnon dispersion in the half-filled repulsive model. The Hessian has a positive definite leading term linear in $U$. A finite-volume gauge identity yields a positive static transverse response in every long-wavelength direction. With the interaction centered at half filling, adding or removing one electron costs $U/4+O_r(U^2/t)$ and breaking a pair at fixed particle number costs $U/2+O_r(U^2/t)$, uniformly in volume. For arbitrary twists we obtain two-sided quadratic bounds on the energy above the nearest half-flux minimum. At fixed interior filling the barrier remains of order $U$, while a flux shift of $hc/(2e)$ changes the energy by an amount tending uniformly to zero. The proof combines a single spectral flow for two spin sectors with an operator comparison on the full Fock space.

<a name="sec-1"></a>

## 1. Introduction

A flat band has no one-electron dispersion. In a partially filled flat band, the energy cost of carrying a supercurrent must therefore be understood in terms of the interacting states. Even when the pair density matrix exhibits long-range order, the energy response poses a separate question. A uniform twist of the boundary conditions can give a nonzero curvature in an ideal conductor. A more discriminating test is the static current induced by a transverse vector potential of long but finite wavelength. There is also a global question. As flux threads a hole of the torus, the minimizing state can change, and the curvature at zero flux alone gives no bound on the energy between neighboring minima.

We address these questions for the two-dimensional attractive Hubbard model on the dimerized Lieb lattice. The ratio $r$ of intercell to intracell hopping is fixed in $(0,1)$. The middle band lies at zero energy and is separated from the two dispersive bands by a gap of at least $\sqrt{2}\,t(1-r)$. This separation suggests projecting onto the flat band at weak attraction. The difficulty is that the norm of the interaction grows with the area, while neutral excitations occur at energies that vanish with increasing system size. We keep the attraction $U>0$ fixed and sufficiently small as we increase the volume, and include virtual transitions to both dispersive bands.

The filling dependence of the stiffness follows from a spin symmetry. A particle–hole transformation on the down spins maps balanced populations in the attractive model to different spin weights of the half-filled repulsive model. On the ground-state spin multiplet, the second derivative in any real field direction is affine in the square of the spin weight. It therefore suffices to compare the highest weight with the weight one step below it. The corresponding excitation has a spin-up hole and a spin-down particle as its two coordinates. Both acquire the same gauge phase. Together with the spin identity, the resulting shift of the total momentum gives the factor $4\nu(1-\nu)$ multiplying the exact one-magnon curvature, where $\nu$ is the filling per spin measured from the filled lower band.

At nonzero wave vector, the lowest magnon branch enters the energy Hessian with a denominator that vanishes in the long-wavelength limit. The two intermediate momenta contribute a single matrix of rank at most one. Gauge invariance fixes that matrix from the regular part of the response before any limit is taken. This gives a positive transverse response even along sequences of nonzero torus momenta tending to zero. The proof requires local bounds on the two-body operator and its field derivatives. We first derive the response from these bounds and then prove them by transporting the reference state and the whole low-energy one-spin-flip subspace with the same unitary spectral flow.

Changing the spin balance in the attractive model changes the total charge in the repulsive model. To obtain the corresponding energy thresholds, we use the spectral flow on the full Fock space and compare the transformed interaction with a sum of squared deviations of local orbital occupancies from one. This positive operator bounds both the charge deviation and the cost of departures from locally symmetric spin states. The first bound gives the leading energy cost $U/4$ per unit of population imbalance. One spin flip at fixed particle number changes this imbalance by two and costs $U/2$ to leading order. The second bound controls the coupling to the dispersive bands even in the presence of arbitrarily many neutral excitations.

The local comparison also permits a finite twist, for which one must minimize over all competing states at each flux. In the repulsive model, exchanging opposite spins along two paths that differ by one winding in direction $i$ gives a relative phase $e^{\pm 2i\theta_i}$ for electron twist $\theta_i$. The energy cost of these exchanges yields a barrier of order $U\nu(1-\nu)$ between adjacent half-flux points at fixed filling. A separate estimate on the symmetric second difference under a twist common to both spin species compares successive segments of the energy curve. After subtraction of their respective minimum energies, the segments agree at every nonzero displacement from a minimum up to a relative error of order $L^{-2}$ on a torus of side $L$.

<a name="sec-2"></a>

## 2. Superfluid stiffness and static transverse response

We define both response tensors by differentiating the ground-state energy in a fixed particle-number sector. A constant bond field implements a twist around the torus. A field with nonzero wave vector couples the ground state to states of different momentum, so the two responses must be evaluated separately.

### 2.1 Hamiltonian and response theorem

Consider the square torus $V_L=(\mathbb Z/L\mathbb Z)^2$ with $L\ge2$ and $M=L^2$ unit cells. Each cell contains one central site $c$ and two edge sites $x,y$. The zero-field one-particle hopping matrix is
$$
 h(k)=t\begin{pmatrix}
 0&1+r e^{ik_1}&1+r e^{ik_2}\\
 1+r e^{-ik_1}&0&0\\
 1+r e^{-ik_2}&0&0
 \end{pmatrix},\qquad t>0,\quad 0<r<1 .
$$
Multiply the intercell hopping term $c^\dagger_{z,c,\sigma}c_{z+e_i,i,\sigma}$ by the phase $e^{iA_i(z)}$ and the reverse hopping term by its complex conjugate, with $i=1,2$ corresponding to $x,y$. The phases are the same for both spins. We study the attractive Hubbard model with all three bands retained,
$$
 H_-(A)=\sum_\sigma\mathrm d\Gamma_\sigma(h(A))
      -U\sum_a(n_{a\uparrow}-1/2)(n_{a\downarrow}-1/2),\qquad U>0 .\tag{2.1}
$$
Here $a$ runs over all physical sites. Fix $N_\uparrow=N_\downarrow=M+\ell$ with $0\le\ell\le M$. Let $E_{\ell,L}(A)$ be the ground-state energy in this sector. For the thermodynamic response we take $\ell/M\to\nu\in(0,1)$, where $\nu=1/2$ corresponds to one electron per site on average.

**Response conventions.** For electron twist angles $\theta$ in the two directions, set $A_i(z)=\theta_i/L$. We use units in which the magnitude of the electron charge, $\hbar$, and the side length of a unit cell are all 1. Let $F_{i,q}(z)=e_i e^{iq\cdot z}$ for $q\in(2\pi/L)\mathbb Z^2$ and define the static kernel
$$
 \mathsf K_{\ell,L}(q)_{ij}=
 \frac1M \,\mathrm d^2 E_{\ell,L}(0)[F_{i,-q},F_{j,q}] . \tag{2.2}
$$
Here we extend the Hessian for real fields by complex bilinearity, equivalently computing the responses to sine and cosine fields separately. The current response is $-\mathsf K A$. In two dimensions, $\mathsf K_{\ell,L}(0)$ is exactly the Hessian of $E_{\ell,L}(\theta/L)$ with respect to $\theta$. We take all derivatives first at finite volume with both particle numbers fixed. If the variable is the pair twist $2\theta$, the curvature must be divided by 4.

**Theorem (static response).** For each fixed $0<r<1$, there exists $u_*(r)>0$ such that the following statements hold for every fixed $0<U/t<u_*(r)$.

1. The pair density matrix has an eigenvalue of the order of the volume. The curvature with respect to a uniform electron twist has a positive definite thermodynamic limit
$$
 \boxed{\quad
 \mathsf D_{\rm e}(\nu,U)=\lim_{L\to\infty}\mathsf K_{\ell,L}(0)
             =4\nu(1-\nu)\,\mathsf D_{\rm mag}(U) .
 \quad} \tag{2.3}
$$
   Here $\mathsf D_{\rm mag}(U)$ is the Hessian at zero momentum of the exact one-magnon dispersion defined below. It has units of energy and includes contributions from transitions to other bands.
2. Let $P$ be the projection onto the middle flat band of the infinite lattice at zero field. For edge-site indices $\alpha,\beta\in\{x,y\}$, set
$$
 C_{\alpha\beta}(q)
     =\sum_{z\in\mathbb Z^2}|P_{0\alpha,z\beta}|^2e^{iq\cdot z},
 \qquad
 \mathsf D_0=\nabla^2_q\big[\tfrac12-\lambda_{\max}(C(q))\big]_{q=0}.
$$
   Then
$$
 \boxed{\qquad \mathsf D_{\rm mag}(U)=U\mathsf D_0+O_r(U^2/t),
                   \qquad \mathsf D_0>0 .\qquad} \tag{2.4}
$$
   The weak-coupling remainder applies to the coefficient after the thermodynamic limit has been taken. We may fix $U>0$ before sending $L\to\infty$.

3. For sufficiently small $q\ne0$, the limit $\mathsf K(q)=\lim_{L\to\infty}\mathsf K_{\ell,L}(q_L)$ exists along sequences of allowed wave vectors $q_L\to q$. For any unit direction $n$,
$$
 \boxed{\quad
 \lim_{\substack{q\to0,\ q\ne0\\ q/|q|\to n}}\mathsf K(q)
  =\mathsf D_{\rm e}
     -\frac{(\mathsf D_{\rm e}n)(\mathsf D_{\rm e}n)^{\mathsf T}}
            {n^{\mathsf T}\mathsf D_{\rm e}n}.
 \quad} \tag{2.5}
$$
   Taking the limit directly along nonzero torus wave vectors with $q_L\to0$ and $q_L/|q_L|\to n$ gives the same matrix. For any unit vector $v$ perpendicular to $n$, the quadratic form of (2.5) equals $\det(\mathsf D_{\rm e})/(n^{\mathsf T}\mathsf D_{\rm e} n)>0$. At finite wave vector the response to the discrete pure gauge field $g_i(q)=1-e^{iq_i}$ vanishes exactly. The null direction in (2.5) is $n$.

Equation (2.5) is the static long-wavelength Meissner kernel of the electron system in linear response. Its null direction is fixed by gauge invariance. Its transverse eigenvalue tests the persistence of a current response to a field that cannot be removed by a gauge transformation.

#### Relation to earlier results

[Shen and Qiu](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.71.4238) and [Goto, Koma, and Yoshida](https://arxiv.org/pdf/2509.19780#page=1) have studied long-range pairing order. [Julku et al.](https://arxiv.org/pdf/1603.03237#page=3) investigated the superfluid weight on this lattice. [Herzog-Arbeitman, Khalaf, and Han](https://arxiv.org/abs/2608.27446) and [Wu, Li, and Yao](https://arxiv.org/abs/2608.26245) discussed exact stiffness relations in special flat-band models. The factor $4\nu(1-\nu)$ in the electron-twist convention has been [derived for a projected model](https://arxiv.org/pdf/2608.27446v1#page=5), and the form of the transverse tensor in (2.5) also appears in [a mean-field treatment of phase fluctuations](https://arxiv.org/pdf/1909.10530v1#page=5). We obtain both relations from the exact energy of (2.1). The one-magnon curvature in (2.3) includes the effect of both dispersive bands. The projected problem will enter only in the evaluation of the leading coefficient in (2.4).

To keep the volume dependence explicit, we first extract the filling factor by a finite-dimensional spin identity. We will then need estimates uniform in $L$ for just two energies and their field derivatives.

### 2.2 Spin symmetry and the filling factor

Assign opposite sublattice signs $\tau_a$ to the central and edge sites. Apply the particle–hole transformation $c_{a\downarrow}\mapsto \tau_a c_{a\downarrow}^\dagger$ to spin-down electrons alone. Equation (2.1) becomes
$$
 H_+(A)=\mathrm d\Gamma_\uparrow(h(A))+\mathrm d\Gamma_\downarrow(h(-A))
       +U\sum_a(n_{a\uparrow}-1/2)(n_{a\downarrow}-1/2).
$$
Since each bond joins different sublattices, the minus sign from anticommutation cancels the sublattice sign, and the spin-down hopping amplitudes are complex conjugated. The particle number becomes $3M$ and the spin weight becomes $m=\ell-S$, where $S=M/2$. Denote the ground-state energy in this weight space by $E_m^+(A)$. Then $E_{\ell,L}(A)=E_m^+(A)$.

At zero field the ground space is a single multiplet of total spin $S$. For even $L$ this follows directly from [Lieb's Theorem 2](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.62.1201). The real hopping graph is connected, the two sublattices have sizes $M,2M$, and the repulsion is positive. To include both parities of $L$, we use Lieb’s Theorem 1 for the attractive model, as in the [spin-rotation argument](../../supplementary/Lieb-lattice-superconductivity/复核/自旋旋转与响应.md). For any allowed $m$, the inverse transformation gives a spin-balanced attractive model with an even number of electrons. In the same real configuration basis for both spins, its ground state can be represented by a strictly positive definite coefficient matrix. Fix a real orthonormal basis of the flat band. Fill the negative-energy band with both spins, occupy the same $\ell$-element subset of the flat-band basis with both spins, and sum with equal weights over all such subsets. The coefficient matrix of this trial vector is a nonzero positive semidefinite projection, so its overlap with the ground state is nonzero.

After the particle–hole transformation the trial vector has total spin $S$, since the negative-energy band is doubly occupied and the flat-band spins are in a fully symmetric state. Specifically, $\eta^+=\sum_a\tau_a c_{a\uparrow}^\dagger c_{a\downarrow}^\dagger$ becomes the total spin-raising operator under the transformation. Multiplication by the sublattice sign maps the negative-energy band to the positive-energy band and is constant on the flat band supported on the edge sites. Thus $\eta^-$ annihilates the state with the negative-energy band doubly filled. When $(\eta^+)^\ell$ acts on this state, the Pauli principle eliminates the creation terms involving the negative-energy band. What remains is precisely a nonzero multiple of the equal-weight sum of flat-band pair configurations. Uniqueness of the ground state at each fixed weight and conservation of total spin imply that the exact ground state also has total spin $S$.

Set $b_a=c_{a\downarrow}c_{a\uparrow}$. The total spin-raising operator corresponds to $\sum_a \tau_a b_a^\dagger$ in the attractive model. Hence
$$
 \sum_{a,b}\tau_a\tau_b\langle b_a^\dagger b_b\rangle
  =S(S+1)-m(m-1)=\ell(M-\ell+1).
$$
The largest eigenvalue of the pair density matrix is at least $\ell(M-\ell+1)/(3M)$. This bound grows linearly in $M$ at fixed interior filling and gives the long-range pairing order in the theorem.

**Exact second-derivative identity.** Fix any real field direction and let $c_m$ be the second derivative of $E_m^+$ at zero field in that direction. Then
$$
 \boxed{\quad c_m=c_S+\frac{S^2-m^2}{2S-1}(c_{S-1}-c_S).\quad} \tag{2.6}
$$
To see why the identity remains valid even for a small many-body gap, let $\Pi$ project onto the entire zero-field ground space and take $R=(1-\Pi)(H_+(0)-E_0)^{-1}(1-\Pi)$ on its orthogonal complement, where $E_0$ is the common ground-state energy. Denote the first and second derivatives of the Hamiltonian in the chosen direction by $J_z,T$. The difference $J_z$ between the spin-up and spin-down currents is a component of a vector operator under spin rotations, and $T$ is a spin scalar. Since $J_z$ preserves $S^z$, the second-order perturbation formula at fixed weight is exactly
$$
 c_m=\langle S,m|T-2J_z R J_z|S,m\rangle .
$$
The operator $R$ commutes with all spin rotations. The product of two identical vector components contains only the symmetric parts of ranks 0 and 2. On a single irreducible spin-$S$ representation, the zero components of these two parts are spanned by $I$ and $3(S^z)^2-S(S+1)I$, respectively. Thus $c_m$ is affine in $m^2$. Evaluating at $S,S-1$ gives (2.6). Polarization extends the identity to every pair of directions in (2.2). We compute only finite-size derivatives here and impose no size-independent operator norm bound on $R$.

Define
$$
 \mathsf I_L(q)_{ij}=\frac1M\,\mathrm d^2 E_S^+(0)[F_{i,-q},F_{j,q}],\quad
 \mathsf B_L(q)_{ij}=\mathrm d^2(E_{S-1}^+-E_S^+)(0)[F_{i,-q},F_{j,q}].
$$
The second quantity has no volume normalization. By (2.6),
$$
 \mathsf K_{\ell,L}(q)=\mathsf I_L(q)+
     \frac{\ell(M-\ell)}{M(M-1)}\,\mathsf B_L(q). \tag{2.7}
$$
It therefore suffices to control the response per unit area at the highest weight $S$ and the change in total response upon lowering this weight by one.

### 2.3 Two-body representation of the energy difference

The second term in (2.7) is a difference of two extensive energies differentiated without a volume factor. To perform the subtraction before estimating derivatives, we use a common reference state for the two spin sectors. We state the reduction here and give the [construction of the effective operator](#sec-3) after deriving its consequences for the response. Set $u=U/t$ and measure the auxiliary operator $T_L$ in units of $t$. For sufficiently small $u$, with a threshold independent of the system size,
$$
 E_{S-1}^+(A)-E_S^+(A)=t\min\operatorname{spec} T_L(A,u),\qquad
 T_L(A,u)=uT_L^{(1)}(A)+u^2 R_L(A,u). \tag{2.8}
$$
The operator $T_L$ acts on two cell coordinates $(x,y)$. The label $x$ denotes a spin-up hole in the flat band, and $y$ a spin-down particle in the flat band. These coordinates merely parametrize the low-energy subspace. The exact eigenstates also include arbitrary virtual excitations in the dispersive bands on either side.

The common spectral flow isolates the reference state at weight $S$ and a band of $M^2$ states at weight $S-1$. An auxiliary Zeeman field opens the gaps used to define this continuation. The field is constant in each sector and is removed in (2.8). After subtraction of the vacuum energy, the transformed interaction is bounded in quadratic form by $Cu N_{\rm ex}$, where $N_{\rm ex}$ counts excitations above the reference vacuum. This estimate keeps the two gaps open uniformly in the volume.

We use four properties of the construction.

- The energy $E_S^+(A)$ is a sum of contributions from individual cells that admit local limits. The kernels of $T_L^{(1)}, R_L$ decay faster than any power of the total displacement of the two coordinates. The same properties hold for field derivatives of any fixed order along directions bounded in the supremum norm. When bounded representatives of the fields and uniformly bounded differentiation directions converge on every fixed finite region, the kernels at fixed positions and the individual cell contributions converge. The bounds are uniform in $L$.
- The construction is covariant under cell translations, and $T_L(-A,u)=\overline{T_L(A,u)}$. Adding a pure gauge field $\partial_i\chi(z)=\chi(z)-\chi(z+e_i)$ conjugates $T_L$ by the unitary multiplication operator $e^{-i(\chi(x)+\chi(y))}$. Both energies in the difference remain unchanged.
- At zero field, the vacuum $\Omega$ before the spectral flow has the negative-energy and zero-energy bands filled for spin up and the negative-energy band filled for spin down. The operator $T_L^{(1)}$ is exactly the compression of the interaction coefficient to the one-hole, one-particle space, less its vacuum expectation.
- All these properties use only gaps to other excitation bands. They require no uniform positive gap between the two lowest levels of $T_L$ itself.

### 2.4 Total-momentum decomposition and the thermodynamic limit

Set
$$
 (\mathcal I_p v)(x,y)=M^{-1/2}e^{ip\cdot x}v(y-x) .
$$
At zero field, $T_L$ commutes with simultaneous translations and decomposes by momentum $p$ into matrices $T_L(p)$ on the relative-coordinate space. Here and below we suppress the fixed parameter $u$ and write $T_L(A;p)$ when displaying both the uniform field and the momentum. The Fourier directional derivative $\mathcal V_j(q)=\mathrm d T_L(0,u)[F_{j,q}]$ at zero field maps momentum $p$ to $p+q$. A second derivative in two directions shifts the momentum by the sum of their wave vectors. Let $B$ denote any such matrix, including the zeroth derivative, with momentum transfer $q$. Translation covariance gives
$$
 \left(\mathcal I_{p+q}^\dagger B\mathcal I_p\right)_{\alpha,\beta}
     =\sum_s e^{ip\cdot s}\,B_{(0,\alpha),(s,s+\beta)} . \tag{2.9}
$$
Here $\alpha,\beta$ are relative coordinates. Even with a factor $|s|^n$ in the sum of absolute values on the right, the bound decays rapidly in $\alpha-\beta$, since the total distance traveled by the two coordinates is $|s|+|s+\beta-\alpha|$, measured using shortest distances on the torus.

Embed the finite relative-coordinate space into $\ell^2(\mathbb Z^2)$ using centered representatives. Along sequences of allowed $p_L,q_L$ tending to $p,q$, (2.9) converges on finitely supported vectors. Uniform row and column sum bounds extend this to strong convergence. The adjoints converge strongly as well. Infinite sums give the limiting operators and their derivatives with respect to a fixed bounded uniform field. Differentiation to any fixed order in $p$ simply inserts powers of $s$ into the infinite sum. Thus the limiting zero-field matrix $T(p)$ is smooth in $p$ in operator norm. The limiting matrix corresponding to $R_L$ also has uniform bounds on momentum derivatives. For matrices involving nonuniform field derivatives, we need only strong continuity in $q$. This follows from the tail bound in (2.9) and local convergence at fixed positions, including the case $q_L\to0$.

#### 2.4.1 The simple eigenvalue of the first-order term

Denote the zero-field flat-band projection on the finite torus by $P_L$. By sublattice symmetry the local weight of the negative-energy band at site $a$ is $(1-p_a)/2$, where $p_a=(P_L)_{aa}$. The flat band has no support on the central sites, and $p_a=1/2$ at every edge site. The latter follows from translation symmetry, interchange of the axes, and $\operatorname{Tr}P_L=M$. Let $f_a$ denote the flat-band projection of an edge-site basis vector, expressed in the real, translation-covariant, exponentially localized orthonormal basis furnished by the two-body construction, and set $F_a=|f_a\rangle\langle f_a|$. In the two copies of the flat-band coordinates for the spin-up hole and the spin-down particle,
$$
 T_L^{(1)}(0)=\tfrac12 I-\sum_{a\ \mathrm{edge\ site}} F_a\otimes F_a . \tag{2.10}
$$
Indeed, the two centered spin densities in this subspace are $p_a/2-F_a$ and $-p_a/2+F_a$, each acting on its own factor. Compressing the two spin densities separately and then multiplying gives exactly the compression of their product. Subtract the vacuum term $-p_a^2/4$ and use $\sum_aF_a=I$ to obtain (2.10). The zero-field matrices are real, so transposition for the hole introduces no extra phase.

The positive operator subtracted in (2.10) is the product of the matrix with columns $f_a\otimes f_a$ and its adjoint. Only two columns remain at each total momentum $p$, and their $2\times2$ Gram matrix gives the nonzero spectrum. Its $\alpha,\beta$ entry is exactly $\sum_{z\in V_L}|(P_L)_{0\alpha,z\beta}|^2 e^{ip\cdot z}$, where $\alpha,\beta$ again denote the two types of edge sites. The finite-lattice projection is the periodization of the infinite-lattice kernel, so the Gram matrix tends to $C(p)$. More explicitly, with fiber columns $W_{p,L}(\eta,\alpha)=\sum_z e^{ip\cdot z} f_{z\alpha}(0) f_{z\alpha}(\eta)$, the positive operator on the fiber is $W_{p,L}W_{p,L}^\dagger$ and the Gram matrix is $W_{p,L}^\dagger W_{p,L}$. Exponential localization of $f_a$ gives strong convergence of these two columns as $p_L\to p$ after embedding by centered coordinates. Thus the nonscalar part of (2.10) converges in operator norm along every sequence tending to a fixed momentum.

The largest eigenvalue $1/2$ of $C(0)$ is simple. The row sums equal $1/2$, and the off-diagonal entry is positive because the off-diagonal Bloch matrix element of the projection is not identically zero. Write $\epsilon_1(p)=1/2-\lambda_{\max} C(p)$. This function is smooth and even near the origin. To see the positivity of the quadratic form, observe that for a unit vector $w\in\mathbb C^2$,
$$
 w^\dagger(\tfrac12 I-C(p))w
   =\tfrac12\sum_{\alpha,\beta,z}|P_{0\alpha,z\beta}|^2
                     |w_\alpha-e^{ip\cdot z}w_\beta|^2 .
$$
The two diagonal entries $P_{\alpha\alpha}(k)$ are $Y/(X+Y)$ and $X/(X+Y)$, respectively, where $X=1+r^2+2r\cos k_1$ and $Y=1+r^2+2r\cos k_2$. With the other coordinate fixed, each entry is a strictly monotone function of the cosine of the chosen coordinate. Thus the first Fourier coefficients along both axes are nonzero, by the sign of the covariance of a strictly monotone function with its argument. Retaining only unit displacements between sites of the same type gives $\epsilon_1(p)\ge c_r\sum_i\sin^2(p_i/2)$. Hence $\mathsf D_0>0$.

An [independent calculation of the coefficient](../../supplementary/Lieb-lattice-superconductivity/复核/首阶色散与几何系数.md) also gives a closed form. Set $\kappa=2r/(1+r^2)$ and let $K_{\rm ell},E_{\rm ell}$ be the complete elliptic integrals of the first and second kinds, respectively, with modulus $\kappa$. The eigenvalues of $\mathsf D_0$ along $e_\pm=(1,\pm1)/\sqrt2$ are
$$
 D_+=\frac{K_{\rm ell}-E_{\rm ell}}{4\pi},\qquad
 D_-=\frac{K_{\rm ell}}{4\pi}
       \left(1-\frac{(1-\kappa^2)K_{\rm ell}}{E_{\rm ell}}\right).
$$
They satisfy $D_->D_+>0$. Dimerization preserves symmetry under interchange of the two axes and allows a nonzero $xy$ component.

#### 2.4.2 The exact one-magnon dispersion

Fix a small neighborhood of the origin. Let $T(p)=u T^{(1)}(p)+u^2 R(p)$ be the limiting dimensionless operator defined by (2.9). In this neighborhood the lowest eigenvalue of $T^{(1)}(p)$ is $\epsilon_1(p)$, separated from the rest of the spectrum by a uniform positive gap. The same holds on the finite lattice. For sufficiently small $u$, (2.8) shows that $T(p)/u$ and its finite-lattice counterparts each have a unique lowest branch, still separated by a gap with a uniform positive lower bound. Write $\epsilon(p)$ for the lowest eigenvalue of $T(p)$ and $\epsilon_L(p)$ for its finite-lattice counterpart.

We explain why strong convergence suffices. Extend each finite-lattice operator $T_L(p)/u$ by $I/2$ on the orthogonal complement of the embedded space. There is a fixed gap between the isolated first-order eigenvalue and the rest of the spectrum, and $uR_L$ is uniformly small. Thus a common contour in the complex plane separates this eigenvalue from the rest of the spectrum. Along this contour the resolvents are uniformly bounded in norm and converge strongly by the resolvent identity. The corresponding spectral projections also converge strongly. Both the limiting and finite-lattice projections have rank one, so we can choose phases such that the normalized eigenvectors converge in norm. The energies converge as well. On the orthogonal complement, the reduced resolvents with this branch removed also converge strongly at real parameters separated by a uniform positive distance from the remaining spectra of the limiting fiber and all sufficiently large finite lattices. This holds in particular at zero. One may first replace the energy of this branch by a fixed distant constant and then take the inverse.

At zero field, $\epsilon_L(0)=0$. To verify the momentum assignment, recall that the highest-weight state corresponds to the vacuum under the change to the band basis and the spectral flow. Physical translations act on the quasiparticle space by cell translations times the translation phase of the reference Slater determinant. This overall phase is common to all states. The operator $S^-$ preserves physical momentum. Thus the ground state obtained by lowering once lies precisely in the $p=0$ fiber in coordinates relative to the vacuum. Uniqueness at zero energy follows from Section 2.2, so $\epsilon_L(q)>0$ for all nonzero allowed wave vectors in the neighborhood.

On the infinite-volume fiber at momentum $p$, the smooth operator $R(p)$ has uniformly bounded derivatives through second order. Differentiating the isolated spectral projection of $T(p)/u$ using the same contour and applying the resolvent identity gives
$$
 \|\epsilon/u-\epsilon_1\|_{C^2}\le C_r u .
$$
For example, one may apply the spectral projection to the lowest first-order eigenvector at $p=0$ and normalize. In a sufficiently small neighborhood, the denominator stays uniformly away from zero. The real structure gives $\epsilon(-p)=\epsilon(p)$, and we also have $\epsilon(0)=0$. Thus the Hessian of the exact one-magnon dispersion
$$
 \mathsf D_{\rm mag}(U):=t\nabla^2\epsilon(0)
       =U\mathsf D_0+O_r(U^2/t) \tag{2.11}
$$
is strictly positive definite, and $\epsilon(p)\ge c_r u |p|^2$ throughout the neighborhood. This proves (2.4). We may choose the radius of the small-momentum neighborhood and then the threshold $u_*$ to be positive numbers depending only on $r$.

### 2.5 Uniform twists

First consider $\mathsf I_L$ in (2.7). By the locality established in Section 2.3, the local contributions to $E_S^+$ from all cells are identical after taking the second derivative in a pair of field directions with wave vectors $-q,q$, since the two phases introduced by translation cancel. Thus $\mathsf I_L(q_L)$ converges to a continuous function $\mathsf I(q)$ for every $q_L\to q$. For a uniform field $A$, the third derivatives of $E_S^+(A)/M$ are uniformly bounded. A lattice gauge transformation on the torus also makes this function periodic with period $2\pi/L$ in each direction. Each second derivative has zero average over a period along one of the corresponding coordinate axes. The third-derivative bound therefore gives an absolute value of $O(1/L)$. Hence
$$
 \mathsf I(0)=0,\qquad \mathsf I_L(q_L)\longrightarrow0
                    \quad\text{whenever }q_L\to0 . \tag{2.12}
$$

Next consider the uniform-field derivatives of $E_{S-1}^+-E_S^+$. At each fixed finite size, the zero-field ground state has a simple minimum energy at $p=0$, and a uniform field preserves $p$. We therefore need only differentiate this one eigenvalue of $T_L(A;0)$. The inverse required for this calculation involves only the other branches of the same fiber. Even if the field interval over which the ground state remains in this fiber shrinks to zero as $L$ increases, the fiber still determines the Hessian at zero.

On the infinite lattice a constant field is the gradient $\partial\chi$ of $\chi(z)=-A\cdot z$. To make the argument precise, first choose centered representatives on the finite torus and use this $\chi$. The resulting pure gauge differs from the constant field only at the distant seams. Reduce the bond phases at the seams modulo $2\pi$ to $(-\pi,\pi]$. Since the construction depends only on the exponentials of these phases, the kernels are unchanged and the fields are uniformly bounded. By the [gauge covariance of the effective operator](#sec-3) and the local limit of the kernels at fixed positions,
$$
 T_\infty(A)_{(x',y'),(x,y)}
  =e^{i A\cdot(x'+y'-x-y)}
                 T_\infty(0)_{(x',y'),(x,y)} .
$$
This argument avoids differentiating the rapidly varying gauge function at the seams. After taking the kernel limit, the decomposition in (2.9) gives
$$
 T(A;p)=e^{iA\cdot\alpha} T(0;p-2A)e^{-iA\cdot\alpha} , \tag{2.13}
$$
where the two phase factors act by multiplication in the relative coordinate $\alpha$. Hence the eigenvalue of this branch in the infinite-volume $p=0$ fiber is $\epsilon(-2A)$.

By the directional derivative bounds of Section 2.3, the finite-lattice zero-field operators and their first two uniform-field derivatives each converge strongly under (2.9). The limits of the derivatives are indeed the derivatives of the infinite matrix. For example, use difference quotients with a uniform third-order remainder for matrix elements between finitely supported vectors and then extend by the uniform row and column sum bounds. Convergence of the eigenvectors and the same-fiber reduced resolvents from Section 2.4.2 gives termwise convergence in the second-order perturbation formula. Thus
$$
 \lim_L\mathsf B_L(0)=4t\nabla^2\epsilon(0)=4\mathsf D_{\rm mag}(U).
 \tag{2.14}
$$
Substitution into (2.7) yields (2.3). The factor of 4 comes from the momentum shifts of the two endpoints, which have the same sign.

### 2.6 Nonzero wave vectors and transverse response

A nonuniform field couples the ground state to the lowest branch at nearby momenta. We isolate this contribution before taking either the thermodynamic limit at fixed $q\ne0$ or a joint limit along nonzero $q_L\to0$. The [matrix form of the gauge identity](../../supplementary/Lieb-lattice-superconductivity/复核/横向响应与规范恒等式.md) is the same in both cases.

For each sufficiently small nonzero allowed wave vector $q$, let $v_0$ be the real normalized zero-energy eigenvector of $T_L$ at zero field. Let $v_q$ be the normalized lowest eigenvector of the $q$ fiber, regarded as a vector in the full space, and choose $v_{-q}=\bar v_q$. We use $\mathcal V_j(q)$ as defined just before (2.9). Define a column vector $w(q)$ by
$$
 b_j(q)=\langle v_q,\mathcal V_j(q)v_0\rangle,\qquad
 w_j(q)=\overline{b_j(q)} .
$$
Apply the second-order perturbation formula to the right side of (2.8). The only possible intermediate momenta are $q,-q$. Set aside the contributions from the lowest branch at these two momenta. Write $\mathsf R_L(q)$ for the sum of the explicit second derivative and the resolvent terms from **all other branches** at these momenta, restoring the energy unit $t$. At $q=0$, omit the ground state directly and define $\mathsf R_L(0)=\mathsf B_L(0)$.

By Section 2.4.2 the remaining spectrum has a uniform dimensionless lower bound $c_r u$. For every $q_L\to q$, equation (2.9) and strong convergence of the reduced resolvents imply that $\mathsf R_L(q_L)$ converges to a function $\mathsf R(q)$ continuous at the origin, with
$$
 \mathsf R(0)=4\mathsf D_{\rm mag}(U)>0 . \tag{2.15}
$$
In particular, $\mathsf R_L(q)$ is positive definite for sufficiently small $q$ and sufficiently large $L$. Here $U>0$ is fixed, and the neighborhood of wave vectors may depend on $U$.

The real structure gives $\mathcal V_j(-q)=-\overline{\mathcal V_j(q)}$, while Hermiticity gives $\mathcal V_j(-q)=\mathcal V_j(q)^\dagger$. Thus $b_j(-q)=-\overline{b_j(q)}$. The two contributions of the lowest branch at $q$ and $-q$ combine into **a single matrix of rank at most one**, giving
$$
 \mathsf B_L(q)=
 \mathsf R_L(q)-\frac{2t}{\epsilon_L(q)}\,w(q)w(q)^\dagger .
 \tag{2.16}
$$
For example, the two numerators in the $ij$ entry are $\bar b_i(q)b_j(q)$ and $\bar b_j(-q)b_i(-q)$, which are equal. The denominator can be very small, but the next step eliminates it exactly.

Set $g_i(q)=1-e^{iq_i}$. Adding a pure gauge to a real bond field leaves either energy unchanged. The mixed second derivative therefore vanishes whenever either direction is a pure gauge. Complex polarization gives
$$
 \mathsf B_L(q)g(q)=0 .
$$
Let $D=\mathsf R_L(q)-\mathsf B_L(q)$. By (2.16), $D$ is positive semidefinite and has rank at most one. The gauge identity gives $Dg=\mathsf R_L g$ and $g^\dagger Dg=g^\dagger\mathsf R_L g>0$. The rank-one matrix identity $D=(Dg)(Dg)^\dagger/(g^\dagger Dg)$ now yields
$$
 \boxed{\quad
 \mathsf B_L(q)=\mathsf R_L(q)-
 \frac{\mathsf R_L(q)g(q)g(q)^\dagger\mathsf R_L(q)}
        {g(q)^\dagger\mathsf R_L(q)g(q)} .
 \quad} \tag{2.17}
$$
This finite-volume identity avoids dividing one small quantity by an asymptotic approximation to a small gap.

For a fixed small nonzero wave vector, first take the limit using (2.17), (2.12), and (2.7). Then let $q\to0$ with $g(q)/|q|\to-i n$. Equation (2.15) gives (2.5). The same proof applies to every sequence of nonzero $q_L\to0$ with direction tending to $n$, since both (2.12) and (2.15) allow such sequences. The determinant identity for two-dimensional positive definite matrices gives the transverse coefficient stated after (2.5). This proves the response theorem subject to the two-body reduction.

### 2.7 Normalization and range of the response formula

The coupling threshold can depend on $r$. The proof supplies no practical numerical value for it. At $r=0$ the cells decouple, and at $r=1$ the single-particle bands touch. Neither endpoint is included.

Equation (2.2) uses a complex Fourier basis. For a real transverse cosine field of unit peak amplitude with $q\ne -q$, the second derivative per unit area is half the corresponding complex quadratic form because the spatial average of $\cos^2$ is $1/2$. Placing the phases on intercell bonds fixes a unit-cell gauge for both the uniform and the spatially varying fields.

Both spin populations are fixed when taking the derivatives. At half filling, minimizing anew across sectors of different total particle number as the field varies would define a different variational problem. The response theorem makes no assertion about its second derivative.

The [small-torus calculations with all bands retained](../../supplementary/Lieb-lattice-superconductivity/checks/full/README.md) check the particle–hole transformation, the curvature interpolation, and the first-order expansion. The [geometric coefficient checks](../../supplementary/Lieb-lattice-superconductivity/checks/geometry/README.md) compute finite-size coefficients independently from the real-space projection and in momentum space. These calculations play no role in taking the thermodynamic limit or establishing the uniform remainder in (2.8).

<a name="sec-3"></a>

## 3. Proof of the two-body reduction

The response calculation expressed $E_{S-1}^+(A)-E_S^+(A)$ as the lowest eigenvalue of a two-body operator in physical units. We need volume-independent bounds on this operator and its field derivatives. Since the reference energy is extensive, we construct a single change of basis for $H_+(A)$ that allows us to subtract this energy term by term before compression to the two-body space.

We work in units of $t$ with $u=U/t$ and allow independent real phases $A_i(z)$ on the intercell bonds. A field derivative of fixed order is a mixed derivative along a finite list of real directions. The estimates are uniform when every direction has supremum norm at most 1, and we extend the derivatives by multilinearity to complex directions.

### 3.1 Isolated spectral subspaces and local bounds

Write $V_L=(\mathbb Z/L\mathbb Z)^2$ for the set of cells. With $M=L^2$ and $S=M/2$ as before, we prove the following statements for every fixed $0<r<1$ and all $0\le u\le u_*(r)$, reducing the positive threshold if necessary.

- The sector $(N_\uparrow,N_\downarrow)=(2M,M)$ has a unique ground state with a positive gap uniform in system size and field. Its energy $E_S^+(A)/t$ is a sum of local contributions, one per cell.
- In the sector $(2M-1,M+1)$, a uniform positive gap separates the lowest $M^2$ states from the rest of the spectrum. There is a Hermitian matrix $T_L(A,u)$ on $\ell^2(V_L\times V_L)$ whose entire spectrum consists of these $M^2$ energies, each shifted by subtracting $E_S^+(A)$ and then divided by $t$. In particular,
$$
     (E_{S-1}^+(A)-E_S^+(A))/t=\min\operatorname{spec} T_L(A,u). \tag{3.8}
$$
- Let $\Omega$ be the noninteracting reference vacuum. Let $P_2$ project onto the space obtained by removing one spin-up electron from the flat band of this reference state and adding one spin-down electron to the flat band. Write $V(A)$ for the coefficient of the dimensionless interaction in the same representation. Then
$$
 T_L(A,u)=u\,P_2\big(V(A)-\langle\Omega,V(A)\Omega\rangle\big)P_2
             +u^2 R_L(A,u). \tag{3.9}
$$
  We identify the range of $P_2$ using the fixed basis given below. The norms of both coefficients and of their field derivatives of each fixed order are bounded uniformly in $L$. For every $p$, the kernel satisfies
$$
 |R_L(A,u)_{(x',y'),(x,y)}|
   \le C_p(1+d(x',x)+d(y',y))^{-p} .\tag{3.10}
$$
  The same bound holds for the first-order coefficient and for derivatives of each fixed order. Here $d$ denotes the periodic graph distance between cells. Represent the field by bounded representatives modulo $2\pi$ and take uniformly bounded directions of differentiation. If both the field and the directions converge pointwise on every fixed finite region, the kernel entries at fixed positions and the vacuum energy contribution of each fixed cell converge to limits determined solely by the limiting data. We use local coordinates away from the seams of the torus and may translate the observation region and the data together.
- The construction is covariant under cell translations, and $T_L(-A,u)=\overline{T_L(A,u)}$. Let $\partial_i\chi(z)=\chi(z)-\chi(z+e_i)$ and let $G_\chi$ denote multiplication by $e^{i\chi(z)}$ on the cells. Then
$$
 T_L(A+\partial\chi,u)=
 (\bar G_\chi\otimes\bar G_\chi)T_L(A,u)(G_\chi\otimes G_\chi). \tag{3.11}
$$
  This is the transformation law for two unit charges of the same sign. The effective operator in (3.8) allows arbitrary interactions between them. We make no assumption that their relative motion separates.

At $u=0$ the two required spectral gaps follow from the one-particle bands and an auxiliary Zeeman term. At positive $u$ the spectral flow transports the relevant projections for as long as the gaps exceed a fixed threshold. A relative bound in these coordinates then excludes a first crossing of that threshold.

### 3.2 Single-particle decomposition for arbitrary bond phases

Using the center and edge sites as the two blocks, write $h(A)/t=\begin{pmatrix}0&D\\D^\dagger&0\end{pmatrix}$. Set
$$
 D=(I+r S_1(A),I+r S_2(A)),\qquad
 (S_i(A)v)(z)=e^{iA_i(z)}v(z+e_i).
$$
Since $S_i(A)$ is unitary, $E=(DD^\dagger)^{1/2}$ satisfies
$$
 \Delta I\le E\le\sqrt2(1+r)I,\qquad \Delta=\sqrt2(1-r)>0 .
$$
Set $Y=D^\dagger E^{-1}$. Then $Y^\dagger Y=I$, and the zero-band projection on the edge space is $P_0=I-YY^\dagger$. Consider the isometric embeddings
$Fv=(v,-v)/\sqrt2$ and $F_+v=(v,v)/\sqrt2$. The operator $DF_+$ is invertible with smallest singular value at least $\Delta$, since the norm of $(S_1+S_2)/2$ is at most 1. Thus
$$
 \|F_+^\dagger Y w\|\ge
 \frac{1-r}{1+r}\|w\|,\qquad
 \|F^\dagger Y\|^2\le1-\frac{(1-r)^2}{(1+r)^2}.
$$
It follows that $F^\dagger P_0 F$ has a uniform positive lower bound. For every field we can therefore choose three isometries indexed by cells,
$$
 V_\pm=2^{-1/2}\binom{I}{\pm Y},\qquad
 V_0=\binom{0}{P_0F(F^\dagger P_0F)^{-1/2}} .
$$
Their ranges are mutually orthogonal and span the entire space. In this basis the three blocks are $\pm E,0$, respectively. For spin down we use the complex conjugates.

These matrices and their derivatives of each fixed order along bounded field directions have exponentially decaying real-space kernels. To see this, consider a positive matrix $K$ satisfying $cI\le K\le CI$ with an exponentially decaying kernel. Use the holomorphic functional calculus on a fixed contour surrounding $[c,C]$. Conjugating $K$ by the diagonal weight $e^{\gamma d(\cdot,x)}$ changes it by $O(\gamma)$ in norm, by the row and column sum bounds. The resolvent thus remains uniformly bounded on the contour. Removing the weights from its matrix elements gives exponential decay. Differentiation simply inserts derivative matrices of the appropriate orders between resolvents. Apply this argument first to $DD^\dagger$ and then to $F^\dagger P_0 F$. Limits at fixed positions follow from polynomial approximation with uniform error bounds or from the resolvent identity. Products of kernels are controlled by the summable exponential tails. All formulas use only real coefficients and gauge-covariant matrices, so reversing the bond phases complex conjugates each map. Adding $\partial\chi$ multiplies each map on the left by the phase on the physical sites of each cell and on the right by the inverse phase on the cell index.

### 3.3 Reference vacuum and conserved numbers

Temporarily subtract $b(N_\uparrow-N_\downarrow)$ from the dimensionless Hamiltonian, with $b=\Delta/8$. This term is constant in each sector with fixed particle numbers. In the reference state $\Omega$, spin-up electrons fill the negative-energy and zero-energy bands, while spin-down electrons fill only the negative-energy band. In the band basis above, we use hole operators for the occupied bands. Then $\Omega$ is the empty vacuum for six quasiparticle species. Subtracting the free vacuum energy $e_{\rm bare}(A)=-2\operatorname{Tr}E-bM$ gives
$$
 H_s=H_0+sV(A),\qquad 0\le s\le u .
$$
The free Hamiltonian $H_0$ conserves the number of each quasiparticle species. Each spin-up hole $h$ and spin-down particle $p$ in the flat band has energy exactly $b$. For the other four species the one-particle energies are at least $\Delta-b=7b$. In particular,
$$
 H_0\Omega=0,\qquad H_0\ge b\,N_{\rm ex},
$$
where $N_{\rm ex}$ counts all quasiparticles. The two conserved quantities are the relative electron numbers $N_\uparrow-2M,N_\downarrow-M$. We **do not assume** that $N_{\rm ex}$ is conserved for $s>0$.

In the sector with relative numbers $(-1,1)$, the absence of the other four species forces exactly one $h$ and one $p$. This is the subspace $P_2$, with basis $h_x^\dagger p_y^\dagger\Omega$. On $P_2$ we have $H_0=2b$, while on its orthogonal complement in the same sector $H_0\ge7b$. In the sector with relative numbers $(0,0)$, the vacuum is the unique zero mode. This description holds for every real field.

### 3.4 Simultaneous spectral flow

By the exponential kernel bounds of Section 3.2 and the fact that $V(A)$ is at most quartic, both $H_0,V(A)$ admit expansions in even fermionic terms centered at the cells and decaying exponentially in the radius of their support. The same holds for derivatives of each fixed order along bounded field directions.

Choose a real odd kernel $f$ such that
$$
 \widehat f(\omega)=\int_{\mathbb R}f(v)e^{iv\omega}\,dv
     =i/\omega\quad (|\omega|\ge b/2),\qquad
 \widehat f=0\quad (|\omega|\le b/4).
$$
We interpolate smoothly between these frequency ranges. One can take $f$ bounded and integrable with all absolute polynomial moments finite, allowing a jump at the origin. Define
$$
 D_s=\int_{\mathbb R} f(v)e^{iv H_s}V(A)e^{-iv H_s}\,dv,\qquad
 \dot Y_s=iD_sY_s,\qquad Y_0=I . \tag{3.12}
$$
Here $Y_s$ denotes the many-body spectral flow, distinct from the unsubscripted single-particle isometry of Section 3.2. The operator $D_s$ is Hermitian and preserves both relative electron numbers. Let $\widehat H_s=Y_s^\dagger H_sY_s$. In finite volume (3.12) is well defined for all $s$ without any prior gap assumption.

On any fixed bounded interval of $s$, the operators $\widehat H_s$, $D_s$ and their derivatives of any fixed order with respect to $s$ and along bounded field directions have decompositions of the form
$$
 \sum_{z\in V_L}\sum_{R\ge0} B_{z,R},\qquad
 \operatorname{supp} B_{z,R}\subseteq B(z,R),\qquad
 \|B_{z,R}\|\le C_p(1+R)^{-p}\quad\text{for every }p .
 \tag{3.13}
$$
The decompositions can be chosen covariantly under translations. For fixed $z,R$ the corresponding term has a thermodynamic limit whenever the local data converge. We recall how the estimates in [Locality and parameter derivatives](../../supplementary/Lieb-lattice-superconductivity/复核/局域性与参数导数.md) avoid volume factors for fields that act on every bond.

For each cell, decompose a local observable into differences of its normalized partial traces onto successive balls about that cell. The [fermionic Lieb–Robinson bound](https://arxiv.org/pdf/1705.08553#page=5) controls the error in restricting the real-time evolution under $H_s$ to a ball enlarged by $m$ cells. For a term initially supported in a ball of radius $l$, this error is bounded, up to a constant times its norm, by $(1+l)^2\min\{1,e^{c_1|v|-c_2m}\}$ for positive constants $c_1,c_2$. Splitting the sum over $m$ at $c_1|v|/c_2$ gives polynomial growth in $|v|$ for each fixed spatial moment.

Differentiating an evolution introduces a time integral of a commutator with the differentiated generator. In the local decomposition only intersecting supports contribute, since the terms of the generator are even. The number of possible centers for each radius grows polynomially in the two radii. Each fixed number of derivatives therefore requires only finitely many higher spatial moments and gives a polynomial bound in $|v|$. All such bounds are integrable against $|f(v)|$. For the subsequent evolution generated by $D_s$, the parameter interval is bounded and one can take the power of spatial decay arbitrarily large. Truncation to fixed balls, followed by the uniform tail bound, gives the asserted local limits. No gap in the full many-body spectrum is needed here.

Suppose that, within a fixed relative-number sector, a group of eigenvalues has remained at least $b/2$ away from the rest of the spectrum since the start of the flow. Then (3.12) unitarily transports the initial spectral projection to the current one. To check the sign, observe that
$$
 \dot{\widehat H}_s=Y_s^\dagger\big(V+i[H_s,D_s]\big)Y_s .
$$
In the instantaneous eigenbasis, the matrix elements of the operator in parentheses between the two spectral groups are
$(1+i\omega\widehat f(\omega))V_{\alpha\beta}=0$,
where $\omega=E_\alpha-E_\beta$. Equivalently, for the spectral projection $\Pi_s$, differentiating $[H_s,\Pi_s]=0$ and taking matrix elements between the groups gives $\dot\Pi_s=i[D_s,\Pi_s]$, since both diagonal blocks of the derivative of a projection vanish. No matrix elements connect distinct relative-number sectors, so level crossings in other sectors have no effect.

### 3.5 Relative bound in terms of the excitation number

The following lemma explains why (3.13) suffices to bound energy differences without a volume factor.

**Lemma.** Suppose $B=B^\dagger$ has a decomposition into even terms as in (3.13) and $B\Omega=c\Omega$. Then
$$
 -C N_{\rm ex}\le B-c\le C N_{\rm ex} \tag{3.14}
$$
as quadratic forms. The constant depends on only finitely many of the high-order decay bounds in the decomposition.

**Proof.** Take the Hermitian part of each term and subtract its vacuum expectation. Denote the resulting terms by $B_X$, where the label $X$ includes the center and radius. Let $P_X$ project onto the empty vacuum in $X$ and set $Q_X=1-P_X$. Then $P_X B_X P_X=0$, and the absolute value of the expectation of $Q_X B_X Q_X$ is at most $\|B_X\|\langle Q_X\rangle$. Since $Q_X\le\sum_{x\in X}N_{{\rm ex},x}$, summing over $X$ gives the bound required in (3.14) for these terms. It remains to treat $Q_X B_X P_X$ and its adjoint. We know only that the sum annihilates the vacuum. Individual terms need not do so.

Choose any total order on the cells. Decompose the local vector $B_X\Omega_X$ orthogonally according to the first cell $a$ carrying an excitation. Let $C_{X,a}$ map the local vacuum to the corresponding component and vanish on all vectors orthogonal to the local vacuum. This is an even operator supported in $X$, with norm at most $\|B_X\|$. Embed each local vector into the full system by placing the vacuum at all remaining sites. Then for each $a$,
$$
 \sum_{X\ni a} C_{X,a}\Omega=0 . \tag{3.15}
$$
This is precisely the component of $(B-c)\Omega=0$ in which the first excited cell is $a$.

Group the operators on the left by their original ball radius $r$ (here a summation index, independent of the hopping ratio) and denote each sum by $C_{a,r}$. It is supported in $B(a,2r)$ and its norm decays rapidly in $r$, since there are at most $C(1+r)^2$ possible centers. Set $w_{a,r}=\sum_{s\le r} C_{a,s}\Omega$. By (3.15) its norm equals that of the tail vector and hence also decays rapidly. Define the local operator $W_{a,r}=|w_{a,r}\rangle\langle0|$ on $B(a,2r)$, writing only the vectors inside the ball and extending the operator by the identity outside. Set $W_{a,-1}=0$. Then each operator
$$
 \widetilde C_{a,r}=C_{a,r}-W_{a,r}+W_{a,r-1}
$$
and its adjoint annihilate the vacuum. For the adjoint we use the orthogonality of every $w_{a,r}$ to the vacuum. The correction terms telescope upon summation over $r$. The norm of $\widetilde C_{a,r}$ still decays rapidly, and we can insert $Q_{B(a,2r)}$ on both sides and apply the estimate in the first paragraph. This proves the lemma.

### 3.6 Stability of the two gaps

Fix a field and a finite torus. Starting at $s=0$, track the gap between the lowest state and the remaining spectrum in the sector with relative numbers $(0,0)$, and the gap in the sector $(-1,1)$ between the states numbered $M^2$ and $M^2+1$ in order of increasing energy. Initially these gaps are at least $b,5b$, respectively. For now, consider the interval before either gap first drops to $b/2$.

Throughout this interval, $\widehat H_s$ preserves $\mathbb C\Omega$ and $P_2$. Set $c_s=\langle\Omega,\widehat H_s\Omega\rangle$. Then $\widehat H_s-H_0$ has $\Omega$ as an eigenvector. The first derivative bound in (3.13) with respect to $s$ gives a uniform decomposition of the form (3.13) for this difference divided by $s$. Applying (3.14) yields
$$
 H_0-Cs N_{\rm ex}
 \ \le\ \widehat H_s-c_s\ \le\ H_0+Cs N_{\rm ex}. \tag{3.16}
$$
Take $s$ such that $Cs<b/8$. On the orthogonal complement of the vacuum, the lower bound in (3.16) is at least $7b/8$. On $P_2$ the energies lie in the interval $2b\pm 2Cs$. In the sector $(-1,1)$, the energies on the orthogonal complement of $P_2$ are at least $(1-Cs/b)7b$. Both gaps are strictly greater than $b/2$. By continuity of the finite-dimensional spectrum, a sufficiently small uniform choice of $u_*>0$ precludes a first crossing of this threshold.

We can now define
$$
 \frac{E_S^+(A)}t=e_{\rm bare}(A)+c_u+bM,\qquad
 T_L(A,u)=P_2(\widehat H_u-c_u-2b)P_2
              \big|_{\operatorname{ran}P_2}.
$$
The values of $N_\uparrow-N_\downarrow$ in the two sectors are $M,M-2$, respectively. Restoring the Zeeman term therefore contributes exactly $-2b$ to the difference, proving (3.8). The energy $E_S^+/t$ is a sum of local vacuum expectations and single-particle diagonal entries, with the local limits given by (3.13).

At $s=0$, we have $T_L(A,0)=0$. By (3.12), $\dot{\widehat H}_0=V+i[H_0,D_0]$. Since $H_0$ is scalar on $P_2$ and vanishes on $\Omega$, the commutator contributes to neither block. The first-order term is therefore exactly the compression in (3.9). The second-order remainder is the compression of $\int_0^1(1-v)\,\partial_s^2\widehat H_s|_{s=vu}\,dv$ with the corresponding vacuum expectation subtracted. We must still check that compressing the local derivative bounds in (3.13) introduces no volume factor.

### 3.7 Compression, local limits, and gauge covariance

Subtract the vacuum expectation from each term in (3.13) and then restrict to $P_2$. If the support of a term misses both input positions $x,y$, the input is locally in the vacuum there. After subtraction, the term can only produce additional excitations on its support, so its compression vanishes. Otherwise the ball must contain $x$ or $y$, leaving at most $C(1+R)^2$ centers at each radius. If $x$ moves to $x'\ne x$, the support must contain both the old and new positions, and the same holds for $y,y'$. This gives (3.10) as well as absolute row and column sum bounds weighted by any fixed moment of the displacement. For field derivatives of every order, we again subtract vacuum expectations term by term and apply the same argument. At each fixed radius the local limits follow from (3.13), and the tails are uniformly controlled in the volume.

Finally, under the phase change $A\mapsto A+\partial\chi$, the basis covariance of Section 3.2 gives the single-particle phases $G_\chi$ for spin-up particles and $\bar G_\chi$ for spin-down particles in the quasiparticle representation. Holes carry the respective conjugate phases. The overall phase of the vacuum cancels under operator conjugation, so we may fix it to 1. All terms of $H_s$ transform in this way, and hence the same unitary conjugates $D_s,Y_s$ in (3.12). On $P_2$, both the spin-up hole and the spin-down particle acquire $\bar G_\chi$, giving (3.11). The same argument applies to translations. Complex conjugation sends $H_s(A)$ to $H_s(-A)$. Since $f$ is real and odd, $\overline{D_s(A)}=-D_s(-A)$, which implies $\overline{Y_s(A)}=Y_s(-A)$. This gives the required real structure of $T_L$.

The frequency cutoff in (3.12) depends only on the hopping ratio through $b$. It is independent of the level spacings within the one-spin-flip band. The relative bound (3.16) applies with the auxiliary field present. Once it is removed, the internal low-energy spectrum can be gapless. This completes the construction used to prove the static response theorem.

<a name="sec-4"></a>

## 4. Single-electron and pair-breaking thresholds

The two weights used to compute the response both have total particle number $3M$ in the repulsive model. Adding a single electron to the attractive system takes us outside that sector. The same is true of a spin flip at fixed total particle number in the attractive system. We now use the zero-field spectral flow without restricting it to the two subspaces it transports.

### 4.1 Spin imbalance and the charge gap

Let $\mathcal E_\pm(n_\uparrow,n_\downarrow)$ be the lowest energy of $H_\pm(0)$ at fixed spin populations, with $+$ denoting repulsion and $-$ attraction. Both Hamiltonians use the centered interaction. Let $E_+(N)$ be the minimum over spin populations with total particle number $N$, and write $E_*=E_+(3M)$. The particle–hole transformation gives

$$
 \mathcal E_-(n_\uparrow,n_\downarrow)
       =\mathcal E_+(n_\uparrow,3M-n_\downarrow).
$$
The [spin multiplet at half filling](#sec-2) then implies that the spin-balanced attractive model satisfies $\mathcal E_-(n,n)=E_*$ for $M\le n\le2M$.

**Theorem (energy thresholds).** For each fixed $0<r<1$, there exist constants $c,C>0$ depending only on $r$ such that, for $0<U/t\le c$ and all sufficiently large $L$, we have, for all particle numbers,
$$
 \boxed{\quad
 \mathcal E_-(n_\uparrow,n_\downarrow)-E_*
 \ge \left(\frac U4-C\frac{U^2}t\right)|n_\uparrow-n_\downarrow| .
 \quad} \tag{4.1}
$$
If $M\le n_\uparrow,n_\downarrow\le2M$, we also have
$$
 \boxed{\quad
 \mathcal E_-(n_\uparrow,n_\downarrow)-E_*
 \le\left(\frac U4+C\frac{U^2}t\right)|n_\uparrow-n_\downarrow| .
 \quad} \tag{4.2}
$$
At a balanced filling $M<n<2M$, adding or removing one electron raises the minimum energy by $U/4+O_r(U^2/t)$, where we minimize over the entire resulting odd-particle sector. At fixed total number $2n$, the minimum cost of changing the physical spin component $S^z$ from 0 to 1 is $U/2+O_r(U^2/t)$. The spin here is that of the attractive model. It is distinct from the spin of the repulsive model used in the stiffness calculation. Centering the interaction fixes the chemical potential convention. For an uncentered interaction the corresponding linear term must be restored in the single-electron energy difference.

**Charge gap in the repulsive model.** For every $d=N-3M$, the repulsive model satisfies
$$
 E_+(3M+d)-E_*\ge\left(\frac U4-C\frac{U^2}t\right)|d|.
$$
For $|d|\le M$, we have the uniform expansion
$$
 \boxed{\qquad E_+(3M+d)-E_*=\frac U4|d|+O_r\!\left(\frac{U^2}t|d|\right).\qquad} \tag{4.3}
$$
Thus the second difference of the energy with respect to charge at half filling is $U/2+O_r(U^2/t)$. This gives a weak-coupling charge gap uniform in the volume for arbitrarily small fixed positive repulsion. The filling remains pinned at half filling at least throughout the interval $|\mu|<U/4-CU^2/t$ around zero chemical potential.

[Grover](https://arxiv.org/pdf/2612.19847#page=1) gives a bound for all particle numbers on general graphs at strong coupling. The lower bound of [Goto, Koma, and Yoshida](https://arxiv.org/pdf/2509.19780#page=19) for a class of single-fermion excitations on the Lieb lattice assumes strong coupling and low density. The difficulty here is the abundance of low-energy neutral fluctuations at very weak coupling. We compare two operators directly on the full Fock space, allowing arbitrarily many such fluctuations.

### 4.2 Spin symmetry of the zero-field spectral flow

We work with the repulsive Hamiltonian in units of $t$. In the [orthonormal band basis](#sec-3) at zero field, the three orbitals of each cell are real and identical for the two spin species. Their occupations in $\Omega$ are two, one, and zero in order of increasing band energy, with spin up in the flat band. Define
$$
 N_{\rm h}=\sum_{x,\sigma}(1-n_{x,-,\sigma}+n_{x,+,\sigma}),\qquad
 N_0=\sum_{x,\sigma} n_{x,0,\sigma}.
$$
Here the high-energy excitation number $N_{\rm h}$ counts only holes in the negative band and particles in the positive band. The earlier number $N_{\rm ex}$ also counted flat-band excitations. Let $H_{\rm b}$ be the free Hamiltonian without the auxiliary magnetic field, with its expectation in $\Omega$ subtracted. The single-particle gap $\Delta=\sqrt2(1-r)$ gives
$$
 \Delta N_{\rm h}\le H_{\rm b}\le \sqrt2(1+r) N_{\rm h}. \tag{4.4}
$$

Let $V$ be the interaction coefficient and $Y_s$ the spectral flow constructed above. Although we introduced an auxiliary term $-b(N_\uparrow-N_\downarrow)$, the real-time evolution in the generator satisfies
$$
 e^{iv(H_{\rm b}+sV-b(N_\uparrow-N_\downarrow))}
       V e^{-iv(H_{\rm b}+sV-b(N_\uparrow-N_\downarrow))}
 =e^{iv(H_{\rm b}+sV)}V e^{-iv(H_{\rm b}+sV)} .
$$
Indeed, $H_{\rm b},V$ both conserve the particle numbers of the two spin species separately. The right-hand side is invariant under all spin rotations, so $Y_s$ **commutes with every component of the total spin and with the total particle number**. Using holes in the filled bands as quasiparticles is just a choice of coordinates. Upon returning to electron operators for the orthonormal band orbitals, spin rotations at zero field act within each cell.

Subtracting the half-filling energy, we define
$$
 \mathcal K_u=Y_u^\dagger(H_+/t)Y_u-E_*/t .
$$
The spectral flow sends $\Omega$ to the ground state at the highest weight. By the [ground-state spin identity](#sec-2), this energy is $E_*$, so $\mathcal K_u\Omega=0$. Equivalently, we could use the energy of the highest-weight state as the subtraction constant. The full-space lower bound below also proves its minimality.

Locality of the spectral flow and Taylor expansion in $u=U/t$ with integral remainder give
$$
 \mathcal K_u=H_{\rm b}+uB+u^2 R_u . \tag{4.5}
$$
Both $B,R_u$ conserve particle number and are invariant under spin rotations, and $B\Omega=R_u\Omega=0$. Each operator is a sum of even fermionic terms centered at the cells and supported in balls of radius $R$. For every $p$, the norm of each term is at most $C_p(1+R)^{-p}$, with constants uniform in small $u$ and system size. To remove the scalar part, we subtract the expectation in $\Omega$ term by term. If the original operator has the stated symmetries, averaging each local term over particle-number phases and the spin rotation group gives a local decomposition with the same symmetries.

### 4.3 A comparison operator in the flat band

Take the partial expectation $\mathbb E_{\rm h}$ with the negative and positive bands in their reference occupations, leaving all zero-band degrees of freedom free. Extend the resulting even operator to the full system by the identity on the two dispersive bands. Since $H_{\rm b}$ vanishes on this subspace, the spectral-flow commutator in $B$ in (4.5) vanishes under this compression. Hence
$$
 \mathbb E_{\rm h}B=\mathbb E_{\rm h} V-\langle\Omega,V\Omega\rangle=:G .
$$
Two estimates on $G$ play different roles. A lower bound in terms of the net charge fixes the coefficient in the gap. A second bound in terms of local occupancy and spin controls the remainder in (4.5), including states with no net excess charge.

In this section $P$ denotes the flat-band projection on the finite torus. At each edge site $a$, we have $p_a=P_{aa}=1/2$ and set $u_a=P|a\rangle/\sqrt{p_a}$. Write $T_a=n_\uparrow(u_a)+n_\downarrow(u_a)-1$. For each spin, the expected occupation of the negative band at $a$ is $(1-p_a)/2$. The two density factors in the centered interaction therefore each compress to $p_a(n_\sigma(u_a)-1/2)$, while the flat-band component vanishes at the center sites. Using $n_\sigma(u_a)^2=n_\sigma(u_a)$ and subtracting the expectation in the fully polarized state gives
$$
 G=\tfrac12\sum_{a\ {\rm edge\ site}}p_a^2 T_a^2
    =\tfrac14\sum_a p_a T_a^2,\qquad
 G\ge\tfrac14|N_0-M| . \tag{4.6}
$$
From now on, sums involving $u_a$ run only over edge sites. The last inequality follows by using $T_a^2\ge\pm T_a$ and $\sum_a p_a T_a=N_0-M$ and then decomposing into sectors of fixed $N_0$.

Let $d_x$ project onto the states in which the orthonormal zero-band orbital $x$ is empty or doubly occupied. Let $P^-_{xy}$ project onto the states in which two neighboring zero-band orbitals are both singly occupied and their spins form a singlet. Set
$$
 D_0=\sum_x d_x+\sum_{x\sim y}P^-_{xy}.
$$
Here $D_0$ denotes an operator on Fock space, distinct from the curvature matrix $\mathsf D_0$ and the spectral-flow generator at $s=0$. We claim that
$$
 \boxed{\qquad D_0\le C G .\qquad} \tag{4.7}
$$
The [flat-band overlaps in the curvature calculation](#sec-2) connect sites of each edge type to nearest neighbors in both directions. The two types also have nonzero overlap within a cell. More explicitly, the absolute values of the corresponding projection entries are bounded below by $r(1-r)^2/[4(1+r)^4]$ and $(1-r)^2/[2(1+r)^2]$, respectively, as shown in the [charge and spin comparison](../../supplementary/Lieb-lattice-superconductivity/复核/平带电荷与自旋比较.md). Thus the normalized overlaps on these links are bounded away from zero uniformly in $L$. The [path estimate for intraband hopping](../07-Nearly-flat-band-ferromagnetism/paper.md#sec-2) gives, for each displacement $z$ and pair of endpoint types,
$$
 \sum_a\|\rho(|u_a\rangle\langle u_{a+z}|)\psi\|^2
      \le C(1+|z|)^2\langle G\rangle_\psi,\qquad
 \rho(A)=\mathrm d\Gamma(A)-\operatorname{Tr}A .
$$
Here $\mathrm d\Gamma$ acts on both spins in the flat band and the trace is over orbitals. To recall the path argument, set $X_{ij}=\rho(|u_i\rangle\langle u_j|)$ and $b_i=\|T_i\psi\|$. On a link of overlap $\zeta=\langle u_i,u_j\rangle$, the identity $2\zeta X_{ij}=[T_i,T_j]+[T_i,[T_i,T_j]]+2|\zeta|^2T_i$ bounds $\|X_{ij}\psi\|$ by $C(b_i+b_j)$.

To move one endpoint from $i$ to $j$ with an additive error, take the unit vector $v$ proportional to $u_i+(\bar\zeta/|\zeta|)u_j$. Reflection in the hyperplane normal to $v$ takes $u_i$ to $-(\bar\zeta/|\zeta|)u_j$. Its Fock-space implementer $\mathcal U=\exp(i\pi\rho(|v\rangle\langle v|))$ satisfies $\|(\mathcal U^\dagger-I)\psi\|\le C(b_i+b_j)$ by the link bound. Conjugating $X_{ai}$ reflects both of its orbitals. The change in the first orbital contributes a multiple of $\rho(|v\rangle\langle u_j|)$ controlled by the same bound. Since $\|X_{ai}\|\le3$, we get $\|X_{aj}\psi\|\le\|X_{ai}\psi\|+C(b_i+b_j)$. Iterating from $X_{aa}=T_a$, squaring by Cauchy–Schwarz, and summing over translated paths gives one factor of path length from squaring and one from counting translates. This gives the stated quadratic dependence on $1+|z|$.

We now expand the orthonormal orbitals $\eta_x$ as
$\eta_x=\sum_a\sqrt{p_a}\langle a|\eta_x\rangle u_a$.
Since $\eta_x$ is exponentially localized, we can first fix the displacements and take the $\ell^2$ norm over $x$, then sum over the displacements at both ends using the triangle inequality. This yields
$$
 \sum_x\|\rho(|\eta_x\rangle\langle\eta_{x+e}|)\psi\|^2
      \le C\langle G\rangle_\psi,\qquad e=0,\pm e_1,\pm e_2.
$$
The case $e=0$ gives $d_x$. For $e\ne0$, the squared modulus of the directed hopping operator preserves the occupation of each of the two sites. It equals $2P^-_{x,x+e}$ on the subspace where both sites are singly occupied and is nonnegative elsewhere. This proves (4.7).

### 4.4 Local terms that annihilate the entire symmetric spin multiplet

The relative bound used in the two-body reduction counted every excitation above a single fully polarized vacuum. We need a bound that vanishes throughout the symmetric spin multiplet, including at weights far below the highest one.

**Lemma.** Suppose $R$ is Hermitian, has the locality properties and symmetries of $B,R_u$ in (4.5), and satisfies $R\Omega=0$. Then for every unit vector,
$$
 \begin{aligned}
 |\langle R\rangle|&\le C\langle N_{\rm h}+D_0\rangle,\\
 \big|\langle R-\mathbb E_{\rm h}R\rangle\big|
       &\le C\sqrt{\langle N_{\rm h}\rangle
                     \langle N_{\rm h}+D_0\rangle}.
 \end{aligned} \tag{4.8}
$$
The second bound contains an additional factor that singles out excitations in the dispersive bands. This factor is essential for retaining the coefficient $U/4$ in (4.1). See [Local maximal spin and relative bounds](../../supplementary/Lieb-lattice-superconductivity/复核/局域最高自旋与相对界.md) for an independent derivation.

**Proof.** For each ball $X$, let $\mathcal G_X$ be the local subspace in which the negative and positive bands have their reference occupations, each zero-band orbital is singly occupied, and the spins in these orbitals are totally symmetric. Its highest-weight vector is $\Omega_X$, its spin is $|X|/2$, and we denote its projection by $P_X^{\rm g}$.

We first show that $R$ is a sum of rapidly decaying local Hermitian terms, each of which annihilates the corresponding $\mathcal G_X$ on both sides. Start with the symmetric decomposition from Section 4.2 and subtract the expectation in $\Omega_X$ term by term. This leaves the sum unchanged. For each term $R_X$, the vector $R_X\Omega_X$ still has $S^z$ equal to $|X|/2$. If the three band orbitals in each cell retained their reference occupations $2,1,0$, the only vector of this weight up to a scalar would be $\Omega_X$. Subtracting the expectation has removed this component. Thus in every remaining configuration some cell has band occupations different from $2,1,0$.

Fix a total order and decompose the output orthogonally according to the first cell $a$ with such a deviation. The corresponding projection $D_{X,a}$ commutes with spin rotations and particle number. We obtain
$$
 R_X P_X^{\rm g}=\sum_{a\in X} C_{X,a},
 \qquad C_{X,a}=D_{X,a} R_X P_X^{\rm g}.
$$
This identity holds first on the highest-weight vector and then, by symmetry, on the whole multiplet. After we subtract these terms and their adjoints, the remaining local operator already annihilates $\mathcal G_X$ on both sides. Since $R\Omega=0$, for each $a$ separately we have $\sum_X C_{X,a}\Omega=0$.

Group these terms by the original ball radius $n$, writing the resulting sums as $C_{a,n}$. They are supported in $Y=B(a,2n)$ and decay rapidly in $n$. Let $v_{a,n}=\sum_{s\le n}C_{a,s}\Omega$. This is the negative of the tail vector, so its norm also decays rapidly. After factoring out the fixed state $\Omega$ outside the ball, $v_{a,n}$ has the same particle number and spin weight in $Y$ as $\Omega_Y$ and is annihilated by $S^+_Y$. Indeed, each term commutes with simultaneous spin rotations of all orbitals in $Y$. The vector also has an occupation deviation at $a$.

Define $W_{a,n}$ to vanish on the orthogonal complement of $\mathcal G_Y$. On $\mathcal G_Y$, let it send $\Omega_Y$ to $v_{a,n}$ and determine the remaining images by applying the spin-lowering operator repeatedly to both vectors with the same normalization factors. The two families consist of highest-weight vectors of the same total spin and their descendants. Thus the map intertwines spin rotations, its norm is exactly $\|v_{a,n}\|$, and its adjoint annihilates $\Omega_Y$. If $v_{a,n}=0$, take the zero operator. Equivalently, inside the ball we can write $W_{a,n}=(\sum_{s\le n}C_{a,s})P_Y^{\rm g}$ directly, since the image of the highest-weight vector uniquely determines a spin intertwiner on this irreducible representation. It follows that the operator
$$
 C_{a,n}-W_{a,n}+W_{a,n-1},\qquad W_{a,-1}=0
$$
and its adjoint annihilate $\mathcal G_Y$ on both sides. Here we extend $W_{a,n-1}$ by the identity to the larger ball. The definition of the partial sums gives cancellation on the highest-weight vector, and rotation symmetry gives cancellation on all other weights. The correction terms telescope when summed over the radii. This proves the desired local decomposition. A rank-one vacuum correction alone would not ensure the same estimates for every spin direction in the zero band.

For each new local term $B_X$, set $Q_X=I-P_X^{\rm g}$. We have
$$
 Q_X\le
 \sum_{x\in X}(N_{{\rm h},x}+d_x)+C(1+\operatorname{diam}X)^p
                         \sum_{\substack{x\sim y\\x,y\in X}}P^-_{xy} . \tag{4.9}
$$
It suffices to prove this when all occupations agree with the reference values. The totally symmetric projection is the average over all spin permutations. Each permutation is a product of at most $|X|$ transpositions. Each transposition can be realized by at most $2|X|$ nearest-neighbor exchanges along a path in the connected ball. Telescoping and unitarity bound $\|(I-U_\pi)\phi\|^2$ by a fixed polynomial in $|X|$ times the sum of squared differences under nearest-neighbor exchanges. This sum is $4\sum\langle P^-_{xy}\rangle$. Averaging over permutations gives (4.9). Large balls on the torus are also connected, and their volumes grow at most quadratically.

Since $B_X=Q_X B_X Q_X$, the absolute value of its expectation is at most $\|B_X\|\langle Q_X\rangle$. Rapid decay in the radius absorbs both the polynomial in (4.9) and the number of balls containing each site. Summation proves the first bound in (4.8).

Let $P_X^{\rm h}$ project onto the states with no excitations in the negative or positive band inside the ball. The operator $\mathbb E_{\rm h}B_X$ still annihilates $\mathcal G_X$, and $B_X'=B_X-\mathbb E_{\rm h}B_X$ satisfies
$$
 P_X^{\rm h}B_X'P_X^{\rm h}=0,\qquad
 B_X'=Q_X B_X' Q_X .
$$
Decompose the expectation into blocks with respect to $P_X^{\rm h}$ and its orthogonal complement. Every surviving term contains $1-P_X^{\rm h}$ on at least one side, and we can retain $Q_X$ on the other. Hence
$$
 |\langle B_X'\rangle|\le C\|B_X\|
  \sqrt{\langle1-P_X^{\rm h}\rangle\langle Q_X\rangle}.
$$
Applying the weighted Cauchy–Schwarz inequality to the sum over $X$ and using $1-P_X^{\rm h}\le\sum_{x\in X}N_{{\rm h},x}$ and (4.9) gives the second bound in (4.8). This proves the lemma.

### 4.5 Operator comparison for all particle numbers

For an arbitrary unit vector write $a=\langle N_{\rm h}\rangle$ and $g=\langle G\rangle$. In (4.5), apply the second bound in (4.8) to $B-G$ and the first to $R_u$. With (4.7) this gives
$$
 \big|\langle\mathcal K_u-H_{\rm b}-uG\rangle\big|
       \le C u\sqrt{a(a+g)}+C u^2(a+g). \tag{4.10}
$$
Use $\sqrt{a(a+g)}\le a+\sqrt{ag}$, followed by $Cu\sqrt{ag}\le(\Delta/4)a+C' u^2 g$. For sufficiently small $u$, (4.4) now yields
$$
 \boxed{\qquad
 \mathcal K_u\ge (\Delta/2)N_{\rm h}+u(1-Cu)G .
 \qquad} \tag{4.11}
$$
On the subspace with no excitations in the dispersive bands, (4.10) directly gives
$$
 \boxed{\quad
 |\langle\mathcal K_u\rangle-u\langle G\rangle|
                 \le C u^2\langle G\rangle .
 \quad} \tag{4.12}
$$
The compressed quadratic form estimate (4.12) does not require this subspace to be invariant under the full Hamiltonian. The lower bound (4.11) on the full space controls any additional energy lowering due to coupling to the remaining states.

In the sector $N=3M+d$, the deviation in the zero band and the net deviation in the two dispersive bands sum to $d$, so
$$
 |d|\le |N_0-M|+N_{\rm h}.
$$
These number operators are simultaneously diagonalizable. Combining (4.6) and (4.11) with $\Delta/2\ge u(1-Cu)/4$ gives $\mathcal K_u\ge u(1-Cu)|d|/4$. Restoring $t$ and undoing the transformation yields the lower bounds in (4.1) and (4.3).

To prove matching upper bounds, consider the repulsive model first. Fill the negative band with both spins and leave the positive band empty. For $d\le0$, choose any $M+d$ orthonormal zero-band orbitals and occupy each with a spin-up electron. On the subspace with no spin-down electrons in the zero band, each $T_a$ takes only the values $0,-1$, so the lower bound in (4.6) is attained. For $d\ge0$, fill all spin-up states in the zero band and add any $d$ spin-down electrons. Each $T_a$ now takes only the values $0,1$, and equality holds again. Both constructions give highest-weight states of total spin $(M-|d|)/2$. Spin lowering gives all weights of the multiplet, and since $G$ commutes with spin rotations, we still have $g=|d|/4$. Equation (4.12) then gives the upper bound in (4.3). These trial states are in spectral-flow coordinates. To recover the physical electron states we apply $Y_u$ to them.

More explicitly, suppose that both spin populations in the repulsive model lie in $[M,2M]$. In the trial subspace above with no excitations in the dispersive bands, the required zero-band occupations are $k_\sigma=N_\sigma-M$. Since $0\le k_\sigma\le M$ and $k_\uparrow+k_\downarrow=M+d$, we have $|k_\uparrow-k_\downarrow|\le M-|d|$. Thus the required weight belongs to the multiplet just constructed. Replacing the spin-down electron number by $3M-n_\downarrow$ preserves the interval $[M,2M]$ and turns $d$ into $n_\uparrow-n_\downarrow$ in the original attractive model. This proves (4.2) and completes the proof of the theorem.

### 4.6 Odd-particle sectors and the spin gap

For an odd total electron number, every division into spin populations satisfies $|n_\uparrow-n_\downarrow|\ge1$. At the interior fillings in question we can attain equality, proving the result for the full odd-particle sector. At fixed even total electron number, suppose we require nonzero total spin. By spin-rotation symmetry, every allowed nonzero integer-spin multiplet contains weight 1, so the corresponding minimum energy is precisely the energy in the $S^z=1$ sector given above. At interior fillings, adding or removing an entire pair costs exactly zero energy because the neighboring balanced particle numbers remain in the same pseudospin multiplet.

These are bounds on minimum energies. They give a positive gap and a first-order expansion uniform in the volume. They do not imply a pole of the single-electron Green function or convergence of the even–odd energy difference at fixed $U$ as $L\to\infty$. Hopping that breaks the bipartite structure or the band touching at $r=1$ would require a separate argument for the spin symmetry or the auxiliary gap.

<a name="sec-5"></a>

## 5. Finite-flux barriers and asymptotic half-periodicity

The [static response](#sec-2) fixes the curvature at zero twist. Even a positive curvature and an exact half-period would leave the barrier undetermined. For instance, $\sin^2 s/(1+L^2\sin^2 s)$ has period $\pi$ and curvature 2 at zero, but its value at $\pi/2$ tends to zero. The pair-breaking threshold was also proved at zero field and cannot be used to assume a spin gap at arbitrary flux.

What extends to finite flux is the local operator comparison used to prove that threshold. The costs of a dispersive-band excitation, an empty or doubly occupied flat-band orbital, and a local spin singlet can all be estimated on balls small enough to admit a single gauge. On larger scales we must keep track of winding around the torus. This allows the minimizing state to change even at a crossing of energy branches.

### 5.1 Energy at an arbitrary twist

Return to balanced populations $N_\uparrow=N_\downarrow=M+\ell$ in the [three-band attractive model](../../supplementary/Lieb-lattice-superconductivity/选题.md), now with $1\le\ell\le M-1$. Denote the ground-state energy $E_{\ell,L}(\theta/L)$ by $E_L(\theta)$ for $\theta=(\theta_1,\theta_2)$. An electron acquires a phase $e^{i\theta_i}$ upon winding once around cycle $i$, so a change of $\pi$ corresponds to a flux shift of $hc/(2e)$. Set
$$
 w=\frac{\ell(M-\ell)}{M^2},\qquad
 d(\theta)=\operatorname{dist}(\theta,\pi\mathbb Z^2).
$$
Let $\theta_0$ denote any nearest point of $\pi\mathbb Z^2$ in Euclidean distance. We write $O(L^{-\infty})$ for a quantity that is $O_p(L^{-p})$ for every $p>0$. This notation implies no exponential bound.

**Theorem (finite flux).** For fixed $0<r<1$, take a sufficiently small coupling $0<U/t<u_*(r)$. For all sufficiently large $L$, we have, uniformly over all interior particle numbers and all twists,
$$
 \boxed{\quad
 c_r U w\,d(\theta)^2\ \le\ E_L(\theta)-E_L(\theta_0)\
                  \le C_r U w\,d(\theta)^2 .
 \quad} \tag{5.1}
$$
Every half-flux point is a strict local minimum, and all global minima lie in $\pi\mathbb Z^2$. The energy differences between half-flux points and the differences between adjacent segments of the energy curve satisfy
$$
 \begin{aligned}
 |E_L(\pi n)-E_L(0)|&=t\,O(L^{-\infty}) \quad(n\in\mathbb Z^2),\\
 |E_L(\theta+\pi e_i)-E_L(\theta)|
     &\le \frac{C_r U w}{L^2}\,d(\theta)^2+t\,O(L^{-\infty}),
       \quad i=1,2 .
 \end{aligned} \tag{5.2}
$$
The size threshold may depend on $r,U/t$. At a fixed interior filling fraction the midpoint between adjacent half-flux points costs energy of order $U$ even in the two-dimensional thermodynamic limit. In contrast, if $\ell=1$ or $M-1$, the midpoint energy above the nearest minimum is of order $U/L^2$. The second line of (5.2) compares the whole energy curve with its translate by $hc/(2e)$, including twists away from the minima.

We first transfer the zero-field comparison to the torus with flux, with an error smaller than any inverse power of $L$. Winding exchanges control the barrier, while a common twist of the two spin species in the repulsive model controls the difference between the two segments. Finally, a neutral gap at each half-flux point allows us to remove the additive error from (5.1) for arbitrarily small twists.

### 5.2 Local gauge transformations in the presence of flux

After the particle–hole transformation on the down spins, the repulsive model has $3M$ electrons with $(N_\uparrow,N_\downarrow)=(M+\ell,2M-\ell)$. We allow independent twists
$$
 \theta_\uparrow=\varphi+\theta,\qquad
 \theta_\downarrow=\varphi-\theta .
$$
Here $\varphi$ is a common twist, and the original problem corresponds to $\varphi=0$. Adding $2\pi$ to any component of either spin twist gives an exact gauge equivalence, so it suffices to consider a fixed bounded interval of angles.

Use the zero-field band coordinates and the reference state $\Omega$ of the [single-electron gap estimate](#sec-4). In units of $t$, with the same zero-field ground-state energy subtracted, the Hamiltonian after the number-preserving spectral flow is
$$
 \mathcal K=H_{\rm b}+u B+u^2 R,\qquad G=\mathbb E_{\rm h}B . \tag{5.3}
$$
We suppress the subscript $u=U/t$ on $\mathcal K$ and $R$. The free term $H_{\rm b}$ measures the excitation energy in the dispersive bands, and $\mathbb E_{\rm h}$ takes their partial expectation in the reference state. The operators $B,R$ are spin invariant and annihilate $\Omega$ exactly. For each of the three terms we use a local decomposition with norms bounded by $C_p(1+s)^{-p}$ for every fixed $p$ at each center and support radius $s$.

For a local term $O_X$ supported in a ball of radius $s<L/20$, lift the ball to the infinite lattice and transform the creation operators inside it by
$$
 c_{z,\alpha,\sigma}^\dagger\longmapsto
      e^{-i\theta_\sigma\cdot\widetilde z/L}
               c_{z,\alpha,\sigma}^\dagger . \tag{5.4}
$$
Here $\alpha$ labels the orthonormal band orbitals. Annihilation operators acquire the conjugate phase. Each term preserves both particle numbers, so translating the entire lift does not affect the result. We discard terms on larger balls, whose norms sum to $O(L^{-\infty})$. Denote this operation by $\mathfrak t_{\theta,\varphi}$, often abbreviated to a superscript $A$.

We use two facts proved in [Local twists and unitary transformations](../../supplementary/Lieb-lattice-superconductivity/复核/局部扭转与酉变换.md).

1. If we apply (5.4) term by term to different rapidly decaying local decompositions of the same operator, the results differ by $O(L^{-\infty})$ in the operator norm of the full sum. Taking commutators is also compatible with termwise twisting up to an error of the same order.
2. For the two prescribed twists, subtract **the same zero-field energy** from the full repulsive Hamiltonian as in (5.3) and divide by $t$. In every sector with fixed spin populations, the resulting operator is unitarily equivalent to
$$
 \mathcal K^A=H_{\rm b}^A+u B^A+u^2 R^A \tag{5.5}
$$
  up to an error of $O(L^{-\infty})$ in the operator norm of the full sum.

We outline the two steps behind the second assertion to explain how the argument accommodates flux that cannot be gauged away globally. First, for each cell $a$, define the normalized local trace $\mathbb E_a$ that removes the operator dependence on that cell. Fix a total order and successively apply $(I-\mathbb E_a)\prod_{c<a}\mathbb E_c$ to extract the component whose first nonscalar site is the specified cell. Include the final scalar term as well. These linear maps have norm at most 2 and preserve locality of the support. For a sum of terms on small balls, each extracted component is supported in a ball of twice the radius centered at $a$. Thus (5.4) acts on it by a single local unitary conjugation. Twisting a collection of small-ball terms with cancellations can increase the norm of their sum by at most a factor of $1+2M$. This suffices to control the error from truncating the tails first. Intersecting small balls admit a common lift, and even fermionic terms on disjoint balls commute, so the same argument handles commutators.

Second, the single-particle band basis in a uniform field follows directly from the zero-field Bloch basis by the shift $k\mapsto k+\theta_\sigma/L$. Its real-space kernel is the periodization of the infinite-lattice kernel with the phase in (5.4). Exponential tails control nonlocal winding contributions. Thus in the band basis, before we apply the spectral flow, the full model agrees with the locally twisted zero-field model to the stated accuracy. Write conjugation by the zero-field spectral flow as a commutator differential equation in reversed parameter time and apply (5.4) term by term. This gives the equation with the twisted generator plus an error of norm $O(L^{-\infty})$. Since the generator is Hermitian, integrating the error by unitary evolution over a finite parameter interval introduces no amplification factor growing exponentially in the volume. This accounts for the unitary transformation in (5.5).

### 5.3 Energy comparison on the full space in the presence of flux

Keep the dispersive excitation number $N_{\rm h}$, the empty-or-double-occupancy projections $d_z$, and the nearest-neighbor singlet projections $P^-_{xy}$ from the zero-field comparison. Local twists leave occupation numbers unchanged but modify the phase of a spin exchange. We therefore use
$$
 D_\theta=\sum_z d_z+\sum_{x\sim y}(P^-_{xy})^A . \tag{5.6}
$$
Here $x\sim y$ denotes an undirected nearest-neighbor bond. The operator $D_\theta$ is independent of the common twist $\varphi$ because a nearest-neighbor spin exchange leaves the total occupation of each site unchanged. Set $a=\langle N_{\rm h}\rangle,\ d=\langle D_\theta\rangle$. In this section $d$ does not denote the distance in twist space. Below, $\delta_L$ denotes a nonnegative quantity of order $O(L^{-\infty})$ that may vary from line to line. All bounds are uniform over the fixed range of angles.

**Lemma.** For any unit vector,
$$
 c(a+u d)-\delta_L\le
      \langle\mathcal K^A\rangle\le C(a+u d)+\delta_L . \tag{5.7}
$$
For either coordinate direction $e_i$, we also have
$$
 \left|\left\langle
 \frac{\mathcal K^{(\theta,\pi e_i)}+\mathcal K^{(\theta,-\pi e_i)}}2
                -\mathcal K^{(\theta,0)}
             \right\rangle\right|
 \le \frac{C}{L^2}(a+u d)+\delta_L . \tag{5.8}
$$
All three terms in (5.8) act in the same orthonormal band coordinates. The lemma requires $u$ to lie below a positive constant depending only on $r$. We impose no condition on the total particle number of the state until we take the minimum of the full spectrum.

#### 5.3.1 The local maximal-spin condition persists on small balls

First apply the [local maximal-spin decomposition](../../supplementary/Lieb-lattice-superconductivity/复核/局域最高自旋与相对界.md) separately to the zero-field operators $B,R$. Each local term annihilates on both sides the local subspace with no dispersive-band excitations, one flat-band electron per cell, and totally symmetric spins. Let $Q_X$ project onto its orthogonal complement. After local conjugation on a ball of radius $s$, the [zero-field bound on the local projection](#sec-4) gives
$$
 Q_X^A\le\sum_{z\in X}(N_{{\rm h},z}+d_z)
       +C(1+s)^p\!\sum_{\substack{x\sim y\\x,y\in X}} (P^-_{xy})^A .
 \tag{5.9}
$$
The projection $Q_X^A$ is also independent of $\varphi$ because the total charge of each cell is fixed in the local symmetric subspace. Local twisting is compatible with the partial expectation over the dispersive bands. Thus $G^A$, obtained by applying $\mathbb E_{\rm h}$ to the same decomposition, annihilates the twisted totally symmetric flat-band subspace inside the ball and acts by the identity on the dispersive bands. Each term of $B^A-G^A$ vanishes when compressed on both sides to the subspace with no dispersive-band excitations in the ball.

Sum (5.9) with the local norms as weights. Then decompose into blocks using the projection for the dispersive bands and apply Cauchy–Schwarz as in the [zero-field mixed estimate](#sec-4). This gives
$$
 |\langle R^A\rangle|\le C(a+d),\qquad
 |\langle B^A-G^A\rangle|\le C\sqrt{a(a+d)},\qquad
 |\langle G^A\rangle|\le C d . \tag{5.10}
$$
All terms here use the decompositions just specified. For other decompositions it suffices to add $\delta_L$. The operator $H_{\rm b}^A$ is the local twist of the free particle and hole energies in the two gapped dispersive bands. The Bloch shift gives
$c a-\delta_L\le\langle H_{\rm b}^A\rangle\le C a+\delta_L$.

#### 5.3.2 A lower bound for the flat band in the presence of flux

It remains to prove
$$
 \langle G^A\rangle\ge c\,d-\delta_L . \tag{5.11}
$$
See [Flat-band comparison under twists](../../supplementary/Lieb-lattice-superconductivity/复核/扭角下的平带比较.md) for details. We explain why the lack of a globally defined real phase on the torus poses no obstacle here.

At zero field, $G=\frac18\sum_a T_a^2$, where $a$ here denotes a physical edge site and $T_a$ is the total occupation of the normalized projected orbital minus one. This orbital is exponentially localized. Truncate each $T_a$ about its center at a radius equal to a sufficiently small fixed fraction of $L$. We can then twist each one locally to obtain $T_a^A$, renormalizing the orbital after truncation to the ball. The sum of squares of these finitely supported operators satisfies
$$
 \left\|G^A-\tfrac18\sum_a (T_a^A)^2\right\|\le\delta_L
$$
by the exponentially small truncation error and the independence of the decomposition established in Section 5.2.

To control a nearest-neighbor hop between orthonormal flat-band orbitals, first express both endpoints as exponentially localized linear combinations of normalized projected orbitals. Truncate at distance $\eta L$ with $\eta>0$ sufficiently small. Any pair of retained endpoints can be connected by a path of short links of length at most $C(1+\text{distance})$, entirely within a single ball that admits a lift. Use the same local gauge on this ball for the **entire path** and apply the zero-field [path estimate](../07-Nearly-flat-band-ferromagnetism/paper.md#sec-2). The occupation errors along the path are each $\|T_a^A\psi\|$ plus an exponentially small truncation tail. Sum the squares over all starting points, then sum over the offsets at the two ends with their exponentially decaying weights. This costs only a fixed factor. The argument controls both the empty-or-double-occupancy projections at zero displacement and the nearest-neighbor singlet projections with their phases, proving (5.11). It never requires a consistent global gauge for endpoints half a torus apart.

Substituting (5.10) and (5.11) into (5.5) gives
$$
 \langle\mathcal K^A\rangle
 \ge c_1 a+c_2 u d-Cu\sqrt{a(a+d)}-C u^2(a+d)-\delta_L .
$$
In the cross term, $C u\sqrt{ad}$ is at most $c_1 a/2+C' u^2d$. Taking $u$ sufficiently small gives the lower bound in (5.7). The upper bound follows directly from (5.10).

#### 5.3.3 The symmetric second difference in the common twist

For a local term supported in a ball of radius $s$, changing $\varphi=0$ to $\varphi=\pm\pi e_i$ requires only a further conjugation by $\exp(\mp i\pi X_i/L)$. We may take
$$
 X_i=\sum_{z\in X}(\widetilde z_i-\widetilde z_{*,i})N_z,\qquad
 \|X_i\|\le C(1+s)^3 ,
$$
where $z_*$ is the center of the ball and $N_z$ counts the electrons in all orthonormal band orbitals of the cell. We may subtract the center coordinate because the local term conserves total particle number. Averaging over both signs and subtracting the original term cancels the first derivative. The integral formula for the double commutator bounds the norm of the resulting term by $C(1+s)^6/L^2$ times the original norm.

Crucially, the resulting term still annihilates the local symmetric subspace on both sides, since $X_i$ commutes with the corresponding projection. We can therefore still sum the estimates in (5.9). For $H_{\rm b}$ alone we may use the projection onto states with a dispersive-band excitation in the ball. Each free term is normal ordered in holes or particles and annihilates the subspace without such excitations. The free terms thus contribute at most $Ca/L^2$, and the remaining terms together contribute at most $Cu(a+d)/L^2$. Adding $\delta_L$ for the change of decomposition gives (5.8) and proves the lemma.

### 5.4 The cost of spin exchanges winding around the torus

Return to the sector with spin populations $M+\ell,2M-\ell$. We can simultaneously block diagonalize $N_{\rm h}$, the total occupations of the individual orthonormal flat-band orbitals, and $D_\theta$. If $N_{\rm h}\ge1$, the comparison operator in (5.7) already has a constant positive lower bound. If $N_{\rm h}=0$ but some orbital is empty or doubly occupied, then $D_\theta\ge1$. The remaining space is precisely the spin space with one spin per flat-band orbital and $\ell$ up spins.

On this space, let $U_{xy}^A$ be the unitary that exchanges two nearest-neighbor spins and adds a phase when opposite spins cross the bond. It exchanges the spin tensor factors and satisfies $I-U_{xy}^A=2(P^-_{xy})^A$. The **spin lemma** states that
$$
 c\,w\,d(\theta)^2\le
       \min\operatorname{spec}D_\theta^{\rm spin}
              \le C\,w\,d(\theta)^2 . \tag{5.12}
$$
Moreover, for $\theta\in\pi\mathbb Z^2$, this spin space has a unique zero mode and a gap of at least $c/L^2$ above the kernel. See [Winding exchanges and small twists](../../supplementary/Lieb-lattice-superconductivity/复核/绕环交换与小扭角.md).

We give the main argument. Fix a direction $i$ and two endpoints $x,y$ with different coordinates in that direction. Start at $x$ and walk along this axis to the target coordinate, then along the other axis to $y$. For the first segment we can take either of the two arcs around the cycle, giving two simple paths of length $O(L)$. Along either path, exchange spins bond by bond and then retrace the path, omitting on the return trip the last bond used to reach the endpoint. This swaps the endpoint spins and restores all interior spins. Conjugating site by site along the lifted path as in (5.4) shows that the phases of the two swaps have ratio $e^{\pm2i\theta_i}$ when the endpoint spins are opposite. The swaps act identically when the spins agree. Thus the squared norm of the difference of the two swap operators acting on $\psi$ is
$$
 4\sin^2(\theta_i)\,\Pr_\psi\{x,y\text{ have opposite spins}\}.
$$
We can also compare the exchange along each path separately with the identity. Telescoping the unitary products and applying Cauchy–Schwarz bounds this expression by $CL$ times the sum of the singlet projection expectations over the bonds of both paths.

For a fixed displacement, choose the paths by translation and sum over all starting points. Each bond is counted at most $CL$ times. Summing over all displacements gives the total upper bound $C M L^2\langle D_\theta\rangle$. In every spin configuration with the prescribed populations, the total number of ordered pairs with opposite spins is $2\ell(M-\ell)$. Excluding pairs with the same coordinate in direction $i$ removes at most $2 L\min(\ell,M-\ell)$ pairs. Hence the remaining probabilities sum to at least $c\ell(M-\ell)$, uniformly for all sufficiently large $L$ and all interior fillings. Using $M=L^2$ and adding the two directions proves the lower bound in (5.12). For the upper bound, first use a single-valued spin rotation to remove the nearest integer multiples of $\pi$, then take the totally symmetric state of fixed weight. The probability of opposite spins on each bond is $2\ell(M-\ell)/(M(M-1))$, and the phase deviation is at most $2d(\theta)/L$. Summing gives the upper bound.

When $\theta\in\pi\mathbb Z^2$, removing the phases and applying the same path comparison also gives
$$
 \sum_{x<y} P^-_{xy}\le C M L^2 D_0^{\rm spin}.
$$
The left-hand side equals $\tfrac12[(M/2)(M/2+1)-\mathbf S^2]$ and is at least $M/2$ outside the totally symmetric subspace. The latter has dimension one at fixed weight, proving the gap assertion of the lemma.

### 5.5 The barrier and the difference between adjacent segments

Let $e_{\theta,\varphi}$ denote the exact ground-state energy of the repulsive model at fixed spin populations, with $E_L(0)$ subtracted and the result divided by $t$. By (5.5), (5.7), (5.12), and the block decomposition above, the uniform upper bound on $w\,d(\theta)^2$ gives
$$
 c u w\,d(\theta)^2-\delta_L
      \le e_{\theta,\varphi}\le
 C u w\,d(\theta)^2+\delta_L . \tag{5.13}
$$
For the upper bound it suffices to take a spin trial state with no dispersive-band excitations in the coordinates of (5.5). The lower bound requires no assumption that the true ground state lies in this space. At half-flux points, (5.13) already proves the first line of (5.2). By the spin lemma and the min–max principle, the exact ground state at each half-flux point is nondegenerate. At fixed spin populations the gap between the first two eigenvalues, counted with multiplicity, is at least $cU/L^2$. Here we take $u$ fixed and $L$ sufficiently large that $\delta_L$ is much smaller than $u/L^2$.

The different constants in the upper and lower bounds of (5.13) prevent a direct comparison of the two curve segments at the desired precision. We use (5.8). By the separate $2\pi$ periodicity of the twists of the two spin species,
$$
 e_{\theta+\pi e_i,0}=e_{\theta,\pi e_i}=e_{\theta,-\pi e_i}.
$$
Take a normalized ground state $\psi$ of $\mathcal K^{(\theta,0)}$. By (5.7), (5.13), and the error estimate in (5.5),
$$
 \langle N_{\rm h}+u D_\theta\rangle_\psi
        \le C u w\,d(\theta)^2+\delta_L.
$$
Use the same $\psi$ in the variational upper bounds for $\mathcal K^{(\theta,\pm\pi e_i)}$, take their average, and apply (5.8). This gives
$$
 e_{\theta+\pi e_i,0}-e_{\theta,0}
       \le C u w\,d(\theta)^2/L^2+\delta_L .
$$
Applying the same inequality with $\theta$ shifted by $\pi e_i$ and using exact $2\pi$ periodicity gives the reverse inequality. This proves the second line of (5.2). The key observation is that adding or subtracting half a flux quantum translates into a common twist of both spin species in the repulsive model. The cost of local excitations controls its second difference, which therefore tends to zero even though the number of electrons grows proportionally to the area.

### 5.6 Removing the additive error at very small twists

Fix a nearest half-flux point $\theta_0$ and any real unit direction $v$. Set
$f(s)=[E_L(\theta_0+sv)-E_L(\theta_0)]/t$. By (5.13), as long as $\theta_0$ remains a nearest point,
$$
 c u w s^2-\delta_L\le f(s)\le C u w s^2+\delta_L . \tag{5.14}
$$
Take $h=L^{-12}$. Every interior filling satisfies $w\ge1/(2L^2)$. Thus for $|s|\ge h$, we have $\delta_L=o(u w h^2)$ and can absorb the error directly into the leading terms of (5.14). Here we keep $u>0$ fixed.

For $|s|\le h$, differentiate the **original electron Hamiltonian**. After division by $t$, its first three derivatives along any unit direction have operator norms bounded by $CL,C,C/L$, respectively. Indeed there are $O(L^2)$ intercell hopping terms, and each differentiation brings a factor of $L^{-1}$. Section 5.5 gives a dimensionless ground-state gap of at least $c u/L^2$ at $s=0$. By the min–max principle, the gap remains at least half this large throughout the small interval. The ground state is simple, and complex conjugation together with $2\pi$ periodicity along each axis gives $f(s)=f(-s)$. Third-order perturbation theory for a simple eigenvalue, or differentiating the eigenvalue equation twice, gives
$$
 \sup_{|s|\le h}|f'''(s)|\le C_u L^7 .
$$
For example, take a circular contour of radius half the initial gap around the ground-state energy at zero displacement. On this contour the resolvent norm is $O(L^2/u)$. Differentiating the spectral projection once or twice inserts at most one or two additional resolvents, respectively. The first two derivatives of a rank-one projection have ranks at most two and three, respectively. Differentiating the trace formula for $f'$ twice therefore introduces no factor of the Hilbert-space dimension. The largest term contains three first derivatives of the Hamiltonian and two inverse gap factors, giving the stated power of $L$. See the [small-twist estimate](../../supplementary/Lieb-lattice-superconductivity/复核/绕环交换与小扭角.md).

Evaluate (5.14) at $s=h$ and divide by $h^2$. The resulting quotient differs from $f''(0)/2$ by at most $C_u L^7 h=o(u w)$. Hence $f''(0)/2$ lies between two positive constant multiples of $uw$. Applying the same Taylor remainder bound for every $|s|\le h$ proves (5.1) without an additive error, uniformly in direction and interior filling. This completes the proof of both sets of estimates.

### 5.7 Relative errors and finite-size splitting

The two-sided bounds for all twists determine only the scale of the barrier. They require no differentiability of the energy where branches meet and do not establish that the entire curve is exactly piecewise parabolic. The estimate for the energy splitting between half-flux points comes from the tails of the local decomposition, whereas the $O(L^{-2})$ term in (5.2) comes from the symmetric second difference in the common phase. The two error estimates are not interchangeable.

#### Comparison after subtracting the two minimum energies

After subtracting the exact energy at the corresponding half-flux point from each segment, we can also remove the additive error from the second inequality in (5.2). Let $F(\theta)=E_L(\theta+\pi e_i)-E_L(\theta)$. Then
$$
 |F(\theta)-F(\theta_0)|
        \le C_r U w\,d(\theta)^2/L^2 . \tag{5.15}
$$
For $d(\theta)\ge h=L^{-12}$, take an $O(L^{-30})$ tail bound on the right-hand side of (5.2) and absorb it using $w\ge 1/(2L^2)$. For smaller distances, expand the exact energies about their respective centers along the direction $v$ of Section 5.6. Their difference is still even about the origin, and the third derivative bound gains a factor of 2. Thus the symmetric second difference quotients at $0<|s|<h$ and at $h$ differ by at most $C_{r,u}tL^7h=o(Uw/L^2)$. This proves (5.15). By (5.1), whenever $d(\theta)>0$, the two energy curves measured relative to their respective minima differ by a relative error of $O(L^{-2})$, uniformly over all interior fillings.

#### Failure of exact half-periodicity at finite size

The [finite-size splitting](../../supplementary/Lieb-lattice-superconductivity/有限磁通查新.md) explains why the two minimum energies were subtracted separately. At fixed $r$, outside an at most countable set of $U/t>0$, one has $E_L(\pi,0)\ne E_L(0,0)$ for every $L\ge2$ and every interior $\ell$.

Indeed, at $U=0$ both spins fill the negative band and the occupied flat-band states contribute zero. For a fixed transverse momentum $k_y$, put $a=2(1+r^2)+2r\cos k_y$. The negative-band energies in this row are obtained by summing $-2t\sqrt{a+2r\cos((2\pi n+s)/L)}$ over $0\le n<L$ for $s=0,\pi$. Since $a>2r$, the binomial expansion in the cosine converges absolutely. In the difference of the two sums of the $m$th cosine powers, only harmonics that are odd multiples of $L$ survive. Each such harmonic contributes with the same negative sign for the $\pi$ grid minus the zero grid. There is a nonzero term at $m=L$, and all contributing $m$ have the parity of $L$. Thus the relevant binomial coefficients $\binom{1/2}{m}$ have the same sign, and the zero-coupling splitting has sign $(-1)^{L-1}$.

At either twist the phases can be moved to a seam with real hopping amplitudes. The graph remains connected. By Lieb’s uniqueness theorem for the attractive model, the two ground-state energies at fixed balanced populations are simple eigenvalues for $U>0$, hence real analytic in $U$. Their difference is continuous down to $U=0$ and is not identically zero. Its positive zeros are isolated. Taking the union over $(L,\ell)$ proves the countable-exception statement, without extrapolating the sign at zero coupling to positive $U$.

<a name="sec-6"></a>

## 6. Conclusions

At fixed dimerization and sufficiently weak attraction, the three-band model has a positive zero-temperature stiffness and a positive static transverse response at every fixed interior filling. The stiffness is determined by the exact one-magnon curvature after the particle–hole transformation. Only its leading weak-coupling coefficient is computed by flat-band projection. The same transformation relates the cost of breaking a pair to the charge gap of the half-filled repulsive system. The bounds on these thresholds are uniform in volume and allow low-energy neutral fluctuations.

The finite-flux result concerns the minimum energy at fixed spin populations for each twist. At fixed interior filling a barrier of order $U$ persists even as the energy difference under a shift by $hc/(2e)$ tends uniformly to zero. The estimates allow unequal depths at finite size and do not determine an exact parabolic profile. They concern a prescribed static field, with no dynamical electromagnetic field. The argument does not cover decoupled cells at $r=0$, band touching at $r=1$, or a transition at positive temperature.
