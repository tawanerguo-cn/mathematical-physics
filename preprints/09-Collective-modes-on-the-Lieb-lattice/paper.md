# Neutral excitations, optical absorption and low-temperature free energy on the dimerized Lieb lattice

**Abstract.** We study the three-band attractive Hubbard model on the dimerized Lieb lattice at fixed hopping ratio $0<r<1$ and sufficiently small fixed coupling $U/t>0$. A particle–hole transformation relates the low-energy neutral spectrum to spin multiplets of a half-filled ferrimagnet. On every sufficiently large $L\times L$ torus the first excitation at fixed electron number is fourfold degenerate and has exactly the same energy at all interior flat-band fillings. Its energy is $2\pi^2 D_{11}/L^2+O(tL^{-4})$, where $D$ is the Hessian of the exact one-magnon dispersion at zero momentum. We determine all limiting values and multiplicities of the rescaled excitation energies $L^2\Delta E$ below any fixed cutoff outside the limiting spectrum. A spin selection rule excludes the low-lying multimagnon multiplets from the zero-temperature optical response. At fixed interior filling and with edge orbitals at the bond midpoints, the thermodynamic conductivity in a specified positive-frequency window below the pair-breaking threshold has one line for polarization along $(1,-1)$ and none along $(1,1)$. Taking the thermodynamic limit before the low-temperature limit, we estimate the thermal trace by counting spin multiplets in boxes. At fixed interior filling the canonical free energy per cell decreases from its ground-state value by $\pi T^2/(12\sqrt{\det D})+o(T^2)$. A uniform crossover formula covers both band edges.

<a name="sec-1"></a>

## 1. Introduction

A finite energy cost for breaking an electron pair leaves open the energy scale of fluctuations that preserve both particle number and spin balance. On the dimerized Lieb lattice such fluctuations close the neutral gap as the inverse area of a square torus. Yet a uniform electric field can produce a sharp absorption line at a nonzero frequency even in the presence of many lower levels. To relate these observations to the low-temperature free energy, we need to know which states occur, which have a nonzero current matrix element and how many contribute appreciably to the thermal trace.

We consider a square lattice of unit cells, each containing a central orbital $c$ and two edge orbitals $x,y$. The intracell and intercell hopping amplitudes are $t$ and $rt$, respectively, with $t>0$. The nonzero entries of the zero-field hopping matrix are $h_{c,i}(k)=t(1+r e^{ik_i})$ and their Hermitian conjugates, with $i=1,2$ labeling $x,y$. The Hamiltonian $H_-$ adds the interaction $-U(n_\uparrow-1/2)(n_\downarrow-1/2)$ at each physical site. We retain all three bands. For each fixed $0<r<1$ we choose $u=U/t>0$ sufficiently small, independently of volume, and keep it fixed in the limits below. On a torus of $M=L^2$ cells the balanced sector has $N_\uparrow=N_\downarrow=M+\ell$. The fraction $\ell/M$ runs from zero to one across the flat band, with half filling of the lattice at $\ell/M=1/2$.

A particle–hole transformation on the down spins maps these fillings onto different values $m=\ell-S$ of $S^z$ in the half-filled repulsive model. Its ground states form a single multiplet of total spin $S=M/2$. The companion analysis of the static superfluid response gives the electron-twist stiffness $\mathsf D_{\rm e}(\nu,U)=4\nu(1-\nu)\mathsf D_{\rm mag}(U)$ for $\ell/M\to\nu\in(0,1)$. Here $\mathsf D_{\rm mag}(U)$ is the positive Hessian of the exact one-magnon energy at zero momentum. The spectral flow used to obtain this identity preserves spin rotations and incorporates virtual transitions to the dispersive bands. We use its one-magnon eigenvectors as well as its dispersion.

At zero momentum the lowest magnon is a spin descendant of the ground state. To count distinct excitations we construct products of long-wavelength spin waves and subtract the multiplicities at adjacent spin weights. This removes precisely the products containing a zero momentum label. A bound on the energy at given total spin and a compactness estimate for the remaining wave functions make the count exhaustive in a fixed window of $L^2(E-E_*)$, where $E_*$ is the ground-state energy. The four states of lowest positive energy belong to multiplets of total spin $S-1$, each containing every interior weight. This accounts for the exact equality of the first excitation energies even at fillings only one pair from an endpoint.

The effect of the zero mode on a probe depends on the momentum transfer. At small nonzero momentum the charge density couples to the quadratic branch with a weight tending to $4\nu(1-\nu)$. At zero momentum the density is conserved. The uniform current can instead couple to a second branch, odd under interchange of the two lattice axes. In the repulsive model the current transforms as a spin vector, excluding all final spins below $S-1$. The continuity equation then expresses the optical matrix element through the gradient of a density form factor. Its dependence on the intracell orbital positions determines a unique point of vanishing absorption in the family considered here.

At every fixed temperature $T>0$ the number of thermal excitations can grow with the volume. A fixed-window count alone cannot justify treating them as a gas of independent magnons. We bound the trace in boxes of side proportional to $T^{-1/2}$, counting each spin multiplet once and controlling the multiplicities from adding spins on larger scales. Upper and lower bounds with different boundary conditions lead to the same two-dimensional Bose integral. Its value depends on the determinant of the same Hessian that sets the first finite-volume gap. The available spin weights govern the crossover when the filling approaches either edge of the flat band.

<a name="sec-2"></a>

## 2. The neutral spectrum on a finite torus

To identify the first neutral excitation we must compare the lowest positive one-magnon energy with the rest of the spectrum at the same electron number. The relevant energy scale is $L^{-2}$.

### 2.1 The first excited level and the rescaled spectrum

On the [dimerized Lieb lattice](../../supplementary/Lieb-lattice-superconductivity/选题.md) with $M=L^2$ cells, fix the total electron number $2(M+\ell)$, where $1\le\ell\le M-1$. We impose no spin constraint in defining the gap. Write $E_*$ for the zero-field ground-state energy and $\Delta_{\ell,L}$ for the least energy above $E_*$ on the orthogonal complement of the ground state.

Let $e_1,e_2$ be the unit vectors along the cell axes. With the normalization of the one-magnon Hessian $\mathsf D_{\rm mag}(U)$ in [Eq. (2.11) of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2), define
$$
 Q(n)=2\pi^2 n^{\mathsf T}\mathsf D_{\rm mag}(U)n,\qquad
 \omega_*=Q(e_1)=Q(e_2).
$$
The two directions are equivalent by the symmetry that interchanges the two unit-cell axes. The off-diagonal entries of $\mathsf D_{\rm mag}$ may be nonzero.

**Theorem 2.1.** There exists $L_0$ depending only on $r,u$ such that, for $L\ge L_0$, the first positive excitation energies at all interior fillings coincide exactly at finite size and satisfy
$$
 \boxed{\quad
 \Delta_{\ell,L}=\Delta_{1,L}
   =\frac{\omega_*}{L^2}+O_{r,u}(t/L^4).
 \quad} \tag{2.1}
$$
At each fixed electron number this level is exactly fourfold degenerate. The four crystal momenta relative to the ground state, measured with respect to unit-cell translations, are $\pm2\pi e_1/L,\pm2\pi e_2/L$. After the particle–hole transformation all four states have total spin $M/2-1$. In terms of the electronic twist stiffness at any interior limiting filling $\nu$, we have
$$
 \boxed{\quad
 \omega_*=\frac{\pi^2}{2\nu(1-\nu)}
                          (\mathsf D_{\rm e}(\nu,U))_{11} .
 \quad} \tag{2.2}
$$
The filling $\nu$ in (2.2) is the one at which the stiffness is evaluated. The finite torus in (2.1) can be just one electron pair above the lower endpoint or below the upper endpoint, regardless of this choice of $\nu$.

**Theorem 2.2.** Fix $0<B<\infty$ outside the set of finite sums of $Q(n)$ with $n\in\mathbb Z^2\setminus\{0\}$. For all sufficiently large $L$, the exact energies in $0\le L^2(E-E_*)\le B$, counted with multiplicity, are in one-to-one correspondence with the entries of the following list
$$
 \left\{\ \sum_{i=1}^j Q(n_i):
 0\le j\le\min(\ell,M-\ell),\
 n_i\in\mathbb Z^2\setminus\{0\},\
 \sum_i Q(n_i)\le B\ \right\} \tag{2.3}
$$
Each unordered multiset of momenta contributes once, with repetitions allowed. The empty multiset gives the ground state. Distinct multisets count separately even when their sums agree. Pairing the ordered rescaled energies $L^2(E-E_*)$ with the ordered entries of (2.3) gives an error of at most $C_{B,r,u,t}L^{-2}$, uniformly in $\ell$. The same correspondence holds for each $j$ separately, with the exact spectrum restricted to total spin $M/2-j$ in the repulsive model. Accidental degeneracies of the sums need not persist at finite size.

The [single-electron gap](../08-Lieb-lattice-superconductivity/paper.md#sec-4) concerns transitions to sectors with an extra electron or hole and stays positive. To locate an excitation of order $L^{-2}$ at fixed particle number we must first exclude spin imbalance and then control the number of spin waves in the balanced sector.

### 2.2 Energy bounds at fixed total spin

By [the single-electron gap theorem, Eq. (4.1)](../08-Lieb-lattice-superconductivity/paper.md#sec-4), at total electron number $2(M+\ell)$ any spin imbalance costs at least $U/2-O_r(U^2/t)$. Thus, for fixed $B$ and sufficiently large systems, it suffices to study the subspace with equal numbers of spin-up and spin-down electrons. A particle–hole transformation on the spin-down electrons maps this subspace to the sector of the repulsive model with total electron number $3M$ and spin weight $m=\ell-S$, where $S=M/2$ is the total spin of the ferrimagnetic ground state.

In the band basis, $K$ denotes the exact Hamiltonian after [spectral flow](../08-Lieb-lattice-superconductivity/paper.md#sec-3) and subtraction of $E_*$. We use physical energy units. The following properties will enter the count.

1. In a highest-weight ground state $\Omega$, the negative-energy band is filled for both spins, the positive-energy band is empty, and the flat band contains exactly one spin-up electron per cell. The Hamiltonian $K$ decomposes into local terms centered at unit cells. Each term is invariant under spin rotations and conserves particle number, and their norms decay faster than any power of the support radius. The full Hamiltonian $K$ commutes with translations. See [Section 4.2 of the proof of the single-electron gap](../08-Lieb-lattice-superconductivity/paper.md#sec-4).
2. $K$ preserves the $M^2$-dimensional subspace with one hole in the spin-up flat band and one electron in the spin-down flat band, with both other bands at their reference occupations. This **exact invariance** follows from spectral flow in the weight sector one step below the highest weight. The restriction of $K$ to this subspace is precisely $tT_L(0,u)$ in [Eq. (2.8) of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2).
3. On the full space we have the lower bound
$$
 K\ge c_r t N_{\rm h}+c_r U\left(\sum_x d_x+
                            \sum_{x\sim y}P^-_{xy}\right). \tag{2.4}
$$
   Here $N_{\rm h}$ counts particles in the positive-energy band and holes in the negative-energy band together, $d_x$ projects onto states in which orbital $x$ of the orthonormal flat-band basis is empty or doubly occupied, and $P^-_{xy}$ projects onto states in which the two neighboring flat-band orbitals are singly occupied and form a spin singlet. See [Eqs. (4.7) and (4.11) of the proof of the single-electron gap](../08-Lieb-lattice-superconductivity/paper.md#sec-4).

Let $\mathcal H_k$ be the subspace of the repulsive model with $3M$ electrons and $S^z=S-k$, and set $\mathcal P_k=\ker S^+\cap\mathcal H_k$. Sectors of spin greater than $S$ lie entirely in $N_{\rm h}\ge1$, since $M$ flat-band electrons alone cannot have spin greater than $S$. By (2.4) these sectors have an energy cost bounded below by a positive constant. Let $\mathcal Z$ be the subspace with $N_{\rm h}=0$ and exactly one electron in each flat-band orbital. Although $K$ need not preserve this subspace, the right-hand side of (2.4) preserves it and is bounded below by $c_r U$ on its orthogonal complement. The spin-$S$ representation occurs only once in $\mathcal Z$, as the ground-state multiplet. All other excitations of this spin therefore also have a constant lower bound on their energy.

For total spin $S-j$ with $1\le j\le S$, the [zero-field comparison in the proof for exchanges around the torus](../../supplementary/Lieb-lattice-superconductivity/复核/绕环交换与小扭角.md) gives, on $\mathcal Z$,
$$
 C M L^2\sum_{x\sim y}P^-_{xy}
 \ \ge\ \sum_{x<y}P^-_{xy}
 =\tfrac12[S(S+1)-\mathbf S^2]=j(M+1-j)/2 .
$$
On $\mathcal Z^\perp$ we use $j\le L^2/2$. Both subspaces are invariant under spin rotations, so the two bounds together give
$$
 K\big|_{\mathbf S^2=(S-j)(S-j+1)}\ \ge\ c_r U j/L^2 . \tag{2.5}
$$
Thus only finitely many values of $j$ need to be considered in any fixed low-energy window, independently of $\ell$.

### 2.3 Momentum, energy, and wave function of a single spin flip

Fix an integer vector $n$ and write $q_n=2\pi n/L$. Let $\lambda_L(q_n)$ be the exact energy of the lowest branch of $K$ on the $M^2$-dimensional invariant subspace above, including $\lambda_L(0)=0$. Take the relative coordinate to be the particle position minus the hole position. The following one-magnon estimates come from [One-magnon localization and the multiplicity of the first excited level](../../supplementary/Lieb-lattice-superconductivity/复核/单波局域化与首层重数.md) and [Finite-volume errors for local kernels](../../supplementary/Lieb-lattice-superconductivity/复核/局域核的体积误差.md). We explain how each hypothesis enters.

[Section 2.4 of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2) shows that at fixed total momentum near zero, this branch is a simple eigenvalue separated from the other branches by at least $c_r U$. The spatial moments of the two-body kernel are bounded uniformly in the volume. For Fourier interpolation in the total momentum, use shortest displacements, averaging over opposite representatives in the event of a tie. The interpolated matrix is Hermitian and its derivatives of every fixed order have uniform operator norm bounds. The same bounds hold after any fixed number of commutations with multiplication by the distance in the relative coordinate, since the kernel decays rapidly in the relative displacement. Applying these bounds to the contour integral for the isolated eigenvalue yields a normalized eigenvector $v_{q,L}$ from the unit vector at the origin of the relative coordinate. At zero momentum this vector is exactly $\delta_0$, since in spectral-flow coordinates the spin-lowered ground state is $S^-\Omega/\sqrt M$. With a suitable choice of phase,
$$
 \sum_z(1+|z|)^a |v_{q,L}(z)-\delta_{z0}|
        \le C_a |q| \quad\text{for every fixed }a\ge0 . \tag{2.6}
$$
We use the operator ordering $c^\dagger_{x+z,0,\downarrow}c_{x,0,\uparrow}$ to label the hole and particle. Reversing the order changes only the overall sign.

The one-particle kernel in the zero-field construction is the periodization of a fixed infinite-lattice kernel. When we restrict the one-particle basis and the spectral flow to a region of radius $cL$ about the center, propagation bounds and the tail of the filter give an error of $O(L^{-\infty})$, which decays faster than every inverse power. The finite-lattice and limiting fiber operators agree to the same accuracy on vectors supported near the center. By (2.6) or its limiting weighted-moment analogue, truncating the relative coordinate at large distances introduces an error of this same order. Thus for small allowed wave vectors, $\lambda_L(q)=t\epsilon(q)+t O(L^{-\infty})$, where $\epsilon$ is the dimensionless limiting dispersion in the [static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2). The real structure makes this dispersion even. A fourth-order Taylor expansion gives
$$
 \lambda_L(q_n)=\frac{Q(n)}{L^2}+O_{r,u,n}(t L^{-4}). \tag{2.7}
$$

#### The four minimizing axial momenta

Following the [elliptic-integral formulas](../../supplementary/Lieb-lattice-superconductivity/复核/首阶色散与几何系数.md), put $\kappa=2r/(1+r^2)$ and $x=E_{\rm ell}(\kappa)/K_{\rm ell}(\kappa)$. The two eigenvalues $D_- > D_+>0$ of the leading-order matrix $\mathsf D_0$ satisfy
$$
 \frac{D_-}{D_+}=
     \frac{1-(1-\kappa^2)/x}{1-x}.
$$
Here $x$ is the average of $1-\kappa^2\sin^2 v$ with weight $(1-\kappa^2\sin^2 v)^{-1/2}$. The weight favors larger values of $\sin^2 v$, so $x\le1-\kappa^2/2$. As $x$ increases, the numerator of the ratio increases and its denominator decreases. Hence
$$
 1< D_-/D_+ \le \frac1{1-\kappa^2/2}<2 .
$$
For fixed $r$ and sufficiently small $u>0$, the largest eigenvalue of $\mathsf D_{\rm mag}=U\mathsf D_0+O_r(U^2/t)$ is still less than twice its smallest eigenvalue. Every integer vector of squared length at least 2 therefore gives a strictly larger value than the four axial unit vectors. Complex conjugation and interchange of the two axes ensure that these four momenta have exactly equal one-magnon energies on every sufficiently large finite torus. This argument compares fixed integer labels. The low-energy count below also rules out additional levels with labels that escape to infinity as $L$ grows.

### 2.4 Products of spin waves and their residuals

A single spin flip determines the candidate momenta for the first level. To test additivity for several flips, we choose the spin-wave operators so that their zero-momentum limit commutes with every local term of $K$.

In the orthonormal band basis let $S_x^-$ be the spin-lowering operator acting on all three bands in cell $x$. Define
$$
 B_q=\frac1{\sqrt M}\sum_x e^{iq\cdot x}
 \left(S_x^-+\sum_z b_q(z)c^\dagger_{x+z,0,\downarrow}c_{x,0,\uparrow}\right),
 \qquad b_q(z)=v_{q,L}(z)-\delta_{z0}. \tag{2.8}
$$
Spin lowering in the filled negative-energy band and in the empty positive-energy band annihilates $\Omega$, so $B_q\Omega$ is an exact one-magnon eigenstate. The operators $B_q$ commute with one another, and their products acting on $\Omega$ also flip spins only in the zero-energy band. Keeping the contributions of all three bands in $S_x^-$ in (2.8) is essential, since it ensures that $B_0=S^-/\sqrt M$ commutes with $K$ on the **full Hilbert space**.

Fix $k$ and let $\mathbf n$ be an unordered multiset of size $k$, allowing zero labels. Write
$$
 V_{\mathbf n}=B_{q_{n_1}}\cdots B_{q_{n_k}}\Omega,\quad
 d_{\mathbf n,L}=\sum_i\lambda_L(q_{n_i}),\quad
 R_{\mathbf n}=(K-d_{\mathbf n,L})V_{\mathbf n}.
$$
For any fixed finite collection of labels we have
$$
 \begin{aligned}
 \langle V_{\mathbf m},V_{\mathbf n}\rangle
 &=\mathbf1_{\{\mathbf m=\mathbf n\}}\prod_a m_a(\mathbf n)!+o(1),\\
 \|R_{\mathbf n}\|&\le C t L^{-3},\qquad
 |\langle V_{\mathbf m},R_{\mathbf n}\rangle|\le C t L^{-4}.
 \end{aligned} \tag{2.9}
$$
Here $m_a(\mathbf n)$ is the multiplicity of $a$ in the multiset.

The first estimate follows directly. On the subspace with no higher-band excitations and a fixed number of spin-down electrons in the zero-energy band, the correction term in (2.8) has norm $O(|q|)$. For fixed $z$, insert the spin-down occupation projection at the endpoint $x+z$ on the left of the matrix element. Cauchy–Schwarz in $x$ gives a bound of $\sqrt{k+1}$, and we then apply (2.6). We can therefore replace $B_q$ by $M^{-1/2}\sum_x e^{iq\cdot x}S_x^-$ with an error of $o(1)$ in norm. No site can be flipped twice. Extending the plane-wave inner product from tuples of distinct sites to all tuples introduces an error of $O_k(M^{-1})$. Fourier orthogonality leaves precisely the permutations that match the labels, giving the first estimate.

For the two residual bounds we use the [multimagnon commutator estimates](../../supplementary/Lieb-lattice-superconductivity/复核/亚铁磁体中的多波残差.md). Commute $K$ through all the $B_q$. The identity $K B_q\Omega=\lambda_L(q)B_q\Omega$ cancels the energy terms arising from single commutations. After moving the commutators to the far left, the remainder consists of nested commutators of order at least two acting on products of the remaining spin waves. For each local term centered at $x$, the first commutation allows us to replace the phase $e^{iq\cdot y}$ by $e^{iq\cdot y}-e^{iq\cdot x}$, since the local term commutes with the total spin-lowering operator. The correction $b_q$ already carries a factor of $|q|$. All spin-lowering bilinears commute with one another, so the resulting commutator still commutes with the total spin-lowering operator. We can thus repeat the argument at the next commutation.

Each local residual term at a given center therefore contains at least two factors of order $O(|q|/\sqrt M)$, giving an overall bound of $O(tL^{-4})$ with summable moments of every order in the support radius. Acting on the remaining product, the term lowers the spin within its support by at least two units in total. The output must therefore differ from the local configuration of $\Omega$ within the support. For fixed radius $s$, the input has only a fixed number of spin flips in the zero-energy band. The output has no new changes outside the ball, and at most $C(1+s)^2$ cells inside the ball can change. To sum over centers, we use projections onto local deviations on the output side and apply Cauchy–Schwarz. This costs only a factor of $C_k(1+s)^p\sqrt M$ and gives $O(tL^{-3})$. The estimate allows the Hamiltonian to excite arbitrarily many higher-band particles inside the ball.

If the bra is also a product of a fixed number of spin waves, it has no higher-band excitations. For the local residual term to have a nonzero matrix element, the bra must have at least two spin-down flat-band electrons in the specified ball, since at fixed particle number each net unit of spin lowering adds one spin-down electron. This component has norm at most $C_k(1+s)^p/M$. Indeed, expand the product in the endpoint coordinates of the spin-down flat-band electrons. By (2.6) and (2.8), fixing two endpoints gives a factor of $1/\sqrt M$ for each, while the remaining factors have uniformly bounded norms. We can now sum absolute values directly over the $M$ centers to obtain $O(t L^{-4})$. Both estimates are summable over the support radius.

### 2.5 Completeness of the low-energy count

The residual bounds produce independent directions near the candidate energies. The converse requires a uniform approximation to every vector of low energy, including any vector orthogonal to these trial states.

#### 2.5.1 Approximation by finitely many spin-wave products

Take $\psi\in\mathcal H_k$ with $k$ fixed, $\|\psi\|=1$, and $\langle K\rangle_\psi\le B/L^2$. By (2.4), the error in projecting onto $\mathcal Z$ is $O(1/L)$. The projection is a superposition of states with spins flipped in $k$ distinct cells. Denote the coefficient of the state indexed by the $k$-element subset $I$ by $f(I)$. In this orthonormal basis, a nearest-neighbor singlet projection is half the difference between the identity and the neighboring transposition. Hence
$$
 \sum_{I\sim I'}|f(I)-f(I')|^2\le C_{k,B}/L^2, \tag{2.10}
$$
where two subsets are adjacent if one spin flip moves to a neighboring unflipped site.

Following Section 3 of the [proof of the extension lemma for functions on tuples of distinct sites](../../supplementary/Nearly-flat-band-ferromagnetism/复核/无序轨道的低能紧性.md), extend $f$ to a symmetric function on all ordered $k$-tuples. Specifically, move coincident points one at a time by at most $k-1$ steps along the first axis until each finds a vacant site, then average over permutations of the labels. Each subset in the original domain has a bounded number of preimages. Pair the images of two adjacent ordered tuples by their original labels. The total displacement is bounded. After removing common points and cycles, one can connect the two images by a bounded number of neighboring transpositions, with bounded congestion on each edge of the graph of subsets. Thus the extended function $g$ has bounded squared norm, and the sum of its squared differences remains $O(L^{-2})$.

Take the discrete Fourier transform on all ordered tuples. By the extended version of (2.10), discarding terms with any integer frequency component larger than $J$ in absolute value incurs an $\ell^2$ error of at most $C_{k,B}/J$. Upon restriction to tuples of distinct sites, the retained waves correspond exactly to the products in (2.8) with $b_q$ omitted, up to a permutation normalization factor depending only on $k$. For fixed $J$ the coefficients are bounded, so restoring $B_q$ gives a total error of $o(1)$. Thus for each $\eta>0$ there is a finite $J$ independent of $L$ such that, for all sufficiently large $L$, every such $\psi$ lies within distance $\eta$ of
$$
 \operatorname{span}\{V_{\mathbf n}:\max_i|n_i|_\infty\le J\}
$$

#### 2.5.2 Multiplicities and errors in a fixed window

First consider a bounded window of rescaled energies in $\mathcal H_k$ whose endpoints avoid all values $\sum_i Q(n_i)$, temporarily allowing $n_i=0$. For a window starting at zero, $K\ge0$ allows us to move the left endpoint to any strictly negative number. By (2.7) and (2.9), the product associated with each fixed multiset concentrates at the corresponding rescaled energy. Its spectral projection outside any fixed neighborhood of that value has norm $O(1/L)$. Only finitely many candidate multisets lie in the window, and their products remain linearly independent after projection onto the exact spectral subspace.

If an additional direction existed along some subsequence, we could choose a unit vector in the window orthogonal to every $V_{\mathbf n}$ whose candidate energy lies inside the window. Its inner product with the product for any fixed label outside the window would also tend to zero. By the Gram matrix bound in (2.9), its distance from the span of any fixed finite family of products would tend to 1. This contradicts the approximation in Section 2.5.1 with $\eta=1/2$.

We can sharpen the error to $O(t/L^4)$ in the original energy units. Let $\Pi$ be the exact spectral projection just described, let $V$ be the matrix with all candidate products in the window as columns, let $D$ be the diagonal matrix of the corresponding $d_{\mathbf n,L}$, and put $R=KV-VD$. By (2.9),
$$
 \|(1-\Pi)V\|=O(L^{-1}),\quad
 \|R\|=O(tL^{-3}),\quad
 \|V^\dagger R\|=O(t L^{-4}).
$$
Thus $G=V^\dagger\Pi V$ is uniformly positive definite and
$$
 \|V^\dagger\Pi K\Pi V-GD\|
    =\|V^\dagger\Pi R\|=O(tL^{-4}).
$$
Subtracting the adjoint gives $\|[G,D]\|=O(tL^{-4})$. In an orthonormal eigenbasis of $G$, the lower bound on its smallest eigenvalue and the bounded number of columns give $\|[G^{1/2},D]\|=O(tL^{-4})$. Pulling the restriction to the spectral window back to the column coordinate space by the unitary map $\Pi V G^{-1/2}$ therefore gives a Hermitian matrix whose operator norm distance from $D$ is $O(tL^{-4})$. The min–max principle and (2.7) give the stated accuracy.

#### 2.5.3 From fixed spin weight to fixed total particle number

Within the low-energy window, (2.4) excludes representations of total spin greater than $S$. For fixed $k$ and sufficiently large $L$, the low-energy spectrum in $\mathcal H_k$ is the union, with multiplicities, of the low-energy spectra in $\mathcal P_0,\ldots,\mathcal P_k$, since each representation contributes exactly one direction at the given spin weight. Subtracting the counts for $k=j,j-1$ removes precisely the multisets containing a zero momentum label. Separate the distinct candidate limiting energies by disjoint small intervals. For both weights, the exact energies associated with a given interval differ from its limiting value divided by $L^2$ by at most $O(tL^{-4})$. The same bound holds after subtraction. For $j=0$ we retain just one ground state.

At the prescribed spin-balanced filling we have $m=\ell-S$, so $|m|\le S-j$ is equivalent to $j\le\min(\ell,M-\ell)$. By (2.5) only finitely many values of $j$ enter, and all conclusions are therefore uniform over interior fillings. This proves Theorem 2.2.

In (2.3) the empty multiset gives zero energy, and the smallest nonzero value $\omega_*$ comes only from the four axial labels with $j=1$. Every candidate with $j\ge2$ has value at least $2\omega_*$. The preceding count shows that four **exact** one-magnon eigenvectors exhaust the first excited level in $\mathcal H_1$, and their finite-size energies coincide. They have total spin $S-1$. Each corresponding multiplet contributes exactly one direction at the weight allowed by any interior filling, and raising or lowering the spin preserves both the energy and the crystal momentum. Transforming back to the attractive model also preserves relative crystal momentum, since the sublattice sign is invariant under unit-cell translations and the translation phase from the filled band cancels in the comparison with the ground state. Thus the lowest positive energy, its multiplicity, and the relative momenta at every interior filling are as stated in Theorem 2.1. Finally, [the stiffness formula (2.3)](../08-Lieb-lattice-superconductivity/paper.md#sec-2) gives (2.2).

### 2.6 Dependence on system size and filling

Equality of the gaps holds exactly on each sufficiently large finite torus, although the proof does not give a numerical value of $L_0$. At $\ell=0,M$ the required weights are absent from the spin-$S-1$ representation, so the four states do not occur in the balanced subspace. The count of higher levels applies to a fixed rescaled window and makes no assertion of additivity at finite excitation density.

<a name="sec-3"></a>

## 3. Optical selection rules and long-wavelength density response

None of the four first excited states can be reached from the ground state by a uniform current, which transfers zero crystal momentum. Momentum conservation alone does not settle the optical spectrum. Two spin waves of opposite momenta also have zero total momentum and can have arbitrarily low energy on large tori. To determine their weight we use the spin of the final multiplet.

### 3.1 Orbital positions and the optical measure

We now take the zero-temperature response of the [dimerized Lieb lattice](../../supplementary/Lieb-lattice-superconductivity/选题.md) at $N_\uparrow=N_\downarrow=M+\ell$ and pass to the thermodynamic limit with $\ell/M\to\nu\in(0,1)$. The coupling $u=U/t$ remains fixed. The optical line identified below has a frequency of order $U$, outside the fixed $L^2(E-E_*)$ windows used in the level count.

The orbital positions enter the coupling to the electric field. Let
$$
 R_{z,c}=z,\qquad R_{z,x}=z-a e_1,\qquad R_{z,y}=z-a e_2,
 \qquad 0\le a\le\tfrac12 .
$$
The physical edge midpoints correspond to $a=1/2$, and placing the entire phase on intercell bonds corresponds to $a=0$. Multiply $c^\dagger_{i\sigma}c_{j\sigma}$ by $e^{i A\cdot(R_j-R_i)}$. For bonds crossing a seam of the torus, use the short bond displacement in the covering lattice before periodic identification. Define the current $J_v$ as the derivative of the Hamiltonian at zero field in the real unit direction $v$ of a Peierls field applied equally to both spins. The overall sign does not affect the weights below. Set the magnitude of the electron charge and $\hbar$ equal to 1. Define the positive-frequency part of the zero-temperature conductivity as the measure
$$
 \operatorname{Re}\sigma^{\rm reg}_{v,L}(d\omega)
 =\frac{\pi}{M}\sum_{E_j>E_*}
 \frac{|\langle j|J_v|{\rm gs}\rangle|^2}{E_j-E_*}
                         \,\delta_{E_j-E_*}(d\omega).
 \tag{3.1}
$$
Here $\delta_x$ denotes a unit point mass. The [static response theorem](../08-Lieb-lattice-superconductivity/paper.md#sec-2) gives the zero-frequency superfluid contribution separately. In a static uniform field varying $a$ is an intracell gauge transformation. For a prescribed time-dependent electric field the same displacement changes the electric dipole matrix elements. Equation (3.1) uses the current associated with each specified set of orbital positions.

To express the coefficients, define
$$
 \begin{gathered}
 X=|1+r e^{ik_1}|^2,\qquad Y=|1+r e^{ik_2}|^2,\qquad
 \mu=\left\langle\frac{XY}{(X+Y)^2}\right\rangle,\qquad
 \gamma=\tfrac12-2\mu,\\
 a_r=\tfrac12-\frac{1-r^2}{4\mu}
             \left\langle\frac1{X+Y}\right\rangle,\qquad
 e_\pm=(1,\pm1)/\sqrt2 .
 \end{gathered} \tag{3.2}
$$
Angle brackets denote the normalized average over the Brillouin zone. Since $0<\mu<1/4$, we have $\gamma>0$. We also prove below that $0<a_r<1/2$.

**Theorem 3.1.** Let $\omega_c=U(1/2-\gamma/2)$. Tested against continuous functions compactly supported in $0<\omega<\omega_c$, the positive-frequency optical conductivity converges in the thermodynamic limit to
$$
 \boxed{\quad
 \operatorname{Re}\sigma^{\rm reg}_v\big|_{(0,\omega_c)}
 =4\pi\nu(1-\nu)\,\Omega_{\rm o}\,
       Z_{\rm o}\,(a-a_*)^2\,|v\cdot e_-|^2\,\delta_{\Omega_{\rm o}} .
 \quad} \tag{3.3}
$$
The energy $\Omega_{\rm o}$, the coefficient $Z_{\rm o}$ and the position $a_*$ depend only on the Hamiltonian parameters. They satisfy
$$
 \begin{aligned}
 \Omega_{\rm o}&=2\mu U+O_r(U^2/t),\\
 Z_{\rm o}&=\gamma+O_r(U/t)>0,\qquad
 a_*=a_r+O_r(U/t)\in(0,1/2).
 \end{aligned} \tag{3.4}
$$
Thus, with the orbitals at the physical edge midpoints, the $e_-$ polarization has one sharp peak of strictly positive weight, while the $e_+$ polarization has no absorption anywhere in this frequency interval. At $a=0$ the peak persists for the former polarization. At a unique intermediate position $a_*$ the peak vanishes for all polarizations. Uniqueness refers to the one-parameter family of orbital positions considered here.

**Energy scales.** The [pair-breaking threshold at fixed particle number](../08-Lieb-lattice-superconductivity/paper.md#sec-4) is $U/2+O_r(U^2/t)$ uniformly on all sufficiently large finite tori. For fixed $r$ and sufficiently small $U/t$ its thermodynamic lower limit strictly exceeds $\omega_c$. The single-electron gap $U/4+O_r(U^2/t)$ pertains to a change in particle number. The [lowest neutral excitation](#sec-2) has energy of order $L^{-2}$. We can observe this quadratic branch in the density spectrum by allowing a small nonzero momentum transfer.

**Theorem 3.2.** For small momenta $q\ne0$, take the physical charge density
$$
 \rho_{q,a}=\frac1{\sqrt M}\sum_j e^{iq\cdot R_j}
                          (n_{j\uparrow}+n_{j\downarrow}-1).
$$
Set the cutoff at $\omega_{\rm d}=\mu U$. For all sufficiently small nonzero $q$, the positive-frequency density spectrum below this cutoff consists of a single line. In the thermodynamic limit its energy and weight are, respectively,
$$
 \omega_{\rm s}(q)=\tfrac12 q^{\mathsf T}\mathsf D_{\rm mag}(U)q
                       +O_{r,u}(t|q|^4),\qquad
 W_{\rm s}(q)=4\nu(1-\nu)\big[1+O_{r,u}(|q|^2)\big]. \tag{3.5}
$$
The weight is the sum of the squared moduli of the normalized density matrix elements, without the factor $\pi/\omega$ in (3.1). At $q=0$ the density is fixed by the total particle number and the positive-frequency weight is zero. Thus (3.5) gives the limit through nonzero wave vectors.

### 3.2 Spin selection for the current and density

Under the particle–hole transformation on the down spins, the two sublattices carry opposite signs. We work in the half-filled repulsive model $H_+$ at the weight $m=\ell-S$ of the spin-$S$ ground multiplet, $S=M/2$, as in [Section 2.2 of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2). Here $c$ denotes the transformed electron operators and $\mathbf S$ their total spin.

For any one-particle matrix $B$, write
$$
 \begin{aligned}
 O_z(B)&=\frac1{2\sqrt M}\sum_{ij} B_{ij}
            (c^\dagger_{i\uparrow}c_{j\uparrow}
             -c^\dagger_{i\downarrow}c_{j\downarrow}),\\
 O_-(B)&=\frac1{\sqrt M}\sum_{ij}B_{ij}
                      c^\dagger_{i\downarrow}c_{j\uparrow}.
 \end{aligned} \tag{3.6}
$$
Both $J_v/\sqrt M$ and $\rho_{q,a}$ transform into $2O_z(B)$, with respective matrices
$$
 B^J_{v,ij}=i h_{ij}\,v\cdot(R_j-R_i),
 \qquad B^\rho_{q,ij}=\delta_{ij} e^{iq\cdot R_j},
 \tag{3.7}
$$
where $h$ includes the signs and scale of the zero-field hopping amplitudes. The transformed current is the difference of the spin-up and spin-down currents because the transformation reverses the Peierls phase for spin-down electrons.

The operators in (3.6) are components of a spin vector. The only allowed final spins at particle number $3M$ are therefore $S-1,S,S+1$. Positive excitation energies for spins $S,S+1$ exceed $c_rt$ uniformly in volume. Indeed, every such multiplet contains weight $S$. At this weight the free ground space consists of a single vacuum, and every other state requires a dispersive-band excitation. [Spectral flow and the bound relative to the vacuum](../08-Lieb-lattice-superconductivity/paper.md#sec-3) preserve a positive gap in this weight space. Once the conserved numbers are fixed, the auxiliary Zeeman term is constant. The spin selection rule eliminates every state with $j\ge2$ in the [multimagnon count](#sec-2). The same rule holds at energies of order $U$ and requires no separation between the energies of distinct spin sectors.

For an excited multiplet $f$ of total spin $S-1$, we have
$$
 \left|\langle f,m|2O_z(B)|S,m\rangle\right|^2
 =\frac{4\ell(M-\ell)}{M(M-1)}
     \left|\langle f,S-1|O_-(B)|S,S\rangle\right|^2 .
 \tag{3.8}
$$
To verify the prefactor, insert the projection onto the entire final multiplet between the two factors of $O_z^\dagger O_z$. The diagonal matrix elements of the resulting operator in the ground-state multiplet are affine functions of $m^2$. The $z,z$ component of the product of two vectors contains only ranks 0 and 2, an argument that also holds for complex $B$. Since the diagonal element vanishes at $m=S$, it is proportional to $S^2-m^2$. At $m=S-1$, use $|S,S-1\rangle=S^-|S,S\rangle/\sqrt{2S}$ and $[O_z,S^-]=-O_-$. Then $\langle f,S-1|S^-=0$ gives (3.8). At fixed energy and relative momentum we can sum over the individual multiplets. This reduces the calculation to a highest-weight vacuum and the sector obtained by lowering the spin weight by one unit.

### 3.3 The two low branches of the one-spin-flip operator

Use a real localized band basis and the zero-field spectral flow $Y_u$ to return to the reference vacuum $\Omega$ of the [two-body construction](../08-Lieb-lattice-superconductivity/paper.md#sec-3). The flow $Y_u$ preserves spin rotations because adding or subtracting the Zeeman term leaves the time evolution of the conserved interaction in the generator unchanged. In the sector one weight below the vacuum with particle number unchanged, the lowest group of $M^2$ states maps exactly onto the range of $P_2$, whose standard basis vectors are
$$
 |x,y\rangle=b^\dagger_{y,0\downarrow} b_{x,0\uparrow}\Omega .
$$
Here $b$ denotes the electron operators in the band basis and 0 denotes the flat band. The rest of the spectrum remains above $c_rt$. Write a vector of momentum $q$ relative to the vacuum as $(\mathcal I_q v)(x,y)=M^{-1/2}e^{iq\cdot x}v(y-x)$. After subtraction of the exact ground-state energy, the relative-coordinate operator in the thermodynamic limit, in physical energy units, is
$$
 \begin{aligned}
 \mathcal T_u(q)&=U\big[\tfrac12 I-W_qW_q^\dagger+u R_u(q)\big],\\
 W_q(z,\alpha)&=\sum_y e^{iq\cdot y} f_{y\alpha}(0) f_{y\alpha}(z),\\
 C(q)_{\alpha\beta}&=(W_q^\dagger W_q)_{\alpha\beta}
       =\sum_y e^{iq\cdot y}|P_{0\alpha,y\beta}|^2 ,
       \qquad\alpha,\beta\in\{x,y\}.
 \end{aligned}\tag{3.9}
$$
Here $f_{y\alpha}$ is the column representing the projection of the physical edge orbital onto the real flat-band basis, and $P$ is the one-particle flat-band projection. [Section 2.4 of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2) establishes (3.9), uniform bounds on the momentum derivatives of $R_u$ of every fixed order, strong convergence of the finite-lattice operators to the limit, and norm convergence of the finite-rank leading term.

The matrix $C(0)$ has equal diagonal entries $1/2-\mu$ and off-diagonal entries $\mu$. The symmetric and antisymmetric unit vectors $b_\pm=(1,\pm1)^{\mathsf T}/\sqrt2$ have eigenvalues $1/2$ and $\gamma$, respectively. Thus at $q=0$ the zeroth-order spectrum of $\mathcal T_u/U$ is $0,2\mu,1/2$, with the first two eigenvalues simple. For fixed $r$, first take a sufficiently small momentum neighborhood and then take $u>0$ sufficiently small. These two simple eigenvalues continue to two branches $\omega_{\rm s}(q),\omega_{\rm o}(q)$ satisfying
$$
 0\le\omega_{\rm s}(q)<\mu U<\omega_{\rm o}(q)<\omega_c,
 \qquad \text{remaining spectrum}>\omega_c.
 \tag{3.10}
$$
The same holds at the allowed wave vectors of every sufficiently large finite lattice. For each branch, choose a fixed contour isolating its eigenvalue in the spectrum of $\mathcal T_u/U$. After extending the finite-lattice operator by $I/2$ on the orthogonal complement of the finite-lattice space, the resolvents are uniformly bounded and converge strongly. The spectral projections on both sides have rank one, so the energies and, with suitable phases, the normalized eigenvectors converge. This argument imposes no spectral isolation assumption on the multimagnon sectors.

At $q=0$, the state at $\omega_{\rm s}(0)=0$ is a descendant of the ground state. Its normalized vector is exactly $\delta_0$ because $Y_u$ commutes with $S^-$. The energy $\Omega_{\rm o}=\omega_{\rm o}(0)$ satisfies (3.4). For small nonzero momenta, [the stiffness formula (2.11)](../08-Lieb-lattice-superconductivity/paper.md#sec-2) and the real structure give the expansion of the lowest branch in (3.5). On a finite lattice the only zero-energy state in this sector has zero momentum, and the positive-energy states on both branches have total spin $S-1$.

### 3.4 Long-wavelength density form factors

We have isolated the two branches in the sector selected by the probe. To evaluate their weights we need the local density transformed by the same spectral flow as the Hamiltonian.

Define the vector $\zeta_{u,a}(q)$ as the thermodynamic limit of $\mathcal I_q^\dagger P_2Y_u^\dagger O_-(B^\rho_q)Y_u\Omega$, with the electron operators already expressed in the zero-field band basis. We show that this limit exists and is smooth in $q$. Write $d_c=0,d_x=-a e_1,d_y=-a e_2$ and
$$
 l_{\alpha,u}(x,z)=\langle x,x+z|Y_u^\dagger
       c^\dagger_{0\alpha\downarrow}c_{0\alpha\uparrow}Y_u|\Omega\rangle .
$$
On a finite lattice, translating the local probe and multiplying the two factors of $1/\sqrt M$ gives the finite-sum version of
$$
 \zeta_{u,a}(q;z)=
   \sum_{\alpha,x}e^{iq\cdot(d_\alpha-x)}l_{\alpha,u}(x,z)
 \tag{3.11}
$$
By [Locality and parameter derivatives](../../supplementary/Lieb-lattice-superconductivity/复核/局域性与参数导数.md), the transformed probe in the matrix element decomposes into terms centered at the origin with radius $R$ and norm bounded by $C_n(1+R)^{-n}$ for every fixed $n$. Since the reference vacuum contains no quasiparticles, a term can have a nonzero matrix element only if its support includes both $x,x+z$. The coefficients therefore decay faster than any inverse power of $|x|+|z|$. The same holds for derivatives of any fixed order in $u$, with bounds independent of $L$. Taking the local limit at fixed positions and then summing the uniformly summable tails gives the infinite sum in (3.11), norm convergence of the finite-lattice vectors along $q_L\to q$, and momentum derivatives of every order in the limit. The same conclusions hold if we replace the probe by a spin flip across a bond of fixed length and multiply it by a smooth bounded function of momentum.

At $u=0$ neither dispersive band contributes to these low-energy matrix elements. Direct compression gives
$$
 \zeta_{0,a}(q)=W_q d(q),\qquad
 d(q)=(e^{-iaq_1},e^{-iaq_2})^{\mathsf T}.
 \tag{3.12}
$$
For every $u$, we have $\zeta_{u,a}(0)=\delta_0$ because $O_-(B^\rho_0)=S^-/\sqrt M$. Choose the phases of the normalized eigenvectors $v_{\rm s}(q),v_{\rm o}(q)$ in (3.10) by applying the corresponding spectral projections to the real zeroth-order eigenvectors at zero momentum and normalizing. The resulting vectors are smooth and satisfy $v_j(-q)=\overline{v_j(q)}$. As $u\to0$, the vectors and their first momentum derivatives differ from their zeroth-order values by only $O_r(u)$. This follows directly by differentiating the contour integrals for the isolated eigenvalues of (3.9). Define
$$
 A_{j,u,a}(q)=\langle v_j(q),\zeta_{u,a}(q)\rangle,\qquad j={\rm s,o}.
 \tag{3.13}
$$
We have $A_{\rm s}(0)=1$ and $A_{\rm o}(0)=0$, and the squared moduli of both amplitudes are even. Hence $|A_{\rm s}(q)|^2=1+O(|q|^2)$. Applying (3.8) and (3.10) at nonzero $q$ proves Theorem 3.2.

### 3.5 The uniform current from the continuity equation

The density amplitude of the optical branch vanishes at $q=0$. Its first derivative determines the matrix element of the uniform current.

The centered on-site interaction commutes with spin lowering at every site. Thus on a finite lattice,
$$
 [H_+,O_-(B^\rho_q)]
   =\frac1{\sqrt M}\sum_{ij}
      h_{ij}(e^{iq\cdot R_j}-e^{iq\cdot R_i})
                 c^\dagger_{i\downarrow}c_{j\uparrow}.
 \tag{3.14}
$$
First take $q=s e_i$ with $i=1,2$. After dividing the right-hand side by $s$, we can write each bond coefficient as a Fourier phase based at a unit cell times a factor smooth at $s=0$. The allowed wave vectors ensure that this representation also holds for short bonds crossing the boundary. The extension to $s=0$ is precisely $O_-(B^J_{e_i})$. By Section 3.4, the form factors of the quotient operator on the two branches therefore have continuous limits.

Take the matrix element of (3.14) between the ground state and the optical branch. First take the thermodynamic limit at nonzero $s$, then let $s\to0$. Since $A_{\rm o}(0)=0$, we obtain the exact uniform-current matrix element in the thermodynamic limit,
$$
 {\cal J}_{v,u,a}
 = \Omega_{\rm o}\,v\cdot\nabla_q A_{{\rm o},u,a}(0).
 \tag{3.15}
$$
The left-hand side is the limiting matrix element of $O_-(B_v^J)$ from the highest-weight ground state to the optical state at $q=0$. Linearity gives the result for any real direction. This argument avoids differentiating with respect to wave vectors unavailable on the finite torus.

Let $\mathcal R$ interchange the two axes and the two types of edge orbitals. Relative to the vacuum, $W_0b_-$ is odd under $\mathcal R$, as is also clear from the difference of the local spin-lowering operators on the two edge orbitals. The overall exchange phase of the vacuum cancels. Any minus sign acquired by the flat-band vector upon passing to the band basis occurs for both the hole and the particle, so their product is positive. The zero-field flow $Y_u$ and the Hamiltonian preserve this symmetry. Continuing the isolated eigenvalue with the phase convention of the preceding section gives $A_{\rm o}(\mathcal R q)=-A_{\rm o}(q)$. The real structure also gives $A_{\rm o}(-q)=\overline{A_{\rm o}(q)}$. The gradient is therefore a purely imaginary multiple of $e_-$. After factoring out the imaginary unit, the real coefficient is **exactly affine** in $a$. Indeed, a first derivative of (3.11) at $q=0$ differentiates the intracell phase at most once, and the zero-field Hamiltonian and its eigenvectors are independent of $a$.

### 3.6 Peak weight and the unique point of extinction

In the limit $u\to0$, take the smaller eigenvalue $\lambda_-(q)$ of $C(q)$ and a normalized eigenvector $b_-(q)$ with $b_-(0)=b_-$. We may choose $v_{\rm o}(q)=W_q b_-(q)/\sqrt{\lambda_-(q)}$, so
$$
 A_{{\rm o},0,a}(q)=\sqrt{\lambda_-(q)}\,b_-(q)^\dagger d(q).
 \tag{3.16}
$$
This phase convention agrees with that of Section 3.4 at the origin. Since the amplitude vanishes there, its derivative is independent of the derivative of the phase.

Write $D_i=1+r e^{ik_i}$ and $w=XY/(X+Y)^2$. From $P_{xy}(k)=-\overline{D_1}D_2/(X+Y)$ and $C_{xy}(q)=\langle P_{xy}(k+q)\overline{P_{xy}(k)}\rangle$ we obtain
$$
 \nabla C_{xy}(0)=i\mu\bar\beta,\qquad
 \bar\beta=\frac{\langle w(-b(X),b(Y))\rangle}{\mu}
    =(-a_r,a_r),\qquad
 b(X)=\tfrac12\left(1-\frac{1-r^2}{X}\right).
$$
The real part vanishes because it is the average of a derivative of a periodic function. The last step uses the symmetry between $X,Y$. The first derivatives of the diagonal entries also vanish. Since the two eigenvalues differ by $2\mu$, the coefficient of $b_+$ in $\partial_i b_-(0)$ is $i\bar\beta_i/2$. Substitution into (3.16) gives
$$
 \nabla A_{{\rm o},0,a}(0)
    =i\sqrt{\gamma/2}\,(d_x-d_y-\bar\beta)
    =i\sqrt\gamma\,(a_r-a)e_- .
 \tag{3.17}
$$
Let $F=\langle1/(X+Y)\rangle$ and $J=\langle1/(X+Y)^2\rangle$. The [calculation of the geometric coefficients](../../supplementary/Lieb-lattice-superconductivity/复核/首阶色散与几何系数.md) established $\mu=(1-r^2)^2J$ and $F^2/4<\mu J$. Hence $(1-r^2)F<2\mu$, proving $0<a_r<1/2$.

Equation (3.11) and the derivative bounds on the isolated spectral projection show that each of the two coefficients in the affine function in (3.17) changes by at most $O_r(u)$. Thus for fixed sufficiently small $u>0$ there are unique $a_*\in(0,1/2)$ and $Z_{\rm o}>0$ such that
$$
 \nabla A_{{\rm o},u,a}(0)=i\sqrt{Z_{\rm o}}\,(a_*-a)e_- ,
 \quad Z_{\rm o}=\gamma+O_r(u),\qquad a_*=a_r+O_r(u).
 \tag{3.18}
$$
Substituting (3.18) into (3.15), applying (3.8) and taking $\ell/M\to\nu$ gives the squared current matrix element per cell. Multiplication by $\pi/\Omega_{\rm o}$ as in (3.1) gives (3.3). At finite size the lowest branch at zero momentum belongs to the ground multiplet. Equation (3.10) and the spin selection rule exclude any other positive-frequency contribution in the interval. This proves the measure identity in Theorem 3.1.

### 3.7 The upper cutoff and comparison with earlier results

The cutoff $\omega_c$ leaves a fixed margin between the two branches and $U/2$ in units of $U$. At $q=0$ the rank-two leading term in (3.9) bounds the third and all subsequent levels of the one-spin-flip operator below by $U/2-C_rU^2/t$. The interval in (3.3) thus extends up to this higher lower bound. The spectral type near $U/2$ remains open.

In the density spectrum at small nonzero momentum, the optical branch has weight $4\nu(1-\nu)Z_{\rm o}(a-a_*)^2(q\cdot e_-)^2+O(|q|^4)$. The total weight outside the lowest branch is $O(|q|^2)$. For the low-energy part, we use the vanishing at the origin of the component of the vector in (3.11) perpendicular to the lowest branch. For the higher bands, we use the $O(t|q|^2)$ first-moment bound from the density double commutator. See [Section 6 of Spectral selection and form factors](../../supplementary/Lieb-lattice-superconductivity/复核/谱选择与形式因子.md).

An [exact expression for the flat-band projection](https://arxiv.org/pdf/2608.27446#page=6) and a [mean-field analysis of a relative-phase mode](https://arxiv.org/pdf/2612.22648#page=3) give related results. At half filling, the leading terms of the peak frequency and integrated weight agree with the mean-field prediction, as shown by the [comparison of coefficients](../../supplementary/Lieb-lattice-superconductivity/复核/光学矩阵元的首项.md). Here we establish the existence and isolation of the line in the conductivity, as well as its dependence on polarization and orbital positions, with all three bands retained and $U/t>0$ fixed before the thermodynamic limit. Whether $a_*$ coincides exactly with $a_r$ remains open.

The [numerical checks](../../supplementary/Lieb-lattice-superconductivity/checks/optical/README.md) report separately a direct leading-order calculation of the three-band current on a square torus, a check using the density gradient, and a full Hilbert space calculation at finite $U$ for a two-cell sample with a real boundary twist. The last calculation uses a different geometry and cannot substitute for the thermodynamic limit on square tori.

<a name="sec-4"></a>

## 4. Canonical free energy and the dilute limits

The optical weight of an excited state depends on the squared modulus of a current matrix element. In the canonical partition function every state at the prescribed particle numbers enters with its Boltzmann weight. Thus the spin sectors absent from the conductivity must be restored, and their multiplicities must be controlled as the volume grows.

### 4.1 The free energy across the flat band

For the same zero-field Hamiltonian $H_-$ on the [dimerized Lieb lattice](../../supplementary/Lieb-lattice-superconductivity/选题.md), we now write $V$ for the total number of cells and reserve $L$ for the side of a smaller box. The interaction retains its centered form $-U(n_\uparrow-1/2)(n_\downarrow-1/2)$. Measure $T$ in energy units and put $\beta=1/T$. At $N_\uparrow=N_\downarrow=V+\ell$, with $0\le\ell\le V$ and $\ell/V\to\nu\in[0,1]$, define the canonical free energy per cell by
$$
 f(T,\nu)=-T\lim_{V\to\infty}\frac1V\log
       \operatorname{Tr}_{V+\ell,V+\ell}e^{-\beta H_-} .
$$
We take the thermodynamic limit at each fixed $T>0$ before letting $T$ go to zero. The spin multiplet of the repulsive model gives a common ground-state energy per cell $e_*$ throughout this filling interval. In the thermal calculation the symbol $a$ denotes a density-of-states coefficient, independent of the orbital positions used to define the probe. Set
$$
 D=\mathsf D_{\rm mag}(U),\qquad
 a=\frac1{2\pi\sqrt{\det D}},\qquad
 \Phi(\rho)=a\left[\frac{\pi^2}6-\operatorname{Li}_2(e^{-\rho/a})\right],
 \qquad \operatorname{Li}_2(z)=\sum_{n\ge1}\frac{z^n}{n^2}.
 \tag{4.1}
$$
The matrix $D$ is the Hessian of the exact one-magnon dispersion in [Eq. (2.11) of the static-response analysis](../08-Lieb-lattice-superconductivity/paper.md#sec-2). The long-wavelength energy is $q^{\mathsf T}Dq/2+O(|q|^4)$ with $D>0$. The crossover function satisfies $\Phi(0)=0$ and $\Phi(\infty)=a\pi^2/6$.

**Theorem.** Let $b_\nu=\min(\nu,1-\nu)$. As $T\downarrow0$,
$$
 \boxed{\displaystyle
 \sup_{0\le\nu\le1}\left|
       \frac{e_*-f(T,\nu)}{T^2}-\Phi(b_\nu/T)
                   \right|\longrightarrow0 .} \tag{4.2}
$$
In particular, for every fixed interior filling, or more generally whenever $b_\nu/T\to\infty$,
$$
 \boxed{\displaystyle
 f(T,\nu)=e_*-\frac{\pi}{12\sqrt{\det\mathsf D_{\rm mag}(U)}}\,T^2+o(T^2).}
 \tag{4.3}
$$
Since the zero-temperature stiffness under an electronic boundary twist is $\mathsf D_{\rm e}(\nu,U)=4\nu(1-\nu)D$, the positive coefficient of the free-energy decrease in (4.3) equals $\pi\nu(1-\nu)/(3\sqrt{\det\mathsf D_{\rm e}})$ for fixed $0<\nu<1$. When $b_\nu$ is of the same order as $T$, we need the full function in (4.2). At the endpoints, (4.2) gives only $e_*-f=o(T^2)$.

The [fixed-window count](#sec-2) identifies a quadratic dispersion and a bound on the number of nonzero-momentum magnons at each filling. The trace requires estimates that also cover arbitrarily many excitations, fluctuations of the spin orientation, fermionic occupation constraints and transitions to the dispersive bands. We first bound a pressure on the full Fock space. For this bound we divide the torus into boxes of side approximately $A\sqrt\beta$ and count the highest weights in each box. At fixed $A$ the resulting trace stays bounded as $\beta\to\infty$. Angular momentum addition at larger scales controls the remaining multiplicities. For the reverse bound, we construct states of fixed particle number and spin weight from smooth spin waves supported inside the boxes. We send $A$ to infinity only after taking the low-temperature limit.

### 4.2 The thermodynamic limit and the two ensembles

At fixed $T>0$, the finite range of the original model gives a direct proof of the thermodynamic limits we need. Tile a large periodic square with disjoint squares of side $b$, treating each cell in the remaining narrow strips as a separate block. Removing the hopping terms between blocks introduces an operator norm error of at most $C(V/b+b\sqrt V)$. In every fixed-particle-number sector, the min–max principle compares the partition functions and bounds the error in the free energy per cell by $C/b+o_V(1)$.

To establish the fixed-density limit for the decoupled system, let $n=(n_1,n_2)$ denote the particle numbers of the two spin species in a standard square. Each component ranges over $0,\ldots,3b^2$. Write $Z_n>0$ for the corresponding partition function. At a prescribed density vector $\alpha$, the limiting logarithm of the partition function per cell is
$$
 \frac1{b^2}\max_{\sum p_n=1,\ \sum p_n n=b^2\alpha}
       \sum_n p_n\log(Z_n/p_n),\qquad p_n\ge0 .
$$
This follows by applying Stirling's formula to the multinomial counts for the frequencies of the box occupations. There are finitely many box types, so the number of frequency tables grows only polynomially. Both the number of degrees of freedom and the number of particles in the leftover strips are $o(V)$. Here both densities lie in $[1,2]$, in the interior of the allowed density range. We may first mix in an arbitrarily small proportion of a distribution with the same mean and full support. After rounding, we can adjust the occupations of $o(V)$ boxes to realize the prescribed totals exactly, since adjacent occupation numbers are all allowed. Thus every sequence approaching the prescribed density gives the same limit. Sending $b\to\infty$ proves that $f$ exists and is convex in the density. The same argument applies to the pressure in a uniform field with no particle-number constraint. The ground-state energy density also has a limit, as follows from the [energy per cell in the three-band spectral flow](../08-Lieb-lattice-superconductivity/paper.md#sec-3).

In the repulsive model $H_+$ the constraint becomes a total of $3V$ electrons with spin weight $\ell-V/2$. By spin reversal we may take the required weight to be nonnegative. We write
$m=V/2-B$, where $B=\min(\ell,V-\ell)$ now counts the number of pairs or pair vacancies relative to the nearer endpoint. Denote the [zero-field spectral flow](../08-Lieb-lattice-superconductivity/paper.md#sec-4) by $Y$. In physical energy units, define the shifted Hamiltonian and the dimensionless pressure by
$$
 K_V=Y^\dagger H_+Y-E_{*,V},\qquad
 {\cal P}_\beta(\lambda)=\lim_{V\to\infty}\frac1V
 \log\operatorname{Tr}\exp[-\beta K_V-\lambda(V/2-S^z)],\qquad\lambda\ge0 .
 \tag{4.4}
$$
Here $E_{*,V}$ is the ground-state energy at half filling, with $E_{*,V}/V\to e_*$. The unitary $Y$ conserves particle number and total spin. The highest-weight product state $\Omega$ of the finite-volume analysis has net spin $1/2$ per cell and is a ground state of $K_V$. The trace in (4.4) extends over the entire Fock space and thus includes charged excitations. Keeping only its positive contribution at the prescribed particle number and weight gives
$$
 \frac{e_*-f(T,\nu)}{T^2}
   \le \beta{\cal P}_\beta(\lambda)+\lambda\frac{b_\nu}T .
 \tag{4.5}
$$
We first prove the upper bound
$$
 \limsup_{\beta\to\infty}\beta{\cal P}_\beta(\lambda)
       \le a\operatorname{Li}_2(e^{-\lambda})
           \quad\text{for each fixed }\lambda\ge0 .
 \tag{4.6}
$$
We then establish a matching lower bound in the required canonical ensemble.

### 4.3 A weighted energy bound for open boxes

The norm estimate for removing interbox hoppings suffices to prove existence of the thermodynamic limit at fixed $T$. On the scale of the correction in (4.2) we need a more precise localization bound. We use a smooth spatial weight and the positivity estimate for the full Hamiltonian.

In the localized band basis, a cell has *normal occupation* if its negative-band orbital is doubly occupied, its positive-band orbital is empty and its flat-band orbital is singly occupied. This local space carries one copy of the spin-$1/2$ representation. We now use $d_x$ for the projection onto its orthogonal complement, so a defect in any of the three bands is counted. Let $P^-_{xy}$ project onto the spin singlet when both neighboring cells have normal occupation and vanish otherwise. For a square box $Q$ and for the full torus define
$$
 {\cal D}_Q=\sum_{x\in Q}d_x+\sum_{\langle x,y\rangle\subset Q}P^-_{xy},
 \qquad {\cal D}_V\ \text{also includes periodic bonds on the full torus}.
$$
By [Eqs. (4.7) and (4.11) of the charge bound in the full Hilbert space](../08-Lieb-lattice-superconductivity/paper.md#sec-4), there is a volume-independent constant $c>0$ such that
$$
 K_V\ge c{\cal D}_V . \tag{4.7}
$$
The constant $c$ and the bounds below may depend on the fixed parameters $r,U,t$. Subtracting the exact ground-state energy in the definition of $K_V$ removes any extensive error in (4.7).

We use the following result from the [lower bound on the weighted local energy](../../supplementary/Lieb-lattice-superconductivity/复核/加权局域能量的下界.md). Take a translation-covariant decomposition $K_V=\sum_x\sum_{n\ge0}K_{x,n}$ in which each term is supported in a neighborhood of radius $n$ centered at $x$ and satisfies $\|K_{x,n}\|\le C_p(1+n)^{-p}$ for every $p$. Each term is real and Hermitian, conserves particle number and spin, and annihilates the fully symmetric spin space with normal occupation throughout its support. Each local term at fixed position and radius has a thermodynamic limit. The local bounds are uniform in the volume, and the zero-field one-magnon operator and dispersion are independent of the subsequence.

Choose a smooth function $0\le\chi\le1$ compactly supported in the unit square $\mathcal O=(0,1)^2$, and set $w=\chi^2$. For a square box $Q$ of side $L$ with open boundaries, use coordinates within the box to define
$$
 K_Q(w)=\sum_{x\in Q} w(x/L)
                  \sum_{n:\ B(x,n)\subset Q}K_{x,n},
 \qquad H_Q=K_Q(w)+\eta{\cal D}_Q,\qquad\eta>0 . \tag{4.8}
$$
Here $B(x,n)$ is the support ball assigned to the term in the construction of the decomposition. For fixed $w,\eta$ and sufficiently large $L$,
$$
 K_Q(w)\ge-o_L(1){\cal D}_Q,\qquad H_Q\ge(\eta/2){\cal D}_Q .
 \tag{4.9}
$$
The key to this weighted bound is to express the noninteracting energy of the high-energy bands and the interaction compressed to the flat band as positive sums of squares. When we introduce weights into the local occupation and spin comparisons, the values of $\chi(x/L)$ at sites a distance $s$ apart differ by only $O_w(s/L)$. The unweighted $\mathcal D_Q$ absorbs these errors. We estimate the remainder relative to the weighted local energy, with a smallness condition on $u$ independent of $\chi$. This independence is essential because in Section 4.5 we let $\chi$ approach the constant 1.

Write $\gamma$ for the finite-volume Gibbs state in (4.4). It remains translation invariant in spectral-flow coordinates. For the box construction let $m$ denote the number of successive subdivisions of a periodic square of side $2^mL$ into four smaller squares. This yields $4^m$ boxes of side $L$. With the local terms on the finite torus we obtain
$$
 \sum_Q\langle K_Q(w)\rangle_\gamma
 \le\langle K_V\rangle_\gamma+C_{w,p}V L^{-p}\qquad(p>0).
 \tag{4.10}
$$

Indeed, if we retain all radii at every center, the sum is exactly $\langle K_V\rangle_\gamma$ times the box average of $w$, which lies in $[0,1]$. All omitted terms with nonzero weight have radius at least $c_wL$. Rapid decay therefore gives (4.10). We use (4.10) only for the expectation in this state, so we need no assumption that arbitrarily deleting local terms that cross box boundaries decreases the operator.

### 4.4 Counting each spin multiplet once per box

Let $S_Q$ denote the total-spin quantum number operator $\sqrt{\mathbf S_Q^2+1/4}-1/2$. Write $\operatorname{tr}_{\rm hw}$ for the trace over the kernel of the total raising operator, which counts each spin multiplet once. Choose $0<\delta<1/2$ and set
$$
 \eta=c\delta/4,\qquad b=(1-\delta)\beta .
$$
We use the lemmas and notation of [Angular momentum trees and the reduced thermal trace](../../supplementary/Lieb-lattice-superconductivity/复核/角动量树与约化热迹.md). At each successive level, combine groups of four adjacent squares. For a box $P$ of side $s=2^jL$ with $j\ge1$, write $d_P=\sum_{Q\ \text{a child box}}S_Q-S_P$. This is a nonnegative integer. Set
$$
 W=\sum_{j=1}^m\sum_{P\ \text{of side}\ s}
                   (L/s)s^{-2}d_P,\qquad
 W\le C_0 {\cal D}_V,\qquad C_0=32 .
 \tag{4.11}
$$
The bound on $W$ in (4.11) is Eq. (9) of the angular momentum tree argument. Its proof uses estimates for two-site spin exchanges along nearest-neighbor paths. Combining it with (4.7) and (4.10) and setting $c_\delta=c\delta/(2C_0)$ gives
$$
 \left\langle b\sum_Q H_Q+\beta c_\delta W\right\rangle_\gamma
 \le\beta\langle K_V\rangle_\gamma+C_{w,p}\beta V L^{-p}.
 \tag{4.12}
$$

Apply (4.12) to $\gamma$ in the Gibbs variational principle, keeping the field term $\lambda(V/2-S^z)$ unchanged. Then take the variational supremum once more for the resulting operator on the right. Since $H_Q$ commutes with the total-spin quantum numbers at every node of the tree, [Eq. (12) of the angular momentum tree argument](../../supplementary/Lieb-lattice-superconductivity/复核/角动量树与约化热迹.md) gives
$$
 \begin{aligned}
 {\cal P}_\beta(\lambda)&\le
 \frac1{L^2}\left[\log z_L(b,\lambda)+4\log 2+
         \log(1+L^2/(c_\delta\beta))\right]+C_{w,p}\beta L^{-p},
 \\
 z_L(b,\lambda)&=\operatorname{tr}_{\rm hw}
           e^{-b H_Q-\lambda(L^2/2-S_Q)} .
 \end{aligned} \tag{4.13}
$$
Here we first take the number of subdivisions $m\to\infty$. On the right we may use any local subsequential limit of $H_Q$, since $L,\beta$ are fixed at this stage and the finite-box operators converge in norm. The orientational multiplicity of the total spin of the system is at most $3V+1$, so its logarithm divided by $V$ vanishes in this limit.

To see the size of the extra terms in (4.13), consider adding four specified spins. If the resulting spin falls short of their sum by $d$, there are at most $\binom{d+2}{2}$ coupling paths. At each level this deficit costs a dimensionless energy $\beta c_\delta(L/s)s^{-2}d$. Thus the extra contribution to the logarithm per lowest-level box is at most
$$
 3\sum_{j\ge1}4^{-j}\log\big(1+2^{3j} L^2/(c_\delta\beta)\big)
 \le 4\log 2+\log(1+L^2/(c_\delta\beta)).
$$
When $L=\lfloor A\sqrt\beta\rfloor$, this quantity is bounded uniformly in $\beta$ and tends to zero after division by $A^2$ in the final large-box limit. Including a factor of $L^2+1$ for each lowest-level box would prevent us from taking the low-temperature limit at fixed $A$.

### 4.5 The reduced trace in an open square box

Let $L=\lfloor A\sqrt\beta\rfloor$ with $A>0$ fixed, so that $b/L^2\to \tau=(1-\delta)/A^2$. On the unit square $\mathcal O$, define the Neumann form of the constant-coefficient operator by
$$
 h_N[\phi]=\int_{\mathcal O}(\nabla\phi)^*\frac D2\nabla\phi,\qquad
 \phi\in H^1(\mathcal O).
$$
Denote the eigenvalues, counted with multiplicity, by $0=\lambda_0^N<\lambda_1^N\le\cdots$. For nondiagonal $D$, the natural boundary condition is the conormal Neumann condition. We will prove
$$
 \limsup_{j\to\infty}\ \limsup_{\beta\to\infty}
     \log z_L^{(j)}(b,\lambda)
 \le \sum_{i\ge1}-\log(1-e^{-\tau\lambda_i^N-\lambda}) .
 \tag{4.14}
$$
Here $z_L^{(j)}$ is defined by (4.13) with $w_j=\chi_j^2$, where $0\le\chi_j\uparrow1$ and each $\chi_j$ is smooth and compactly supported in $\mathcal O$. We first take the low-temperature limit for each fixed cutoff. The bosonic zero mode associated with the constant function is absent because we retain only the highest weight of each multiplet.

#### 4.5.1 A tail bound for the reduced trace

By (4.9) and [Eqs. (6) and (8) of the angular momentum tree argument](../../supplementary/Lieb-lattice-superconductivity/复核/角动量树与约化热迹.md), for every fixed $\lambda\ge0$ and sufficiently large $\beta$,
$$
 \operatorname{tr}_{\rm hw}\left[
    \mathbf1_{\{L^2 H_Q>R\}}\,e^{-bH_Q-\lambda(L^2/2-S_Q)}
                    \right]
    \le C_{\eta,\tau}\,e^{-\tau R/8}.
 \tag{4.15}
$$

More explicitly, we eventually have $\lambda\le\eta b/4$ and $b/L^2\ge\tau/2$, so we may take $C_{\eta,\tau}=C(\eta\tau/16)$ with $C$ as in Eq. (6) of the angular momentum tree argument. When some cells in the box do not have normal occupation, the total spin can exceed $L^2/2$. We control this possibility using $L^2/2-S_Q\ge-\sum_{x\in Q}d_x\ge-{\cal D}_Q$ and $b\to\infty$. After taking the limit, the constant in the tail bound is independent of $j$. The proof subdivides the angular momentum tree down to individual cells. At depth $h$, a unit deficit in coupling the spins costs at least $c_{\eta,\tau}2^h$ in the exponent, and there are at most $4^h$ boxes. The sum of the logarithms over the levels therefore converges. A linear lower bound on the energy in terms of total spin followed by a factor equal to the dimension of the entire spin space would not suffice for (4.15).

In the subspace $L^2 H_Q\le R$, every unit vector satisfies $\langle{\cal D}_Q\rangle\le 2R/(\eta L^2)$ and hence lies within $O_{R,\eta}(L^{-1})$ of the space with normal occupation at every cell. The projection onto this space commutes with particle number and total spin. Choose highest-weight vectors that are simultaneous eigenvectors of the conserved quantities. For sufficiently large $L$, their particle number must be $3L^2$ and their total spin must be $L^2/2-k$ for a nonnegative integer $k$. Applying [Eq. (4) of the angular momentum tree argument](../../supplementary/Lieb-lattice-superconductivity/复核/角动量树与约化热迹.md) to the normally occupied component gives $k\le C R/\eta$. This bound is independent of $L$ and $j$. The same reduced thermal trace estimate at zero field directly gives a uniform bound on the dimension of the highest-weight subspace in this window.

#### 4.5.2 The long-wavelength limit at fixed excitation number

For fixed $k\ge1$, let $\mathscr H_k=\operatorname{Sym}^k L^2_0(\mathcal O)$, where $L^2_0$ denotes the space of functions with integral zero. Integrating a tensor in any one coordinate gives zero. In the normally occupied component, label the coefficients by the distinct cells occupied by the $k$ down spins. Regard the coefficients as a symmetric function on ordered tuples of distinct cells, divide by $\sqrt{k!}$, and use the volume of each small square to obtain an isometric embedding as piecewise constant functions. Initially set the function to zero on tuples in which two coordinates occupy the same cell.

The [low-energy compactness result for open square boxes](../../supplementary/Lieb-lattice-superconductivity/复核/开放方盒的低能紧性.md) gives the following conclusion. For fixed $k$ and fixed $j,\eta$, every sequence of low-energy highest-weight vectors as above has a subsequence along which the normally occupied components converge strongly in $L^2$ to a unit vector $F\in\mathscr H_k\cap H^1(\mathcal O^k)$, with
$$
 \begin{aligned}
 \liminf_{L\to\infty}L^2\langle H_Q\rangle
 &\ge h_{k,j,\eta}[F]\\
 &:=\sum_{i=1}^k\int_{\mathcal O^k}
   (\nabla_iF)^*\big[w_j(x_i)D/2+c_k\eta I\big]\nabla_i F ,
 \qquad c_k>0 .
 \end{aligned}\tag{4.16}
$$
We may take $c_k=1/2$ independently of $k,j$. Here $x_i$ is the two-dimensional coordinate of the $i$th magnon in the unit square. When $k=0$, there is only one possible limiting direction, and $\Omega$ itself is a zero-energy highest-weight vector.

To identify the two terms of (4.16), first use the nearest-neighbor exchange energy to bound the discrete gradients of the normally occupied component. As in the finite-torus count, extension to tuples with coincident sites gives compactness, now in the open box. The highest-weight condition enforces zero mean in each particle coordinate. Away from the collision diagonals, weak lower semicontinuity of the gradient energy gives the $\eta$ term. To recover the exact curvature in the other term we need test states that include the momentum dependence of the one-magnon eigenvector.

Let $v(q)$ be the thermodynamic limit of the normalized [one-magnon relative-coordinate eigenvector](#sec-2), with $v(0)=\delta_0$. For a smooth profile $\phi$ we supplement the usual spin-lowering operator
$L^{-1}\sum_x\phi(x/L)S_x^-$
with the correction
$$
 L^{-2}\!\!\sum_{x,z,i:\ x,x+z\in Q}
       \partial_i\phi(x/L)\,\frac{\partial_{q_i}v(0;z)}{\mathrm i}\,
                  b^\dagger_{x+z,0,\downarrow}b_{x,0,\uparrow},
 \qquad \mathrm i=\sqrt{-1}.
 \tag{4.17}
$$
Here $S_x^-$ acts on all three bands, and $b_{x,0,\sigma}$ is the annihilation operator for an orthonormal zero-band orbital. Apply products of these operators to $\Omega$ and form linear combinations with the normalization for symmetric tensors. Denote the resulting test state by $\Psi_L(G)$, where $G$ is a finite symmetrized sum of products of smooth functions. We allow functions smooth up to the boundary and impose no vanishing boundary values at this stage.

The [weighted matrix element estimates for smooth spin waves](../../supplementary/Lieb-lattice-superconductivity/复核/光滑自旋波的加权矩阵元.md) give
$$
 \begin{aligned}
 \|K_Q(w_j)\Psi_L(G)\|&=O_{G,j}(L^{-2}),\\
 L^2\langle\Psi_L(G'), K_Q(w_j)\Psi_L(G)\rangle
 &\longrightarrow
 h_{k,j,0}(G',G).
 \end{aligned} \tag{4.18}
$$
Here $h_{k,j,0}$ is the polarized form of (4.16) without the $\eta$ term. Although the norm of (4.17) is only $O(L^{-1})$, this correction cancels the residual term linear in the spatial gradient. The cancellation follows by differentiating the exact one-magnon eigenvalue equation once at $q=0$ and includes the components excited into the high-energy bands. The quadratic term in the matrix element thus has coefficient exactly $D/2$.

The norm bound in (4.18) allows us to replace the test vector on the left by a strongly convergent low-energy sequence. We first approximate its limit by smooth functions and then pass to the limit in $L^2$. For a smooth function on the right, the compact support of $w_j$ ensures that integration by parts produces no boundary term. Apply (4.9) to the difference between the low-energy vector and the test vector. Both have $\mathcal D_Q$ expectation of order $O(L^{-2})$, so the negative error tends to zero even after multiplication by $L^2$. This gives the lower bound for the $K_Q(w_j)$ contribution,
$$
 \sup_G\left[2\operatorname{Re} h_{k,j,0}(F,G)-h_{k,j,0}[G]\right]
    =h_{k,j,0}[F].
$$
The equality uses only the density of finite sums of smooth products in $H^1$. Combining this bound with the $\eta$ term gives (4.16).

#### 4.5.3 From a fixed energy window to the thermal trace

Fix $R,j,\eta$ and choose orthonormal eigenvectors in the window. The dimension is uniformly bounded, so we can take simultaneous limits along a subsequence. The normally occupied components remain orthogonal in the limit. Inequality (4.16) applies to every fixed linear combination of these vectors. By the min–max principle, for a given $k$ the lower limit of the $n$th rescaled energy is at least the $n$th eigenvalue of the form $h_{k,j,\eta}$ on $\mathscr H_k$. This gives an upper bound in the opposite direction for the sum of the thermal weights of these levels.

Now let $j\to\infty$. For each fixed $k$, the condition $c_k\eta>0$ ensures uniform ellipticity both before and after taking the limit. Each eigenvalue increases to the value obtained by replacing $w_j$ by 1 in (4.16). To verify the lower limit, take the corresponding first few eigenvectors. Their $H^1$ norms are uniformly bounded, so we may extract a strongly convergent subsequence in $L^2$. First use weak lower semicontinuity of $h_{k,j_0,\eta}$ for fixed $j_0$, then send $j_0$ to infinity. Testing on the eigenspaces of the limiting operator gives the reverse inequality. Dropping the remaining nonnegative $c_k\eta$ term can only increase the upper bound on the thermal trace. The resulting $k$-particle spectrum consists precisely of all unordered sums of $k$ eigenvalues $\lambda_i^N$ with $i\ge1$, allowing repetitions.

Extend the upper bound for finitely many $k,n$ to the full bosonic sum and use (4.15) to send $R\to\infty$. We obtain
$$
 \limsup_{j\to\infty}\limsup_{\beta\to\infty} z_L^{(j)}(b,\lambda)
 \le\sum_{k\ge0}e^{-\lambda k}
    \sum_{1\le i_1\le\cdots\le i_k}
                 e^{-\tau\sum_m\lambda_{i_m}^N}
 =\prod_{i\ge1}(1-e^{-\tau\lambda_i^N-\lambda})^{-1}.
$$
The empty tuple contributes 1. The product is finite, proving (4.14).

### 4.6 The two-dimensional Bose integral and the pressure upper bound

Let $\lambda_i^D$, $i\ge1$, be the Dirichlet eigenvalues of $-\nabla\cdot(D/2)\nabla$ on the same unit square. For both boundary conditions $b'=N,D$, omitting the zero mode in the Neumann case, we have
$$
 \mathcal H_{b'}(s)=\sum_{i\ge1}e^{-s\lambda_i^{b'}},
 \qquad \lim_{s\downarrow0}s\mathcal H_{b'}(s)=a,\qquad
 \sup_{s>0}s\mathcal H_{b'}(s)<\infty .
 \tag{4.19}
$$
We derive the coefficient to account for nondiagonal $D$, whose principal axes need not align with the square. Under the linear change of variables $y=(D/2)^{-1/2}x$, the operator becomes the ordinary negative Laplacian on a parallelogram of area $2/\sqrt{\det D}$. Partition this domain with a square grid of mesh $h$. Imposing Dirichlet conditions on all interior squares gives a lower bound on the eigenvalue count. Imposing Neumann conditions on the interior squares and the pieces cut by the boundary gives an upper bound. On each interior square, the count divided by the energy $E$ tends to $h^2/(4\pi)$ by a lattice-point count in the first quadrant.

Each boundary piece is convex, and its Neumann eigenvalue count below $E$ is at most $C(1+h^2E)$. Subdivide the piece with a finer grid of mesh $\epsilon/\sqrt E$. Each nonempty subregion of positive area has at most one low mode. Indeed, on a convex set $C$,
$\int_C|f-\bar f|^2\le C_1(\operatorname{diam} C)^2\int_C|\nabla f|^2$.
To see this, express the difference of two function values as an integral along the line segment between the points and apply Cauchy–Schwarz. Split the segment parameter interval into two halves. On each half, change variables using the endpoint whose coefficient is at least $1/2$, incurring a Jacobian factor of at most 4. Taking $\epsilon$ sufficiently small gives the stated counting bound.

There are only $O(1/h)$ boundary pieces. Sending $E\to\infty$ first and then $h\to0$ gives the positive eigenvalue count $aE+o(E)$ for either boundary condition. Since the lowest positive energy is bounded away from zero, the positive eigenvalue count is at most $CE$ for all $E>0$. Taking the Laplace transform of the counting measure gives (4.19).

Define
$$
 Z_{b'}(A,\lambda)=\prod_{i\ge1}
       (1-e^{-\lambda_i^{b'}/A^2-\lambda})^{-1}.
$$
Expanding the logarithm and using the summable bound $C/m^2$ from (4.19), we get
$$
 \lim_{A\to\infty}\frac1{A^2}\log Z_{b'}(A,\lambda)
 =\lim_{A\to\infty}\sum_{m\ge1}\frac{e^{-m\lambda}}{m A^2}
                                   \mathcal H_{b'}(m/A^2)
 =a\operatorname{Li}_2(e^{-\lambda}).
 \tag{4.20}
$$
For $\lambda>0$, the mean total number of excitations $\bar k$ in the corresponding bosonic ensemble satisfies
$$
 \lim_{A\to\infty}\frac{\bar k}{A^2}
 =a\sum_{m\ge1}\frac{e^{-m\lambda}}m
 =-a\log(1-e^{-\lambda})=:\rho_\lambda .
 \tag{4.21}
$$
Here $\bar k$ counts excitations with repeated occupations of each mode included.

Take $p>4$ in (4.13), first send $\beta\to\infty$, and then send $j\to\infty$ as in (4.14). Since $\beta/L^2\to1/A^2$, we obtain
$$
 \limsup_{\beta\to\infty}\beta{\cal P}_\beta(\lambda)
 \le\frac{\log Z_N(A/\sqrt{1-\delta},\lambda)
       +4\log2+\log(1+A^2/c_\delta)}{A^2}.
$$
At fixed $\delta$, send $A\to\infty$ and use (4.20). The right-hand side tends to $a\operatorname{Li}_2(e^{-\lambda})/(1-\delta)$. Letting $\delta\downarrow0$ now gives (4.6).

### 4.7 The reverse bound at fixed particle number and spin weight

We now return to the canonical sector, so $m$ again denotes the required spin weight. The upper bound used open boxes and a Neumann form. For the reverse inequality we need trial states in distinct boxes whose product has negligible energy across the boundaries. Dirichlet modes approximated by smooth functions with interior support provide such states.

Consider any sequence along which $T\downarrow0$ and $b_\nu/T\to\rho\in[0,\infty]$. If $\rho=0$, the ground state alone gives $(e_*-f)/T^2\ge0$. For $\rho>0$ and any parameter satisfying
$$
 \lambda>0,\qquad \rho_\lambda=-a\log(1-e^{-\lambda})<\rho
 \tag{4.22}
$$
we will prove
$$
 \liminf_{T\downarrow0}\frac{e_*-f(T,\nu)}{T^2}
 \ge a\operatorname{Li}_2(e^{-\lambda})+\lambda \rho_\lambda .
 \tag{4.23}
$$

#### 4.7.1 Constructing local trial states

First fix $A$ and a finite table of Dirichlet mode occupations that includes the vacuum. Denote a row of occupation numbers by $\alpha=(n_1,n_2,\ldots)$, its total excitation number by $k_\alpha=\sum_i n_i$, and its kinetic energy by $E_\alpha=\sum_i n_i\lambda_i^D$. The standard bosonic wave function is the normalized symmetric product with these occupation numbers. On the finite-dimensional space we need, we can approximate the Dirichlet eigenfunctions arbitrarily well in the $H^1_0$ norm by a finite orthonormal family of smooth orbitals compactly supported in the interior. It suffices to approximate each orbital by a smooth function and then orthonormalize in finite dimensions. All supports have a common positive distance from the boundary.

Transfer the wave functions to a box of side $L=\lfloor A\sqrt\beta\rfloor$ using the construction in Section 4.5 with the correction (4.17). Restrict the displacement $z$ to at most half the common distance from the boundary, a constant times $L$ in lattice units. The truncation error decays faster than any inverse power because the correction kernel has displacement moments of all orders. Thus all the vectors agree with the reference state on a strip of width $c_1L$ along the boundary of the box. Group them by $k_\alpha$ and multiply within each group by the inverse square root of the discrete Gram matrix to obtain exactly orthonormal vectors $v_{\alpha,L}$. After normalization, the difference between the Gram matrices of the continuum products and their discrete counterparts tends to zero. Vectors with different $k_\alpha$ are already orthogonal because they have different spin weights. Here $k_\alpha$ specifies the decrease in $S^z$ relative to the reference state. We do not require $v_{\alpha,L}$ to be an eigenstate of total spin.

Taking $w=1$ in the [compactly supported version of Eq. (4) for smooth waves](../../supplementary/Lieb-lattice-superconductivity/复核/光滑自旋波的加权矩阵元.md) gives
$$
 N_Q(v_{\alpha,L})=3L^2,\qquad
 S_Q^z(v_{\alpha,L})=L^2/2-k_\alpha,\qquad
 L^2\langle v_{\alpha,L},K_Q(1)v_{\alpha,L}\rangle
                 =E_\alpha+O(\epsilon)+o_L(1).
 \tag{4.24}
$$
The first two equalities specify exact quantum numbers. We can make $\epsilon$ arbitrarily small by our initial choice of continuum approximation. The last equality uses convergence of the finite-dimensional compression matrices, so orthonormalization does not amplify the energy error.

#### 4.7.2 Satisfying the canonical constraints

Take $N_{\rm box}=n^2$ boxes on a torus of side $nL$, with $V=n^2L^2$. By Section 4.2 we can take the thermodynamic limit along this subsequence. Assign a probability $p_\alpha$ to each row. Choose counts with $N_\alpha/N_{\rm box}\to p_\alpha$ and form products of the corresponding $v_{\alpha,L}$ for all distinct assignments of the rows to the boxes with these counts. Order the fermionic degrees of freedom by box. Each factor has a definite particle number, so ordinary tensor products give the matrix elements of local even operators. The resulting product states are orthogonal and all have particle number $3V$ and the same weight
$$
 m'=V/2-\sum_\alpha N_\alpha k_\alpha .
$$
The energy of each product state is the sum of the box energies in (4.24), up to an error of $O_p(L^{-p})$ per box and a further local error per box that vanishes when we take the thermodynamic limit first. Indeed, terms supported on balls of radius less than $c_1L/2$ that cross a boundary act only on the reference state and thus contribute zero. For larger balls, we multiply a decay bound of arbitrarily high order by the $L^2$ possible centers per box. At fixed $L$ the local limit within each box is uniform because we use only finitely many rows.

Provided that
$$
 A^{-2}\sum_\alpha p_\alpha k_\alpha <\rho ,
 \tag{4.25}
$$
we have $m'\ge m=V/2-B\ge0$ along the chosen temperature sequence for sufficiently small $T$ and then sufficiently large volume. Indeed, $L^2 b_\nu\to A^2\rho$, and the inequality has a strict margin. By spin-rotation invariance, at fixed particle number the partition function at weight $m$ is at least that at weight $m'$. Every spin multiplet containing the latter weight also contains the former, and both have the same energy. We can therefore construct trial states at $m'$ and obtain a lower bound at $m$ without summing over nonorthogonal descendants under spin lowering.

For each of these orthonormal vectors, use $\langle e^{-\beta K_V}\rangle\ge e^{-\beta\langle K_V\rangle}$. Their number is $N_{\rm box}!/\prod_\alpha N_\alpha!$, whose logarithm per box tends to $H(p)=-\sum_\alpha p_\alpha\log p_\alpha$. Taking the thermodynamic limit, the low-temperature limit, and finally $\epsilon\downarrow0$, in that order, gives
$$
 \liminf_{T\downarrow0}\frac{e_*-f(T,\nu)}{T^2}
 \ge \frac1{A^2}\left[H(p)-\frac1{A^2}\sum_\alpha p_\alpha E_\alpha\right].
 \tag{4.26}
$$

Choose $p_\alpha$ proportional to $\exp(-E_\alpha/A^2-\lambda k_\alpha)$. For sufficiently large $A$, (4.21) and (4.22) imply that (4.25) holds with a strict margin even for the complete table of Dirichlet occupations. Fix such an $A$ and let the finite tables exhaust all rows. The normalization and the first moments converge, so every sufficiently large truncation satisfies (4.25). The bracket on the right tends to $\log Z_D(A,\lambda)+\lambda\bar k$. Finally, sending $A\to\infty$ and using (4.20) and (4.21) gives (4.23). We first fix a finite table and then realize it at sufficiently low temperature and large volume. This order of limits avoids any assumption of an independent-magnon approximation for growing $k$.

### 4.8 Optimization and uniformity in the filling

When $0<\rho<\infty$, (4.5) and (4.6) bound the upper limit by
$$
 \inf_{\lambda\ge0}
     \big[a\operatorname{Li}_2(e^{-\lambda})+\lambda\rho\big].
 \tag{4.27}
$$
The derivative of the expression in brackets is $\rho-\rho_\lambda$, so its minimizer is $\lambda_\rho=-\log(1-e^{-\rho/a})$. Taking $\lambda\downarrow\lambda_\rho$ in (4.23) gives the same value. Differentiation with respect to $\rho$ or the dilogarithm identity shows that (4.27) equals $\Phi(\rho)$. Indeed, both expressions extend continuously to zero at $\rho=0$ and have derivative $\lambda_\rho$.

For $\rho=0$, let $\lambda\to\infty$ in the upper bound. For $\rho=\infty$, take $\lambda=0$ in the upper bound and let $\lambda\downarrow0$ in the lower bound, so that $\lambda \rho_\lambda\to0$. Thus along every sequence for which $b_\nu/T$ has a limit, the rescaled free-energy difference converges to the corresponding value in (4.1). Every sequence has a convergent subsequence in the compactified interval $[0,\infty]$, and $\Phi$ is continuous at both endpoints. The result is therefore uniform in $\nu$. This proves (4.2) and (4.3).

The same optimization shows that the pressure bound (4.6) is sharp. For any $\lambda>0$, choose $b_\nu/T=\rho_\lambda$ and use (4.5) and (4.2) to obtain the reverse bound. For $\lambda=0$, any fixed interior filling suffices.

### 4.9 Entropy and internal energy

At fixed density the free energy is concave in temperature. Let $s$ be the negative of either one-sided temperature derivative and set $e=f+Ts$. Along $b_\nu/T\to\rho$ we have
$$
 \frac{s}{T}\ \longrightarrow\
     2\Phi(\rho)-\rho\lambda_\rho,\qquad
 \frac{e-e_*}{T^2}\ \longrightarrow\
      \Phi(\rho)-\rho\lambda_\rho ,
 \tag{4.28}
$$
where $\rho\lambda_\rho$ extends continuously to zero at both endpoints. Every thermodynamic limit point of the finite-volume Gibbs entropy density also lies between the negatives of the two one-sided derivatives, by finite-volume concavity and the same secant bounds. To prove these statements, at each $T$ hold the corresponding $\nu$ fixed and bound the temperature derivative by the slopes of the two secants joining $T$ to $(1\pm h)T$. First take $T\downarrow0$ using (4.2), then let $h\to0$. The resulting coefficient is the derivative of $x^2\Phi(\rho/x)$ at $x=1$. At the endpoints we use the constant limiting values $\Phi(0),\Phi(\infty)$. In particular, for fixed interior filling the entropy per cell is $\pi T/(6\sqrt{\det D})+o(T)$. We make no pointwise inference about the specific heat from a second derivative of the remainder.

The [free energy of the two-dimensional Heisenberg ferromagnet](https://arxiv.org/pdf/2608.25506#page=1) involves the same Bose integral. In the Hubbard model its coefficient depends on the full three-band excitation spectrum, including the correction to the one-magnon wave function from the dispersive bands. A [comparison of the models](../../supplementary/Lieb-lattice-superconductivity/低温自由能查新.md) details the different magnetization constraints. The [numerical checks](../../supplementary/Lieb-lattice-superconductivity/checks/thermal/README.md) cover angular momentum multiplicities, selected thermal traces of pure spin systems, the two-dimensional Bose coefficient and the crossover function for constrained occupations. They do not evaluate the thermal trace of the infinite three-band system. The free-energy asymptotic (4.2) alone does not establish long-range pairing order, a superfluid transition or a Meissner effect at positive temperature in two dimensions.

<a name="sec-5"></a>

## 5. Conclusions

The spin multiplet structure distinguishes the lowest neutral energy from the energy observed in uniform optical absorption. The four states at the first excited level have nonzero crystal momentum. Even among states of zero total momentum, the current cannot reach the lower-spin multiplets formed by two or more nonzero-momentum magnons in the low-energy count. In the specified subgap interval the optical weight is therefore concentrated on a single branch, with its polarization and possible extinction fixed by the current matrix element. The spectral structure near the pair-breaking threshold remains open.

The low-temperature trace includes states with vanishing optical weight. After taking the thermodynamic limit, the same quadratic dispersion that gives the finite-size gap yields a free-energy decrease of order $T^2$ at fixed interior filling. The coefficient depends on the determinant of the exact curvature matrix, and the uniform formula accounts for the restriction on spin weights at either band edge. At the endpoints the estimate gives only $e_*-f=o(T^2)$. These thermodynamic bounds do not establish a superfluid transition or a Meissner response at positive temperature.
