# Stability and spin waves in nearly flat-band Hubbard ferromagnets

**Abstract.** We study the repulsive Hubbard model at one electron per orbital of an isolated lowest flat band. We assume that the band projection has positive diagonal entries and that its nonzero matrix elements connect the infinite lattice. Under sufficiently weak spin-independent hopping perturbations with exponential decay, the ground space remains a single saturated ferromagnetic multiplet. The charge gap is of order $\tau=\min(t,U)$ and the neutral gap is of order $\tau L^{-2}$, where $t$ is a lower bound on the unperturbed band gap and $U$ is the on-site repulsion. A quadratic form estimate bounds the intraband kinetic energy gain by deviations from single occupancy of the perturbed orbitals. On the decorated square lattice with weak finite-range hopping disorder, the first excitation has total spin one below saturation for all sufficiently large $L$. At fixed spin deficit $j$, each fixed ordered low-energy level, counted once per multiplet, differs from the corresponding sum of $j$ positive one-spin-flip energies by $O(L^{-4}\log(2L))$. Each sum uses the exact one-spin-flip energies of the same finite sample and may contain repeated modes. Estimates on nearby spin flips make the error bound uniform in the disorder.

<a name="sec-1"></a>

## 1. Introduction

Filling every orbital of a flat lowest band with a spin-up electron minimizes the kinetic energy and eliminates on-site double occupancy. When a perturbation gives the band a dispersion, filling the perturbed band with the same spin still produces an eigenstate. A state of lower spin, however, can put two electrons into a low-lying orbital and leave a higher-energy orbital empty. The question is whether the repulsion offsets this kinetic energy gain for every state, even when the perturbation changes the orbitals themselves.

The lowest spin waves make a direct perturbation argument difficult. On a torus of side $L$ their energies vanish as $L^{-2}$, while the norm of a perturbation summed over all electrons can grow in proportion to the volume. We instead measure the deviations from single occupancy in the normalized projections of the physical site orbitals onto the perturbed band. These orbitals need not be orthogonal. Their overlaps allow us to compare a hop between distant sites with local occupation fluctuations along a path. A commutator identity then gives a bound linear in the sum of the squared fluctuations. This estimate applies on the full Fock space and leaves the upper bands in the Hamiltonian.

Let $M$ be the number of lower-band orbitals per spin, $t$ a positive lower bound on the unperturbed band gap, and $U>0$ the repulsion. Under the connectivity and locality assumptions below, the stability interval for the hopping perturbation has width bounded below by a constant times $\tau=\min(t,U)$, independently of $L$. A single energy inequality yields a particle-number plateau at $M$ and a lower bound of order $\tau j/L^2$ at total spin $S=M/2-j$. Two long-wavelength trial states give matching upper bounds on the neutral gap in the limits of small and large $U/t$.

The bounds leave several spin sectors in competition at energies of order $L^{-2}$. For the Tasaki model on the decorated square lattice we resolve this competition by counting the states in each sector. With finite-range disorder the excitation energies need not carry momentum labels. We use the exact spectrum with one spin-down electron in the same finite sample, allowing all accompanying interband excitations. For large $L$ its first positive energy equals the neutral gap, and every state at that energy has $j=1$.

To count higher levels, we generate low-energy one-spin-flip eigenstates by applying a common frequency filter to spatially weighted spin-lowering operators. Products of these operators have an energy residual concentrated on configurations where two spin-down electrons are close. A bound on the probability of such configurations and an approximation by long-wavelength spin flips yield the complete low-energy count. Keeping track of the location of each pair in the residual then gives an error of order $L^{-4}\log(2L)$ in the ordered spin-wave sums, even when different sums are arbitrarily close.

<a name="sec-2"></a>

## 2. Ferromagnetic stability and the charge gap

We start at arbitrary particle number. Subtracting a suitable chemical-potential term allows one quadratic form to control both the cost of changing the particle number and the energy of a spin excitation at fixed filling.

### 2.1 Model and stability theorem

Each unit cell contains $b$ physical sites. Write $\Lambda_L=(\mathbb Z/L\mathbb Z)^d\times\{1,\ldots,b\}$ and $a=(x,\alpha)$, and let $d(a,a')$ denote the torus $\ell^1$ distance between the cell coordinates of the two sites. Let $\mathcal N$ be the total particle-number operator and $\mathrm d\Gamma(A)$ the second quantization of the same one-particle operator acting on both spin components. On the full fermionic Fock space, consider
$$
 H=\mathrm d\Gamma(h)+U D,\qquad
 D=\sum_{a\in\Lambda_L}n_{a\uparrow}n_{a\downarrow},\qquad
 h=h_0+W,\quad U>0. \tag{2.1}
$$
Here $h_0$ is the periodization on the torus of a fixed periodic hopping operator on the infinite lattice. We shift the lowest one-particle energy to zero and make two assumptions.

1. The matrix elements of $h_0$ decay exponentially. Each Bloch matrix has $r_0\ge1$ zero eigenvalues, and all remaining eigenvalues are at least $t>0$.
2. Every diagonal entry of the infinite-lattice zero-band projection $P^0$ is positive. Joining physical sites whenever $P^0_{aa'}\ne0$ gives a connected **infinite graph**.

The perturbation $W$ may depend on $L$. We require only that it be Hermitian and spin independent and that, for some fixed $\lambda>0$,
$$
 \sup_a\sum_{a'}e^{\lambda d(a,a')}|W_{aa'}|\le\varepsilon . \tag{2.2}
$$
Set $M=r_0L^d$ and $\tau=\min(t,U)$. Let $P$ be the spectral projection onto the lowest $M$ states of $h$ and $Q=1-P$. The trace in $E_{\rm F}=\operatorname{Tr}(Ph)$ is over a single spin component. Filling each orbital of $\operatorname{ran}P$ with one spin-up electron gives a normalized state $|{\rm F}\rangle$. Since there is no double occupancy, this is an exact eigenstate of (2.1).

**Stability theorem.** There exist $L_0$ and positive constants $c_0,c_1,c_2$ depending only on $h_0/t$, $\lambda$, and the lattice structure. If $L\ge L_0$ and $\varepsilon\le c_0\tau$, the following conclusions hold uniformly for every $W$.

- At $\mathcal N=M$, the ground space is precisely the multiplet of dimension $M+1$ generated from $|{\rm F}\rangle$ by spin lowering. Let $\Delta_L$ be the lowest energy on the orthogonal complement of this entire multiplet minus $E_{\rm F}$. Then
$$
 c_1\tau L^{-2}\le\Delta_L\le c_2\tau L^{-2}. \tag{2.3}
$$
  More precisely, in each sector of total spin $S=M/2-j$ with $j\ge1$, we have $H-E_{\rm F}\ge c_1\tau j/L^2$. Within the maximal-spin sector, the orthogonal complement of the ground space has a positive gap independent of system size.
- There is a $\mu\asymp\tau$ independent of $W,L$ such that, for every particle number $N$, the energies $E_L(N)=\min\operatorname{spec} H|_{\mathcal N=N}$ satisfy
$$
 E_L(N)-E_{\rm F}-\mu(N-M)\ge\tfrac{\mu}{2}|N-M|. \tag{2.4}
$$
  Thus, for every chemical potential $\mu'\in(\mu/2,3\mu/2)$, all ground states of $H-\mu'\mathcal N$ have exactly $M$ electrons. The charge gap $E_L(M+1)+E_L(M-1)-2E_L(M)$ is at least $\mu$.

The [decorated square lattice](../../supplementary/Nearly-flat-band-ferromagnetism/选题.md) of the Tasaki model satisfies both hypotheses for every fixed $\nu>0$, as verified in Section 2.7. If $W$ has range at most $R$, the left-hand side of (2.2) is bounded by $e^{\lambda R}\max_a\sum_{a'}|W_{aa'}|$. Thus the admissible row sum has a positive, size-independent upper threshold for each fixed $R$. The hopping amplitudes may be complex, and each realization may break translation symmetry and change the lowest-band wave functions.

The hypotheses can be checked without choosing a global Bloch eigenvector. For example, consider the spectrally flattened [Qi–Wu–Zhang Hamiltonian](https://arxiv.org/pdf/1509.02295#page=88) with mass $-1$,
$$
 h_0(p)=\frac t2(I+\widehat d(p)\cdot\boldsymbol\sigma),\qquad
 d(p)=(\sin p_1,\sin p_2,\cos p_1+\cos p_2-1),\quad
 \widehat d=d/|d| .
$$
Here $\boldsymbol\sigma$ acts on the two sites of the cell. Since $|d|^2=1+2(1-\cos p_1)(1-\cos p_2)\ge1$, the projection $P^0=I-h_0/t$ is analytic in a strip and has exponentially decaying matrix elements. The north pole has just one preimage, $p=0$, with positive local degree. Thus the lower band has Chern number of absolute value one. Both mean diagonal weights are strictly positive. The nonzero Fourier displacements of $\widehat d_3$ generate $\mathbb Z^2$. Otherwise a nontrivial character trivial on their subgroup would yield a nonzero period of $\widehat d_3$ on the momentum torus, contradicting its unique maximum. Consequently each of the two site types is connected within itself, and a nonzero Fourier coefficient of the off-diagonal entry connects the two types. The stability theorem applies to this model. The more detailed spectral estimates in Sections 3 and 4 concern the decorated square lattice.

#### Energy comparison in all spin sectors

For a finite lattice with real symmetric hopping and as many electrons as orbitals in the exactly degenerate lowest band, [Mielke's irreducibility criterion](https://arxiv.org/pdf/cond-mat/9910385#page=6) characterizes uniqueness up to spin rotation. For complex Hermitian hopping the corresponding result is the two-component case of [Tamura and Katsura, Theorem 1](https://arxiv.org/pdf/2303.15820#page=7), with the projection restricted to sites of positive diagonal weight. [Tasaki’s analysis of weak perturbations](https://arxiv.org/pdf/1901.02617#page=6) distinguishes stability against a single spin flip from stability against all states of lower total spin. A bound on the energy of a single spin wave, which can be as small as order $L^{-2}$, cannot by itself exclude lower energies in the other sectors. Comparing this scale with the many-body perturbation norm, of order up to $\varepsilon L^d$, would give a stability interval that shrinks with $L$. The [global result for special hopping amplitudes](https://arxiv.org/pdf/cond-mat/0301071#page=10) relies on additional structure of the hopping matrix.

For the perturbed lowest band, each normalized projection of a physical site orbital is singly occupied in $|{\rm F}\rangle$. We will bound the kinetic energy gain of an arbitrary state by $O(\varepsilon)$ times a weighted sum of squared deviations from these occupations. The interaction and the cost of exciting electrons into higher bands control the same sum. The constants in the comparison are independent of how many spins have been flipped.

### 2.2 Perturbed orbitals and the connected graph

Constants below may depend on the fixed data listed in the theorem. Initially assume $\varepsilon\le t/4$. Denote the unperturbed projection on the finite torus by $P^0_L$ and set $B=PhP$. Then
$$
 QhQ\ge(3t/4)Q,\qquad
 |P_{aa'}|\le C e^{-\kappa d(a,a')},\qquad
 t|(P-P^0_L)_{aa'}|+|B_{aa'}|\le C\varepsilon e^{-\kappa d(a,a')}. \tag{2.5}
$$
The first inequality follows from the one-particle min–max principle. For the other two, integrate the resolvent along $|z|=t/2$. Fix $a'$ and conjugate $h$ and $h_0$ by the diagonal matrix $G_{aa}=e^{\kappa d(a,a')}$. Since $|d(a,a')-d(c,a')|\le d(a,c)$, the absolute row and column sums of the change induced by conjugation are at most $C\kappa t$. For sufficiently small $\kappa>0$, the conjugated resolvents still have norm at most $8/t$. By the resolvent identity, their difference has norm at most $C\varepsilon/t^2$. Contour integration gives the projections, and inserting an extra factor of $z$ before integration gives $B$. Using $P_L^0 h_0=0$ yields (2.5).

Set
$$
 f_a=P|a\rangle,\qquad p_a=P_{aa},\quad
 u_a=f_a/\sqrt{p_a},\qquad F_a=|u_a\rangle\langle u_a|.
$$
Then $\sum_a p_a F_a=P$ and $\sum_a p_a=M$. For sufficiently small $\varepsilon/t$ and sufficiently large $L$,
$$
 p_a\ge p_*>0,\qquad
 |\langle u_a,u_{a'}\rangle|\ge\zeta>0
       \quad\text{on a fixed set of short edges}. \tag{2.6}
$$
To see this, fix a site type within the unit cell of the infinite graph. Choose finitely many paths connecting the site of this type at the origin to all other types in the same cell and to each unit translate of the original site. Retain all edges on these paths and all their translates. In the unperturbed case, the entries of $P^0_L$ on each retained edge type converge to the corresponding infinite-lattice matrix elements by convergence of the Riemann sums for the continuous Bloch projection. There are only finitely many retained edge types, and all the corresponding matrix elements are nonzero. Applying (2.5) now proves (2.6).

Given two site types and a torus displacement $z$, fix a shortest coordinate representative of the displacement. Concatenating the paths above connects each corresponding pair of sites in at most $C(1+|z|_1)$ steps. For different starting points, use cell translates of the same path. This translation covariance concerns only the paths. The entries of the perturbed projection can depend on the starting point.

### 2.3 A relative bound on the intraband kinetic energy

Extend matrices acting on $\operatorname{ran}P$ by zero to the full one-particle space. For these matrices define
$$
 \rho(A)=\mathrm d\Gamma(A)-\operatorname{Tr}A,\quad
 T_a=\rho(F_a),\qquad \mathcal D=\sum_a p_a T_a^2 . \tag{2.7}
$$
On the full Fock space, $\rho(A)^\dagger=\rho(A^\dagger)$ and $[\rho(A),\rho(C)]=\rho([A,C])$. For a rank-one matrix $|v\rangle\langle w|$ with unit vectors $v,w$, we have $\|\rho(|v\rangle\langle w|)\|\le3$. Each spin component contributes only one pair of creation and annihilation operators of norm at most 1, and the absolute value of the trace is also at most 1. The spectrum of $T_a=n_\uparrow(u_a)+n_\downarrow(u_a)-1$ is contained in $\{-1,0,1\}$. In particular,
$$
 |T_a|=T_a^2. \tag{2.8}
$$
We will show that, in the sense of quadratic forms on the full Fock space,
$$
 \boxed{\qquad -C_B\varepsilon\mathcal D
        \ \le\ \rho(B)\ \le\ C_B\varepsilon\mathcal D.\qquad} \tag{2.9}
$$
The bound in (2.9) is on $|\langle\psi,\rho(B)\psi\rangle|$. A bound of the same form on $\langle\psi,|\rho(B)|\psi\rangle$ generally fails, as the [counterexample for the spectral absolute value](../../supplementary/Nearly-flat-band-ferromagnetism/复核/全空间估计.md) shows.

#### 2.3.1 Transporting hopping operators along the overlap graph

Fix a unit vector $\psi$ and write $E_{ij}=|u_i\rangle\langle u_j|$, $A_{ij}=\rho(E_{ij})$, and $b_i=\|T_i\psi\|$. Along any path $\gamma:a\to a'$ chosen in the previous section,
$$
 \|A_{aa'}\psi\|\le C\sum_{i\in\gamma}b_i . \tag{2.10}
$$
This is the single-projection version of the [path comparison for the projected attractive model](../03-Projected-flat-band-superconductivity/paper.md#sec-3). We give the full proof in the representation needed here.

For a short edge $ij$, write $z=\langle u_i,u_j\rangle$. Then
$$
 [F_i,F_j]=zE_{ij}-\bar zE_{ji},\qquad
 [F_i,[F_i,F_j]]=zE_{ij}+\bar zE_{ji}-2|z|^2 F_i .
$$
After applying $\rho$, both left-hand sides acting on $\psi$ have norm at most $C(b_i+b_j)$ because $\|T_i\|,\|T_j\|\le1$. Taking the sum and difference of the two identities and using $|z|\ge\zeta$ gives $\|A_{ij}\psi\|+\|A_{ji}\psi\|\le C(b_i+b_j)$.

To avoid accumulating a multiplicative factor greater than 1 at every step along a long path, set
$$
 \alpha=\bar z/|z|,\quad
 w=(u_i+\alpha u_j)/\sqrt{2+2|z|},\qquad
 S=I-2|w\rangle\langle w|,\quad
 \mathcal U=\exp(i\pi\rho(|w\rangle\langle w|)).
$$
Then $S u_i=-\alpha u_j$ and $\|(\mathcal U^\dagger-I)\psi\|\le\pi\|\rho(|w\rangle\langle w|)\psi\|\le C(b_i+b_j)$, where the last step uses the short-edge estimate. Conjugation gives
$$
 \mathcal U A_{ai}\mathcal U^\dagger
 =\rho(S E_{ai}S)
 =-\bar\alpha A_{aj}
   +2\bar\alpha\langle w,u_a\rangle\rho(|w\rangle\langle u_j|).
$$
The operator in the final term involves only $i,j$ and also has norm at most $C(b_i+b_j)$ when applied to $\psi$. Unitarity and $\|A_{ai}\|\le3$ therefore give $\|A_{aj}\psi\|\le\|A_{ai}\psi\|+C(b_i+b_j)$. Iterating from $i=a$ proves (2.10) without requiring the orbitals along the path to be linearly independent.

#### 2.3.2 A quadratic estimate for hopping expectations

For a fixed pair of types and a fixed displacement $z$, let $\sum^{(z)}$ denote summation over all starting points. By (2.10), Cauchy–Schwarz, and the choice of translated paths,
$$
 \sum_{a,a'}^{(z)}\|A_{aa'}\psi\|^2\le
 C(1+|z|_1)^2\langle\mathcal D\rangle_\psi . \tag{2.11}
$$
One factor of the path length comes from Cauchy–Schwarz and the other from the number of times each site can occur in the family of paths. The reverse operators $A_{a'a}$ satisfy the same sum estimate.

Taking the square root of (2.11) directly would give only a square-root bound in $\mathcal D$. To obtain a linear bound, use
$$
 A_{aa'}=[T_a,A_{aa'}]+\langle u_{a'},u_a\rangle T_a.
$$
By (2.8), letting the factors in the commutator act on the state from opposite sides gives
$$
 |\langle A_{aa'}\rangle_\psi|
 \le b_a\big(\|A_{aa'}\psi\|+\|A_{a'a}\psi\|\big)+b_a^2 .
$$
Thus $\sum^{(z)}|\langle A_{aa'}\rangle_\psi|\le C(1+|z|_1)\langle\mathcal D\rangle_\psi$. Finally, use
$$
 B=PBP=\sum_{a,a'} B_{aa'}\sqrt{p_a p_{a'}}E_{aa'}
$$
together with (2.5) to sum over displacements. Since $\sum_{z\in\mathbb Z^d}(1+|z|_1)e^{-\kappa|z|_1}<\infty$, this proves (2.9).

### 2.4 Double occupancy, upper-band excitations and the charge gap

The estimate (2.9) is expressed in terms of projected orbitals. To compare it with the on-site repulsion, we separate the upper-band contribution to each physical annihilation operator. Write $N_Q=\mathrm d\Gamma(Q)$, $\bar c_{a\sigma}=c_\sigma(f_a)$, $\bar n_{a\sigma}=\bar c_{a\sigma}^\dagger\bar c_{a\sigma}$, and
$$
 A_{\rm d}=\sum_a p_a^{-1}\bar n_{a\uparrow}\bar n_{a\downarrow}.
$$
Expanding $T_a^2$ and using the fact that the occupation operator for each spin in a normalized orbital is a projection gives the full-space identity and bounds
$$
 \mathcal D=M-\mathcal N+N_Q+2 A_{\rm d},\qquad
 \mathcal D\ge\pm(\mathcal N-M-N_Q). \tag{2.12}
$$
The last two inequalities follow directly by summing $T_a^2\ge\pm T_a$.

The physical interaction $D$ and the upper-band occupation $N_Q$ suffice to control $A_{\rm d}$ even when $\psi$ contains arbitrarily many upper-band electrons. With $d_{a\sigma}=c_\sigma(Q|a\rangle)$, we have
$$
 \bar c_{a\downarrow}\bar c_{a\uparrow}
 =c_{a\downarrow}c_{a\uparrow}
   +c_{a\uparrow}d_{a\downarrow}-\bar c_{a\downarrow}d_{a\uparrow}.
$$
Apply the right-hand side to the state and take the squared norm. The three-term Cauchy–Schwarz inequality and the norm bound for annihilation operators give, after summation,
$$
 A_{\rm d}\le K(D+N_Q),\qquad K=3/p_* . \tag{2.13}
$$
Substitute $\mathcal N-M=N_Q+2A_{\rm d}-\mathcal D$ into the chemical potential term. Choose
$$
 \mu=\frac{\tau}{4(1+2K)},\qquad
 C_B\varepsilon\le\mu/2 .
$$
By (2.5), (2.9), and (2.13),
$$
 \begin{aligned}
 H-E_{\rm F}-\mu(\mathcal N-M)
 &=\rho(B)+\mathrm d\Gamma(QhQ)+UD
       +\mu\mathcal D-\mu N_Q-2\mu A_{\rm d}\\
 &\ge \tfrac{\mu}{2}\mathcal D+\tfrac t2 N_Q+\tfrac U2D .
 \end{aligned} \tag{2.14}
$$
We also require $\varepsilon/t$ to be small enough for (2.5) and (2.6). All these requirements follow from $\varepsilon\le c_0\tau$ with a suitable choice of the constant. By (2.12), $\mathcal D+N_Q\ge|N-M|$ in every fixed particle-number sector, which proves (2.4).

### 2.5 A neutral excitation bound at each total spin

To distinguish total spins we compare the local fluctuations in $\mathcal D$ with the sum of squares of all intraband hopping operators after trace subtraction. From now on let $\mathcal N=M$. Choose any orthonormal basis in the band, let $e_{ij}$ be the matrix units, set $n=\mathcal N-N_Q$, and denote the total spin in the band by $\mathbf S_P$. Using $\sum_a p_a F_a=P$ and summing (2.11) over all displacements, we obtain
$$
 \begin{aligned}
 \mathcal C
 &:=\sum_{i,j=1}^M\rho(e_{ij})^\dagger\rho(e_{ij})
 =\sum_{a,a'}p_ap_{a'} A_{aa'}^\dagger A_{aa'}\\
 &\le C L^{d+2}\mathcal D .
 \end{aligned} \tag{2.15}
$$
To verify the change of basis after the first equality, expand $\rho(|f_a\rangle\langle f_{a'}|)$ on an arbitrary state and sum separately over $a,a'$.

In terms of spin, this sum of squares reduces to
$$
 \mathcal C=M n+M-n^2/2-2\mathbf S_P^2 . \tag{2.16}
$$
To verify it, write $E_{ij}^{\rm n}=\sum_\sigma c_{i\sigma}^\dagger c_{j\sigma}$ and $J_{\sigma\tau}=\sum_i c_{i\sigma}^\dagger c_{i\tau}$, where $c_{i\sigma}$ refers to the chosen orthonormal basis. The anticommutation relations give
$$
 \sum_{ij}E_{ij}^{\rm n} E_{ji}^{\rm n}
  +\sum_{\sigma,\tau}J_{\sigma\tau}J_{\tau\sigma}
 =(M+2)n .
$$
In this identity the four-fermion terms in the two sums of products cancel exactly after a single interchange of annihilation operators. Moreover, $\sum J_{\sigma\tau}J_{\tau\sigma}=n^2/2+2\mathbf S_P^2$, and the trace shift adds $M-2n$ to the first sum. This gives (2.16).

Set $h'=M-n=N_Q$, $S_P=n/2-j_P$, and $S=M/2-j$. Here $h',n,S_P,S$ label joint eigenvalues, with $S_P$ and $S$ expressed as spin quantum numbers. Then
$$
 \mathcal C=h'(n+1)+2j_P(n+1-j_P),\qquad j\le h'+j_P . \tag{2.17}
$$
The inequality follows from angular momentum addition, since the upper-band spin is at most $h'/2$. When $n\ge M/2$, we have $j_P\le n/2$, so $\mathcal C\ge Mj/2$. When $n<M/2$, we have $N_Q\ge M/2\ge j$. It follows that
$$
 N_Q+\mathcal C/(C L^{d+2})\ge c j/L^2.
$$
We apply this decomposition only to the lower bound obtained by first using (2.15) on the right-hand side of (2.14). Neither $N_Q$ nor $\mathbf S_P^2$ needs to commute with $H$. Equation (2.14) now gives the lower bound for every $j\ge1$.

At maximal total spin with no upper-band electrons, the highest-weight vector must be a scalar multiple of $|{\rm F}\rangle$, since the exterior power for $M$ electrons of the same spin in an $M$-dimensional space is one-dimensional. The entire multiplet has energy $E_{\rm F}$, and its orthogonal complement within the maximal-spin sector satisfies $N_Q\ge1$. By (2.14), the gap on this complement is at least $t/2$. This proves both uniqueness of the ground state up to spin degeneracy and the lower bound in (2.3).

### 2.6 Two long-wavelength trial states

We seek an upper bound valid for both $U\ll t$ and $U\gg t$. Let $Z$ be the diagonal unitary matrix with $Z_a=e^{2\pi i x_1/L}$ for $a=(x,\alpha)$, and write $z_0=M^{-1}\sum_a p_a Z_a$. Apply $S^-_Z=\sum_a Z_a c^\dagger_{a\downarrow}c_{a\uparrow}$ to flip one spin. The projection of $S^-_Z|{\rm F}\rangle$ onto the ground space is $z_0 S^-|{\rm F}\rangle$. After subtracting this component, the squared norm is
$$
 \sum_a p_a |Z_a-z_0|^2\ge p_* b L^d ,
$$
where the last step uses $\sum_a Z_a=0$. Subtracting the ground-state component leaves the numerator of the energy quotient unchanged.

First flip the spin on the physical lattice sites. Since $S^-_Z$ commutes with $D$ and $D|{\rm F}\rangle=0$, the energy numerator is
$$
 \langle{\rm F}|(S^-_Z)^\dagger(H-E_{\rm F})S^-_Z|{\rm F}\rangle
 =\operatorname{Tr}\big[P(Z^\dagger h Z-h)\big].
$$
This is the particle–hole energy difference for a transition from an occupied spin-up orbital to the spin-down orbital formed by multiplying it by $Z$. One can also verify the identity directly using $[H,S^-_Z]$. Adding the numerators for $Z$ and $Z^\dagger$ gives
$$
 -\sum_{a,a'}h_{aa'}P_{a'a}|Z_a-Z_{a'}|^2
 \le C t M/L^2
$$
because $|Z_a-Z_{a'}|\le 2\pi d(a,a')/L$ and the hopping amplitudes decay exponentially. Both numerators are nonnegative, so $\Delta_L\le Ct/L^2$.

To obtain a bound for small $U$, we instead flip a spin entirely within the band. States with one intraband spin flip are in isometric correspondence with $M\times M$ matrices via
$$
 \Phi(A)=\sum_{ij} A_{ij}c_{i\downarrow}^\dagger c_{j\uparrow}|{\rm F}\rangle,\qquad
 \|\Phi(A)\|^2=\|A\|_{\rm HS}^2 .
$$
Take $A=P(Z-z_0)P$ restricted to the lower band. It is traceless, so the state is orthogonal to the ground space. By (2.5),
$$
 \begin{aligned}
 \|A\|_{\rm HS}^2
 &=\sum_a p_a|Z_a-z_0|^2-\|Q ZP\|_{\rm HS}^2,\\
 \|Q ZP\|_{\rm HS}^2
 &\le\|[Z,P]\|_{\rm HS}^2
 =\sum_{a,a'}|Z_a-Z_{a'}|^2|P_{aa'}|^2\le CM/L^2 .
 \end{aligned}
$$
Thus $\|A\|_{\rm HS}^2\ge cM$ for sufficiently large $L$. We have $T_a\Phi(A)=\Phi([F_a,A])$ and
$$
 \|[F_a,A]\|_{\rm HS}
 \le\| (Z-Z_a)u_a\|+\|(Z^\dagger-\bar Z_a)u_a\|
 \le C/L .
$$
The last inequality uses the locality estimate in (2.5) and the bound in (2.6). Consequently, $\langle\Phi(A),\mathcal D\Phi(A)\rangle\le CM/L^2$. In any $M$-particle state with no upper-band electrons, the expectation of $D$ equals that of $\sum_a\bar n_{a\uparrow}\bar n_{a\downarrow}$ and is at most that of $A_{\rm d}$. By (2.12), it is also at most half the expectation of $\mathcal D$. Using (2.9) gives $\Delta_L\le C(U+\varepsilon)/L^2$. Combining the two trial states proves (2.3).

In fact both upper bounds hold in the sector $j=1$. The purely intraband trial state corresponds to a traceless matrix and already lies in this sector. The first trial state after subtraction of the ground-state component, $\Psi=(S_Z^- -z_0 S^-)|{\rm F}\rangle$, satisfies $S^z=M/2-1$. Its projection onto the maximal-spin sector has squared norm $\|S^+\Psi\|^2/M=\|QZP\|_{\rm HS}^2/M$, since $S^+\Psi$ contains only one upper-band particle and one lower-band hole. Removing this component costs only $O(L^{-2})$ in squared norm and cannot increase the energy numerator.

The charge gap also has an upper bound of the same order as its lower bound. To remove one electron, empty the highest-energy occupied orbital of the filled lower band. To add one electron, fill the lowest-energy lower-band orbital with an electron of opposite spin. The two kinetic energy changes sum to a nonpositive number, and the increase in expected double occupancy is at most 1. Alternatively, add an electron of the same spin to the lowest upper-band orbital, which produces no double occupancy. The charge gap is therefore at most $\min\{U,\|h_0\|+2\varepsilon\}\le C\tau$.

### 2.7 The decorated square lattice

We now specialize to a square torus with a physical orbital at each vertex and each edge midpoint. A cell contains a vertex and the midpoints of its two outgoing edges in the positive coordinate directions. For this [choice of hopping](../../supplementary/Nearly-flat-band-ferromagnetism/选题.md), let $J$ be the unsigned incidence matrix between vertices and undirected edges, with $J_{xe}=1$ if $x\in e$ and zero otherwise. Order the vertices before the midpoints and set
$$
 X=\begin{pmatrix}\nu J\\I\end{pmatrix},\qquad
 Y=\begin{pmatrix}I\\-\nu J^\dagger\end{pmatrix},\qquad
 h_0=t X X^\dagger .
$$
Since $X^\dagger Y=0$ and $X^\dagger X\ge I$, the lower band has dimension $|V|=L^2$ and the rest of the spectrum lies at or above $t$. With $K_0=(I+\nu^2 JJ^\dagger)^{-1}$, we have
$$
 P^0_L=Y K_0Y^\dagger,\qquad
 (1+8\nu^2)^{-1}I\le K_0\le I ,
$$
because $JJ^\dagger$ is $4I$ plus the adjacency matrix of the square lattice. Set $a_0=(1+8\nu^2)^{-1}$. The diagonal entries are at least $a_0$ at vertices and at least $2\nu^2 a_0$ at midpoints. For every endpoint $x$ and incident edge $e=\{x,y\}$, the matrix element satisfies
$$
 |(P^0_L)_{xe}|=\nu |(K_0)_{xx}+(K_0)_{xy}|
 =\frac{\nu}2\langle x+y|K_0|x+y\rangle\ge\nu a_0 .
$$
Here $|x+y\rangle$ denotes $|x\rangle+|y\rangle$. The equality uses the fact that the two endpoints have identical diagonal entries and that $K_0$ is real symmetric. The same calculation holds on the infinite lattice. The edges between endpoints and midpoints already connect the entire infinite graph, so the theorem applies for every $\nu>0$. Replacing 4 by $2d$ and 8 by $4d$ gives the same verification for the decorated hypercubic lattice in any fixed dimension.

The two-dimensional square lattice admits a more explicit charge bound. Since $J$ has $M$ rows and $2M$ columns, at least $M$ eigenvalues of $X^\dagger X$ equal 1. For $1\le k\le M$, remove the $k$ highest-energy lower-band electrons or add $k$ electrons to the fully polarized state. For the addition, we can choose the $k$ lowest lower-band orbitals with opposite spin or the $k$ lowest upper-band orbitals with the same spin. Equation (2.4) and these two trial states give
$$
 \boxed{\quad k\mu\le E_L(M+k)+E_L(M-k)-2E_{\rm F}
 \le k\min\{U,t+2\varepsilon\} .\quad} \tag{2.18}
$$
In the opposite-spin trial state, each new electron contributes at most $U$ to the interaction energy because the spin-up occupation at each physical site is at most 1. No diluteness assumption is required.

#### Explicit sufficient bounds for short-range hopping

For an explicit estimate, use the distance on the subdivided square lattice, in which an edge joining a vertex to an incident midpoint has length 1. Let $\varepsilon_0$ denote the unweighted maximum absolute row sum of $W$. Suppose the hopping perturbation has range at most 2 in this metric and $L\ge3$. The [one-particle estimates](../../supplementary/Nearly-flat-band-ferromagnetism/复核/显式单粒子常数.md) give the following sufficient conditions for (2.14), (2.18), uniqueness of the ferromagnetic ground-state multiplet and, for large $L$, (2.3).
$$
 \nu=\tfrac14:\quad \varepsilon_0\le\tau/(4\cdot10^9),
 \qquad
 \nu=1:\quad \varepsilon_0\le\tau/(2\cdot10^{10}).
$$
The constants are conservative and give no estimate of a transition point. Let $\eta$ be a lower bound on the absolute overlap of neighboring normalized orbitals. Write $b(z)=\max_{x,\alpha,\alpha'}|B_{(x,\alpha),(x+z,\alpha')}|$ and $S_k=\sum_z(1+|z|_1)^k b(z)$ for $k=0,1$. For each site type and cell displacement $z$, construct a path through the vertex of the initial cell, neighboring vertices, and the destination, with at most $2|z|_1+3$ sites. Apply [Eqs. (4) and (6) of the full-space estimate](../../supplementary/Nearly-flat-band-ferromagnetism/复核/全空间估计.md) and sum over visits along the paths. The one-step recurrence proving (2.10) holds on any path, counting repeated vertices with multiplicity. A shortest path is unnecessary here. At each step, $\sum_x b_x b_{i(x)}$ is at most $\sum_a b_a^2$. Thus in (2.9) we can replace $C_B\varepsilon$ by
$$
 \beta=\frac9{p_*}\left(S_0+\frac{246}{\eta}S_1\right).
$$
The factor 9 counts the ordered pairs of site types. For $(p_*,\eta,S_0/\varepsilon_0,S_1/\varepsilon_0)$, substitute the conservative values $(1/12,5/8,37,144)$ and $(3/16,3/8,234,2121)$, respectively. Both stated bounds ensure $\beta\le\tau/[8(1+6/p_*)]=\mu/2$ and satisfy the condition $\varepsilon_0\le t/400$ required by the one-particle estimates. If $\varepsilon_0=0$, take $\beta=0$ directly.

### 2.8 Spin sectors that can contain the first excitation

The estimates so far used only a one-particle gap, with no assumption on the many-body excitation spectrum. They require a connected set of overlaps bounded away from zero and short-range hopping. Arbitrary long-range hopping, spin-dependent disorder and flat bands touching an upper band lie outside this argument. The [explicit orbital bounds](../../supplementary/Nearly-flat-band-ferromagnetism/复核/显式单粒子常数.md) illustrate how to choose constants independently of $L$. As a separate numerical check, [calculations on small decorated rings](../../supplementary/Nearly-flat-band-ferromagnetism/checks/README.md) test (2.12), (2.16) and the spin-sector energies using the unprojected lattice operators.

At particle number $M$, the lower bound $c_1\tau j/L^2$ and the trial energy $c_2\tau/L^2$ exclude all $j>c_2/c_1$ from the first excitation. The gap within the maximal-spin sector also excludes $j=0$ for large $L$. The remaining comparison is between finitely many positive spin deficits. On the decorated square lattice it can be made by resolving the spectrum on the $L^{-2}$ scale.

<a name="sec-3"></a>

## 3. The first excitation and the low-energy spin-wave spectrum

A state with $k$ spin-down electrons has fixed $S^z=M/2-k$, but its total spin need not be $M/2-k$. We first count levels at fixed $k$ and then use spin-rotation symmetry to extract the number of multiplets at each total spin. This distinction also determines how the zero-energy spin rotation enters the spin-wave sums.

### 3.1 The first excitation and the ordered spin-wave sums

For the rest of the paper take $M=L^2$ electrons on the [decorated square lattice](../../supplementary/Nearly-flat-band-ferromagnetism/选题.md), retaining all three sites per cell and all bands. Fix $t,U,\nu>0$ and restrict $W=W_L$ to spin-independent Hermitian hopping of fixed range at most $R$, with $\max_a\sum_b|W_{ab}|\le c(\nu,R)\min(U,t)$ for sufficiently small $c>0$. The entries may be complex and can vary with $L$. All convergence statements are uniform over this class. We now use $K$ for the excitation Hamiltonian $H-E_{\rm F}$. Denote the sector with $k$ spin-down electrons by $\mathcal H_k$. List the eigenvalues of $K$ on $\mathcal H_1$ in nondecreasing order, including multiplicities.
$$
 0=\lambda_{0,L}<\lambda_{1,L}\le\lambda_{2,L}\le\cdots .
$$
The zero mode in $\mathcal H_1$ belongs to the unique ground multiplet of spin $M/2$. The positive $\lambda_{i,L}$ are the exact one-spin-flip energies for the given realization. The only restriction on the spin content is the presence of one spin-down electron. The spin-up electrons can undergo any number of interband excitations consistent with the fixed particle number.

**Theorem 3.1.** There exists $L_0$, independent of the disorder realization, such that for $L\ge L_0$,
$$
 \boxed{\quad\Delta_L=\lambda_{1,L}.\quad} \tag{3.1}
$$
The whole eigenspace at the lowest positive energy has total spin $M/2-1$. If $\lambda_{1,L}$ has multiplicity $m_L$ in $\mathcal H_1$, its multiplicity in the full $M$-electron space is exactly $(M-1)m_L$.

**Theorem 3.2.** For $0\le j\le M/2$, let $\mathcal P_j=\ker S^+$ in $\mathcal H_j$. Each nonzero vector in this subspace generates a multiplet of total spin $M/2-j$. Let $\xi_{j,a,L}$ be the $a$th eigenvalue of $K|_{\mathcal P_j}$, counting from 1 and including multiplicities. Order the multiset
$$
 \left\{\lambda_{i_1,L}+\cdots+\lambda_{i_j,L}:
             1\le i_1\le\cdots\le i_j\right\} \tag{3.2}
$$
with multiplicities and denote its $a$th entry by $\sigma_{j,a,L}$. For every fixed $j\ge1$ and $a\ge1$,
$$
 \boxed{\quad \xi_{j,a,L}=\sigma_{j,a,L}+o(L^{-2}).\quad} \tag{3.3}
$$
A mode may occur more than once in a sum. All summands are evaluated at the same $L$ and for the same $W$ as the level being approximated. We need no assumption that $L^2\lambda_{i,L}$ converges. Once we have established (3.3) with multiplicities, a [finite-size estimate](#sec-4) will sharpen the remainder to $O_{j,a}(\log(2L)/L^4)$.

For fixed $B$, all levels and all candidate sums in the window $0<L^2 K\le B$ have indices $j,a$ bounded solely in terms of $B$ and the fixed parameters. In the full $M$-electron space, each entry represents a multiplet of dimension $M-2j+1$, in addition to the $M+1$ ground states at zero. In a bounded interval whose endpoints stay a uniformly positive distance from the rescaled candidate energies, the two counts agree exactly for sufficiently large $L$. If a level approaches an endpoint, (3.3) still pairs the ordered energies but need not determine on which side of the endpoint the level lies.

With $a=1$, (3.3) gives $j\lambda_{1,L}+o(L^{-2})$ for the minimum at fixed spin deficit $j$. The positive uniform lower bound on $L^2\lambda_{1,L}$ then orders these minima strictly on every fixed finite set of deficits once $L$ is large enough. The bound proportional to $j/L^2$ in the stability theorem excludes the remaining large deficits. Together these comparisons will turn the asymptotic statement (3.3) into the exact identity (3.1).

#### Products of spin flips in the presence of upper bands

To obtain (3.3), we need operators that generate the exact one-spin-flip eigenvectors from the fully polarized state and whose products we can control. The freedom to create additional interband excitations matters here. At energy $O(L^{-2})$ the bound on upper-band occupation permits an upper-band component of norm $O(L^{-1})$. Its squared norm is already of the order of the energy under study. A norm approximation alone would therefore leave the leading energy unresolved. We first use a scalar field on the cells to construct an exact generating operator with rapidly decaying spatial tails. This construction lets us locate the residual of a product of such operators near pairs of spin flips.

### 3.2 Scalar fields in the one-spin-flip sector

Let $x$ label a cell and $a=(x,\alpha)$ a physical site. We use $P,Q,p_a,u_a,F_a,\mathcal D,N_Q$ as in the [stability estimate](#sec-2). In this section $J$ denotes the map from scalar fields on cells to one-spin-flip states, replacing the incidence matrix used in the lattice construction. Set
$$
 S_x^-=\sum_{\alpha} c^\dagger_{x\alpha,\downarrow}c_{x\alpha,\uparrow},
 \quad T(v)=\sum_x v_x S_x^-,
 \quad Jv=T(v)|{\rm F}\rangle,\qquad m_x=\sum_\alpha p_{x\alpha}.
$$
Equip the space of scalar fields with the norm $\|v\|_m^2=\sum_x m_x|v_x|^2$. Since $0<c\le m_x\le3$, this norm is uniformly equivalent to the $\ell^2$ norm for counting measure. The map $J$ is an isometry because spin-down orbitals at distinct physical sites are orthogonal. We always take the adjoint $J^*$ with respect to the weighted inner product. Write $\|\nabla v\|_2^2$ for the sum of squared differences over nearest-neighbor lattice edges.

**Lemma 3.3.** For every scalar field $v$ and every $\psi\in\mathcal H_1$,
$$
 \begin{aligned}
 0\le\langle Jv,KJv\rangle&\le C\|\nabla v\|_2^2,\\
 \|(I-JJ^*)\psi\|^2+\|\nabla J^*\psi\|_2^2
       &\le C\langle\psi,K\psi\rangle .
 \end{aligned}\tag{3.4}
$$
For the first estimate we allow $v$ to be complex and regard it as a diagonal matrix constant within each cell. Applying the physical spin-flip calculation for the long-wavelength trial state to $v$ and $\bar v$ gives
$$
 \langle Jv,KJv\rangle+\langle J\bar v,KJ\bar v\rangle
 =-\sum_{a,b}h_{ab} P_{ba}|v_a-v_b|^2 .
$$
The upper bound follows from nonnegativity, the uniform bound on the hopping range, and summation along nearest-neighbor paths.

To prove the second inequality, write $E=\langle\psi,K\psi\rangle$. By the full-space lower bound on the upper-band occupation, discarding all components with upper-band electrons changes the state by at most $C\sqrt E$ in norm. Write the remaining component as $\Phi(A)$, where $A$ is a matrix within the band. Since $\mathcal D$ commutes with $N_Q$,
$$
 \sum_a p_a\|[F_a,A]\|_{\rm HS}^2\le CE.
$$
Set $s_a=\langle u_a,A u_a\rangle$. The squared norm of the commutator equals $\|Au_a-s_au_a\|^2+\|A^\dagger u_a-\bar s_a u_a\|^2$. On each selected short edge $ab$, expand $\langle u_b,A u_a\rangle$ from both sides and use the uniform positive lower bound on the orbital overlap to obtain $\sum_{ab\text{ short}} |s_a-s_b|^2\le CE$. Connect sites in the same cell and sites in neighboring cells by paths of bounded length and bounded multiplicity. This yields a scalar field $v$ satisfying
$$
 \sum_a|s_a-v_{x(a)}|^2+\|\nabla v\|_2^2\le CE .
$$
For example, take the value at the vertex of each cell. The resolution of the identity provided by the frame $f_a=P|a\rangle$ gives
$$
 \|A-PvP\|_{\rm HS}^2
 \le \sum_a\|Af_a-v_{x(a)} f_a\|^2\le CE .
$$
Here we have written the difference as $\sum_a|Af_a-v_{x(a)}f_a\rangle\langle f_a|$. Moreover, $\|QvP\|_{\rm HS}^2\le\|[v,P]\|_{\rm HS}^2\le C\|\nabla v\|_2^2$, where the last step uses exponential decay of $P$ and sums along paths realizing each displacement. The component of $Jv$ entirely within the band is $\Phi(PvP)$, and the component outside the band has norm exactly $\|QvP\|_{\rm HS}$. Thus $\|\psi-Jv\|\le C\sqrt E$. Since $J^*$ is a contraction and the lattice gradient is bounded, replacing $v$ by $J^*\psi$ gives (3.4).

**Two consequences.** For every fixed $i$, we have $\lambda_{i,L}\le C_i/L^2$. For every fixed $B$, the dimension of the spectral subspace $L^2 K\le B$ in $\mathcal H_1$ is uniformly bounded. For the first claim, take as a trial space the span of plane waves at $i+1$ distinct fixed integer wave vectors and apply the first inequality of (3.4). For the second, apply the second inequality of (3.4) on the relevant spectral subspace. There $J^*$ is nearly isometric and $\|\nabla J^*\psi\|_2\le C_B\|\psi\|/L$. The map remains injective after projection onto a sufficiently large fixed set of integer frequencies, since at centered frequencies with $\max |n_\ell|>D$ the sum of squared moduli of the difference multipliers is at least $cD^2/L^2$. Neither conclusion requires translation invariance of $W$.

### 3.3 Exact one-spin-flip eigenstates from a fixed frequency filter

The approximate isometry in (3.4) can be inverted on a whole energy interval. Let $P_\delta$ be the spectral projection of $K$ for $[0,\delta]$ in $\mathcal H_1$, where $\delta>0$ is fixed and sufficiently small. By (3.4), on $\operatorname{ran}P_\delta$ we have
$$
 G=P_\delta JJ^*P_\delta\ge (1-C\delta)I\ge\tfrac12 I .
$$
Choose a real even function $\chi\in C_c^\infty((-\delta,\delta))$ identically equal to 1 on $[-\delta/2,\delta/2]$, and require that $\int f(s)e^{is\omega}\,ds=\chi(\omega)$. Write $B(v)$ for the resulting filtered spin-lowering operator
$$
 B(v)=\int_{\mathbb R} f(s)\,e^{isH}T(v)e^{-isH}\,ds . \tag{3.5}
$$
This operator preserves the total particle number and increases the number of spin-down electrons by one. The function $f$ and all its derivatives decay rapidly. Take a normalized one-spin-flip eigenstate $\psi$ with eigenvalue $\lambda\le B_0/L^2$. Define
$$
 w=J^*G^{-1}\psi ,
$$
where the inverse is taken only on $\operatorname{ran}P_\delta$. For sufficiently large $L$,
$$
 \boxed{\quad B(w)|{\rm F}\rangle=\chi(K)Jw=\psi .\quad} \tag{3.6}
$$
Indeed, $P_\delta Jw=\psi$, and $\chi$ removes all remaining frequencies. This step uses the inequality $G\ge I/2$ on the entire fixed low-energy subspace and requires no separation between one-spin-flip eigenvalues.

We also have
$$
 \|w-J^*\psi\|_m+\|Jw-\psi\|+\|\nabla w\|_2\le C_{B_0}/L,\qquad
 \|w\|_2\le C . \tag{3.7}
$$
This follows from $\|(I-G)\psi\|\le\|(I-JJ^*)\psi\|\le C\sqrt{\lambda}$ together with (3.4) and boundedness of $G^{-1}$. For any fixed number of mutually orthogonal eigenstates $\psi_i$, the corresponding fields $w_i$ satisfy
$$
 \langle w_i,w_j\rangle_m=\delta_{ij}+O(L^{-1}),\qquad
 \max_x|w_i(x)|=o(1). \tag{3.8}
$$
To see the last assertion, average over a square of radius $\lfloor\sqrt L\rfloor$ around each point. The average absolute value is at most $C/\sqrt L$, and the absolute difference along any path of length $O(\sqrt L)$ is at most $C L^{1/4}\|\nabla w_i\|_2$.

Equation (3.6) avoids narrow frequency filtering of individual one-spin-flip eigenstates. If the filter width also shrank on the scale $L^{-2}$, the locality estimates of the next section would no longer apply directly.

### 3.4 Localization of the residual near pairs of spin flips

Fix an upper bound on the number of spin-down electrons. In the physical occupation-number basis, let $P_{\rm near}(r)$ project onto configurations containing at least one pair of spin-down electrons whose cells are at distance at most $r$. This includes electrons at distinct sites of the same cell. We will use both the norm of the residual and its spatial distribution. We give the estimates here and refer to the [local operator product estimates](../../supplementary/Nearly-flat-band-ferromagnetism/复核/局域算符的乘积.md) for details of the support decomposition.

**Lemma 3.4.** For fields $w$ satisfying (3.7), write $\|\cdot\|_{k\to k'}$ for the operator norm from $\mathcal H_k$ to $\mathcal H_{k'}$. Then
$$
 \|T(w)\|_{k\to k+1}+\|B(w)\|_{k\to k+1}\le C_k,\qquad
 \|B(w)-T(w)\|_{k\to k+1}\le C_k/L . \tag{3.9}
$$
For a fixed number of such one-spin-flip eigenstates, define
$$
 V_{\mathbf i}=B(w_{i_1})\cdots B(w_{i_k})|{\rm F}\rangle,\qquad
 R_{\mathbf i}=\left(K-\sum_{\ell=1}^k\lambda_{i_\ell,L}\right)V_{\mathbf i}.
$$
Here each $\lambda_{i_\ell,L}\le B_0/L^2$. For fixed $k$ and $B_0$, the following estimates hold uniformly.
$$
 \|R_{\mathbf i}\|\le C L^{-2},\qquad
 \lim_{r\to\infty}\limsup_{L\to\infty}
 L^2\|(1-P_{\rm near}(r))R_{\mathbf i}\|=0 . \tag{3.10}
$$

**Proof.** For each local even fermionic operator $O$, the time average in (3.5) admits a decomposition into a sum of operators supported on neighborhoods of radius $r$ of the original support. Their norms decay faster than any power of $r$, uniformly in $L$. All the local operators we start with have bounded support and bounded norm. The [fermionic Lieb–Robinson bound of Nachtergaele, Sims, and Young, Theorem 3.1](https://arxiv.org/pdf/1705.08553#page=5) applies because the lattice has at most quadratic volume growth and the Hamiltonian is a sum of bounded, finite-range even terms. Specifically, evolve with the Hamiltonian restricted to the neighborhood and apply the Duhamel formula to compare the evolutions across the boundary. The error is exponentially small for $|s|\le c r$. For the remaining times, use the tail bound on $f$, then take differences between successive radii. The truncation retains both spin components of each hopping term together, so each term induces the original change in spin. If the initial operator satisfies $[O,S^-]=0$, each term also commutes with $S^-$. The same conclusions hold for any rapidly decaying integrable kernel with all polynomial moments finite.

We use a volume-independent summation bound. If $O_x$ is supported in the ball of radius $r$ centered at $x$ and increases the number of spin-down electrons by $s\ge1$, its output has at least $s$ spin-down electrons in that ball. Let $P_x^{(r)}$ project onto states with at least one spin-down electron in the ball. On $\mathcal H_{k+s}$ we have $\sum_x P_x^{(r)}\le C(1+r)^2(k+s)I$. Inserting these projections on the left in matrix elements and applying Cauchy–Schwarz gives
$$
 \Big\|\sum_x v_x O_x\Big\|_{k\to k+s}
 \le C\sqrt{k+s}(1+r)\|v\|_2\sup_x\|O_x\|. \tag{3.11}
$$
We may therefore sum rapidly decaying local decompositions over the radii.

Write $v_a=v_{x(a)}$. Since the interaction commutes with each local spin,
$$
 [H,T(v)]=\sum_{a,b} h_{ab}(v_b-v_a)c_{a\downarrow}^\dagger c_{b\uparrow}. \tag{3.12}
$$
For each displacement within the finite hopping range, the coefficient sequence has $\ell^2$ norm at most $C\|\nabla v\|_2$. Apply (3.11) to the time average of (3.12) and write $\tau_s(T(v))-T(v)$ as a time integral of the evolution of (3.12), where $\tau_s(O)=e^{isH}Oe^{-isH}$. This proves (3.9).

Set $C_i=[H,B(w_i)]-\lambda_{i,L}B(w_i)$. By (3.6), $C_i|{\rm F}\rangle=0$. Commute $K$ through the operator product and then move each $C_i$ to the right until it acts on $|{\rm F}\rangle$. The only terms left contain
$$
 [C_i,B(w_j)]=[[H,B(w_i)],B(w_j)]-\lambda_{i,L}[B(w_i),B(w_j)] \tag{3.13}
$$
We show that (3.13) is a sum of local operators with a sum of norms of order $O(L^{-2})$. This bound persists if each norm is multiplied by any fixed power of one plus the diameter of its support.

In the first term, decompose the inner commutator into local terms using (3.12). Fix one such term $O_x$ centered at $x$, keeping the difference coefficient outside. The initial operator $c_{a\downarrow}^\dagger c_{b\uparrow}$ commutes with $S^-$, so $[O_x,S^-]=0$. Write $B(w_j)=\sum_y w_j(y)B_y$, where $B_y=B(\mathbf1_y)$. Since $\sum_y B_y=S^-$, we obtain
$$
 [O_x,B(w_j)]=\sum_y(w_j(y)-w_j(x))[O_x,B_y] .
$$
Decompose $B_y$ into local terms as well. For radii $r,s$, respectively, only $d(x,y)\le r+s+C$ contributes, since even operators with disjoint supports commute. For fixed $y-x=z$, the second difference has $\ell^2$ norm at most $|z|_1\|\nabla w_j\|_2$. Applying Cauchy–Schwarz to this difference and the first one bounds the absolute sum by $C(1+|z|_1)L^{-2}$ times the product of the norm bounds for the two local terms. Rapid decay absorbs all polynomial factors when we sum over the displacements and both radii. The second term already carries a factor $\lambda_{i,L}=O(L^{-2})$, so $\|w_i\|_2\|w_j\|_2\le C$ suffices.

Finally move (3.13) to the far left of the product. Each time it passes a factor $B(w_\ell)$, the term with the order exchanged retains the original local operator. The additional commutator satisfies the same bound on the sum of norms, since we need only sum over intersecting supports and $\|w_\ell\|_\infty$ is bounded. This introduces at most polynomial factors in the radii. The leftmost local operator adds at least two spin-down electrons within its support, and (3.9) uniformly bounds the product of the remaining factors to its right. If the diameter of the support is at most $r$, the output lies entirely in the range of $P_{\rm near}(r)$. The remaining terms have a tail bound of arbitrary polynomial order, proving (3.10).

The argument requires only that the sum of squared differences be $O(L^{-2})$. The differences need not be equally small on every bond of a disorder realization.

### 3.5 Pair probabilities and approximation by long-wavelength products

The residual bound (3.10) becomes useful if all low-energy states have small weight near pairs. We need a second fact to count eigenvalues, namely that a finite set of long-wavelength products approximates the whole low-energy subspace. Both follow from a gradient estimate. Write $v_n(x)=L^{-1}e^{2\pi i n\cdot x/L}$ for $n\in\mathbb Z^2$. Fix $k$ and $B_1$. For every unit vector $\psi\in\mathcal H_k$ with $\langle\psi,K\psi\rangle\le B_1/L^2$, the following two assertions hold uniformly.

1. For each fixed $r$, we have $\|P_{\rm near}(r)\psi\|=o(1)$.
2. Given $\eta>0$, there exist $D,C$ and $L_0$ depending only on $k,B_1,\eta$ and the fixed model bounds. For every $L\ge L_0$ and every allowed sample $W$, the vector $\psi$ is within norm distance $\eta$ of a vector of the form
$$
 \sum_{\max_\ell|n_\ell|_\infty\le D}a_{\mathbf n}
      T(v_{n_1})\cdots T(v_{n_k})|{\rm F}\rangle,\qquad
 \sum_{\mathbf n}|a_{\mathbf n}|\le C . \tag{3.14}
$$

For $k=0$ the gap above the fully polarized state gives the approximation by the empty product, and there are no spin-down electrons. For $k\ge1$ we use the [compactness estimate for disordered orbitals](../../supplementary/Nearly-flat-band-ferromagnetism/复核/无序轨道的低能紧性.md). The geometry of the decorated lattice enters through the vertex block of the band projection. If $\iota$ embeds the vertex orbitals into the physical space, the explicit formula for the unperturbed projection gives $\iota^\dagger P_L^0\iota\ge (1+8\nu^2)^{-1}I$. The resolvent estimate preserves at least half this lower bound for sufficiently weak perturbations. We now use $Z$ for the following isometry from the vertex space to the lower band.
$$
 Z=P\iota(\iota^\dagger P\iota)^{-1/2}.
$$
Since $\operatorname{rank}P=M$, the columns $\eta_x$ of $Z$ form an orthonormal basis of the lower band. Set $A=\iota^\dagger P\iota$ and $(\Omega_\gamma)_{yy}=e^{\gamma d(y,x)}$ for fixed $x$. Exponential decay of $P$ gives $\|\Omega_\gamma A\Omega_\gamma^{-1}-A\|\le C\gamma$. For sufficiently small $\gamma>0$, the lower bound on $A$ and $A\le I$ imply $\|I-\Omega_\gamma A\Omega_\gamma^{-1}\|\le1-c$ with $c>0$ independent of $L$. The power series for the inverse square root about the identity therefore converges uniformly for the conjugated matrix. Thus both the inverse square root and $Z$ have exponentially decaying kernels.

Let $\Pi_0$ project onto states without upper-band electrons. Expand $\eta_x$ and $\eta_{x+e}$ in columns of $P$ at vertex displacements $s,t'$ from their respective centers. For each pair $s,t'$, the path estimate for hopping operators gives a factor $C(1+|e+t'-s|_1)$ in the $\ell^2$ norm over $x$. The coefficients decay exponentially in $|s|_1+|t'|_1$, so this sum over displacements converges. The full-space energy bound on $\mathcal D$ and $N_Q$ then gives
$$
 \sum_{x,\,e\in\{0,\pm e_1,\pm e_2\}}
 \|\rho(|\eta_x\rangle\langle\eta_{x+e}|)\Pi_0\psi\|^2
       +\|(1-\Pi_0)\psi\|^2\le C\langle\psi,K\psi\rangle .
$$
In $\operatorname{ran}\Pi_0$ the $k$ spin-down particles and $k$ spin-up holes identify $\Pi_0\psi$ isometrically with a Hilbert–Schmidt matrix $A_0$ on $\bigwedge^k\ell^2(V)$, where $V$ is the vertex set. For a vertex matrix $E$, the operator $\rho(ZEZ^\dagger)$ acts by $[\mathrm d\Gamma_k(E),A_0]$, where the subscript denotes the $k$th exterior power. The two terms come from commuting through spin-down creation and spin-up annihilation operators, respectively.

For $e=0$, summing the squared commutator norms over $x$ weights each matrix element $|(A_0)_{I,I'}|^2$ by the cardinality of the symmetric difference $I\triangle I'$ of the two vertex sets. Thus the off-diagonal part has Hilbert–Schmidt norm $O(L^{-1})$. If $I'$ is obtained from $I$ by moving one vertex to a neighboring vacancy, the corresponding hopping matrix has a unique preimage of $I'$. The $(I',I)$ entry of its commutator is, up to sign, the difference of the two diagonal entries. The terms with $e\ne0$ therefore control the sum of the squared differences.

The diagonal entries define a symmetric function of $k$ distinct vertices. To extend it to $X\in V^k$, place the coordinates successively at the first vacant site among $x_i,x_i+e_1,\ldots,x_i+(k-1)e_1$ and average over the orderings. For $L\ge k$ each placement is possible, and each resulting set has at most $k!k^k$ preimages for a fixed ordering. Adjacent tuples yield sets whose matched vertices have total displacement at most $k(2k-1)$. Regard the matching as directed edges. Delete cycles and concatenate edges at common vertices, leaving a matching between the two set differences. The triangle inequality bounds its total length by the original one. Join each new pair by a shortest lattice path. For a path with successive edges $b_1,\ldots,b_m$, swap occupations in the order $b_1,\ldots,b_m,b_{m-1},\ldots,b_1$, skipping swaps of equal occupations. This exchanges the endpoints and restores every interior occupation. This uses at most $2k(2k-1)$ allowed moves. Since the graph of sets has degree at most $4k$, each original edge enters only a bounded number of comparisons at fixed $k$. Applying Cauchy–Schwarz along these paths and using the [orbital-to-site comparison, Eqs. (10)–(13)](../../supplementary/Nearly-flat-band-ferromagnetism/复核/无序轨道的低能紧性.md), we obtain a symmetric function $g$ satisfying
$$
 \|g\|_2\le C_k\|\psi\|,\qquad
 \|\nabla g\|_2+\left\|\psi-\frac1{k!}\sum_{X\in V^k}
    g(X)S^-_{x_1}\cdots S^-_{x_k}|{\rm F}\rangle\right\|
 \le C_k\langle\psi,K\psi\rangle^{1/2}.
$$
For the last norm in this estimate, let $Z_k=\bigwedge^k Z$. The diagonal orbital state has matrix $Z_k d_g$, where $d_g$ multiplies a vertex tuple by $g$. The physical spin-flip sum has matrix $D_g Z_k$, where $D_g$ evaluates $g$ on the cells of the physical sites. The coefficients of the hole configurations are minors of $Z$. Repeated flips at one physical site vanish, and the $k!$ orderings of distinct sites give the same term, accounting for the factor $1/k!$. The squared Hilbert–Schmidt norm of the difference is bounded on the full tensor product by $C_k\sum_h e^{-c\sum_i |h_i|_1}\|g(\cdot+h)-g\|_2^2$. Telescoping the translations bounds this by $C_k\|\nabla g\|_2^2$.

The map from $g$ to the physical spin-flip sum has norm at most $(3^k/k!)^{1/2}$ because $Z_kZ_k^\dagger\le I$ and there are three sites per cell. The Fourier tail above cutoff $D$ has norm bounded by $C_k L\|\nabla g\|_2/D$. This proves (3.14) with error at most $C_{k,B_1}(L^{-1}+D^{-1})$. The number of retained frequencies is fixed for fixed $D$, so the coefficient sum in (3.14) is bounded as well.

Fix the other coordinates, take a two-dimensional Fourier expansion in just one coordinate, and use Cauchy–Schwarz together with $\sum_{|n|_\infty\le L}(1+|n|^2)^{-1}\le C\log(2L)$. Set $\|\psi\|_{\mathcal E}^2=\|\psi\|^2+L^2\langle\psi,K\psi\rangle$. For every $\psi\in\mathcal H_k$ we obtain
$$
 \boxed{\quad
 \|P_{\rm near}(r)\psi\|
 \le C_k(1+r)\frac{\sqrt{\log(2L)}}{L}
            \|\psi\|_{\mathcal E} .\quad} \tag{3.15}
$$
Indeed, fixing all but one coordinate gives a function $f$ on the two-dimensional torus. Fourier summation yields the pointwise bound $|f(x)|^2\le C L^{-2}\log(2L)(\|f\|_2^2+L^2\|\nabla f\|_2^2)$. Sum first over the $O((1+r)^2)$ sites near a second coordinate, then over the other coordinates and the pairs. In the matrix $D_g Z_k$, the projection $P_{\rm near}(r)$ simply restricts $g$ to these tuples. The norm error in the approximation by physical flips adds at most $C_k\|\psi\|_{\mathcal E}/L$. This proves (3.15) and hence the first assertion, without translation invariance of $H$.

### 3.6 Counting the complete low-energy spectrum

#### 3.6.1 Bosonic multiplicities of the product vectors

Choose an orthonormal basis of one-spin-flip eigenstates $\psi_i$ in $\mathcal H_1$, including $\psi_0=M^{-1/2}S^-|{\rm F}\rangle$. For any fixed finite set of indices, take the fields $w_i$ from Section 3.3. For a nondecreasing tuple $\mathbf i=(i_1,\ldots,i_k)$, let $m_b(\mathbf i)$ count the occurrences of $b$. Then
$$
 \langle V_{\mathbf i},V_{\mathbf j}\rangle
   =\mathbf1_{\{\mathbf i=\mathbf j\}}\prod_b m_b(\mathbf i)!+o(1).
 \tag{3.16}
$$
First use (3.9) to replace the factors by $T(w_i)$, at a cost of $O(1/L)$. Let $D_i$ be the matrix $w_i P$ mapping the occupied spin-up band subspace to the full spin-down one-particle space. Here $w_i$ acts as a diagonal matrix constant within each cell. We have
$$
 \|D_i\|_{\rm HS}=\|w_i\|_m,\qquad
 \operatorname{Tr}(D_i^\dagger D_j)=\langle w_i,w_j\rangle_m,\qquad
 \|D_i\|_{\rm op}\le \|w_i\|_\infty=o(1).
$$
In the exterior-power representation of particles and holes, the product of bare spin flips corresponds to
$k!\,\Pi_{\rm out}(D_{i_1}\otimes\cdots\otimes D_{i_k})\Pi_{\rm in}$
up to a possible overall sign depending only on $k$. The two projections $\Pi$ are the orthogonal projections onto the antisymmetric subspaces. Expand the two sums over permutations in the inner product. When the composite permutation is the identity, the two signs cancel and we obtain the products of inner products for all possible pairings. Each remaining term contains a cycle of length greater than one, hence a trace with at least four matrices. Bounding two by their Hilbert–Schmidt norms and the rest by their operator norms gives a contribution of $o(1)$. Equation (3.8) now yields (3.16).

#### 3.6.2 Suppression of the residual in the low-energy subspace

Start with any sequence of system sizes tending to infinity and admissible disorder realizations. The two consequences of (3.4) and a diagonal argument give a subsequence along which, for every fixed index,
$$
 L^2\lambda_{i,L}\longrightarrow a_i,\qquad
 0=a_0<a_1\le a_2\le\cdots,\qquad a_i\to\infty .
$$
The strict inequality $a_1>0$ uses the lower bound for the full spectrum. We work along this subsequence. Write $A_{\mathbf i}=\sum_\ell a_{i_\ell}$. For each fixed $B_1$, let $\Pi_{B_1}$ be the spectral projection for $L^2 K\le B_1$ on $\mathcal H_k$. By (3.10) and the first assertion of Section 3.5,
$$
 \begin{aligned}
 L^2\|\Pi_{B_1}R_{\mathbf i}\|
 &\le C\sup_{\psi\in\operatorname{ran}\Pi_{B_1},\,\|\psi\|=1}
               \|P_{\rm near}(r)\psi\|
       +L^2\|(I-P_{\rm near}(r))R_{\mathbf i}\|
 \longrightarrow 0 ,
 \end{aligned} \tag{3.17}
$$
where we first take the upper limit in $L$ and then let $r\to\infty$. Consequently, for any $\gamma>0$,
$$
 \big\|\mathbf1_{\{|L^2K-A_{\mathbf i}|>\gamma\}}V_{\mathbf i}\big\|
        \longrightarrow0 . \tag{3.18}
$$
Indeed, on the part with $L^2K\le B_1$, it suffices to divide the bound in (3.17) by $\gamma/2$. On the complement, the first estimate of (3.10) bounds the upper limit of the norm by $C/(B_1-A_{\mathbf i})$. Finally let $B_1\to\infty$. A residual norm of order $O(L^{-2})$ alone would be insufficient here. We first need the collision probability estimate to obtain (3.17).

#### 3.6.3 Completeness of the products at low energy

Given $\eta>0$, there is a finite index cutoff $I$ depending only on $k,B_1,\eta$ and the fixed model parameters such that, for sufficiently large $L$, every unit vector in $\operatorname{ran}\Pi_{B_1}$ lies within distance $\eta$ of
$$
 \operatorname{span}\{V_{\mathbf i}:0\le i_1\le\cdots\le i_k\le I\}
 \tag{3.19}
$$
To prove this, first use (3.14) to reduce the error to $\eta/2$. It remains to replace the operators $T(v_n)$ for the finitely many plane waves in (3.14). By (3.4), each of these operators acting on $|{\rm F}\rangle$ produces a vector of energy at most $C_n/L^2$. Truncating the one-spin-flip spectrum to $L^2 K\le A$ gives
$$
 \left\|Jv_n-\sum_{L^2\lambda_{i,L}\le A}d_i\psi_i\right\|
      \le\sqrt{C_n/A},\qquad \sum_i |d_i|^2\le\|v_n\|_m^2 .
$$
For fixed $A$ the number of terms is uniformly bounded. By (3.7) and the isometry of $J$, we may replace $v_n$ by $\sum_i d_i w_i$ in $\ell^2$ with error at most $C\sqrt{C_n/A}+O_A(1/L)$. By (3.11), the replacement is equally accurate in operator norm at fixed spin-down electron number. In each product, first reorder the indices while the factors are still of the form $T$, since these bare spin flips commute. Then use (3.9) to pass to ordered products of $B$ operators. For fixed $A$, the sum of the absolute values of the coefficients in each finite linear combination is bounded. Taking $A$ large and then $L$ large proves (3.19).

#### 3.6.4 Interval counts and total spin

Take a bounded interval whose endpoints avoid all $A_{\mathbf i}$. By (3.16) and (3.18), the vectors $V_{\mathbf i}$ with target values in the interval retain an invertible Gram matrix after projection onto the corresponding exact spectral subspace. Its dimension is therefore at least the number of $A_{\mathbf i}$ in the interval, counted with multiplicity. If extra directions existed for infinitely many sizes along the subsequence, we could choose a unit vector in that spectral subspace orthogonal to all these $V_{\mathbf i}$. By (3.18), its inner product with each fixed $V_{\mathbf i}$ with target value outside the interval would also tend to zero. This contradicts (3.19) with $\eta=1/2$ and the uniform invertibility of the Gram matrix in (3.16). Shrinking the intervals gives the complete limiting spectrum, with multiplicities, on $\mathcal H_k$
$$
 \{a_{i_1}+\cdots+a_{i_k}:0\le i_1\le\cdots\le i_k\}.
$$
For fixed $k$ and sufficiently large sizes we have the exact decomposition
$$
 \operatorname{spec}(K|_{\mathcal H_k})
   =\biguplus_{j=0}^k\operatorname{spec}(K|_{\mathcal P_j}).
$$
Indeed, $K$ commutes with spin rotations, and each total-spin multiplet contributes either one direction or none at a given $S^z$. Subtracting the interval count for $k=j-1$ from that for $k=j$ removes precisely the multisets containing a zero index. The resulting limiting spectrum of $\mathcal P_j$ is exactly (3.2) with $a_i$ in place of each $\lambda_{i,L}$.

For fixed $j,a$, the rescaled $a$th sum in (3.2) also converges to the $a$th entry of this limiting spectrum. The uniform upper bound on the number of one-spin-flip levels ensures that only finitely many indices can enter any bounded window. Since every sequence of sizes and disorder realizations admits such a subsequence, (3.3) holds uniformly over all realizations. In a fixed window, the bound $L^2 K\ge c j$ from the [stability theorem](#sec-2) excludes sufficiently large $j$ from the exact spectrum. The bound $L^2\lambda_{1,L}\ge c$ does the same for the candidate spectrum. For each remaining $j$, the low-energy count is uniformly bounded. This follows directly from (3.14) with $\eta=1/2$, since projection onto the span of the finitely many products is injective.

Finally, $\mathcal P_0$ also contains states with spin-up electrons excited into upper bands, but the gap in the maximal-spin sector leaves only zero in the window $K<t/2$. The consequences of (3.4) give $\lambda_{1,L}<t/2$ for sufficiently large sizes. Thus the entire spectrum of $\mathcal H_1$ in $0<K<t/2$, including multiplicities, comes from $\mathcal P_1$. For every fixed $j\ge2$ the minimum energy is strictly greater than $\lambda_{1,L}$, and only finitely many $j$ need to be checked. Hence for sufficiently large sizes the first positive energy and its full multiplicity are exactly as stated in (3.1) and Theorem 3.1. Likewise, for any fixed $j_0$ and sufficiently large sizes, the minimum energy of $\mathcal P_{j_0}$ is strictly below the minimum energy for every $j>j_0$. This proves both theorems.

### 3.7 From interval counts to individual energy errors

The proof gives a uniform size threshold for the gap identity, though no explicit numerical value. It identifies the entire spectrum on the $L^{-2}$ scale using the one-spin-flip energies of each sample. Its use of convergent subsequences gives no rate in (3.3). For a rate we return to the same product vectors and keep the location of each close pair when estimating matrix elements of the residual.

<a name="sec-4"></a>

## 4. Finite-size error in the additive spin-wave spectrum

The [low-energy count](#sec-3) supplies the dimension of a spectral subspace once its boundary is separated from the candidate sums. We use this information only at an outer cutoff, keeping arbitrarily close levels together inside the subspace. As above, $\xi_{j,a,L}$ is the $a$th energy at highest weight with spin deficit $j$, and $\sigma_{j,a,L}$ is the $a$th ordered sum of $j$ positive one-spin-flip energies from the same sample at the same size.

**Finite-size bound.** For every fixed $j\ge1$ and $a\ge1$, there exist $C_{j,a},L_{j,a}$ independent of the disorder realization such that for $L\ge L_{j,a}$,
$$
 \boxed{\qquad
  |\xi_{j,a,L}-\sigma_{j,a,L}|
          \le C_{j,a}\frac{\log(2L)}{L^4}.
 \qquad} \tag{4.A}
$$
Only finitely many such constants are needed in any fixed bounded window for $L^2 K$. The same estimate holds for a fixed number $k\ge1$ of spin-down electrons, allowing the zero mode in the sums. For $k=0$ and sufficiently large $L$, only the ground energy, represented by the empty sum, can lie in a fixed bounded window of $L^2K$. We require no separation between the nonzero one-spin-flip energies. The theorem gives an upper bound and leaves open whether the logarithm is necessary.

The norm of the product-state residual $R_{\mathbf i}$ is bounded by $O(L^{-2})$, the scale of the energies themselves. Its matrix elements are smaller. Against a second product vector, we can use the probability that two spin flips lie in a specified ball. Against an arbitrary vector, we use the probability of a close pair anywhere on the lattice. The first estimate controls the direct correction to the energy matrix. The second controls the effect of leaving the low-energy subspace and returning to it.

### 4.1 Two bounds on residual matrix elements

Let $\ell=\log(2L)$ and write the energy norm as $\|u\|_{\mathcal E}=\|(1+L^2K)^{1/2}u\|$. Fix $k$ and take products $V_{\mathbf i}$ with $0\le i_1\le\cdots\le i_k$ and $\sum_b\lambda_{i_b,L}\le B_0/L^2$. Constants below are uniform over these products. Put
$$
 d_{\mathbf i}=\sum_b\lambda_{i_b,L},\quad
 R_{\mathbf i}=(K-d_{\mathbf i})V_{\mathbf i}.
$$
The two matrix element bounds we need are
$$
 \begin{aligned}
 |\langle\phi,R_{\mathbf i}\rangle|
    &\le C\frac{\sqrt\ell}{L^3}\|\phi\|_{\mathcal E}
             &&(\phi\in\mathcal H_k),\\
 |\langle V_{\mathbf j},R_{\mathbf i}\rangle|
    &\le C\frac{\ell}{L^4}.
 \end{aligned} \tag{4.B}
$$

To localize the product-state residual, we moved each local term of $[C_i,B(w_j)]$ to the far left of the product. This gives $R_{\mathbf i}$ as a sum of vectors $O_\alpha v_\alpha$. Each $O_\alpha$ is supported in a ball of radius $r_\alpha$ and increases the number of spin-down electrons in that ball by at least two. The weighted sum of norms satisfies, for every fixed $p$,
$$
 \sum_\alpha(1+r_\alpha)^p\|O_\alpha\|\,\|v_\alpha\|
 \le C_p L^{-2}. \tag{4.C}
$$
Indeed, the commutator $[H,T(v)]$ provides the first difference, and commutation with the conserved total spin-lowering operator provides the second. For each displacement, use the product of the $\ell^2$ norms of the two differences. Additional commutators cost at most polynomial factors in the support radii. For the terms proportional to $\lambda_{i,L}$ we use that coefficient directly. Each $O_\alpha v_\alpha$ lies in the range of $P_{\rm near}(2r_\alpha)$. Applying the pair probability bound to $\phi$ and summing with (4.C) gives the first inequality in (4.B).

For the second bound we use the precise location of each term in the residual. Let $P_{x,r}^{(2)}$ project onto states with at least two spin-down electrons in the specified ball $B(x,r)$. By the gradient bound on the generating fields and two-dimensional Fourier summation,
$$
 \|w_i\|_\infty
 \le \frac1L\left(\sum_n\frac1{1+|n|^2}\right)^{1/2}
     \left(\sum_n(1+|n|^2)|\widehat w_i(n)|^2\right)^{1/2}
 \le C\sqrt\ell/L .
$$
We use centered representatives for all frequencies. The quantity $\|w_i\|_2^2+L^2\|\nabla w_i\|_2^2$ controls the second factor. For every specified ball we then have
$$
 \big\|P_{x,r}^{(2)}V_{\mathbf j}\big\|
          \le C(1+r)^4\ell/L^2 . \tag{4.D}
$$

To prove (4.D), decompose each $B(w_i)$ into terms grouped by the radius $s_i$ of their local support. First fix $s_1,\ldots,s_k$ and set $s=1+\sum_i s_i$. At each radius, split the terms into a near part and a far part according to whether their centers are within distance $r+4s$ of $x$. Summing the norms of the near terms bounds the norm of the near part by $C_p(1+r+s)^2(1+s_i)^{-p}\sqrt\ell/L$. On the subspace with at most $k$ spin-down electrons, the volume-independent local summation estimate bounds the far part by $C_{p,k}(1+s_i)^{1-p}$.

Only products containing at least two near parts contribute to the expansion. To see this, consider the individual local terms. If no support meets $B(x,r)$, no spin-down electron can appear in the ball. If there is just one near term and its support meets the ball, that support lies in $B(x,r+2s)$. Every far term has support disjoint from both the original ball and the support of the near term. We may therefore move this one local operator to the far right so that it acts directly on $|{\rm F}\rangle$, which has no spin-down electrons. It adds only one spin-down electron in total, and none of the other factors can change the spin-down occupation in the ball. The projection thus vanishes in this case as well. For a product containing at least two near parts, choose any two and use the sum of norms for each. Use the same local summation estimate on every remaining factor, near or far. Finally, choose $p$ sufficiently large and sum over all radii to obtain (4.D). Inserting $P_{x,r_\alpha}^{(2)}$ at the corresponding location in each term of (4.C) gives the second bound in (4.B).

### 4.2 Coupling to the complement of the low-energy subspace

Choose $B_*$ above the target window and set $\Pi=\mathbf1_{[0,B_*/L^2]}(K|_{\mathcal H_k})$. Take the vectors $V_{\mathbf i}$ with $L^2 d_{\mathbf i}<B_*$ as columns. For the moment assume that each rescaled column energy is at distance at least $\gamma>0$ from $B_*$ and that the number of columns equals $\operatorname{rank}\Pi$. The counting argument below will supply such a cutoff.

The first bound in (4.B) gives
$$
 \|(1+L^2K)^{-1/2}R_{\mathbf i}\|\le C\sqrt\ell/L^3 .
$$
For $u=(1-\Pi)V_{\mathbf i}$, the bound $\sup_{s>B_*}(1+s)/(s-L^2d_{\mathbf i})\le1+(1+B_*)/\gamma$ and the spectral theorem give
$$
 \|u\|_{\mathcal E}
 \le C L^2\|(1+L^2K)^{-1/2}R_{\mathbf i}\|
 \le C\sqrt\ell/L . \tag{4.E}
$$
Combining (4.E) with the first bound in (4.B) yields $|\langle (1-\Pi)V_{\mathbf j},R_{\mathbf i}\rangle|\le C\ell/L^4$. Applying the second bound in (4.B) then gives
$$
 |\langle \Pi V_{\mathbf j},(K-d_{\mathbf i})\Pi V_{\mathbf i}\rangle|
 \le C\ell/L^4 . \tag{4.F}
$$

### 4.3 Matching ordered eigenvalues without a level-spacing assumption

For a fixed window $[0,B]$ of rescaled energies, consider all $0\le k\le j$ simultaneously. The uniform dimension estimate in the one-spin-flip sector gives a bound $N_*$ on the total number of candidate sums in $[0,B+3]$ for these $k$ combined. We can take $B_0=B+3$ in the product estimates. For each realization choose $B_*\in[B+1,B+2]$ at distance at least $\gamma=1/[4(N_*+1)]$ from all candidate sums in rescaled units. This separates the cutoff from the sums without imposing any condition on their mutual spacings.

For sufficiently large sizes, the interval counts give $\operatorname{rank}\Pi$ equal to the number of selected columns. Indeed, from any sequence on which equality fails, extract a subsequence along which $B_*$ and the rescaled one-spin-flip energies at every fixed index converge. The limiting cutoff is still separated from the limiting sums by at least $\gamma$. Applying the interval counts on either side of this cutoff gives a contradiction.

Form the matrix $U_*$ with columns $\Pi V_{\mathbf i}$. In this finite-dimensional comparison, $D$ denotes the diagonal matrix of the $d_{\mathbf i}$, and $G=U_*^\dagger U_*$ is the Gram matrix of the projected columns. The asymptotic inner products of the product vectors, (4.E) and the uniform dimension bound give $cI\le G\le CI$. By (4.F),
$$
 \|U_*^\dagger K U_*-GD\|\le C\ell/L^4,\qquad
 \|[G,D]\|\le 2C\ell/L^4,
$$
where the second estimate follows by subtracting the adjoint of the matrix in the first estimate from the matrix itself. The identity $G^{1/2}[G^{1/2},D]+[G^{1/2},D]G^{1/2}=[G,D]$ gives $\|[G^{1/2},D]\|\le C'\ell/L^4$. For example, in an eigenbasis of $G$, divide each entry by the sum of the two corresponding square roots and use the uniform dimension bound. Thus $V_*=U_*G^{-1/2}$ is a unitary map onto $\operatorname{ran}\Pi$ and
$$
 \|V_*^\dagger K V_*-D\|\le C''\ell/L^4 .
$$
The min–max principle for Hermitian matrices gives the error bound for each ordered eigenvalue at fixed spin-down electron number.

It remains to remove the terms containing a zero mode. Write $\epsilon_L=C''\ell/L^4$ with a common constant for all $k\le j$. Below the chosen cutoff, the exact spectrum of $\mathcal H_j$ is the multiset union of the spectra of $\mathcal P_j$ and $\mathcal H_{j-1}$. The candidate sums admit the corresponding decomposition. We have a bijection with error at most $\epsilon_L$ between the two full lists and another such bijection between the two lists to be removed. Starting at a retained exact level, follow the full bijection to a candidate level. If that level is to be removed, follow the inverse of the second bijection back to an exact level to be removed, then follow the full bijection forward again. Injectivity of both matchings prevents a path from entering a cycle. This produces a bijection between the retained lists, with each path of length at most $2N_*+1$. Matching in sorted order cannot increase the maximum distance, so the error remains $O(\ell/L^4)$.

Finally, the plane-wave upper bound $\lambda_{i,L}\le C_i/L^2$ gives a uniform upper bound on $L^2\sigma_{j,a,L}$ at every fixed $j,a$. Taking $B$ above that bound at the outset proves (4.A).

<a name="sec-5"></a>

## 5. Conclusions

Local deviations from single occupancy control the energy gained by broadening an isolated flat band. Together with the cost of double occupancy and excitation to higher bands, this gives a uniform charge gap and a neutral gap that vanishes as $L^{-2}$. The stability argument uses a connected set of orbital overlaps bounded away from zero and a positive one-particle gap. Spin-dependent perturbations and crossings between the lowest band and an upper band lie outside its scope.

For the decorated square lattice with weak finite-range disorder, a single spin flip determines the first excitation energy exactly at sufficiently large sizes. In each fixed spin-deficit sector the ordered sums of positive one-spin-flip energies reproduce the low-energy spectrum, including multiplicities, to within $O(L^{-4}\log(2L))$ at fixed rank. This is an upper bound on the error. Whether the logarithm is necessary remains open. The estimate allows smaller interaction corrections and makes no assertion about bound states on other energy scales or a finite density of spin waves.
