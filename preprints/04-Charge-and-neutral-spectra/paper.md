# The charge gap and neutral excitation spectrum of the quantum Hall ferromagnet at filling one

**Abstract.** We study the Coulomb interaction projected onto the lowest Landau level of a sphere with $m$ flux quanta and zero Zeeman splitting. At filling one, we prove that the second difference of the ground-state energy with respect to electron number at fixed flux is $g[\sqrt{\pi/8}+\sqrt{2/m}+O(m^{-3/4})]$, where $g=e^2/(\epsilon\ell_B)$. The second term is the electrostatic contribution of the uniform net charge. For an electron-number deviation $d$, removing the uniform energy $g d^2/\sqrt{2m}$ and the affine reference leaves a minimum energy per unit charge tending to $g\sqrt{\pi/32}$ for every sequence $1\le d=o(m)$. The lower bound uses integer constraints on cumulative orbital occupations and a positive resolvent representation of the Coulomb kernel. Charged spin textures give matching variational bounds. In the neutral sector we determine the spectrum with multiplicities in bounded windows of excitation energies scaled by $m/g$. At total spin deficit $r$, each limiting energy is a sum of $r$ nonconstant spherical harmonic mode energies. A compactness estimate excludes additional states concentrated near coincident spin flips. For all sufficiently large $m$, the first level above the ferromagnetic multiplet has orbital angular momentum one, multiplicity $3m$, and energy asymptotic to $g\sqrt{\pi/2}/m$.

<a name="sec-1"></a>

## 1. Introduction

At filling one, the lowest Landau level contains one electron per spatial orbital on average. At zero Zeeman splitting a slow spatial rotation of the polarization can cost very little energy. Adding or removing an electron also allows the polarization to rearrange, and the resulting charge can spread over the whole sample. How much energy must such a charged state retain when the sample grows? The same freedom to rearrange the spins raises a second question at fixed charge. Could a state with several reversed spins lie below the lowest nonuniform spin wave?

We consider a layer of zero thickness on a sphere, with the Coulomb potential evaluated at the three-dimensional chord distance. The lowest Landau level at flux $m$ contains $M=m+1$ spatial orbitals. We compare $M-1$, $M$, and $M+1$ electrons on the same sphere. This comparison removes the contribution of any chemical potential and retains the electrostatic energy of the net charge. With $g=e^2/(\epsilon\ell_B)$, the charge gap tends to $g\sqrt{\pi/8}$. At $M$ electrons the first excitation above the entire ground multiplet costs only $g\sqrt{\pi/2}/m$ to leading order.

The value of the limiting energy was anticipated in the [continuum theory of charged spin textures](https://doi.org/10.1103/PhysRevB.47.16419) and follows as an upper bound from radial trial states. For the same microscopic sphere and fixed-flux second difference, the [Physics Commons problem PC-90734](https://github.com/OpenRSI-Foundation/physics-commons/issues/5723) formulates the missing lower bound. The [first uniform bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/6490) in that discussion was improved by [Qian's two-orbital estimate](https://github.com/OpenRSI-Foundation/physics-commons/issues/6609) to $\liminf_m\Delta_m^{\rm c}/g\ge0.471486$. The latter calculation also evaluates the radial upper bound. In our notation its nonuniform part is $m C_m/(2M)$, as in (3.2). We obtain the matching leading lower bound in the entire charged space and control the error after subtracting the constant harmonic.

Both estimates start with the occupation of a normalized coherent orbital. Its deviation from one electron takes the values $-1,0,1$. We bound the second moment of the angular momentum distribution of this fluctuation. The bound ensures that the Coulomb energy controls the integral of the squared deviation. For $N$ electrons this integral is at least $|N-M|$ when the integration measure has mass $M$. In the neutral sector the same estimate controls the action of local orbital rotations. Averaging products of these rotations along great circles gives an energy lower bound proportional to the loss of total spin. This limits the number of spin sectors in a fixed window of excitation energies scaled by $m/g$.

The charged spin textures of Moon and collaborators give trial states at the energy scale predicted by the effective theory. The issue is to match that prediction when minimizing over all many-body states. Along each quantization axis we successively include orbitals in order of decreasing angular momentum projection. The cumulative excess occupation is integer valued and changes by at most one at each step. Adjacent values therefore have nonnegative product. A resolvent decomposition converts these inequalities into a lower bound with a coefficient given by a one-particle exchange integral. Evaluating the two complementary trial determinants supplies the matching upper bound and relates their energy to the angular-momentum-one spin wave.

For an electron-number deviation $d=|N-M|$ the uniform electrostatic contribution grows quadratically in $d$. It can exceed the linear energy of the defects even when their density tends to zero. We separate the constant spherical harmonic before estimating the resolvent and construct trial determinants from orthogonalized groups of orbitals. The resulting bounds give the same energy per unit charge for fixed $d$ and for every growing sequence with $d/m\to0$. For $d=1$ they also fix the first finite-size correction to the charge gap.

In the neutral sector the known single-spin-wave dispersion gives candidate energies. To count all levels on the scale $g/m$, we first express the dispersion as an average with positive weights. Products of finitely many one-wave modes then give approximate eigenstates. Completeness requires control of configurations where several coherent orbitals nearly coincide. A short-distance estimate rules out concentration there, and averaging over spherical caps gives compactness away from coincidences. Resolving the total spin removes the uniform rotation mode. The remaining levels converge, with multiplicities, to sums of mode energies $\sqrt{\pi/2}\,l(l+1)/2$ with $l\ge1$ in these rescaled units.

<a name="sec-2"></a>

## 2. The two gaps and a common density bound

The charge gap compares ground states in three particle-number sectors. The neutral gap compares levels in a single sector, with all global rotations of the ground state removed. A common estimate on the projected density controls both minimizations.

### 2.1 Hamiltonian and spectral statements

The sphere carries $m\ge1$ flux quanta and has radius $R=\sqrt{m/2}\,\ell_B$. The lowest Landau level has $M=m+1$ spatial orbitals. Each electron has two spin states, and the Zeeman energy is zero. We set $g=e^2/(\epsilon\ell_B)$, absorbing the dielectric constant and the prefactor in Coulomb's law into this definition. Unit vectors $x,y\in S^2$ specify the physical positions $Rx,Ry$. For a strictly two-dimensional electron layer, we take the Coulomb potential defined by the **three-dimensional chord distance**
$$
 V(x,y)=\frac{g\ell_B}{R|x-y|}
       =\frac{g}{\sqrt{2m}}\frac1{\sqrt{1-t}},\qquad
 t=\frac{1+x\cdot y}{2}.
$$
On the antisymmetric $N$-particle space, compress $\sum_{i<j} V(x_i,x_j)$ to the lowest Landau level by orthogonal projection. Denote the resulting Hamiltonian by $H_m(N)$ and its lowest eigenvalue by $E_m(N)$. We keep the sphere fixed as $N$ varies and introduce no particle-number-dependent background. An affine shift in $N$ cancels in the second difference $\Delta_m^{\rm c}=E_m(M+1)+E_m(M-1)-2E_m(M)$ and in every neutral excitation energy.

**Theorem 2.1 (Charge gap).** For all $m\ge1$,
$$
 \boxed{\ E_m(M+1)+E_m(M-1)-2E_m(M)
 \ \ge\ g\,\frac{M\sqrt{2/m}}{\sqrt{8m+1}}
 \ >\ \frac{g}{2}.\ } \tag{2.1}
$$
This estimate is uniform in spin and orbital angular momentum. The [lower bound from cumulative orbital occupations](#sec-3) and the [charged trial states](#sec-4) determine the limiting value
$$
 \boxed{\displaystyle\lim_{m\to\infty}\frac{E_m(M+1)+E_m(M-1)-2E_m(M)}g=\sqrt{\pi/8}.}
$$
With the uniform net charge retained, the first [finite-size correction](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md) to the dimensionless gap is $\sqrt{2/m}+O(m^{-3/4})$. We give the short proof of (2.1) first because it controls density fluctuations even when the net charge is zero.

**Theorem 2.2 (Neutral gap).** At $N=M$, the ground space consists of a single multiplet of total spin $S=M/2$. Let $\Delta_m^{\rm n}$ denote the first positive excitation energy above this multiplet. For all sufficiently large $m$,
$$
 \boxed{\ \frac{\Delta_m^{\rm n}}{g}
 =\frac{M\,\mathrm B(m+1,\tfrac12)}
             {\sqrt{2m}\,(m+2)}
 =\frac{\sqrt{\pi/2}}{m}+O(m^{-2}).\ } \tag{2.2}
$$
Here $\mathrm B$ is Euler's beta function. This level has total orbital angular momentum $1$ and total spin $M/2-1$. Its multiplicity, summed over all spin projections, is exactly $3(M-1)$. The [low-energy neutral spectrum](#sec-7) also gives the asymptotic values and multiplicities of all excitation energies for which $m(E-E_m(M))/g$ remains bounded.

[Nakajima and Aoki](https://arxiv.org/pdf/cond-mat/9408004#page=4) obtained the single-spin-wave dispersion on the sphere by angular momentum recoupling. [Wójs and Quinn](https://arxiv.org/pdf/cond-mat/0109548#page=3) studied multiple spin waves in small spherical systems. To deduce (2.2) from the one-wave dispersion, one must exclude lower or coincident levels in every other total spin sector. We first obtain a bound that does this for sufficiently large spin deficits.

### 2.2 An exact representation in terms of projected densities

All matrices below act on finite-dimensional spaces. Write $d\sigma=d\Omega/(4\pi)$ for the uniform probability measure on the sphere and set $d\mu=M\,d\sigma$. The orbital space is $\mathcal K_m=\operatorname{Sym}^m\mathbb C^2$, with angular momentum $j=m/2$. For $x\in S^2$, choose a unit spinor $z_x$ satisfying $z_x z_x^\dagger=(I+x\cdot\boldsymbol\sigma)/2$ and set $u_x=z_x^{\otimes m}$ and $P_x=|u_x\rangle\langle u_x|$. The spinor phase cancels in the projection. Then
$$
 \int P_x\,d\mu(x)=I,\qquad
 \operatorname{tr}(P_xP_y)=|\langle u_x,u_y\rangle|^2=t^m.
 \tag{2.3}
$$
The first identity follows from rotation invariance, irreducibility, and evaluation of the trace. The second follows from the inner product of the two spinors. In the homogeneous polynomial representation of the spherical lowest Landau level, the compression of multiplication by $a(x)$ is $\int a(x)P_x\,d\mu(x)$. Indeed, the orbital functions with respect to $d\mu$ are $\phi_l(x)=\langle u_x|l\rangle=\sqrt{\binom m l}\,\bar z_0^{m-l}\bar z_1^l$, so the matrix elements of the compression are $\int \bar\phi_i a\phi_j\,d\mu$. Reversing the magnetic field amounts to complex conjugation throughout and leaves the spectrum unchanged.

Let $\rho_x=\mathrm d\Gamma(P_x\otimes I_{\rm spin})$ be the sum of the occupation numbers for both spins in this normalized orbital, and set $D_x=\rho_x-1$. Observe that
$$
 \int D_x\,d\mu(x)=(N-M)I,\qquad
 \operatorname{spec}D_x\ \subseteq\{-1,0,1\}. \tag{2.4}
$$
For ease of comparison we divide energies by $g$. Set
$$
 v=V/g,\quad
 a_0=\int v(x,y)d\mu(y)=M\sqrt{2/m},\qquad
 c_0=\int v(x,y)t^m d\mu(y)
     =\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
Here $t$ has the uniform distribution under $d\sigma(y)$ on the interval $[0,1]$. We have the exact identity
$$
 \frac{H_m(N)}g=\mathcal K(N)+a_0(N-M/2)I-\frac{c_0}2 N I,\qquad
 \mathcal K(N)=\frac12\int\!\!\int
                 v(x,y)D_xD_y\,d\mu(x)d\mu(y).
 \tag{2.5}
$$
To prove it, split $\rho_x\rho_y$ into terms acting on distinct particles and terms acting on the same particle. Integrating the first sum and dividing by 2 gives precisely the two-body interaction. The second sum involves $\int\!\!\int v P_xP_y$, which commutes with all rotations and equals $c_0 I$ by evaluation of its trace. Substituting $\rho_x=D_x+1$ gives the identity. By symmetry of the kernel, (2.5) requires neither commutativity of projected densities at distinct points nor a separate normal-ordering prescription.

### 2.3 A local moment bound for the charge gap

For any unit vector $\psi$, set $F(x)=D_x\psi$, decompose it into spherical harmonics of degree $\ell$, and write
$$
 S_\ell=\|\Pi_\ell F\|_{L^2(d\mu)}^2,\qquad
 S=\sum_{\ell=0}^m S_\ell=\int\|D_x\psi\|^2 d\mu(x).
$$
Since $P_x$ is a polynomial in $x$ of degree at most $m$, all components of degree greater than $m$ vanish. Applying the spherical harmonic addition theorem to the Coulomb kernel gives
$$
 2\langle\psi,\mathcal K(N)\psi\rangle
 =M\sqrt{2/m}\sum_{\ell=0}^m\frac{S_\ell}{2\ell+1} . \tag{2.6}
$$
One can first use $\sum_{\ell\ge0}r^\ell P_\ell^{\rm Leg}(x\cdot y)=(1-2r x\cdot y+r^2)^{-1/2}$ for $r<1$ and then let $r\uparrow1$. For $r\ge1/2$, a constant times $|x-y|^{-1}$ dominates the right-hand side, justifying passage to the limit. In particular, $\mathcal K(N)\ge0$.

High angular momenta carry little weight in (2.6). Using only $\ell\le m$ would give a lower bound that vanishes as $m$ grows. The key observation is that density fluctuations cannot concentrate at such high angular momenta.

**Lemma.** For every electron number and every state,
$$
 \sum_\ell\ell(\ell+1)S_\ell\le2m S . \tag{2.7}
$$

**Proof.** Let $P_{x,1}$ project onto the orbital whose angular momentum component along $x$ is $j-1$, whereas $P_x$ corresponds to component $j$. Take the Laplacian $\Delta$ on the unit sphere with eigenvalues $-\ell(\ell+1)$ on spherical harmonics. We have the exact identity
$$
 \Delta P_x=m(P_{x,1}-P_x).
$$
It suffices to check this at the north pole. The sum of the second derivatives along two orthogonal great circles is
$-[J_1,[J_1,P_x]]-[J_2,[J_2,P_x]]$.
The identity now follows from $J_-|j,j\rangle=\sqrt m\,|j,j-1\rangle$. Set $D_{x,1}=\mathrm d\Gamma(P_{x,1}\otimes I_{\rm spin})-1$. Orthogonality of the two orbitals implies that $D_{x,1}$ and $D_x$ commute. Both take values in $\{-1,0,1\}$, so
$$
 -D_x^2\le D_xD_{x,1}\le D_x^2 .
$$
Taking the inner product of $-\Delta F(x)=m(D_x-D_{x,1})\psi$ with $F(x)$ and integrating gives (2.7). ∎

The function $(1+4s)^{-1/2}$ is convex and decreasing on $s\ge0$. For $S>0$, Jensen's inequality with probabilities $S_\ell/S$ and the bound (2.7) give
$$
 \boxed{\quad
 2\langle\psi,\mathcal K(N)\psi\rangle
 \ge \frac{M\sqrt{2/m}}{\sqrt{8m+1}}\,S
 \ge \frac12 S .\quad} \tag{2.8}
$$
This is immediate for $S=0$ as well. The comparison of quadratic forms holds for all particle numbers and spins.

From $D_x^2\ge\pm D_x$ and (2.4) we obtain $S\ge |N-M|$. When $N=M$ and all orbitals of one spin component are filled, every $D_x$ annihilates the state, so $\min\mathcal K(M)=0$. Hence (2.5) and (2.8) also yield the more general inequality
$$
 \frac{E_m(M+d)-E_m(M)}g
 \ \ge\ (a_0-c_0/2)d+\frac{M\sqrt{2/m}}{2\sqrt{8m+1}}|d|,
 \qquad -M\le d\le M. \tag{2.9}
$$
Adding the bounds for $d=\pm1$ cancels the linear terms and proves the lower bound in Theorem 2.1. The derivation makes no assumption that a charge defect arises from the removal of a localized electron. The integer occupation constraint in (2.4) holds even when the charge spreads over the entire sphere.

### 2.4 A global comparison in the neutral sector

At $N=M$ the bound $S\ge |N-M|$ gives no information. To relate the fluctuation $S$ to total spin we compare local densities with arbitrary orbital rotations. Use the filled band of one spin component as the reference state and perform a particle–hole transformation on that component. If the other component has $k$ electrons, the reference component has $k$ holes. The corresponding space is $\bigwedge^k\mathcal K_m\otimes\overline{\bigwedge^k\mathcal K_m}$, which we may also view as the space of matrices on $\bigwedge^k\mathcal K_m$. For a one-particle matrix $A$, define
$$
 T(A)=\mathrm d\Gamma_a(A)-\mathrm d\Gamma_b(A^{\mathsf T}).
$$
Here $a,b$ denote electrons and holes, respectively. The transpose in the hole term gives $D_x=T(P_x)$. On the matrix space this action is the commutator with $\mathrm d\Gamma(A)$. Moreover,
$$
 [T(A),T(B)]=T([A,B]),\qquad \|T(A)\|\le2\|A\|_1 ,
$$
where $\|\cdot\|_1$ is the trace norm. The second bound follows from the singular value decomposition and the norm bounds for fermionic operators.

Write $b(x)=\|T(P_x)\psi\|$ and $E_{xy}=|u_x\rangle\langle u_y|$. We will prove that
$$
 \int\!\!\int\|T(E_{xy})\psi\|^2\,d\mu(x)d\mu(y)
       \le C M m\, S . \tag{2.10}
$$
This estimate holds simultaneously for all $k$. The phases of the coherent states are arbitrary, since changing them leaves the norm on the left unchanged.

#### 2.4.1 Short-range rotations

Let $\rho(x,y)$ be the angle between two points on the unit sphere. If $\rho(y,z)\le A/\sqrt m$ with $A$ fixed and $m$ sufficiently large, then $|\langle u_y,u_z\rangle|=\cos^m(\rho(y,z)/2)\ge c_A>0$. Choose phases so that this inner product is a positive real number $a$. The identities
$$
 [P_y,P_z]=a(E_{yz}-E_{zy}),\qquad
 [P_y,[P_y,P_z]]=a(E_{yz}+E_{zy})-2a^2P_y,
$$
together with the commutator property and $\|T(P_y)\|,\|T(P_z)\|\le2$ give
$$
 \|T(E_{yz})\psi\|+\|T(E_{zy})\psi\|\le C_A(b(y)+b(z)).
$$
Set $w=(u_y+u_z)/\sqrt{2+2a}$. The reflection $S_w=I-2|w\rangle\langle w|$ sends $u_y$ to $-u_z$. Its many-body implementation $U=\exp(i\pi T(|w\rangle\langle w|))$ satisfies
$$
 \|(U-I)\psi\|+\|(U^\dagger-I)\psi\|
     \le C_A(b(y)+b(z)).
$$
Moreover, $UT(E_{xy})U^\dagger=T(S_wE_{xy}S_w)$, where the matrix in parentheses is $-E_{xz}$ plus a linear combination of $E_{yz},P_z$ with bounded coefficients. Thus
$$
 \|T(E_{xz})\psi\|\le\|T(E_{xy})\psi\|+C_A(b(y)+b(z)). \tag{2.11}
$$
The accumulated error carries over with coefficient 1. A smooth global choice of phases for the one-particle coherent states need not exist. Equation (2.11) uses only the relative phase of two states and estimates a phase-independent norm.

#### 2.4.2 Averaging along great circles

Fix the angle $\rho$ and divide the shorter arc on a reference great circle into $n=\max(1,\lceil\sqrt m\,\rho\rceil)$ equal segments. Apply a single Haar-distributed rotation in three dimensions to the entire path. Each subdivision point has marginal distribution $d\sigma$. The step length is at most $1/\sqrt m$, so the overlap bound above holds with a uniform constant for all $m\ge1$. Iterating (2.11), squaring, and applying Cauchy–Schwarz gives
$$
 \mathbb E_{\rho}\|T(E_{xy})\psi\|^2
  \le C(1+m\rho^2)\frac{S}{M}. \tag{2.12}
$$
Here $\mathbb E_\rho$ denotes the average over this rotation. Taking $\rho$ with density $\sin\rho/2$ gives two independent uniform points. Restoring the factor $M^2$ yields (2.10). For every $a>0$, (2.12) also gives
$$
 \int\!\!\int e^{-am\rho(x,y)^2}\|T(E_{xy})\psi\|^2\,d\mu(x)d\mu(y)
 \le C_a S . \tag{2.13}
$$
Indeed, $\int_0^\pi (1+m\rho^2)e^{-am\rho^2}\sin\rho\,d\rho\le C_a/m$. The local weight eliminates the loss of a factor $M m$.

### 2.5 A uniform lower bound for all spins

By (2.3), the left-hand side of (2.10) equals $\langle\psi,\mathcal C\psi\rangle$, where in any orthonormal orbital basis
$$
 \mathcal C=\sum_{i,j=1}^M
        (a_i^\dagger a_j-b_j^\dagger b_i)^\dagger
        (a_i^\dagger a_j-b_j^\dagger b_i).
$$
Here $b_i$ denotes a hole operator, distinct from the function $b(x)$ above. Under the particle–hole transformation the original spin-flip operators become $J^+_{\rm s}=\sum_i a_i^\dagger b_i^\dagger$ and its adjoint. Expanding the square and using the anticommutation relations on the space of $k$ electrons and $k$ holes gives
$$
 \mathcal C=2k(M+1-k)-2J^+_{\rm s}J^-_{\rm s}.
$$
Take the spin projection $J_{\rm s}^z=k-M/2$. Here $k$ counts up spins. A global spin rotation interchanges the two orientations, so the estimate also applies when $k$ counts down spins as in Sec. 7. For total spin $S_{\rm tot}=M/2-r$, the spin ladder formulas give
$$
 \mathcal C=2r(M+1-r),\qquad 0\le r\le \min(k,M-k).
$$
Combining this with (2.8) and (2.10) yields the rigorous bound on the full space
$$
 \left.\mathcal K(M)\right|_{S_{\rm tot}=M/2-r}\ge c\,r/m . \tag{2.14}
$$

The lowest-weight space of maximal spin consists of a single Slater determinant with one spin component completely filled. By the spin-rotation symmetry of the original model, every state in the $M+1$-dimensional multiplet it generates is a ground state. Equation (2.14) rules out all other zero modes. In any fixed bounded spectral window of $m\mathcal K(M)$, only finitely many values of $r$ require further analysis.

It remains to compare these finitely many sectors. The [single-spin-wave formula](#sec-6) gives (2.2) at $r=1$ and orbital angular momentum one. The [count of all low-energy modes](#sec-7) will show that for each fixed $r\ge2$ the minimum of $m\mathcal K(M)$ tends to $r\sqrt{\pi/2}$. Together with (2.14) this isolates the first level for all sufficiently large $m$. Its orbital multiplicity is 3 and its spin multiplicity is $M-1$.

The [finite-sphere checks](../../supplementary/Quantum-Hall-ferromagnets/checks/README.md) reconstruct the Hamiltonian from the three-dimensional chord-distance potential. They test the normalization and the level ordering at small sizes. They do not provide a uniform size threshold for Theorem 2.2.

We turn first to the charged sectors. The local moment bound measures the size of a density fluctuation, but it does not fix its distribution among angular momenta. Resolving successive orbitals along each axis supplies the missing information.

<a name="sec-3"></a>

## 3. A lower bound on the charge gap from cumulative occupations

The [projected density representation](#sec-2) isolates the positive operator $\mathcal K(N)$ after an affine shift in $N$. We now bound it in terms of the exchange integral, denoted in what follows by
$$
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$

**Charge bound.** For every $m\ge1$ and every $0\le N\le2M$, the following operator inequality holds.
$$
 \boxed{\qquad \mathcal K(N)\ \ge\ \frac{C_m}{4}|N-M|\,I .\qquad} \tag{3.1}
$$
Adding the bounds for $M-1$ and $M+1$ gives the lower estimate below. The [charged trial states](#sec-4) constructed in the next section give the upper estimate.
$$
 \frac{C_m}2\le\frac{\Delta_m^{\rm c}}g
     \le\frac m{2M} C_m+\sqrt{\frac2m},
 \qquad
 \boxed{\ \lim_{m\to\infty}\frac{\Delta_m^{\rm c}}g
                  =\sqrt{\frac{\pi}{8}}\ }. \tag{3.2}
$$
All energies here refer to the same flux and radius. Subtracting the electrostatic energy of the uniform net charge changes the second difference by $g\sqrt{2/m}$ and leaves the limit unchanged.

The lower estimate applies to all many-body states, irrespective of their spin or their contact interaction energy. The proof uses a sequence of commuting partial occupation sums for each fixed axis. Their adjacent products enter with a definite sign when the Coulomb kernel is resolved into a positive integral of inverse operators.

### 3.1 Cumulative charge along a quantization axis

The one-particle space carries the irreducible representation of angular momentum $j=m/2$. For a unit vector $x\in S^2$, let $P_i(x)$ be the rank-one spectral projection of $x\cdot\mathbf J$ at eigenvalue $j-i$, with $0\le i\le m$. Thus $P_0(x)=P_x$ is the coherent-state projection. These projections are mutually orthogonal for a fixed direction. Set
$$
 Q_i(x)=\sum_{a=0}^i P_a(x),\qquad
 Z_i(x)=\mathrm d\Gamma(Q_i(x)\otimes I_{\rm spin})-(i+1)I .
$$
We adopt the convention $Q_{-1}=0,\ Z_{-1}=0$. Then $Q_m=I,\ Z_m=(N-M)I$ and $Z_0=D_x$.

Let $\psi$ be any normalized $N$-electron state and set $F_i(x)=Z_i(x)\psi$. Use the inner product with measure $d\mu=M d\Omega/(4\pi)$ for vector-valued functions, and write $d=N-M$. For each $i$ we have
$$
 \|F_i\|^2\ge(i+1)|d|,\qquad
 \langle F_i,F_{i+1}\rangle\ge0 \quad (i<m). \tag{3.3}
$$
The first bound follows because $Z_i$ has integer eigenvalues, so $Z_i^2\ge\pm Z_i$. Rotation invariance gives $\int Q_i\,d\mu=(i+1)I$ and hence $\int Z_i\,d\mu=(i+1)dI$. For the second bound, at each fixed $x$ the operators $Z_i,Z_{i+1}$ commute, and each pair of joint eigenvalues consists of two integers differing by at most 1. One cannot be positive and the other negative. It is essential here to count both spin states of the newly added orbital before subtracting 1.

Set $X=-\Delta_{S^2}/m$ and write
$$
 c_i=\frac{(i+1)(m-i)}{m},\qquad 0\le i<m .
$$
Here the $c_i$ are recurrence coefficients, so $c_0=1$. The symbol $C_m$ distinguishes the exchange integral from this coefficient. Differentiation on the sphere gives the exact three-term recurrences
$$
 X Q_i=c_i(2Q_i-Q_{i-1}-Q_{i+1}),\qquad
 X F_i=c_i(2F_i-F_{i-1}-F_{i+1}). \tag{3.4}
$$
It suffices to compute at the north pole. For each $P_a$, apply $\sum_{\alpha=1}^3[J_\alpha,[J_\alpha,\cdot]]$ and divide by $m$. The angular momentum ladder coefficients give exactly $c_{a-1}(P_a-P_{a-1})+c_a(P_a-P_{a+1})$, with missing terms taken to be zero. Summation over $a$ gives the first identity. The constant terms in the second identity have zero second difference.

### 3.2 A positive decomposition for each resolvent

Fix $s>0$. Set $v_{-1}=1,\ v_m=0$ and determine the remaining real values by the boundary value problem
$$
 v_{i-1}+v_{i+1}=(2+s/c_i)v_i,\qquad 0\le i<m \tag{3.5}
$$
The coefficient matrix is strictly positive definite, so the solution is unique. The discrete minimum principle gives $v_i>0$ at interior points. By (3.5) the sequence is strictly convex, and it decreases since it vanishes at the right endpoint. Comparison with the chord joining the points at $i$ and $m$ gives
$$
 0\le\frac{v_{i+1}}{v_i}\le\frac{m-i-1}{m-i}.
$$
Thus, setting $a_i=v_i^2/c_i$ for $0\le i<m$ and $a_m=0$, we have $a_i\ge a_{i+1}$. Indeed, for $i\le m-2$ the ratio satisfies
$$
 \frac{a_{i+1}}{a_i}\le\frac{i+1}{i+2}\frac{m-i-1}{m-i}<1 .
$$

Set $W_i=v_iF_{i+1}-v_{i+1}F_i$, including $W_{-1}=F_0$ and $W_{m-1}=v_{m-1}F_m$. Combining (3.4) and (3.5) gives
$$
 W_{i-1}-W_i=(X+s)\frac{v_i}{c_i}F_i .
$$
Write $\|W\|_s^2=\langle W,(X+s)^{-1}W\rangle$. Take the real part of the inner product of this identity with $(X+s)^{-1}(W_{i-1}+W_i)$ and sum over $i$. The differences of squares on the left telescope. Collecting adjacent cross terms on the right gives
$$
\begin{aligned}
 \langle F_0,(X+s)^{-1}F_0\rangle
 ={}&\|W_{m-1}\|_s^2
   +\sum_{i=0}^{m-1}\frac{v_i(v_{i-1}-v_{i+1})}{c_i}\|F_i\|^2\\
 &+\sum_{i=0}^{m-1}(a_i-a_{i+1})\operatorname{Re}\langle F_i,F_{i+1}\rangle .
\end{aligned}\tag{3.6}
$$
All terms are nonnegative. Using (3.3) and $(i+1)/c_i=m/(m-i)\ge1$, we obtain
$$
 \boxed{\quad \langle F_0,(X+s)^{-1}F_0\rangle
 \ \ge\ |d|\sum_{i=0}^{m-1} v_i(v_{i-1}-v_{i+1})
 \ =\ |d|\,v_0(s).\quad} \tag{3.7}
$$
The last equality uses only the two boundary values.

### 3.3 Reduction to a one-particle integral

For **functions taking values in one-particle matrices**, we now use the probability measure $d\sigma=d\mu/M$ and the Hilbert–Schmidt inner product, denoting the resulting inner product by $(\ ,\ )_{\rm sp}$. We retain $d\mu$ on the many-body side. Taking traces of products of nested projections gives
$$
 (Q_i,Q_j)_{\rm sp}=1+\min(i,j),\qquad
 (Q_i,XQ_j)_{\rm sp}=c_j\delta_{ij}\qquad (0\le i,j<m).
$$
The second identity follows by taking differences in the first according to (3.4). Thus the vectors $e_i=X^{1/2}Q_i/\sqrt{c_i}$, $0\le i<m$, are orthonormal. Since $Q_m=I$ is constant, $X^{1/2}Q_m=0$. By (3.4), the span of these $m$ vectors is invariant under $X$. In this basis $X$ is represented by the Jacobi matrix
$$
 J_{ii}=2c_i,\qquad J_{i,i+1}=J_{i+1,i}=-\sqrt{c_i c_{i+1}} .
$$
Set $h_i=v_i/\sqrt{c_i}$. Multiplying (3.5) by $\sqrt{c_i}$ and using $c_0=1$ gives $(J+sI)h=(1,0,\ldots,0)^{\mathsf T}$. Hence
$$
 v_0(s)=(P_0,X(X+s)^{-1}P_0)_{\rm sp}. \tag{3.8}
$$
This identity holds without taking any large-system limit.

Consequently, for every function of the form
$$
 f(q)=a+\int_0^\infty\frac{d\lambda(s)}{q+s},
 \qquad a\ge0,\quad d\lambda\ge0,\quad f(0)<\infty
$$
equations (3.3), (3.7), and (3.8), together with $(P_0,XP_0)_{\rm sp}=1$, give
$$
 \boxed{\quad \langle F_0,f(X)F_0\rangle
     \ \ge\ |d|\,(P_0,X f(X)P_0)_{\rm sp}.\quad} \tag{3.9}
$$
The integral is with respect to a positive measure, and each spectral expansion involves at most $m+1$ distinct angular momenta.

### 3.4 Evaluation of the Coulomb coefficient

[The harmonic expansion of the density form](#sec-2) gives the multiplier
$$
 f_m(X)=\frac{M}{\sqrt2\,m}
     \left(X+\frac1{4m}\right)^{-1/2}.
$$
Its value on spherical harmonics of degree $\ell$ is $M\sqrt{2/m}/(2\ell+1)$. Thus the left-hand side of (3.9) is $2\langle\psi,\mathcal K(N)\psi\rangle$. The identity $z^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(z+t)^{-1}dt$ shows that the multiplier satisfies the hypotheses of (3.9).

To evaluate the right-hand side, observe that $XP_0=P_0-P_1$. The integral kernel of $f_m(X)$ with respect to $d\mu(y)$ is precisely $v(x,y)=V(x,y)/g$. Fix $x$ and set $t=(1+x\cdot y)/2$. With $x$ as the north pole, the expansion of $u_y$ in the corresponding basis gives
$$
 \operatorname{tr}P_0(x)P_0(y)=t^m,\qquad
 \operatorname{tr}P_1(x)P_0(y)=m(1-t)t^{m-1}.
$$
Hence
$$
 \begin{aligned}
 (P_0,X f_m(X)P_0)_{\rm sp}
 &=\frac M{\sqrt{2m}}
  \int_0^1\frac{t^m-m(1-t)t^{m-1}}{\sqrt{1-t}}\,dt\\
 &=\frac M{\sqrt{2m}}\left[
    \mathrm B(m+1,\tfrac12)-m\mathrm B(m,\tfrac32)\right]
 =\frac{C_m}2.
 \end{aligned}
$$
Substitution in (3.9) proves (3.1). The operator $\mathcal K(M)$ annihilates the fully polarized state. At $M\pm1$ the two affine shifts cancel against twice the shift at $M$, so the sum of the two lower bounds gives the left side of (3.2). ∎

### 3.5 From the lower bound to the limiting gap

Log-convexity of the gamma function gives $C_m/2\ge\sqrt{\pi/8}\sqrt{(m+1)/m}$. Thus the lower bound exceeds $\sqrt{\pi/8}$ at every finite flux. Since $C_m\to\sqrt{\pi/2}$, it remains to produce states whose combined excitation energy approaches this bound. This will establish $\sqrt{\pi/8}$ as the best uniform constant with the net-charge term retained. The [sharper electrostatic estimate](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md) requires separating the constant harmonic, a step we carry out below for arbitrary dilute charges.

<a name="sec-4"></a>

## 4. A matching upper bound from radial spin textures

To match the occupation bound, we fill complementary subspaces of the one-electron Hilbert space. One determinant has $M-1$ electrons and its particle–hole conjugate has $M+1$. Under the [fixed-flux convention](../../supplementary/Quantum-Hall-ferromagnets/选题.md), with no particle-number-dependent background, their variational bound reads

$$
\begin{aligned}
\Delta_m^{\rm c}
&=E_m(M+1)+E_m(M-1)-2E_m(M)\\
&\le U_m
=g\sqrt{\frac{2}{m}}
+g\sqrt{\frac{\pi}{8}}\,
\frac{\sqrt m\,\Gamma(m+1)}{\Gamma(m+3/2)} .
\end{aligned}
\tag{4.1}
$$

The first term is the energy of the uniform net charges. The second tends to $g\sqrt{\pi/8}$, the energy of two infinitely large skyrmions in the effective theory. To identify the origin of both terms, we evaluate the determinants directly in the lowest Landau level.

### 4.1 Separation of the uniform charge

For this kernel calculation we write $d\mu=d\Omega/(4\pi)$ for the probability measure, previously denoted by $d\sigma$. Thus each normalized orbital function acquires a factor $\sqrt M$. In this section $(u_x,v_x)^{\mathsf T}=\overline{z_x}$ in the convention of Sec. 2.2. Thus $u_x$ here is the first scalar coordinate of the conjugate spinor, while in Sec. 2 it denotes a coherent orbital. Set

$$
b(x,y)=u_x\bar u_y+v_x\bar v_y,\qquad
t=|b(x,y)|^2=\cos^2(\theta_{xy}/2).
$$

For fixed $x$, the variable $t$ is uniform on $[0,1]$. Writing $a=g\ell_B/R=g\sqrt{2/m}$, we have $V(t)=a/(2\sqrt{1-t})$. The homogeneous polynomials of degree $m$ form a space $\mathcal H_m$ with orthonormal basis $\phi_k(x)=\sqrt{M\binom{m}{k}}\,u_x^{m-k}v_x^k$, $0\le k\le m$. Hence the orbital projection kernel is $K_m(x,y)=M b(x,y)^m$. Changing the local phase of the spinor changes only the phases at the two ends of the kernel and leaves the energies below unchanged.

We separate the constant harmonic in the density representation to keep track of the electrostatic energy in (4.1). With respect to $d\mu$, choose an orthonormal basis of real spherical harmonics $Y_{\ell r}$ with $Y_{00}=1$. Let $A_{\ell r}$ be the matrix of multiplication by $Y_{\ell r}$ compressed to $\mathcal H_m$, and let $D(A)=d\Gamma(A\otimes I_2)$ be the corresponding many-body density operator. At degree $\ell$, the integral operator with the chord-distance Coulomb kernel has eigenvalue $c_\ell=a/(2\ell+1)$. This follows by expanding $a(1-2s\cos\theta+s^2)^{-1/2}$ with the Legendre generating function and taking $s\uparrow1$. For $s\ge1/2$ the kernel is bounded by $\sqrt{2}\,V$. Since $\bar\phi_k\phi_{k'}$ has spherical harmonic degree at most $m$, only finitely many terms survive projection.

Subtracting the terms in the density square that come from the same electron gives

$$
\begin{aligned}
H_m\big|_N&=\frac{aN^2-\kappa_m N}{2}+W_m,\\
W_m&=\frac12\sum_{\ell=1}^{m} c_\ell\sum_r D(A_{\ell r})^2\ \ge 0,\\
\kappa_m I_M&=\sum_{\ell=0}^{m} c_\ell\sum_r A_{\ell r}^2,\qquad
\kappa_m=M\int_0^1 V(t)t^m\,dt .
\end{aligned}
\tag{4.2}
$$

In these units $\kappa_m=gC_m$, and $W_m$ has units of energy. The matrix in the last line is scalar by orbital rotation invariance. Taking the trace and using $|K_m(x,y)|^2=M^2 t^m$ gives the integral. The ferromagnetic state $F$ with one spin component completely filled satisfies $D(A)F=(\operatorname{tr}A)F$. For $\ell>0$ all $A_{\ell r}$ are traceless, so $W_m F=0$. At $N=M$ the constant term in (4.2) therefore equals $E_m(M)$.

In a fixed orthonormal basis the antiunitary particle–hole transformation replaces each annihilation operator by its creation operator. For Hermitian $A$ it takes $D(A)$ to $2\operatorname{tr}A-D(A)$, hence preserves $W_m$ and interchanges the $M-1$ and $M+1$ sectors. In particular,

$$
\Delta_m^{\rm c}=a+2\min\operatorname{spec}\!\left(W_m\big|_{M-1}\right).
\tag{4.3}
$$

This also explains why the second difference retains $a$ even when both charged states have uniform density. On its own, (4.3) yields only a lower bound that vanishes as the radius grows.

### 4.2 Two complementary occupied subspaces

[Equations (126)–(128) of Moon et al.](https://arxiv.org/pdf/cond-mat/9407031#page=29) already give the many-body wave functions of this pair of radial textures on the sphere. [Equations (104)–(106) of the same paper](https://arxiv.org/pdf/cond-mat/9407031#page=25) use effective theory to discuss the energy of a single large texture and the energy reference for adding and removing electrons. [Appendix A of Fertig et al.](https://arxiv.org/pdf/cond-mat/9612210#page=20) describes the two corresponding angular momentum multiplets. Its [final paragraph](https://arxiv.org/pdf/cond-mat/9612210#page=21) points out that subtracting the spherical Hartree self-energy of a single net charge can improve convergence. Here each net charge contributes $a/2$. The trial states and the limiting constant are known. We keep both self-energies in computing the finite-size second difference.

Let $j=m/2$, let $\mathbf L$ be the orbital angular momentum on $\mathcal H_m$, and let $\boldsymbol\sigma$ denote the spin Pauli matrices. Under simultaneous orbital and spin rotations the one-electron space decomposes into two irreducible components of angular momenta $j-1/2$ and $j+1/2$. The corresponding orthogonal projections are

$$
P_-=\frac{jI-\mathbf L\cdot\boldsymbol\sigma}{M},\qquad
P_+=I-P_- .
\tag{4.4}
$$

Indeed, $\mathbf L\cdot\boldsymbol\sigma$ has eigenvalues $-(j+1)$ and $j$ on the two components, respectively. Let $\Psi_\pm$ denote the Slater determinants that fill the respective components, with particle numbers $M\pm1$. They are particle–hole conjugates. Both determinants are invariant under simultaneous orbital and spin rotations, and no further projection onto a fixed total spin is needed.

To compute the kernel of $P_-$, set $\chi(x)=(v_x,-u_x)^{\mathsf T}$. The map

$$
\mathcal H_{m-1}\longrightarrow\mathcal H_m\otimes\mathbb C^2,\qquad
f(x)\longmapsto\chi(x)f(x)
$$

is an isometry because $\chi^\dagger\chi=1$. Using $L_+=u\partial_v$, $L_-=v\partial_u$, and $L_z=(u\partial_u-v\partial_v)/2$, one verifies directly that $(\mathbf L+\boldsymbol\sigma/2)\chi=0$. Thus the image is exactly the component of dimension $m$ in (4.4). It follows that

$$
\begin{aligned}
P_-(x,y)&=m b(x,y)^{m-1}\chi(x)\chi(y)^\dagger,\\
P_+(x,y)&=M b(x,y)^m I_2-P_-(x,y).
\end{aligned}
\tag{4.5}
$$

The degree $m-1$ enters only in the construction of the orbitals. After multiplication by $\chi$, every term is a lowest-Landau-level wave function of degree $m$. With one electron missing, the local spin aligns with the direction selected by $\chi(x)$, while the total density equals $m$ everywhere. The missing unit of charge is distributed uniformly over the entire sphere.

### 4.3 Coulomb integrals

For a determinant with occupied-space projection $P$, set $n_P(x)=\operatorname{tr}_{s}P(x,x)$ and $X_P(x,y)=\operatorname{tr}_{s}[P(x,y)P(y,x)]$, where the trace runs only over spin indices. Antisymmetry gives the exact expectation value

$$
\mathcal E(P)=\frac12\iint V(t)
\left[n_P(x)n_P(y)-X_P(x,y)\right]d\mu(x)d\mu(y).
$$

Since $\chi(y)^\dagger\chi(x)=b(x,y)$, we have $\operatorname{tr}_s P_-(x,y)=m b(x,y)^m$. Applying this identity to the cross terms for $P_+$ gives the following quantities for the three states.

| Occupied subspace | $n_P$ | $X_P$ |
| --- | ---: | ---: |
| Ferromagnetic state $F$ | $M$ | $M^2t^m$ |
| $\Psi_-$ | $m$ | $m^2t^{m-1}$ |
| $\Psi_+$ | $m+2$ | $m^2t^{m-1}+2Mt^m$ |

Since $F$ attains the ground-state energy, the variational principle gives

$$
\begin{aligned}
\Delta_m^{\rm c}
&\le \mathcal E(P_+)+\mathcal E(P_-)-2E_m(M)\\
&=\int_0^1 V(t)\,[1+mM t^m-m^2 t^{m-1}]\,dt\\
&=a+\frac{a}{2}\left[mM\,B(m+1,\tfrac12)-m^2B(m,\tfrac12)\right]\\
&=a+\frac{am}{4}\,B(m+1,\tfrac12)
=a+\frac{m}{2M}\,\kappa_m=U_m .
\end{aligned}
\tag{4.6}
$$

The last step uses $B(m+1,1/2)=2m B(m,1/2)/(2m+1)$. Expressing the beta function in terms of gamma functions gives (4.1). Stirling's expansion yields

$$
\frac{U_m}{g}=\sqrt{\frac{2}{m}}+
\sqrt{\frac{\pi}{8}}
\left(1-\frac{3}{8m}+\frac{25}{128m^2}+O(m^{-3})\right).
\tag{4.7}
$$

We can also bound the error directly for every $m$. Applying log-convexity of the gamma function to the endpoint pairs $(m,m+1)$ and $(m+1/2,m+3/2)$ gives

$$
\frac{m}{m+1/2}
\ \le\ \frac{\sqrt m\,\Gamma(m+1)}{\Gamma(m+3/2)}
\ \le\ \sqrt{\frac m{m+1/2}}<1.
$$

After subtraction of $a$, the trial energy therefore differs from its limit by at most $g\sqrt{\pi/8}/(2m+1)$. Together with the lower bound $C_m/2$ for $\Delta_m^{\rm c}/g$, this proves the charge-gap limit. The error just obtained refers to the trial energy. It does not imply that either determinant minimizes the energy at finite $m$ or that charged ground states converge in norm to a specific texture.

### 4.4 Relation to the spin wave of orbital angular momentum one

Equation (4.4) also yields a finite-size identity relating two energies. Let $\varepsilon_{m,1}$ be the excitation energy of a single spin wave of orbital angular momentum one above the ferromagnetic state. For an orbital matrix $T$, the single-spin-flip state

$$
|T\rangle=\sum_{p,q}T_{pq}c^\dagger_{p\downarrow}c_{q\uparrow}F
$$

has squared norm $\|T\|_{\rm HS}^2=\operatorname{tr}(T^\dagger T)$. If $\operatorname{tr}A=0$, then $D(A)|T\rangle=|[A,T]\rangle$. Under rotations the matrix space contains each angular momentum $0,1,\ldots,m$ once. The three $L_i$ span the unique angular-momentum-one component. By (4.2), summing the energy numerators and the squared norms separately over these three states gives

$$
2M j(j+1)\,\varepsilon_{m,1}
=\sum_{\ell>0,r} c_\ell\sum_{i=1}^3
\|[A_{\ell r},L_i]\|_{\rm HS}^2 .
$$

On the other hand, $\langle D(A)\rangle_{\Psi_-}=0$ for all traceless $A$, since $\operatorname{tr}_s P_-=(m/M)I_M$. For Hermitian $A$ the variance of $D(A)$ in the determinant is

$$
\begin{aligned}
\operatorname{tr}\left[P_-(A\otimes I_2)P_+(A\otimes I_2)\right]
&=\tfrac12\|[A\otimes I_2,P_-]\|_{\rm HS}^2\\
&=\frac{1}{M^2}\sum_{i=1}^3\|[A,L_i]\|_{\rm HS}^2 .
\end{aligned}
$$

Substituting into (4.2) and using $U_m-a=2\langle W_m\rangle_{\Psi_-}$ gives

$$
\boxed{U_m-a=\frac{m(m+2)}{2M}\,\varepsilon_{m,1}},
\qquad
\varepsilon_{m,1}=\frac{\kappa_m}{m+2}.
\tag{4.8}
$$

The first identity uses only the rotationally invariant decomposition into density squares and the occupied-space projection of the trial state. The second also uses the Coulomb integral (4.6). The coefficient multiplying $\varepsilon_{m,1}$ grows linearly in $m$. The same exchange integral can thus govern a spin-wave energy of order $g/m$ and a charged trial energy of order $g$. To order the neutral levels one still needs a comparison across total spins.

### 4.5 Numerical evaluation of the trial energies

For the numerical check we constructed the projection matrices in (4.4) directly from $L_z,L_\pm$, evaluated the basis functions $\phi_k$ at the north pole and at angular separation $\theta$, and computed the direct and exchange terms of the three determinants. Setting $s=\sin(\theta/2)$ gives $V(t)|dt|=a\,ds$. The remaining integrand is a polynomial of degree at most $2m$, so Gauss–Legendre quadrature with $m+1$ nodes suffices. For $m=1,2,3,5,10,20,50$, the maximum deviation of the double-precision second difference from (4.1) was less than $7\times 10^{-14}g$. For example, $U_2/g=23/15$ and $U_{20}/g\simeq0.931433161179$. This check evaluates only the energies of the specified determinants.

<a name="sec-5"></a>

## 5. Energy per unit charge in the dilute limit

A single net charge can be spread uniformly over the sphere. With many charges, the uniform contribution to the energy grows as the square of the charge, while the cost we seek is linear. A bound on the total energy alone can therefore lose the entire linear term.

### 5.1 Subtraction of the uniform electrostatic energy

In the [same projected Coulomb model](#sec-2) take $N=M\pm d$. From now on $d=|N-M|$ is positive. Express the energy in units of $g$ and write
$$
 \gamma_m=\sqrt{2/m},\qquad
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
In this section $W_m(N)$ denotes the dimensionless form of the nonconstant part $W_m$ used for the trial determinants. Define
$$
 W_m(N)=H_m(N)/g-\tfrac12\big(\gamma_m N^2-C_m N\big)I,\qquad
 w_m(d)=\min\operatorname{spec} W_m(M-d).
 \tag{5.1}
$$
The [affinely shifted Hamiltonian](#sec-2) satisfies $\mathcal K(N)=W_m(N)+\gamma_m(N-M)^2 I/2$. The minimum of $W_m(M)$ is zero. The [particle–hole transformation used for the trial states](#sec-4) acts on all orbitals and both spins, so $W_m(M+d)$ and $W_m(M-d)$ have identical spectra.

**Dilute energy bound.** There are absolute constants $c,C>0$ such that for $1\le d\le c m$,
$$
 \frac{C_m}{4}-C(d/m)^{3/4}
       \ \le\ \frac{w_m(d)}{d}
       \ \le\ \frac{C_m}{4}+C(d/m)^{1/3}. \tag{5.2}
$$
Consequently, for every sequence $1\le d=o(m)$, including fixed $d$,
$$
 \boxed{\displaystyle \lim_{m\to\infty}\frac{w_m(d)}d
        =\sqrt{\frac{\pi}{32}}.} \tag{5.3}
$$
Equivalently, in terms of the original two-body energies,
$$
 E_m(M+d)+E_m(M-d)-2E_m(M)
 =g\left[\sqrt{\frac2m}d^2+
              \sqrt{\frac\pi8}\,d+o(d)\right]. \tag{5.4}
$$
For $d\gg\sqrt m$ the quadratic term dominates. The error in (5.4) is small even relative to the linear term. We need estimates uniform in the number of charges to resolve this contribution.

### 5.2 A lower bound after removal of the constant spherical harmonic

Return to the [resolvent for the cumulative occupation bound](#sec-3). For any normalized $N$-electron state, set $F(x)=(\rho_x-1)\psi$. Take function norms with respect to $d\mu=M d\sigma$ of total mass $M$, where $d\sigma=d\Omega/(4\pi)$. Set $X=-\Delta_{S^2}/m$ and $\epsilon=1/(4m)$. Write
$$
 R(s)=\langle F,(X+s)^{-1}F\rangle,\qquad
 v(s)=(P_0,X(X+s)^{-1}P_0)_{\rm sp}.
$$
The inner product on the right uses the one-particle Hilbert–Schmidt inner product for normalized coherent-state projections, integrated against $d\sigma$. [The resolvent comparison](#sec-3) gives $R(s)\ge d\,v(s)$. The constant spherical harmonic contributes $d^2/(Ms)$ to $R$. Set
$$
 R^\circ(s)=R(s)-d^2/(Ms).
$$
This is a sum of terms $(s+x_l)^{-1}$ with positive coefficients and is therefore convex. The resolvent integral for the Coulomb kernel gives
$$
 2\langle W_m(N)\rangle
 =\frac{M}{\pi\sqrt2\,m}\int_0^\infty
            R^\circ(\epsilon+t)\frac{dt}{\sqrt t}.
$$
Replacing $R^\circ$ by $v$ in the same integral gives $C_m/2$.

Integrating $d v-R^\circ\le d^2/(Ms)$ directly would lose the uniform contribution just subtracted. To control the small-$s$ region we use the [spectral weights of the coherent-state projection](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md). If $p_l$ is the squared norm of its degree-$l$ component in the one-particle inner product, then
$$
 v(s)=\sum_{l=1}^m p_l\frac{x_l}{x_l+s},\qquad
 x_l=\frac{l(l+1)}m,\quad
 \sum_{l=1}^m\frac{p_l}{(x_l+s)^2}\le\frac1s .
$$
For the last inequality, the addition theorem gives $p_l=(2l+1)\int_0^1 z^m P_l^{\rm Leg}(2z-1)\,dz\le(2l+1)/M$. Set $b=ms$. The ratio of $(2l+1)/(l(l+1)+b)^2$ to $1/(l^2+b)-1/((l+1)^2+b)$ is $1+b/(l(l+1)+b)^2\le1+1/b$. The differences telescope from $l=1$ to a sum at most $1/(1+b)$. Multiplying by $m^2/M$ gives the claimed bound $m/(Ms)\le1/s$.

On $0<t<\eta$, take the probability measure $dt/(2\sqrt{\eta t})$ and set $\bar s=\epsilon+\eta/3$. Jensen's inequality gives $\mathbb E R^\circ(\epsilon+t)\ge d v(\bar s)-d^2/(M\bar s)$. Expand each fraction about $\bar s$ and use the vanishing mean of the linear term to obtain
$$
 \mathbb E v(\epsilon+t)-v(\bar s)
 =\sum_{l=1}^m p_l\mathbb E\frac{x_l(t-\eta/3)^2}
              {(x_l+\epsilon+t)(x_l+\bar s)^2}\le C\eta .
$$
On the remaining interval use $d^2/[M(\epsilon+t)]$ directly. The total loss in the integral is at most $C(d\eta^{3/2}+d^2/(M\sqrt\eta))$. Taking $\eta=\sqrt{d/M}$ gives the lower bound in (5.2).

For $d=1$, particle–hole symmetry gives $\Delta_m^{\rm c}/g=\gamma_m+2w_m(1)$. The lower bound just proved and the radial trial bound $2w_m(1)\le m C_m/(2M)$, together with $C_m=\sqrt{\pi/2}+O(m^{-1})$, give $\Delta_m^{\rm c}/g=\sqrt{\pi/8}+\sqrt{2/m}+O(m^{-3/4})$. For growing $d$ we need a trial state that accommodates many defects simultaneously.

### 5.3 An upper bound on the exchange energy of a Slater determinant

Let $\Pi$ be an orthogonal projection of rank $M-d$ on the one-particle space $\mathcal K_m\otimes\mathbb C^2$, and take the Slater determinant that fills its range. Set $P_x=|u_x\rangle\langle u_x|$ and write $A_x=P_x\otimes I_2$. Define the electron deficit density with respect to the probability measure by
$$
 \rho(x)=M\bigl(1-\operatorname{Tr}(\Pi A_x)\bigr),\qquad
 \int\rho\,d\sigma=d .
$$
This density need not be nonnegative for a general state. It will be nonnegative in the construction below. Define
$$
 \mathfrak C(\nu,\nu)=\iint \frac{d\nu(x)d\nu(y)}{|x-y|}.
$$
Here $|x-y|$ is the chord distance on the unit sphere.

The variance of the orbital density can be expressed through commutators for any determinant, as in the calculation for the radial textures. Let $\mathscr H_1$ be the [single-spin-flip operator](#sec-6) in units of $g$, acting on orbital matrices. For a matrix with spin indices, apply it separately to each of the four spin blocks. Then
$$
 \langle W_m(M-d)\rangle_\Pi
 =\frac{\gamma_m}2\mathfrak C((\rho-d)d\sigma,(\rho-d)d\sigma)
    +\frac12\langle\Pi,\mathscr H_1\Pi\rangle_{\rm HS}. \tag{5.5}
$$
Indeed, the connected part of the density product is $\operatorname{Tr}\Pi A_x(I-\Pi) A_y$. Its integral against the symmetric kernel is precisely half the corresponding integral of $\operatorname{Tr}\Pi[A_x,[A_y,\Pi]]$. Using $\mathscr H_1=\frac12\iint v(x,y)[P_x,[P_y,\cdot]]\,d\mu(x)d\mu(y)$ and the factor $1/2$ in the density form gives (5.5). Subtracting the uniform charge term from the disconnected part gives the first term, since the potential of the uniform probability measure for the inverse chord distance is identically 1.

**Single-spin-wave bound.** By the [positive-weight formula proved below](#sec-6), the energy in the irreducible component of degree $l$ is $C_m\sum_a p_{l,a}(1-4^{-a}\binom{2a}a)$, where $p_{l,a}$ is a probability distribution. The ratio of successive central binomial coefficients gives $1-4^{-a}\binom{2a}a\le a/2$. Moreover,
$$
 \sum_a a p_{l,a}=\frac{l(l+1)}{m+2}. \tag{5.6}
$$
To verify this directly, replace the potential in the one-wave kernel integral by $1-t$, where $t=(1+x\cdot y)/2$. The beta integral there gives the corresponding kernel eigenvalue $\sum_a (a+1)p_{l,a}/(m+2)$ in component $l$. On the other hand, $M\int x_i P_x\,d\sigma=J_i/(j+1)$, where $j=m/2$, by rotational covariance and taking the trace against $J_i$. The kernel is thus $\frac12(I_{\rm op}-\sum_i J_i(\cdot) J_i/(j+1)^2)$. Since $\sum_i[J_i,[J_i,B]]=l(l+1)B$, its eigenvalue is $1/(m+2)+l(l+1)/(m+2)^2$, proving (5.6).

It follows that for every matrix $Y$,
$$
 0\le\langle Y,\mathscr H_1Y\rangle_{\rm HS}
 \le\frac{C_m}{2(m+2)}\sum_{i=1}^3\|[J_i,Y]\|_2^2,
 \qquad \|\mathscr H_1\|\le C_m .
 \tag{5.7}
$$
The subscript 2 denotes the Hilbert–Schmidt norm. The $J_i$ act only on the orbital factor. Thus for the exchange term in (5.5) it suffices to construct a local modification for each missing electron such that the sum of the squared norms of its angular momentum commutators is at most $m+o(m)$, and then to control the overlaps between modifications.

### 5.4 Removing one electron from a finite cluster of orbitals

Set $q=m/d$. In what follows we require $q$ to exceed a fixed threshold. Take
$$
 R=\lfloor c_0 q\rfloor,\qquad A=q^{2/3}.
$$
Here $R$ is an orbital cutoff, distinct from the physical sphere radius, and $c_0>0$ is a small geometric constant chosen when placing the clusters. We may assume $2\le A\le R/4$ and $R+2\le m/4$. Choose any direction as the north pole and take an orthonormal basis $|l\rangle$ of eigenvectors of $J_z$ with eigenvalues $j-l$, using the convention $J_-|l\rangle=\sqrt{(m-l)(l+1)}|l+1\rangle$. Starting from the fully spin-up projection $\Pi_{\rm F}=I\otimes[\uparrow]$, replace the $R+1$ spin-up states with $0\le l\le R$ by the following $R$ orthonormal states.
$$
 \varphi_l=a_l|l,\downarrow\rangle+b_l|l+1,\uparrow\rangle ,
 \qquad
 \frac{a_l}{b_l}=\frac{\sqrt{Am}\,\chi_l}{\sqrt{(m-l)(l+1)}},
 \qquad
 \chi_l=\min\{1,2(1-l/R)\}\quad(0\le l<R).
 \tag{5.8}
$$
The coefficients $a_l,b_l$ are nonnegative and their squares sum to 1. Let $\Pi_*$ denote the resulting projection on the full space. The difference $Y_*=\Pi_*-\Pi_{\rm F}$ is supported on these $R+1$ orbitals with both spins. Write $t_l=a_l^2$ and set $t_{-1}=1,t_R=0$ and $h_l=t_{l-1}-t_l$. Then
$$
 \operatorname{tr}_{\rm spin}Y_*=-\sum_{l=0}^R h_l|l\rangle\langle l|,
 \qquad 0\le h_l\le C/A,\quad \sum_{l=0}^R h_l=1 . \tag{5.9}
$$
Tracing over spin removes the cross terms. The sequence $t_l$ decreases because $\chi_l$ is nonincreasing and $(m-l)(l+1)$ increases. For $l\le R/2$ we have $t_l=A/(A+(1-l/m)(l+1))$, and successive values differ by at most $C/A$. In the second half the denominator is at least $cR$, and $\chi_l$ changes by at most $2/R$ per step, so successive values differ by at most $CA/R^2$. The sum of these bounds also applies at the junction.

#### Angular momentum cost

Let $E_\pm=\|(I-\Pi_*)J_\pm\Pi_*\|_2^2$ and $E_z=\|(I-\Pi_*)J_z\Pi_*\|_2^2$. Expanding $E_--E_+$ cancels the two traces involving only the occupied space. By (5.9),
$$
 E_- - E_+=2\operatorname{Tr}(\Pi_*J_z)
          =-m+2\sum_l l h_l=-m+2\sum_{l=0}^{R-1} t_l.
$$
We also have $E_z=\sum_l t_l(1-t_l)$. Hence
$$
 \sum_{i=1}^3\|[J_i,Y_*]\|_2^2
 = E_++E_-+2E_z
 = m+2E_- -2\sum_l t_l^2 . \tag{5.10}
$$
Observe that $\Pi_{\rm F}$ commutes with every $J_i$. Applying $J_-$ to (5.8) gives a vector in the span of the next pair of basis vectors. Taking the component orthogonal to the next occupied state gives
$$
 E_-=Am\sum_{l=0}^{R-1}b_l^2 b_{l+1}^2
                           (\chi_l-\chi_{l+1})^2\le C m A/R .
$$
In the final term we use $a_R=\chi_R=0,\ b_R=1$, corresponding to the next occupied state $|R+1,\uparrow\rangle$. Acting with $J_-$ on the fully spin-up orbitals farther out produces no unoccupied component. Thus
$$
 \sum_i\|[J_i,Y_*]\|_2^2\le m(1+C A/R). \tag{5.11}
$$
The smooth cutoff in this construction avoids an additional cost of order $m$ at orbital $R$. We have used no continuum field approximation.

### 5.5 Simultaneous placement of the orbital clusters

By [Theorem 2 of Gigante and Leopardi](https://arxiv.org/pdf/1510.05236#page=5), the unit sphere admits a partition into $d$ regions $B_i$ of probability measure $1/d$, each containing a spherical cap of radius $c/\sqrt d$ and having diameter at most $C/\sqrt d$. The unit sphere satisfies the hypotheses of the theorem since it is connected and the area of a small cap of radius $r$ is comparable to $r^2$. For the finitely many small values of $d$, one can use equal-area longitudinal sectors and adjust the constants. Let $\xi_i$ be the centers of the inscribed caps. Then $\rho(\xi_i,\xi_j)\ge c/\sqrt d$. By area comparison, for each $i$ there are at most $C(n+1)$ centers at distances in $[n/\sqrt d,(n+1)/\sqrt d)$ from it.

#### 5.5.1 Near orthogonality of the orbital clusters

Let $T_i$ be the isometry that maps the standard orthonormal basis to $|0\rangle,\ldots,|R\rangle$ with north pole $\xi_i$. The following estimates also hold for $T_i^+$, which includes the additional orbital $|R+1\rangle$. Write $s(x,i)=\sqrt d\,\rho(x,\xi_i)$ and $s(i,j)=\sqrt d\,\rho(\xi_i,\xi_j)$. Choose a small constant $\beta$, independent of $d$, such that $8\beta<s(i,j)$ for all $i\ne j$. For $c_0$ sufficiently small,
$$
 \|(T_i^+)^\dagger u_x\|^2\le
                  C\exp(-c q\,s(x,i)^2)\qquad(s(x,i)\ge\beta). \tag{5.12}
$$
Indeed, the left-hand side is exactly the probability that a binomial random variable with distribution $\operatorname{Bin}(m,\sin^2(\rho(x,\xi_i)/2))$ takes a value at most $R+1$. Its mean is at least $q s(x,i)^2/\pi^2$, and we can ensure that $R+1$ is less than half this mean. The binomial lower-tail bound gives (5.12). Outside the cap the radial measure induced by $\mu$ is bounded by $C q s\,ds$, so the integral over $s(x,i)\ge b\ge\beta$ is also at most $C e^{-c q b^2}$.

Let $T=(T_1,\ldots,T_d)$ and $G=T^\dagger T$. Using $\int P_x d\mu=I$ for $i\ne j$, split the integral into the region at scaled distance at least $s(i,j)/2$ from center $i$ and its complement. On each region apply Cauchy–Schwarz to the coherent-state wave functions of two unit vectors. Use the tail bound above for one vector and the full integral of 1 for the other. This gives
$$
 \|G_{ij}\|\le C e^{-c q\,s(i,j)^2}.
$$
For block matrices, take the weighted row-sum norm $\|B\|_*=\max_i\sum_j e^{\lambda q s(i,j)}\|B_{ij}\|$. The triangle inequality for distances makes this norm submultiplicative. Fixing $\lambda>0$ sufficiently small and summing over distance shells around each center gives
$$
 \|G-I\|_*\le C e^{-c q},\qquad
 \|G^{-1/2}-I\|_*\le C e^{-c q}. \tag{5.13}
$$
The second estimate follows from a convergent power series. Since the relevant matrices are Hermitian, the ordinary operator norm satisfies the same bound. Both estimates remain valid with one extra orbital. The estimates for $R+2$ columns in the [geometric appendix](../../supplementary/Quantum-Hall-ferromagnets/复核/稀释几何.md) still apply after deleting the last column. In each case one takes the inverse square root of the Gram matrix for that number of columns. These errors are controlled by $q=m/d$ without any factor of the potentially rapidly growing total number of centers.

#### 5.5.2 Rank and exchange cost after orthogonalization

Set $\widetilde T=T G^{-1/2}$, whose columns are orthonormal. Below we use the same notation for an orbital matrix and its tensor product with the identity on spin. At each center take the local change corresponding to (5.8) in its own orbital space of dimension $R+1$, and let $Y$ be the direct sum of these local matrices. Then
$$
 \Pi=\Pi_{\rm F}+\widetilde T Y\widetilde T^\dagger
$$
is an exact orthogonal projection. The replacements at different centers take place in mutually orthogonal orbital subspaces, so the rank is exactly $M-d$. Compare with the unorthogonalized change $Y^{(0)}=TYT^\dagger$. By (5.13) and $\|Y\|_2^2\le C d(R+1)$,
$$
 \|\Pi-\Pi_{\rm F}-Y^{(0)}\|_2^2\le C d R e^{-cq}.
$$
The operator norm bound in (5.7) gives a bound of the same order for the squared norm of this error after applying $\mathscr H_1^{1/2}$. This avoids taking angular momentum derivatives of the orthogonalization error directly.

When we apply $[J_a,\cdot]$ to $Y^{(0)}$, the contribution from each center is supported in its enlarged subspace of $R+2$ orbitals. Indeed, after rotation to that center, $J_a$ is a linear combination of the three local generators, and a single application changes one orbital index by at most one step. Consequently,
$$
 \sum_a\|[J_a,Y^{(0)}]\|_2^2
 \le (1+C e^{-c q})\sum_{i=1}^d\sum_a\|[J_a,Y_i^{(0)}]\|_2^2
 \le dm(1+C e^{-c q})(1+C A/R). \tag{5.14}
$$
For the first step, multiply the direct sum of the local commutator matrices on the left by $T^+$ and on the right by its adjoint, then use $\|T^+\|^2\le1+C e^{-cq}$. The second step uses (5.11) and rotational invariance of the sum of squares over the three components.

The operator $\mathscr H_1$ annihilates $\Pi_{\rm F}$. Apply (5.7) to (5.14) and restore the orthogonalization error by the triangle inequality after applying $\mathscr H_1^{1/2}$. This gives
$$
 \frac12\langle\Pi,\mathscr H_1\Pi\rangle_{\rm HS}
 \le \frac{C_m}{4}d+C d q^{-1/3}.
 \tag{5.15}
$$
Here $A/R=O(q^{-1/3})$, and any fixed power of $q$ can be absorbed into the exponential $e^{-c q}$.

### 5.6 Long-range electrostatic interactions between clusters

Let $\widetilde T_i$ denote the $i$th group of columns after orthogonalization. By (5.9), the electron deficit density is $\rho=\sum_i \rho_i$, where
$$
 \rho_i(x)=M\sum_{l=0}^R h_l
            |\langle u_x|\widetilde T_i|l\rangle|^2,\qquad
 \int\rho_i\,d\sigma=1,\qquad 0\le\rho_i\le C M/A .
$$
The second vector in the inner product is $\widetilde T_i|l\rangle$. If $s(x,i)\ge2\beta$, (5.12)–(5.13) give
$$
 \|\widetilde T_i^\dagger u_x\|\le C e^{-c q s(x,i)} .
 \tag{5.16}
$$
Indeed, in $\widetilde T_i=\sum_j T_j(G^{-1/2})_{ji}$ the weighted column sum controls the terms with $s(i,j)\ge s(x,i)/2$. For the remaining terms use $s(x,j)\ge s(x,i)/2$ and (5.12). Thus for $s(x,i)\ge 2\beta$ we have $\rho_i(x)\le C(M/A)e^{-c q s(x,i)}$.

Define the signed measures $\nu_i=(\rho_i-d\mathbf1_{B_i})d\sigma$. Each $\nu_i$ has zero total mass, total variation at most 2, and density bounded in absolute value by $C M/A$. Its first absolute moment satisfies
$$
 \int \rho(x,\xi_i)\,d|\nu_i|(x)\le C/\sqrt d . \tag{5.17}
$$
Here the two-argument function $\rho(x,\xi_i)$ still denotes angular distance. The bound follows from the diameter of the partition elements and integration of (5.16). More precisely, for $u$ above a fixed constant, the restriction to $s(x,i)\ge u$ has total variation at most $Ce^{-cqu}$ and density bounded by $C(M/A)e^{-cqu}$, with constants adjusted after integration.

For a measure on the sphere with total variation $b$ and absolute density bounded by $D$, the absolute value of its Coulomb potential is at most $C\sqrt{bD}$. Split the integral at distance $\sqrt{b/D}$ from the observation point. In the near region use the density bound times the integral of the inverse chord distance, and in the far region use the total variation. Here and below we use only the comparability of chord distance and angular distance on the unit sphere. It follows that $\mathfrak C(\nu_i,\nu_j)$ has absolute value at most $C\sqrt{M/A}$. The sum over self-interactions and nearby pairs with bounded $s(i,j)$ is at most $Cd\sqrt{M/A}$.

For the remaining pairs write $r=\rho(\xi_i,\xi_j)$ and replace $K(x,y)=|x-y|^{-1}$ in the double integral by
$$
 K(x,y)-K(x,\xi_j)-K(\xi_i,y)+K(\xi_i,\xi_j).
$$
The integral is unchanged since both measures have zero total mass. For $\rho(x,\xi_i),\rho(y,\xi_j)\le r/4$, the absolute value of this difference is at most $C r^{-3}\rho(x,\xi_i)\rho(y,\xi_j)$. Indeed, when we integrate the mixed second derivative along the two shorter great-circle arcs, the two positions stay at least $r/2$ apart. By (5.17), this region contributes at most $C/(dr^3)$.

Outside this region at least one variable lies in a tail. For the original kernel, multiply the total variation of the tail by the potential bound for the other measure. For a kernel depending on just one integration variable, if that variable lies in the tail, bound the potential directly using the tail density and total variation. Otherwise use the total variation of the tail on the other side. For the constant kernel use $r^{-1}\le C\sqrt d$. The combined contribution is at most $C\sqrt{M/A}e^{-cq s(i,j)}$. Summing over distant centers in distance shells, we find that the first bound contributes at most $C\sqrt d\sum_{n\ge1}n^{-2}$ per center, and the exponential term is summable as well. Hence
$$
 \mathfrak C\left(\sum_i\nu_i,\sum_i\nu_i\right)
    \le C d\big(\sqrt{M/A}+\sqrt d\big).
$$
This is precisely the quadratic form required in (5.5). Multiplication by $\gamma_m/2$ gives an upper bound of $C d(A^{-1/2}+q^{-1/2})\le C d q^{-1/3}$. Combining this with (5.15) and the variational principle proves the upper bound in (5.2). ∎

### 5.7 Relation to the energy density

Let $\delta=d/M$ and define the energy per orbital after background subtraction by $e_m^\pm(\delta)=\min\operatorname{spec}W_m(M\pm d)/M$. For every $0<\delta\le c'$ on the allowed grid, (5.2) implies
$$
 \frac{C_m}4\delta-C\delta^{7/4}
 \ \le\ e_m^\pm(\delta)\
 \le\ \frac{C_m}4\delta+C\delta^{4/3}.
$$
As a function of filling $\nu=N/M$, any thermodynamic limit of the energy density has left derivative $-\sqrt{\pi/32}$ and right derivative $+\sqrt{\pi/32}$ at $\nu=1$. The difference is $\sqrt{\pi/8}$ in units of $g$. Even without assuming the existence of a thermodynamic limit at fixed noninteger filling, the upper and lower envelopes give the same first-order slopes.

This conclusion concerns the minimum energy. The construction allows a choice of partition and of spin phases at the different centers. It does not establish which lattice the actual low-energy states select, whether each defect has a fixed shape, or whether the slopes persist at nonzero Zeeman splitting. See the [radial checks](../../supplementary/Quantum-Hall-ferromagnets/checks/radial/README.md) for the local orbital calculations and the [geometry of the dilute limit](../../supplementary/Quantum-Hall-ferromagnets/复核/稀释几何.md) for supplementary proofs of the partition, orthogonalization, and electrostatic estimates.

<a name="sec-6"></a>

## 6. Dispersion and ordering of single spin waves

The one-spin-flip operator entered the charged calculation through the exchange energy of a determinant. At $N=M$ it describes actual excitations. Return to the [zero-Zeeman Hamiltonian](../../supplementary/Quantum-Hall-ferromagnets/选题.md) and flip one spin from the fully spin-up state. Write $E_l$ for the resulting excitation energy at total orbital angular momentum $l$. In this notation the wave that entered the radial trial bound has energy $E_1=\varepsilon_{m,1}$, while $l=0$ is the uniform spin rotation.

**Single-spin-flip spectrum.** For every $m$ we have $0=E_0<E_1<\cdots<E_m$ and

$$
\boxed{\displaystyle
\frac{E_1}{g}=\frac{M B(m+1,\tfrac12)}{\sqrt{2m}\,(m+2)}
=\frac{\sqrt{\pi/2}}{m}
 \left(1-\frac{11}{8m}+\frac{329}{128m^2}+O(m^{-3})\right).}
\tag{6.1}
$$

For fixed $l$, write $\lambda_l=l(l+1)$. Then

$$
\frac{E_l}{g}=\sqrt{\frac{\pi}{2}}\left[
\frac{\lambda_l}{2m}
-\frac{\lambda_l(3\lambda_l+5)}{16m^2}+O_l(m^{-3})\right].
\tag{6.2}
$$

In the single-spin-flip spectrum, $E_l=O(g/m)$ if and only if $l$ remains bounded. Each $l\ge 1$ gives one orbital multiplet of total spin $S=M/2-1$. Including all spin projections, it contributes $(2l+1)(M-1)$ states, so $l=1$ contributes $3m$ states. To identify (6.1) and $3m$ as the first positive energy and its exact multiplicity in the full space, we must also show that the sectors with $S\le M/2-2$ have no eigenvalues in $(0,E_1]$.

### 6.1 Representing a single spin flip by an orbital matrix

With $F$ the filled spin-up band, the orbital matrix representation used for the radial textures reads

$$
|A\rangle=\sum_{a,b}A_{ab}\,c^\dagger_{a\downarrow}c_{b\uparrow}|F\rangle.
$$

This map is an isometric isomorphism from the Hilbert–Schmidt matrix space onto the subspace $S_z=M/2-1$. Orbital rotations act by $A\mapsto UAU^\dagger$, so $j\otimes j^*$ contains each $l=0,1,\ldots,m$ once. Scalar matrices give multiples of $S^-|F\rangle$. Since $S^+|A\rangle=(\operatorname{tr}A)|F\rangle$, the states in every other component $l$ are highest-weight states of spin $S=M/2-1$. This also gives the multiplicities stated above.

As in the radial trial calculation, $d\mu=d\Omega/(4\pi)$ here denotes the probability measure. We write $|x\rangle$ for a normalized coherent orbital, so $P_x=|x\rangle\langle x|$ satisfies

$$
M\int P_x\,d\mu(x)=I,\qquad
\operatorname{tr}(P_xP_y)=z^m,\qquad z=\frac{1+x\cdot y}{2}.
$$

Since $R=\ell_B\sqrt{m/2}$, the chord distance is $2R\sqrt{1-z}$, so $V(z)=g/\sqrt{2m(1-z)}$. Write $\rho(B)=\sum_{a,b,\sigma}B_{ab}c^\dagger_{a\sigma}c_{b\sigma}$. Write $H=H_m(M)$ and $E_F=E_m(M)$ for the Hamiltonian at filling one and the energy of the fully polarized state. With the factor $M^2$ explicit, the projected density form becomes

$$
H-E_F=\frac{M^2}{2}\iint V(z)
\big(\rho(P_x)-1\big)\big(\rho(P_y)-1\big)\,d\mu(x)d\mu(y).
\tag{6.3}
$$

As before, the integrated one-body contraction $\rho(P_xP_y)$ and the linear terms are scalar at fixed $N$ by rotation symmetry. The relation $\rho(P_x)|F\rangle=|F\rangle$ fixes the energy reference.

The fermionic anticommutation relations give $(\rho(P_x)-1)|A\rangle=|[P_x,A]\rangle$. Expanding the double commutator in (6.3), interchanging $x,y$, and using rotation invariance gives the action on matrix space

$$
A\longmapsto \kappa_0 A-\mathcal K(A),\qquad
\mathcal K(A)=M^2\iint V(z)P_x A P_y\,d\mu(x)d\mu(y).
$$

Here $\mathcal K$ denotes the integral map on orbital matrices, with $\mathcal K(I)=\kappa_0 I$. The full commutator operator $g\mathscr H_1$ is the difference $\kappa_0 I_{\rm op}-\mathcal K$. Taking the trace yields $\kappa_0=M\int_0^1 V(z)z^m\,dz$, since for fixed $x$ the variable $z$ is uniform on $[0,1]$. In this section the subscript on $\kappa_l$ labels orbital angular momentum. Thus $\kappa_0$ is the exchange integral denoted by $\kappa_m$ in (4.2), and $\kappa_l$ is the eigenvalue of $\mathcal K$ on the component of angular momentum $l$. Then $E_l=\kappa_0-\kappa_l$.

### 6.2 A positive-weight formula for the Coulomb kernel

In terms of the same dimensionless exchange integral $C_m$, introduce coefficients $a_k$ and weights $p_{l,k}$ by

$$
\begin{aligned}
C_m&=\frac{\kappa_0}{g}=\frac{M B(m+1,\tfrac12)}{\sqrt{2m}},
& a_k&=4^{-k}\binom{2k}{k},\\
b_l&=\frac{M(m!)^2}{(m+l+1)!(m-l)!}
=\prod_{r=1}^l\frac{M-r}{M+r},
&p_{l,k}&=b_l\frac{\binom{l}{k}\binom{l+k}{k}}{\binom{m}{k}}
\quad(0\le k\le l).
\end{aligned}
$$

We will show that $\sum_{k=0}^l p_{l,k}=1$ and obtain the exact energies of all single spin waves,

$$
\boxed{\displaystyle \frac{E_l}{g}=C_m\sum_{k=0}^l p_{l,k}(1-a_k).}
\tag{6.4}
$$

For component $l$, choose an orthonormal spherical tensor basis $T_{lq}$, $-l\le q\le l$. Taking the trace of $\mathcal K$ on this component gives

$$
\kappa_l=\frac{M^2}{2l+1}
\iint V(z)\sum_q|\langle x|T_{lq}|y\rangle|^2\,d\mu(x)d\mu(y).
$$

After summation the integrand is rotation invariant, so we may fix $x$ at the north pole. Write $|k\rangle=|j,j-k\rangle$. Then $|x\rangle=|0\rangle$ and $|\langle k|y\rangle|^2=\binom{m}{k}z^{m-k}(1-z)^k$. The matrix element $\langle 0|T_{lq}|k\rangle$ can be nonzero only for $q=k$, and its magnitude satisfies

$$
\frac{M}{2l+1}|\langle 0|T_{lk}|k\rangle|^2=p_{l,k}.
\tag{6.5}
$$

We can verify (6.5) directly with ladder operators. Let $J_\pm$ be the one-particle orbital angular momentum ladder operators and write $\operatorname{ad}J_-(A)=[J_-,A]$. Take

$$
T_{ll}=\frac{J_+^l}{\|J_+^l\|_{\rm HS}},\qquad
T_{lk}=\sqrt{\frac{(l+k)!}{(2l)!(l-k)!}}\,
(\operatorname{ad}J_-)^{l-k}T_{ll}.
$$

The relation $J_+|k\rangle=\sqrt{k(m-k+1)}|k-1\rangle$ gives

$$
\|J_+^l\|_{\rm HS}^2
=(l!)^2\sum_{n=l}^m\binom{n}{l}\binom{m-n+l}{l}
=(l!)^2\binom{m+l+1}{2l+1}.
$$

Since $\langle 0|J_-=0$, the only term that survives in the commutator expansion has all factors of $J_-$ on the right. The squared modulus of its unnormalized matrix element is

$$
|\langle 0|J_+^l J_-^{l-k}|k\rangle|^2
=\frac{(l!)^2m!(m-k)!}{k!((m-l)!)^2}.
$$

Dividing by the normalization factors gives (6.5). Therefore

$$
\kappa_l=\sum_{k=0}^l p_{l,k}
\int_0^1 V(z)\,\frac{z^{m-k}(1-z)^k}{B(m-k+1,k+1)}\,dz.
\tag{6.6}
$$

For the constant potential $1$, the resolution of the identity gives $\mathcal K(A)=A$, so the weights sum to $1$. For the Coulomb potential the integral in term $k$ of (6.6) is

$$
\frac{g}{\sqrt{2m}}\,
\frac{B(m-k+1,k+\tfrac12)}{B(m-k+1,k+1)}
=g C_m a_k,
$$

which proves (6.4).

### 6.3 Strict monotonicity and the low-energy scale

For $l<m$, the ratio of two successive distributions on their common support is

$$
\frac{p_{l+1,k}}{p_{l,k}}
=\frac{M-l-1}{M+l+1}\frac{l+1+k}{l+1-k}.
$$

The ratio increases strictly with $k$, and at $k=0$ it is less than $1$. In addition, $p_{l+1,l+1}>0$. Extending $p_{l,l+1}$ by $0$, we see that the difference $p_{l+1,k}-p_{l,k}$ changes sign from negative to positive and sums to zero. Since $a_{k+1}/a_k=(2k+1)/(2k+2)<1$, weighting the difference by the strictly increasing sequence $1-a_k$ gives $E_{l+1}>E_l$.

For $k\ge 1$ we have $\tfrac12\le 1-a_k\le 1$, while $p_{l,0}=b_l$. The product formula gives $b_l\le \exp(-\lambda_l/M)$ and $1-b_l\le\sum_{r=1}^l 2r/(M+r)\le\lambda_l/M$. Thus for all $0\le l\le m$,

$$
\frac{C_m}{2}\left(1-e^{-\lambda_l/M}\right)
\le \frac{E_l}{g}\le C_m\min\left\{1,\frac{\lambda_l}{M}\right\}.
\tag{6.7}
$$

Since $C_m\to\sqrt{\pi/2}$, (6.7) rules out any sequence of single spin waves with $l\to\infty$ remaining in an $O(g/m)$ energy window.

For fixed $l$, we have $b_l=1-\lambda_l/m+O_l(m^{-2})$. The weights for $k=1,2$ in (6.4) are $b_l\lambda_l/m$ and $b_l\lambda_l(\lambda_l-2)/(2m(m-1))$, respectively, with terms outside the support set to zero. The total weight of the remaining terms with $k\ge 3$ is $O_l(m^{-3})$. Using $1-a_1=1/2$ and $1-a_2=5/8$ gives

$$
\frac{E_l}{g C_m}
=\frac{\lambda_l}{2m}-\frac{\lambda_l(3\lambda_l+10)}{16m^2}+O_l(m^{-3}).
$$

Applying Stirling's formula to $C_m=\sqrt{\pi}\,\Gamma(m+2)/[\sqrt{2m}\,\Gamma(m+3/2)]$ yields

$$
C_m=\sqrt{\frac{\pi}{2}}\left(1+\frac{5}{8m}-\frac{23}{128m^2}+O(m^{-3})\right).
$$

Multiplying the two expansions gives (6.2). For $l=1$, only $p_{1,1}=2/(m+2)$ contributes to the energy, so $E_1/g=C_m/(m+2)$, which is (6.1).

### 6.4 Angular momentum recoupling and the planar limit

In [equation (2) on page 4](https://arxiv.org/pdf/cond-mat/9408004#page=4), Nakajima and Aoki obtained the spherical single-spin-wave spectrum at integer filling in terms of Wigner $6j$ symbols. Their $2S,L$ correspond to our $m,l$, respectively, and $V_J$ is the pseudopotential for a pair of electrons of total orbital angular momentum $J$ and relative angular momentum $m-J$. After subtraction of the Zeeman term, their formula reads

$$
E_l=\sum_{J=0}^m (2J+1)V_J
\left[\frac{(-1)^{m-J}}{M}-
\begin{Bmatrix}j&j&l\\j&j&J\end{Bmatrix}\right].
\tag{6.8}
$$

The first term in (6.8) is the trace of the product of the two-body interaction and the orbital exchange operator divided by $M$, which equals $\kappa_0$. The second term recouples the angular momenta of two electrons to those of an electron and a hole and corresponds to $\kappa_l$ in (6.6). Specifically, rearranging the indices of the two-body matrix $W=M^2\iint V(z)P_x\otimes P_y\,d\mu(x)d\mu(y)$ gives $\mathcal K(A)_{ab}=\sum_{c,d}W_{ad,cb}A_{cd}$. After this rearrangement of the projection for each $J$, the coefficient on component $l$ is $(2J+1)\left\{\begin{smallmatrix}j&j&l\\j&j&J\end{smallmatrix}\right\}$.

The inputs to (6.8) can also be computed directly from two-electron states. Fix the first coherent state at the north pole. With the second orbital in the basis state $|k\rangle$, the two-electron magnetic quantum number is $m-k$. The same radial integral as in (6.6) gives

$$
\frac{V_J}{g C_m}=\frac{M}{2J+1}
\sum_{k=0}^m |\langle j,j\,;\,j,j-k\mid J,m-k\rangle|^2 a_k .
$$

We used this two-electron expression to generate the pseudopotentials independently. For $1\le m\le 9$, we evaluated (6.8) in exact arithmetic for all $54$ pairs $(m,l)$. After removal of the common factor $gC_m$, every result agreed with the rational number in (6.4).

In [Figure 1 and the accompanying text on page 3](https://arxiv.org/pdf/cond-mat/0109548#page=3), Wójs and Quinn discuss both multiple spin waves on the sphere and the dispersion on the infinite plane. The planar limit follows directly from (6.4). If $\lambda_l/m\to u<\infty$, the product gives $b_l\to e^{-u}$, and for each fixed $k$ we have $p_{l,k}\to e^{-u}u^k/k!$. The limiting distribution has total mass $1$, so we may pass to the limit in the expectation of the bounded sequence $a_k$. Using $a_k=\pi^{-1}\int_0^\pi\cos^{2k}\theta\,d\theta$ yields

$$
\lim_{m\to\infty}\frac{E_l}{g}
=\sqrt{\frac{\pi}{2}}\left(1-e^{-u/2}I_0(u/2)\right),
$$

where $I_0$ is the modified Bessel function of the first kind. The planar wave number $q$ satisfies $q^2\ell_B^2=2u$, in agreement with the argument of the Bessel function in the cited paper. To obtain the lowest few spherical energies at fixed $l$, one must retain $l(l+1)$ in (6.2). Direct substitution of the planar correspondence $q=l/R$ gives only half the correct leading coefficient for $l=1$.

The fixed-$l$ asymptotics identify every one-wave mode in a bounded window after rescaling by $m/g$. They leave open whether products of these modes exhaust the corresponding window with more than one flipped spin.

<a name="sec-7"></a>

## 7. Completeness of the low-energy neutral spectrum

With several spins reversed, products of one-wave modes provide candidate states. To test their completeness we return to the [many-body density form](#sec-2). Write $E_{\rm F}=E_m(M)$ and $\mathcal K=(H_m(M)-E_{\rm F})/g$ for the dimensionless excitation Hamiltonian. We restore the notation $d\sigma=d\Omega/(4\pi)$ and $d\mu=M d\sigma$ for the probability measure and the coherent-state measure, respectively. Let $\rho$ denote angular distance on the unit sphere, $S$ the total electron spin, and $l$ the orbital angular momentum of a mode.

### 7.1 Limiting levels and multiplicities

Assign to each spherical harmonic label $\alpha=(l,q)$ the energy
$$
 \omega_\alpha=\sqrt{\frac{\pi}{2}}\frac{l(l+1)}2,\qquad
 l=0,1,\ldots,\quad -l\le q\le l .
$$
**Neutral spectrum.** Fix $r\ge0$ and consider the sector of total spin $S=M/2-r$ at any one of its allowed spin projections. In every fixed bounded low-energy window, the spectrum of $m\mathcal K$ converges, with multiplicities, to
$$
 \left\{\ \sum_{i=1}^r \omega_{\alpha_i}:
                  \ l_i\ge1,\quad -l_i\le q_i\le l_i\ \right\}. \tag{7.1}
$$
We count unordered multisets, allowing repetitions. If the endpoints avoid the limiting levels, the numbers of levels in the window eventually agree exactly, and the errors in matching the levels in increasing order tend to zero. In the full spin space, each direction in (7.1) carries $M-2r+1$ spin projections. For a given upper energy cutoff, only finitely many values of $r$ contribute, and this finite set is independent of $m$.

In particular, the lowest cluster for $r=1$ has three orbital directions and limiting energy $\sqrt{\pi/2}$. The lowest cluster for $r=2$ has six directions and limiting energy $2\sqrt{\pi/2}$. The result allows interactions among spin waves on a finite sphere and small splittings between channels of different total angular momentum.

The [one-wave dispersion](#sec-6) settles the case $r=1$. We first fix the number $k$ of flipped spins, leaving the total spin unrestricted, and prove the analogue of (7.1) with $l_i=0$ allowed. We then use spin raising and lowering to subtract the counts for adjacent values of $k$, eliminating the scalar mode. Finally, the [uniform spin bound](#sec-2) excludes large $r$.

### 7.2 From one spin flip to several

We represent states with $k$ electrons and $k$ holes by Hilbert–Schmidt matrices on $\bigwedge^k\mathcal K_m$. Write $\|\cdot\|_2$ for the norm induced by their inner product and $\|\cdot\|$ for the operator norm of a one-particle operator. Set
$$
 T(B)A=[\mathrm d\Gamma(B),A],\qquad
 v(x,y)=\frac{\sqrt{2/m}}{|x-y|}.
$$
On this space the operator
$$
 \mathscr H_k A=\frac12\int\!\!\int
       v(x,y) T(P_x)T(P_y)A\,d\mu(x)d\mu(y)
 \tag{7.2}
$$
is precisely the restriction of $\mathcal K$ to the chosen spin projection. The coherent-state identities and the local moment bound give
$$
 \int P_x\,d\mu(x)=I,\qquad
 |\langle u_x,u_y\rangle|\le e^{-m\rho(x,y)^2/8},\qquad
 \mathcal D(A):=\int\|[N_x,A]\|_2^2 d\mu(x)
       \le4\langle A,\mathscr H_k A\rangle ,
 \tag{7.3}
$$
where $N_x=\mathrm d\Gamma(P_x)$ is the occupation projection on the exterior power. The second estimate uses $\cos(\rho/2)^m\le\exp(-m\rho^2/8)$.

Choose a real orthonormal basis $Y_\alpha$ of spherical harmonics in $L^2(d\sigma)$, with $Y_{00}=1$. At each fixed $l$ we may choose any real orthonormal basis, as $q$ serves only as a label. Define
$$
 B_\alpha=\int Y_\alpha(x)P_x\,d\mu(x),\qquad
 b_l=\frac{M(m!)^2}{(m-l)!(m+l+1)!},\qquad
 C_\alpha=\frac{B_\alpha}{\sqrt{M b_l}}\quad (l\le m).
$$
Rotational covariance places $B_\alpha$ in the unique angular momentum $l$ component of the orbital matrix space. Since $\operatorname{tr}(P_xP_y)=((1+x\cdot y)/2)^m$, we have $\langle B_\alpha,B_\beta\rangle_{\rm HS}=M b_l\delta_{\alpha\beta}$. Here $b_l=M\int_0^1 t^m P_l^{\rm Leg}(2t-1)\,dt$, and the formula for this integral follows by integrating by parts $l$ times using Rodrigues' formula. For a fixed label, $b_l=1+O_l(1/m)$. Thus the $C_\alpha$ form an orthonormal basis of eigenmatrices in the one-flip sector, with
$$
 \mathscr H_1 C_\alpha=\epsilon_{l,m}C_\alpha,\qquad
 m\epsilon_{l,m}\longrightarrow\omega_\alpha,\qquad
 \|C_\alpha\|\le C'_\alpha M^{-1/2}.
 \tag{7.4}
$$
Here $\epsilon_{l,m}=E_l/g$, so the energy limit follows from the [fixed-angular-momentum expansion](#sec-6). The norm bound follows from (7.3) and $\|Y_\alpha\|_\infty<\infty$.

#### Cross terms from the long-range kernel

For fixed $\alpha$, consider the operator mapping scalar functions to matrices on the one-particle orbital space given by
$$
 U_\alpha f=\int f(x)[P_x,C_\alpha]\,d\mu(x).
$$
Its operator norm from $L^2(d\mu)$ to the Hilbert–Schmidt space satisfies
$$
 \|U_\alpha\|\le C_\alpha'/\sqrt{M m}. \tag{7.5}
$$
Indeed, let $z_x=(B_\alpha-Y_\alpha(x)I)u_x$. The frame identity in (7.3) gives
$$
 \|z_x\|^2\le\int |Y_\alpha(y)-Y_\alpha(x)|^2
          |\langle u_y,u_x\rangle|^2 d\mu(y)\le C_\alpha'/m .
$$
The last step uses the Lipschitz continuity of the spherical harmonic and a Gaussian integral. The commutator $[P_x,B_\alpha]$ equals $|u_x\rangle\langle z_x|-|z_x\rangle\langle u_x|$. After integration, the first term is the product of the frame synthesis operator, of norm 1, and the operator with kernel $f(x)\langle z_x|$. Its Hilbert–Schmidt norm is at most $\sup_x\|z_x\|\cdot\|f\|_2$. The same estimate holds for the second term. Dividing by $\sqrt{M b_l}$ proves (7.5).

As a function of $x$, the matrix $[P_x,C_\alpha]$ contains only spherical harmonics of degrees $0$ through $m$. Thus in the cross terms we may replace $v$ by its spherical harmonic truncation $V_{\le m}$ through degree $m$. By the [spherical harmonic expansion of the Coulomb kernel](#sec-2), the squared Hilbert–Schmidt norm of this kernel with respect to $d\mu$ is
$$
 \sum_{l=0}^m(2l+1)\left(\frac{M\sqrt{2/m}}{2l+1}\right)^2
        =O(m\log(m+1)).
$$
In two dimensions the untruncated kernel $1/|x-y|$ fails to be square integrable near the diagonal, so this norm cannot be applied directly to the original kernel. By (7.5) and the operator norm bound for tensor products,
$$
 \left\|\int\!\!\int v(x,y)
       [P_x,C_\alpha]\otimes[P_y,C_\beta]\,d\mu(x)d\mu(y)\right\|_2
  \le C_{\alpha,\beta}\frac{\sqrt{\log(m+1)}}{m^{3/2}} .
 \tag{7.6}
$$
More precisely, the left-hand side is the norm of $(U_\alpha\otimes U_\beta)V_{\le m}$.

#### Approximate eigenstates indexed by multisets of labels

Let $\Pi_-$ be the orthogonal projection onto the antisymmetric subspace of the tensor product. For an unordered multiset $\boldsymbol\alpha$ of $k$ labels, define
$$
 W_{\boldsymbol\alpha}
 =\left.\Pi_-\left(\bigotimes_{i=1}^k C_{\alpha_i}\right)\Pi_-
                    \right|_{\wedge^k\mathcal K_m}.
$$
The signs of a simultaneous permutation on the two sides cancel, so no ordering of the labels is needed. If the multiplicities of the labels are $n_\gamma$, then for two fixed multisets we have
$$
 \langle W_{\boldsymbol\alpha},W_{\boldsymbol\beta}\rangle_{\rm HS}
 =\mathbf1_{\{\boldsymbol\alpha=\boldsymbol\beta\}}
        \frac{\prod_\gamma n_\gamma!}{(k!)^2}+O(M^{-1}).
 \tag{7.7}
$$
To see this, expand the two antisymmetrizers. When the product of the two permutations is the identity, the contribution is a product of inner products of one-particle orbital matrices. It is nonzero only when the labels match. For any other pair of permutations, the cycle decomposition of their product gives a product of traces. A cycle of length $a$ yields the trace of a product of $2a$ one-particle orbital matrices, bounded in absolute value by $C M^{1-a}$ by (7.4). At least one cycle has length greater than 1, so the remainder is $O(M^{-1})$.

Expand the two commutators in (7.2). When both act on the same factor, they give the exact single-spin-wave energy. When they act on distinct factors, we apply (7.6). Compression to the antisymmetric subspace does not increase the Hilbert–Schmidt norm. We obtain
$$
 \left\|\left(m\mathscr H_k-\sum_i m\epsilon_{l_i,m}\right)
                           W_{\boldsymbol\alpha}\right\|_2
      \le C_{\boldsymbol\alpha}\sqrt{\frac{\log(m+1)}m}=o(1). \tag{7.8}
$$
Thus each multiset contributes at least one direction. Estimate (7.8) alone does not rule out additional levels at lower energies.

### 7.3 Short-distance differences on the sphere

We must rule out two types of states that the construction might miss. The first consists of states whose labels diverge. The second consists of states with several spin flips concentrated at the same point. For the corresponding collision and compactness estimates in a discrete flat band, see [Sections 5.5–5.6 of the analysis of multipair states](../03-Projected-flat-band-superconductivity/paper.md#sec-5). Here the coherent states form a continuous family, and nearby orbitals can be arbitrarily close to parallel. We therefore need separate estimates for nearly coincident points.

Set $h=m^{-1/2}$. For a function $f$ on the sphere, write
$$
 \mathcal G(f)=\int\!\!\int_{\rho(y,z)\le h}
           |f(y)-f(z)|^2\,d\mu(z)d\mu(y).
$$
The following estimates also hold for functions of additional variables, upon integrating those variables against the same measure.

For $h\le b\le1$, we have
$$
 \int d\mu(y)\ \fint_{\rho(y,z)\le b}|f(y)-f(z)|^2 d\mu(z)
        \le C (b/h)^2\mathcal G(f). \tag{7.9}
$$
Here $\fint$ denotes the integral divided by the measure of the cap. To prove (7.9), take $n=\lceil b/h\rceil$. For angular separation $\theta\le b$, divide the great-circle arc joining the two points into $n$ equal segments and rotate both endpoints together. By Cauchy–Schwarz, the rotational average of the squared difference is bounded by $n^2$ times the average squared difference at separation $\theta/n$. Integrate in $\theta$ with density $\sin\theta/(1-\cos b)$ and change variables to $\phi=\theta/n$. On $0\le\phi\le b/n$, the new density is at most $C\sin\phi/(1-\cos h)$ because $b/n\in[h/2,h]$. The $\mu$-measure of a cap of radius $h$ is comparable to 1, which proves (7.9).

Let $S_b$ denote averaging over caps of radius $b$. By Jensen's inequality, $\|f-S_b f\|_2^2$ is bounded by the right-hand side of (7.9). For fixed $b>0$, the kernel of $S_b$ is bounded and square integrable, so the operator is compact on $L^2(d\sigma)$. Multiplication by the square root of the ratio of the measures identifies $L^2(d\mu)$ isometrically with $L^2(d\sigma)$ and leaves the averaging operator unchanged. Thus for fixed $k$, finite spherical harmonic truncations also approximate $S_b^{\otimes k}$ in operator norm with an error independent of $m$.

### 7.4 Vanishing mass in the collision region

Fix $k,B$ and take $\|A\|_2=1$ with $m\langle A,\mathscr H_k A\rangle\le B$. Then $\mathcal D(A)\le4B/m$. Write $a(u)$ for the fermionic annihilation operator acting on the output side of a matrix.

Fix $0<\eta<1/8$. For $\rho(x,y)\ge\eta h$, define
$$
 v_{y|x}=\frac{u_y-\langle u_x,u_y\rangle u_x}
             {\sqrt{1-|\langle u_x,u_y\rangle|^2}},\qquad
 G(x,y)=\|a(v_{y|x})a(u_x)A\|_2.
$$
By (7.3), the denominator is at least $\sqrt{1-e^{-\eta^2/4}}$. On the inner cap $\rho(x,y)<\eta h$, define $G(x,y)$ to be its average over the annulus $\eta h\le\rho(x,y')\le2\eta h$. This avoids orthogonalizing two coincident orbitals. Since the ratio of the areas of the inner cap and the annulus is bounded, $a(u_x)^2=0$ and (7.3) give
$$
 \int\!\!\int G(x,y)^2\,d\mu(x)d\mu(y)\le C_{k,\eta}. \tag{7.10}
$$
In fact, before orthogonalization, the integral of the squared norm after two annihilations is exactly $k(k-1)$.

**Key estimate.** Taking differences in the second variable gives
$$
 \int \mathcal G(G(x,\cdot))\,d\mu(x)\le C_{k,\eta}\mathcal D(A). \tag{7.11}
$$
First consider $y,z$ both outside the inner cap, with $\rho(y,z)\le 2h$. Choose a phase $\alpha$ so that $\langle v_{y|x},\alpha v_{z|x}\rangle$ is real and nonnegative, and let $w$ be the normalization of $v_{y|x}+\alpha v_{z|x}$. The reflection $I-2|w\rangle\langle w|$ fixes $u_x$ and takes $v_{y|x}$ to $-\alpha v_{z|x}$. Set $U=\exp(i\pi\mathrm d\Gamma(|w\rangle\langle w|))$. Moving the unitary past the annihilation operators and integrating along the one-parameter unitary group gives
$$
 \begin{aligned}
 |G(x,y)-G(x,z)|
 &\le\|a(u_x)(UAU^\dagger-A)\|_2\\
 &\le\pi\|a(u_x)T(|w\rangle\langle w|)A\|_2 .
 \end{aligned} \tag{7.12}
$$
In the second step, $w\perp u_x$ allows us to move $a(u_x)$ past the unitary on the left in the integrand. Specifically, $a(u_x)U_k(t)=U_{k-1}(t)a(u_x)$, where $U_j(t)=\exp(it\,\mathrm d\Gamma_j(|w\rangle\langle w|))$.

As in the [great-circle comparison](#sec-2), write $E_{yz}=|u_y\rangle\langle u_z|$ and $b_x=\|[N_x,A]\|_2$. By (7.3),
$$
 w=c_yu_y+c_zu_z+c_xu_x,\quad
 |c_y|+|c_z|\le C_\eta,\quad |c_x|\le C_\eta e^{-c m\rho(x,y)^2}.
$$
We square (7.12) and integrate, treating two groups of terms separately.

* For the four terms without $u_x$, retain the left factor $a(u_x)$ until integration. For fixed $y,z$ and $i,j\in\{y,z\}$,
$$
 \int\|a(u_x)T(E_{ij})A\|_2^2 d\mu(x)=k\,\|T(E_{ij})A\|_2^2 .
$$
Here we have dropped the restriction on $x$ in the integration region to obtain an upper bound. For $\rho(y,z)\le2h$, the short-distance commutator estimate bounds the right-hand side by $C k(b_y^2+b_z^2)$. Each cap of radius $2h$ has bounded $\mu$-measure, so the total contribution is $O_{k,\eta}(\mathcal D(A))$.
* For the terms containing $u_x$, each coefficient has at least one exponentially decaying factor. We may first drop the annihilation operator, whose norm is at most 1. For $E_{xy},E_{yx}$, integrate first in $z$ and then apply the Gaussian-weighted great-circle estimate to integrate in $x,y$. For $E_{xz},E_{zx}$, interchange $y,z$ and use $\rho(y,z)\le2h$ to adjust the constant in the exponent. For $E_{xx}$, integrate the Gaussian and the indicator of the small cap directly. The total is again at most $C_{k,\eta}\mathcal D(A)$.

If one endpoint lies inside the inner cap and the other outside, apply Jensen's inequality to the annular average defining the extension to the inner cap. The replaced endpoint moves by at most $3\eta h$, so the new points are at most $2h$ apart. The only extra factor in the integral is the ratio of the areas of the inner cap and the annulus. If both points lie in the inner cap, the difference vanishes. This proves (7.11).

Take $0<\delta<b<1/2$ and $m$ sufficiently large. Comparing $G(x,y)$ with its average over points within distance $b$ of $y$, we obtain from (7.9)–(7.11)
$$
 \iint_{\rho(x,y)\le\delta} G(x,y)^2 d\mu(x)d\mu(y)
 \le C_{k,\eta,B}\left(b^2+\delta^2/b^2\right).
$$
Indeed, (7.9) bounds the squared difference term by $C b^2m\mathcal D(A)$. For the square of the average, apply Jensen's inequality and interchange the order of integration. With $x$ and the averaging point $z$ fixed, the admissible points $y$ lie in a cap of radius $\delta$. Dividing by the area of a cap of radius $b$ gives the factor $\delta^2/b^2$.

When $\rho(x,y)\ge\eta h$, the original norm $\|a(u_y)a(u_x)A\|_2$ is at most $G(x,y)$. On the inner cap, $\|a(u_y)\|\le1$ and the bound on the measure of the cap directly bound the integral of the original squared norm by $C k\eta^2$. Taking $b=\sqrt\delta$ and sending first $\delta\downarrow0$ and then $\eta\downarrow0$ gives
$$
 \lim_{\delta\downarrow0}\limsup_{m\to\infty}
 \iint_{\rho(x,y)\le\delta}
       \|a(u_y)a(u_x)A\|_2^2\,d\mu(x)d\mu(y)=0. \tag{7.13}
$$
The estimate is uniform over all unit states subject to the given energy bound. Since $\mathcal D(A^\dagger)=\mathcal D(A)$, it holds for adjoint matrices as well.

### 7.5 Frame reconstruction and compactness

For an ordered tuple $\mathbf x=(x_1,\ldots,x_k)$, write $w_{\mathbf x}=u_{x_1}\wedge\cdots\wedge u_{x_k}$, with the convention that a wedge of orthonormal vectors has norm one. We use the product measure $d\mu^k$ below. By (7.3),
$$
 \int |w_{\mathbf x}\rangle\langle w_{\mathbf x}|\,d\mu^k=k!I.
$$
Fixing the first point and integrating over the remaining variables gives $(k-1)!N_{x_1}$. Fixing the first two points gives
$$
 \int \|A w_{\mathbf x}\|^2\prod_{i=3}^k d\mu(x_i)
  =(k-2)!\,\|a(u_{x_2})a(u_{x_1})A^\dagger\|_2^2 .
$$
Thus by (7.13), in the limits taken there, configurations with any two points at distance at most $\delta$ make a vanishing contribution to $\int\|Aw_{\mathbf x}\|^2$. For $k=1$ there are no collisions and we omit this step.

#### A scalar function away from collisions

Fix $\delta>0$. On configurations with all pairwise distances greater than $\delta$, the one-particle Gram matrix converges uniformly to the identity. Write
$$
 a(\mathbf x)=\langle w_{\mathbf x},A w_{\mathbf x}\rangle/\|w_{\mathbf x}\|^2,\qquad
 e(\mathbf x)=Aw_{\mathbf x}-a(\mathbf x)w_{\mathbf x}.
$$
The scalar $a$ is independent of the phase choices for the individual spinors. The same decomposition for $A^\dagger$ gives the scalar $\bar a$ and a remainder denoted by $e'$. On this region of separated configurations,
$$
 \int\bigl(\|e(\mathbf x)\|^2+\|e'(\mathbf x)\|^2\bigr)d\mu^k
       \le C_k\mathcal D(A). \tag{7.14}
$$
Indeed, the kernel of $\sum_i (I-N_{x_i})$ is the span of $w_{\mathbf x}$, and the operator is bounded below by $1/2$ on its orthogonal complement. To see this, the one-particle matrix $\sum_i P_{x_i}$ has $k$ positive eigenvalues with sum $k$, the smallest being at least $1/2$. In the $k$-particle space, omitting any one of them decreases the sum by at least $1/2$. Moreover, $(I-N_{x_i})Aw_{\mathbf x}=[A,N_{x_i}]w_{\mathbf x}$. Keeping $x_i$ fixed, integrating over the remaining variables, and using $(k-1)!N_{x_i}\le(k-1)!I$ proves (7.14).

For two such configurations that differ only by moving one point a distance at most $h$, we have $|\langle w_{\mathbf y},w_{\mathbf x}\rangle|\ge c_k>0$. The leading term of the overlap determinant is the overlap of the orbitals before and after the move. The remaining terms are exponentially small. Expanding $\langle w_{\mathbf y},Aw_{\mathbf x}\rangle$ from the two sides gives
$$
 |a(\mathbf x)-a(\mathbf y)|
 \le C_k(\|e(\mathbf x)\|+\|e'(\mathbf y)\|).
$$
Let $\chi$ be zero when the minimum pairwise distance is at most $2\delta$, equal to 1 when it is at least $3\delta$, and linear in between. For $k=1$ take it identically equal to 1. Set $f=\chi a$, extending by zero wherever the product is undefined. By (7.13), (7.14), and the Lipschitz bound on $\chi$,
$$
 \begin{aligned}
 &\|f\|_2^2\le C_k,\qquad
 \sum_{i=1}^k\mathcal G_i(f)\le C_{k,\delta,B}/m,\\
 &\lim_{\delta\downarrow0}\limsup_{m\to\infty}
      \int\|A w_{\mathbf x}-f(\mathbf x)w_{\mathbf x}\|^2d\mu^k=0 .
 \end{aligned} \tag{7.15}
$$
Here $\mathcal G_i$ denotes the short-distance difference form in coordinate $i$, integrated over all remaining coordinates. At fixed $\delta$, take $m$ large enough that $h<\delta$. If either endpoint of a one-coordinate step of length at most $h$ has $\chi\ne0$, both configurations have all mutual distances greater than $\delta$, where the preceding estimate for $a$ applies. We used the bounded $\mu$-measure of a cap of radius $h$ and the fact that the extra squared difference due to the cutoff is bounded by $C h^2/\delta^2$ times the squared modulus of the original scalar.

#### Reconstruction

Define
$$
 \mathcal R(f)=\frac1{k!}\int f(\mathbf x)
                  |w_{\mathbf x}\rangle\langle w_{\mathbf x}|\,d\mu^k .
$$
Define $(F\xi)(\mathbf x)=\langle w_{\mathbf x},\xi\rangle/\sqrt{k!}$. The frame identity gives $F^*F=I$. Let $Q$ have vector kernel $(Aw_{\mathbf x}-f(\mathbf x)w_{\mathbf x})/\sqrt{k!}$. Then $A-\mathcal R(f)=QF$ and $\|QF\|_2\le\|Q\|_2$. Applying this factorization with $A=0$ and using $\|w_{\mathbf x}\|\le1$ also gives $\|\mathcal R(f)\|_2\le\|f\|_2/\sqrt{k!}$. In general,
$$
 \|A-\mathcal R(f)\|_2^2\le
 \frac1{k!}\int\|A w_{\mathbf x}-f(\mathbf x)w_{\mathbf x}\|^2d\mu^k.
$$
For any prescribed accuracy, first use (7.15) to choose $\delta$ small. By (7.9) and (7.15), the $L^2$ distance between $f$ and $S_b^{\otimes k}f$ is at most $C_{k,\delta,B} b$, so we may next choose $b$ small. Once $b$ is fixed, compactness of the cap averaging operator allows approximation by finitely many products of spherical harmonics, with a cutoff independent of $m$. For each such product,
$$
 \mathcal R\left(M^{-k/2}\prod_iY_{\alpha_i}(x_i)\right)
       =\left(\prod_i\sqrt{b_{l_i}}\right)W_{\boldsymbol\alpha}.
$$
This follows from $w_{\mathbf x}=\sqrt{k!}\Pi_-\bigotimes_i u_{x_i}$. Thus for every $\varepsilon>0$ there exists a cutoff $J$ independent of $m$ such that
$$
 \operatorname{dist}_2\bigl(A,\operatorname{span}
   \{W_{\boldsymbol\alpha}: l_i\le J\ \forall i\}\bigr)<\varepsilon .
 \tag{7.16}
$$
For all sufficiently large $m$, this holds simultaneously for all unit matrix states satisfying $m\langle A,\mathscr H_k A\rangle\le B$. Here a unit state simply means a matrix of Hilbert–Schmidt norm 1.

### 7.6 Comparing multiplicities and recovering all spin sectors

The sector with no flipped spins consists solely of the filled-band state. For the other sectors, take any bounded interval $I$ whose endpoints avoid all finite sums of the energies $\omega_\alpha$. For a window containing zero, we may choose a negative left endpoint. Fix $k$ and initially allow $l=0$. Only finitely many multisets of $k$ labels have target energies in $I$. By (7.7) and (7.8), projecting the corresponding $W_{\boldsymbol\alpha}$ onto the actual spectral subspace of $m\mathscr H_k$ for $I$ changes each matrix by $o(1)$ in norm and hence gives the desired lower bound on the dimension.

If the actual spectral subspace had strictly larger dimension for infinitely many sizes, we could choose in it a unit state $A_m$ orthogonal to all the matrices with target energies in $I$. Apply (7.16) to $A_m$ with $\varepsilon=1/2$. The target energies of the finitely many remaining multisets retained in (7.16) lie at strictly positive distance from $I$. By (7.8), their projections onto the actual spectral subspace for $I$ tend to zero. Thus the inner products of $A_m$ with all retained directions tend to zero. Their Gram matrix is uniformly invertible by (7.7), contradicting (7.16). The count in each window is therefore eventually correct. Shrinking the windows to arbitrarily small neighborhoods of the target energies gives convergence of the ordered levels.

For $k\le M/2$, fixing the number $k$ of flipped spins fixes a spin projection. For each total spin $M/2-r$ with $0\le r\le k$, only one weight of each copy of the representation occurs at this projection. By spin rotation symmetry, subtracting the spectrum for $k-1$ from that for $k$, level by level with multiplicities, leaves precisely the sector of total spin $M/2-k$ at the chosen projection. In the corresponding subtraction of limiting multiset counts, adjoining a zero label to each multiset of length $k-1$ gives a bijection onto the multisets of length $k$ containing at least one zero label. Only multisets with all labels nonzero remain, proving (7.1). If an endpoint happens to be a limiting level of another total spin sector, enlarge and shrink the interval slightly so that the new endpoints avoid all finite sums. The limiting spectrum for fixed $r$ is locally finite, so both adjustments can preserve the count in this spin sector. This determines the count in the original interval as well.

The uniform spin estimate $\mathcal K\ge cr/m$ restricts $r$ to a finite set depending only on the window. Decreasing $c$ to at most $\sqrt{\pi/2}$ also excludes all larger $r$ from the limiting spectrum there. Exact spin symmetry gives each orbital state $M-2r+1$ spin projections. The minimum rescaled energy for fixed $r\ge2$ tends to $r\sqrt{\pi/2}$, whereas the $r=1$, $l=1$ level tends to $\sqrt{\pi/2}$. Strict ordering of the one-wave energies now singles out this level on every sufficiently large sphere. Its energy is exactly $gC_m/(m+2)$ and its multiplicity is $3(M-1)=3m$, proving the [neutral gap theorem](#sec-2). ∎

<a name="sec-8"></a>

## 8. Conclusions

The charge gap and the first neutral excitation have different size dependences even though the same exchange integral enters both calculations. For the charge gap, cumulative occupations give a bound on every many-body state, and radial spin textures attain its leading coefficient in the limit. The term $g\sqrt{2/m}$ in the second difference is the combined uniform electrostatic energy of the two charged sectors. Once this energy and the affine reference are removed, the dilute cost per unit charge is $g\sqrt{\pi/32}$. These bounds alone do not identify the exact charged minimizers at finite flux or the coefficient of order $m^{-1}$ in the charge gap.

At $N=M$ the entire ferromagnetic multiplet has zero excitation energy. Above it, the first positive level has exactly $3m$ states for sufficiently large $m$. For a total spin deficit $r$, the limiting orbital count is that of unordered multisets of $r$ nonconstant spherical harmonics. This additive description holds in bounded windows after rescaling by $m/g$ and allows splittings within a cluster at finite flux. All of these conclusions concern zero Zeeman splitting and the Coulomb interaction projected onto the lowest Landau level.
