# Spin textures and binding of like charges in a quantum Hall ferromagnet at filling one

**Abstract.** We study the quantum Hall ferromagnet at filling one with Coulomb repulsion projected onto the lowest Landau level in a layer of zero thickness. On a sphere with $m$ flux quanta, write $M=m+1$ and $g=e^2/(\epsilon\ell_B)$. For one added or removed electron at zero Zeeman splitting, all limits of macroscopic spin moments within $o(g/\sqrt m)$ of the ground energy are mixtures of moments of rotated radial textures. At the electrostatic scale $g/\sqrt m$, integer electron counts and local spin constraints yield a variational limit over rational or antirational maps at each fixed charge. Their Jacobians determine the conditional charge density. For one charge, the electrostatic cost is strictly convex in the magnetization. With splitting $2hg/(M\sqrt{2m})$ and fixed $h$, two like charges favor separate spheres for $0\le h\le1$ and a common sphere for $h\ge100$ as $m\to\infty$. A separate lower bound proves binding at fixed sufficiently small positive splitting. On the infinite plane in this regime, removing overall magnetic translations yields isolated ground levels for net charges $\pm e,\pm2e,\pm3e$, with exponential localization in relative distances. In the direct sum over spin-flip numbers, the internal essential spectrum fills the half-line starting one splitting above the ground energy.

<a name="sec-1"></a>

## 1. Introduction

A skyrmion in a quantum Hall ferromagnet distributes charge over many magnetic lengths through a gradual rotation of the spin. Spreading the texture lowers its electrostatic self-energy but increases the number of reversed spins in a Zeeman field. For two like charges, cancellation of their transverse spins far from the centers could save enough Zeeman energy to overcome their mutual repulsion. To establish binding microscopically, one must bound the energy of an isolated charge from below even for correlated states. One must then determine whether the energy gain corresponds to a bound state of the relative motion on the infinite plane.

We consider a layer of zero thickness with two spin components, no Landau-level mixing and an unscreened Coulomb interaction. The magnetic length $\ell_B$ fixes the unit of energy $g=e^2/(\epsilon\ell_B)$. On a sphere pierced by $m$ flux quanta the filled spin-up band has $M=m+1$ electrons. We write $N=M+dk$ with $k\ge1$ fixed and $d=\pm1$. Thus $d$ records the sign of the change in electron number, and the electric charge relative to the filled band is $-dk$ in units of $e>0$. The orbital magnetic field is present even when the Zeeman splitting vanishes.

At zero splitting, consider a single charge with energy within $o(g/\sqrt m)$ of the minimum in its sector. A sharp bound on orbital transitions along great circles and a lower bound from integer occupation numbers force the rotationally averaged spin correlation to approach $\cos\theta$ at each angular separation $0<\theta<\pi$. In any subsequential limit, the joint spin moments describe a random field $x\mapsto Ax$, with $A$ orthogonal and $\det A=d$. This formulation detects the texture even in a state invariant under spin rotations, where the one-point spin expectation vanishes.

At excess energies of order $g/\sqrt m$, the charge can redistribute over the sphere. The limiting field for one charge is a Möbius or anti-Möbius map, and its area Jacobian gives the conditional charge density. The minimum electrostatic cost relative to a uniform density is a strictly convex function $\Phi(p)$ of the length $p$ of the mean spin. A splitting $2hg/(M\sqrt{2m})$ selects $\Phi'(p)=h$ for $h\ge0$, with initial slope $dp/dh=1/2$. For several charges the local constraint bounds the covering multiplicity by $k$. We recover the opposite bound by counting electrons in orbital subspaces associated with small spherical caps. This step ensures that all $k$ charges contribute to the limiting texture.

We compare two distributions of like charges on identical, noninteracting spheres, keeping the total charge fixed and retaining the electrostatic energy of the uniform net charge on each sphere. At fixed $h$ the charges favor separate spheres for $0\le h\le1$ and a common sphere for $h\ge100$. At fixed physical splitting $\tau g>0$, however, $h=\tau M\sqrt{2m}/2$ grows with $m$, beyond the range of uniform convergence to the spherical variational limit.

A separate estimate on shrinking angular scales gives strict binding at every sufficiently small fixed $\tau>0$. In the joint limit $\tau\downarrow0$, $M\tau^{2/3}\to\infty$, the gain from binding divided by $g\tau^{1/3}$ diverges. A nonconstant local spin field of degree one would have a logarithmically divergent spin deficit. The proof also excludes a diffuse distribution of spin flips by controlling the sum of their mean-square contributions over many windows. Higher-degree trial textures can avoid this divergence.

Finally we pass to the electron–hole representation relative to the filled spin-up band. At fixed $\tau>0$ the spherical spectral infima converge to their planar values after subtraction of an affine function of the particle number. At nonzero net charge we factor out simultaneous magnetic translations and compare all cluster decompositions. For charges $\pm e,\pm2e,\pm3e$ at sufficiently small positive splitting, the lowest dissociation channel consists of the charged ground state and a distant neutral spin wave. The internal ground energy is an isolated eigenvalue of finite multiplicity, one Zeeman splitting below the essential spectrum.

<a name="sec-2"></a>

## 2. Radial rigidity for a single charge

[Small-system calculations on the sphere](https://arxiv.org/pdf/cond-mat/9507054#page=2) suggested a radial texture, and [Yoshioka](https://arxiv.org/pdf/cond-mat/9806363#page=3) obtained its semiclassical spin correlations. Exact many-body states for a [hard-core interaction](https://arxiv.org/pdf/cond-mat/9510080#page=3) and [Hartree–Fock trial states on the sphere](https://arxiv.org/pdf/cond-mat/9612210#page=20) provide explicit examples. The first step in the Coulomb problem is to determine how closely an arbitrary state must approach the minimum energy before these correlations become unavoidable.

### 2.1 Energy precision and macroscopic spin observables

Let $H_m(N)$ be the [Coulomb Hamiltonian on the sphere](../04-Charge-and-neutral-spectra/paper.md#sec-2) at zero Zeeman splitting. The sphere has radius $\sqrt{m/2}\,\ell_B$, and the potential is $e^2/(\epsilon r)$ at three-dimensional chord distance $r$. We project onto the lowest Landau level with $M=m+1$ orbitals per spin and use the energy unit $g=e^2/(\epsilon\ell_B)$. Fix the sign of the electron-number change in
$$
 N=M+d,\qquad d\in\{-1,+1\}.
$$
Let $E_m(N)$ be the lowest energy in this particle-number sector. We consider arbitrary sequences of pure or mixed states subject only to the energy condition
$$
 \boxed{\qquad \langle H_m(N)\rangle-E_m(N)=o(g/\sqrt m).\qquad} \tag{2.1}
$$
In particular, every exact Coulomb ground state satisfies (2.1). We make no assumptions on the wave function, total spin, or orbital angular momentum. For a mixed state $\rho$, we interpret all norm and inner product estimates for $A\psi$ below in terms of the Hilbert–Schmidt norm and inner product of $A\sqrt\rho$. Individual pure components need not satisfy (2.1).

For points $x$ on the unit sphere, let $d\sigma$ denote the uniform probability measure. Set $z_xz_x^\dagger=(I+x\cdot\boldsymbol\sigma)/2$, $u_x=z_x^{\otimes m}$, and $P_x=|u_x\rangle\langle u_x|$. In the Pauli matrix normalization, the local spin and its macroscopic averages are
$$
 {\bf s}(x)=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),\qquad
 {\bf M}_m(f)=\int f(x){\bf s}(x)\,d\sigma(x).
 \tag{2.2}
$$
The physical total spin is $\mathbf S_{\rm tot}=(M/2)\mathbf M_m(1)$. This coherent-state convention fixes the relative orientation of physical space and spin space.

**Theorem 2.1. Total spin and spatial correlations.** Fix $0<\theta<\pi$, choose $x\cdot z=\cos\theta$, and let $R$ have the Haar probability distribution on $SO(3)$. Then
$$
 \begin{aligned}
 \lim_{m\to\infty}
   \int_{SO(3)}\langle {\bf s}(Rx)\cdot{\bf s}(Rz)\rangle\,dR
    &=\cos\theta ,\\
 \lim_{m\to\infty} M^{-2}\langle{\bf S}_{\rm tot}^2\rangle&=0 .
 \end{aligned} \tag{2.3}
$$
For a state of definite total spin $S$, the second limit reads $S/M\to0$. In the highest-weight component with one electron removed, the number of down spins is $m/2-o(m)$. This does not establish that every finite-size ground state has the minimum possible total spin.

**Theorem 2.2. All macroscopic spin moments and the orientation of the texture.** Every sequence satisfying (2.1) admits a subsequence and a probability measure $\pi$ supported on
$$
 \mathcal R_d=\{A\in O(3):\det A=d\}
$$
such that, along this subsequence, for every finite collection of continuous test functions and every choice of spin components,
$$
 \boxed{\displaystyle
 \lim_{m\to\infty}
  \left\langle\prod_{j=1}^k M_m^{a_j}(f_j)\right\rangle
   =\int_{\mathcal R_d}
        \prod_{j=1}^k\left[\int f_j(x)(Ax)_{a_j}\,d\sigma(x)\right]
            d\pi(A).} \tag{2.4}
$$
Every subsequential limit has this form. Conversely, every such probability mixture can be realized by states satisfying (2.1). In particular, if at each size we take the normalized projection onto the ground-state subspace, then $\pi$ is the uniform measure on the corresponding component, and convergence holds along the full sequence.

Thus each sample of the limiting field has unit length and wraps the sphere once. With one electron removed, it is a global spin rotation of $-x$. With one electron added, it is a global spin rotation of $x$. For the matrix of observables
$$
 B^{(m)}_{ab}=3 M_m^a(x_b)
$$
equation (2.4) gives, in particular, $\langle\det B^{(m)}\rangle\to d$, where the factors in each cubic monomial may be taken in any fixed order or fully symmetrized. In a uniform mixture over all orientations within a component, the one-point spin expectation vanishes, yet (2.3) and this three-point statistic still reveal the texture and its orientation.

**Theorem 2.3. Necessity of the energy precision.** If we relax (2.1) to $O(g/\sqrt m)$, there exist Slater determinants satisfying the relaxed bound for which the length of the total spin expectation is of order $M$. Knowing that $g\langle W_m\rangle$ tends to $\sqrt{\pi/32}\,g$ after the uniform term of Section 2.2 is subtracted is insufficient to deduce (2.3), even if the error is known to be of order $m^{-1/2}$.

#### Two bounds on orbital transitions

The upper bound starts with the strength of transitions between coherent orbitals a few magnetic lengths apart. We extend it along a great circle and sharpen it using positivity of the spin correlation kernel. For the lower bound, choose any axis and count the electrons in the $i+1$ orbitals of highest angular momentum projection. The count has integer spectrum. Summing the resulting variance inequalities over all $i$ forces the transition strength to saturate the upper bound in the limit.

### 2.2 Charge harmonics and the energy bound

We henceforth measure energies in units of $g$. Set $T(B)=\mathrm d\Gamma(B\otimes I_{\rm spin})-\operatorname{tr}B$ and $D_x=T(P_x)$. The operator obtained by subtracting the uniform charge term and the exchange integral are
$$
 W_m=H_m(N)/g-\tfrac12\big(\sqrt{2/m}\,N^2-C_m N\big),\qquad
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
The [single-charge trial states](../04-Charge-and-neutral-spectra/paper.md#sec-4) and the [lower bound with an electrostatic correction](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md) give
$$
 \frac{C_m}4-O(m^{-3/4})\le\min\operatorname{spec} W_m
           \le \frac{m}{M}\frac{C_m}4 .
$$
Thus (2.1) is equivalent to $\langle W_m\rangle=C_m/4+o(m^{-1/2})$. We will need this precision for the low-degree spherical harmonics.

Equip the one-particle orbital matrices with the Hilbert–Schmidt inner product. Choose an orthonormal basis $A_{l r}$ adapted to the decomposition under rotations, with $0\le l\le m$ and $2l+1$ matrices at each fixed $l$. Define
$$
 \begin{gathered}
 L_l=l(l+1),\qquad X_l=L_l/m,\qquad
 p_l=\frac{(2l+1)(m!)^2}{(m-l)!(m+l+1)!},\\
 d_l=\frac1{2l+1}\sum_r
     \langle T(A_{lr})^\dagger T(A_{lr})\rangle,\qquad
 \nu_m=\sum_{l=0}^m M p_l d_l\,\delta_{X_l}.
 \end{gathered}\tag{2.5}
$$
Here the $d_l$ are nonnegative spectral weights, with $d_0=1/M$. The number $p_l$ is the squared norm of the projection of $P_x$ onto the irreducible subspace of degree $l$.

The [analysis of charge harmonics in near-ground states](../../supplementary/Quantum-Hall-ferromagnets/复核/近基态的电荷谐波.md) proves that
$$
 \begin{aligned}
 \|\nu_m\|=M\int\langle D_x^2\rangle\,d\sigma(x)&\longrightarrow1,
       &\nu_m&\ \Longrightarrow\ v e^{-v}dv,\\
 \int_{v>0}\frac{d\nu_m(v)}v&\longrightarrow 1,
       &\frac1m\sum_{1\le l\le\sqrt m}\frac{M^2d_l}{L_l}
       &\longrightarrow0 .
 \end{aligned}\tag{2.6}
$$
With one electron removed, the first limit also implies
$$
 M\int\langle n_{x\uparrow}n_{x\downarrow}\rangle\,d\sigma(x)
       =\tfrac12(\|\nu_m\|-1)\longrightarrow0 ,
 \tag{2.7}
$$
where $n_{x\sigma}$ is the corresponding spin occupation number in the coherent orbital $u_x$. The mean probability that the orbital is empty, multiplied by $M$, tends to 1. Here we used $D_x^2=1-\rho_x+2n_{x\uparrow}n_{x\downarrow}$, where $\rho_x$ is the total occupation.

To explain how the energy gives (2.6), write $\mathcal G(s)=\int(v+s)^{-1}d\nu_m(v)$ and $v_m(s)=\sum_l p_l X_l/(X_l+s)$. By the [cumulative charge identity (3.6)](../04-Charge-and-neutral-spectra/paper.md#sec-3), $\mathcal G(s)-v_m(s)$ is a sum of nonnegative terms and also controls $\|\nu_m\|-1$ on any fixed compact interval in the positive half-line. The density-squared term in the Coulomb energy is a constant times an integral of $\mathcal G$ with positive weight. As the energy approaches the lower bound, the Stieltjes transform at every fixed positive $s$ approaches $v_m(s)$. This determines the first line of (2.6).

To control $\mathcal G^\circ(s)=\mathcal G(s)-1/(Ms)$ down to $s=0$, first subtract the constant spherical harmonic. Set $\epsilon=1/(4m)$ and compare $\mathcal G^\circ$ with $v_m$ at $\epsilon+t$, integrating with weight $dt/\sqrt t$. For $t\ge m^{-1/2}$, using $\mathcal G^\circ(s)\ge v_m(s)-1/(Ms)$ costs at most $O(m^{-3/4})$ in the integral. On the remaining interval, monotonicity and the lower bound at the right endpoint give $\mathcal G^\circ\ge1-O(m^{-1/2}\log m)$, while $v_m\le1$. Since the error in (2.1) is $o(m^{-1/2})$ in these units, a positive excess of order one cannot persist on an interval where $t\asymp1/m$. The first positive spectral point $X_1=2/m$ then gives control down to zero, yielding the second line of (2.6). The accompanying derivation gives sharper quantitative estimates using the remainder in Jensen's inequality.

### 2.3 Coherent orbital transitions along a great circle

Write $y=\sin^2(\theta/2)$ with $x\cdot z=\cos\theta$, and define
$$
 F_m(y)=\int_{SO(3)}
      \big\langle T(E_{Rx,Rz})^\dagger T(E_{Rx,Rz})\big\rangle\,dR,
 \qquad E_{xz}=|u_x\rangle\langle u_z|.
 \tag{2.8}
$$
This quantity is independent of the phases of the coherent states. We rotate the initial and final points together without averaging over spin. For all $y$ it satisfies
$$
 0\le F_m(y)\le C(y+1/m).
 \tag{2.9}
$$
The proof of the [charge–neutral comparison bound (2.12)](../04-Charge-and-neutral-spectra/paper.md#sec-2) uses only the commutators of $T$, bounds on the norms of rank-one operators, and $M\int\langle D_x^2\rangle d\sigma=O(1)$. It does not require the particle number to be exactly $M$, so (2.6) makes it applicable here.

#### 2.3.1 Separation by a fixed number of magnetic lengths

Write $\mathsf P_l$ for the Legendre polynomial. The [analysis of coherent orbital transitions at two scales](../../supplementary/Quantum-Hall-ferromagnets/复核/相干轨道跃迁的两种尺度.md) gives the exact formulas
$$
 \begin{aligned}
 F_m(y)&=\sum_{l=0}^m p_l(y)d_l,\\
 p_l(y)&=p_l(0)\,(1-y)^m\,\mathsf P_l\left(\frac{1+y}{1-y}\right),\\
 \int_0^1p_l(y)\,dy&=\frac{2l+1}{M^2},\qquad
 \frac{\int_0^1 y p_l(y)\,dy}{\int_0^1 p_l(y)\,dy}
   =\frac1{m+2}+\frac{L_l}{(m+2)^2}.
 \end{aligned}\tag{2.10}
$$
On the right-hand side of the second line, the coefficient $p_l$ from (2.5) is $p_l(0)$, with $(1-y)^m$ as a multiplicative factor. At $y=1$ we take the continuous extension. For $y=s^2/m$ with fixed $s\ge0$, the same analysis deduces from (2.6) and (2.9) that
$$
 \lim_{m\to\infty}M F_m(s^2/m)
   =e^{-s^2}\int_0^\infty v e^{-v} I_0(2s\sqrt v)\,dv=1+s^2
 \tag{2.11}
$$
uniformly on compact intervals of $s$. Here $I_0(2s\sqrt v)=\sum_{n\ge0}(s^2v)^n/(n!)^2$. Because $p_l(y)/p_l(0)$ can grow at large $l$, weak convergence alone does not justify substituting (2.6). The coefficients of the Legendre polynomials expanded about $1$ are nonnegative. Comparing the tail with (2.9) at a slightly larger fixed value of $s$ therefore gives uniform integrability.

#### 2.3.2 Separation by a fixed angle

Now fix $0<\theta<\pi$. Divide a great-circle arc of length $\theta$ into $n\sim\theta\sqrt m/(2s)$ equal segments, where $s$ is a large constant. The $n+1$ coherent orbitals along the arc are nearly orthogonal. The [sharp path bound for coherent orbitals](../../supplementary/Quantum-Hall-ferromagnets/复核/相干轨道的锐路径界.md) uses the inverse square root of their Gram matrix. Orthogonalization changes the root mean square of each nearest-neighbor transition amplitude by at most $C(1+s)e^{-cs^2}/\sqrt m$. Achieving this scale requires (2.9). An operator norm estimate alone would lose a factor of $\sqrt m$.

In the subspace in which all these orthogonal orbitals are singly occupied, the squared modulus of the spin-independent transition operator from one orbital to another is twice the singlet projection for the two spins. On a spin chain with $n$ edges, the singlet projections satisfy
$$
 p^-_{0n}\ \le\ n\sum_{i=0}^{n-1}p^-_{i,i+1}.
$$
The constant is exactly 1. A weighted square inequality for two spin differences at three sites allows successive segments to be combined. The probability of leaving the subspace of single occupation at every site is at most $C(n+1)/m$. This error enters only once, when estimating the transition between the endpoints of the full arc. Thus (2.11) gives
$$
 \limsup_{m\to\infty}\sqrt{F_m(\sin^2(\theta/2))}
 \le\frac{\theta}{2s}\big(\sqrt{1+s^2}+C(1+s)e^{-cs^2}\big)+C e^{-cs^2}.
$$
Taking first $m\to\infty$ and then $s\to\infty$ yields
$$
 \limsup_m F_m(\sin^2(\theta/2))\le \theta^2/4 .
 \tag{2.12}
$$

### 2.4 The chord bound from positivity of spin correlations

Write
$$
 C_m^{\rm s}(x\cdot z)=
       \int\langle{\bf s}(Rx)\cdot{\bf s}(Rz)\rangle\,dR,\qquad
 C_m^{\rm d}(x\cdot z)=
       \int\langle D_{Rx}D_{Rz}\rangle\,dR .
$$
The rotational average is invariant under interchange of the two points, so both kernels are real and symmetric. By (2.6) and Cauchy–Schwarz, $|C_m^{\rm d}|\le\|\nu_m\|/M$. We have the exact identity
$$
 \boxed{\quad
 F_m(y)=\tfrac12-\tfrac12\big[C_m^{\rm s}(1-2y)+C_m^{\rm d}(1-2y)\big]
                 +(1-y)^m .
 \quad} \tag{2.13}
$$
For the proof, write $R_{xz}=\sum_\alpha c^\dagger_{x\alpha}c_{z\alpha}$ and $a=\langle u_x,u_z\rangle$, so that $T(E_{xz})=R_{xz}-\bar a$. The anticommutation relations and $\sum_i\sigma^i_{ab}\sigma^i_{cd}=2\delta_{ad}\delta_{bc}-\delta_{ab}\delta_{cd}$ give
$$
 T(E_{xz})^\dagger T(E_{xz})
 =\rho_z-\tfrac12(\rho_z\rho_x+{\bf s}(z)\cdot{\bf s}(x))
        +\bar a R_{xz}^\dagger-aR_{xz}+|a|^2 .
$$
The two terms linear in the transition operators cancel upon interchanging the points, and $|a|^2=(1-y)^m$. Substituting $\rho_z=1+D_z$ and averaging over rotations gives (2.13).

The kernel $C_m^{\rm s}$ is positive definite on the sphere. Its quadratic form on any test function is a sum of expectations of squared moduli of the three spin averages, averaged over rotations. The spherical harmonic expansion of a coherent projection stops at degree $m$, so the addition theorem gives
$$
 C_m^{\rm s}(t)=\sum_{l=0}^m b_{m,l}\mathsf P_l(t),\qquad
 b_{m,l}\ge0,\qquad \sum_l b_{m,l}=C_m^{\rm s}(1)\le3 .
$$
The last bound also follows directly from $\mathbf s(x)^2=3(1-D_x^2)$. From any subsequence we can extract a further subsequence along which $b_{m,l}\to b_l$ for each fixed $l$. For $-1<t<1$, we have $\mathsf P_l(t)\to0$ by the integral representation $\mathsf P_l(t)=\pi^{-1}\int_0^\pi(t+i\sqrt{1-t^2}\cos v)^l\,dv$ and dominated convergence. Thus along this subsequence, at every interior point,
$$
 C_m^{\rm s}(t)\to C(t)=\sum_{l\ge0}b_l\mathsf P_l(t),\qquad
 F_m(y)\to F(y)=\tfrac12[1-C(1-2y)] .
 \tag{2.14}
$$
Since $\sum b_l\le3$, the limiting series converges uniformly on the closed interval. The continuous extension of $C$ at $t=1$ need not agree with the limit of the coincident-point observable on finite spheres.

By (2.12) and nonnegativity, $F(y)\to0$ as $y\downarrow0$, so $\sum b_l=C(1)=1$. Using $\mathsf P'_l(1)=L_l/2$ and Fatou's lemma, we find
$$
 \frac12\sum_l b_l L_l
 \le\liminf_{t\uparrow1}\frac{1-C(t)}{1-t}
 \le1 .
$$
The last step follows from (2.12) with $t=\cos\theta$. On the other hand, for $-1\le t\le1$ we have
$$
 0\le1-\mathsf P_l(t)\le(1-t)L_l/2 .
$$
For example, integrate $\mathsf P_l'=\sum_{j=l-1,l-3,\ldots\ge0}(2j+1)\mathsf P_j$ from $t$ to 1 and use $|\mathsf P_j|\le1$. Substitution into (2.14) gives the chord-length bound, sharper than (2.12),
$$
 \boxed{\quad 0\le F(y)\le y,\qquad 0<y<1 .\quad} \tag{2.15}
$$
Any factor lost in the path estimate of Section 2.3 would reappear here.

### 2.5 Saturation by integer charge counts

The [lower bound on macroscopic transitions from cumulative charge](../../supplementary/Quantum-Hall-ferromagnets/复核/累计电荷与宏观跃迁下界.md) gives
$$
 \boxed{\qquad \frac12\int_0^1 y^{-3/2}F(y)\,dy\ge1 .\qquad} \tag{2.16}
$$
We explain the normalization on which this bound depends. Let $Q_i(x)$ project onto the $i+1$ orbitals starting at the highest weight along $x$, with $0\le i<m$, and let $Z_i=T(Q_i)$. Its spectrum consists of integers, and its rotational average is $\int Z_i\,d\sigma=(i+1)d/M$. Consequently,
$$
 \int\langle Z_i^2\rangle\,d\sigma
     -\left(\frac{i+1}M\right)^2
 \ge\frac{(i+1)(m-i)}{M^2}.
$$
After removing the scalar component in the expansion of $Q_i$, the squared norms of the components of degree $l$ multiplied by $L_l/[(i+1)(m-i)]$ are precisely the squared moduli of the entries of an orthogonal matrix. Indeed, with $X=-\Delta_{S^2}/m$, the matrices $X^{1/2}Q_i/\sqrt{(i+1)(m-i)/m}$ form an orthonormal system. [Section 3.3 of the charge-gap analysis](../04-Charge-and-neutral-spectra/paper.md#sec-3) derives this orthonormality from the three-term recurrence given there in Section 3.1, Eq. (3.4). They have exactly $m$ coordinates along the axisymmetric matrix directions of angular momenta $l=1,\ldots,m$. Summing the variance bound above row by row gives
$$
 \frac1m\sum_{l=1}^m\frac{M^2 d_l}{L_l}\ge1.
 \tag{2.17}
$$

By (2.6), the sum over $l\le\sqrt m$ tends to zero. Group the terms with $\sqrt m<l<\delta m$ into dyadic intervals. In each group $h\le l<2h$, the first moment in (2.10) shows that at least half the mass of $p_l(y)$ lies in $0\le y\le C h^2/m^2$. Integrating (2.9) over this interval bounds the contribution of the group to (2.17) by $C h/m$ and that of all such groups by $C\delta$. Thus the leading contribution to (2.17) must come from angular momenta $l$ of order $m$.

For the remaining terms $l\ge\delta m$, apply Jensen's inequality to bound the average of $(y+\varepsilon)^{-3/2}$ from below under the normalized distribution associated with $p_l(y)$. By (2.10),
$$
 \liminf_m\frac12\int_0^1\frac{F_m(y)}{(y+\varepsilon)^{3/2}}\,dy
 \ge (1-C\delta)(1+\varepsilon/\delta^2)^{-3/2}.
$$
Along the subsequence in (2.14), first pass to the limit at fixed $\varepsilon>0$, then let $\varepsilon,\delta$ tend to zero in that order to obtain (2.16). We cannot apply the unregularized singular weight directly to $F_m$ at finite size because $F_m(0)>0$.

Together, (2.15), (2.16), and $\frac12\int_0^1 y^{-1/2}\,dy=1$ force the continuous function to satisfy $F(y)=y$. Hence $C(t)=t$. Every subsequence gives the same result, establishing the first part of (2.3). Integrating over the two points independently and using $\int x\cdot z\,d\sigma(x)d\sigma(z)=0$, we obtain the second part of (2.3) by bounded convergence. This proves Theorem 2.1.

### 2.6 Reconstruction and chirality of the spin field

An [independent derivation](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场的联合矩与手性.md) is available for this step. For a real vector field $f$, set $X_m(f)=\int f(x)\cdot\mathbf s(x)\,d\sigma$. The local spin of a single orbital acts by Pauli matrices on the singly occupied subspace and vanishes on the empty and doubly occupied subspaces. Hence
$$
 \|X_m(f)\|\le\|f\|_1,\qquad
 \|[X_m(f),X_m(h)]\|\le \frac{2N}{M^2}\|f\|_\infty\|h\|_\infty .
$$
The second estimate uses the bound $\|f\|_\infty/M$ on the norm of the one-particle matrix. First take limits of all products associated with a countable dense family of smooth test fields, then apply the joint spectral theorem for commuting bounded self-adjoint operators. This gives the moments of a classical random field $w$ with $|w|\le1$ almost everywhere. The $L^1$ norm bound extends the class of tests to all continuous functions. By (2.3), the degree-one spherical harmonic projection $\Pi_1 w(x)=Ax$ satisfies
$$
 \mathbb E\|\Pi_1 w\|_2^2
 =3\iint(x\cdot z)^2\,d\sigma(x)d\sigma(z)=1 .
$$
But $\|\Pi_1 w\|_2^2\le\|w\|_2^2\le1$. Thus almost every sample satisfies $w(x)=Ax$ and $|Ax|=1$, so $A\in O(3)$. So far we have used only two-point correlations, which cannot distinguish the two orientations.

For $N=M-1$, take any proper rotation $U$ and write $n(x)=Ux$ and $q=\langle X_m(n)\rangle$. In a positively oriented local tangent frame $e_1,e_2$, the derivatives along the two directions satisfy
$$
 (\partial_1+i\partial_2)P_x=\sqrt m\,|0\rangle\langle1| .
$$
Here $0$ denotes the highest-weight coherent orbital and $1$ the next orbital, with phases chosen consistently with the tangent frame. Let $\alpha,\beta$ denote the spins parallel to $n(x)$ and antiparallel to $n(x)$, respectively. Using the Pauli matrices and $\Delta n=-2n$, integration by parts on the sphere gives
$$
 q=\sqrt m\int\operatorname{Re}\langle c^\dagger_{0\beta}c_{1\alpha}\rangle
                            \,d\sigma(x) .
$$
If the highest-weight orbital already contains an electron of spin $\alpha$, this transition creates double occupation. The only other possibility is that the orbital was empty and contains an electron of spin $\beta$ after the transition. Write $\delta=M\int\langle n_{x\uparrow}n_{x\downarrow}\rangle\,d\sigma$. Applying Cauchy–Schwarz to the two contributions separately gives
$$
 q\le\sqrt{m/M}\left(\sqrt\delta+
               \sqrt{(1+\delta)(m/M-q)/2}\right).
 \tag{2.18}
$$
By (2.7), every limiting value satisfies $q_*\le1/2$.

Suppose the support of the limiting distribution contains $U$. Set $K_m=(1+X_m(n))/2$, multiply the original density matrix on both sides by $K_m^p$, and normalize. For each fixed $p$, the limiting distribution is obtained by reweighting by $\left[(1+\operatorname{tr}(U^{\mathsf T}A)/3)/2\right]^{2p}$ and normalizing, with a strictly positive limiting denominator. Since $\|[K_m^p,n_{x\uparrow}n_{x\downarrow}]\|\le2p/M$, the double-occupation estimate (2.7) still holds for these conditioned states. To see this, commute the double-occupation projection past $K_m^p$, estimate the squared norm, and then multiply by $M$. The commutator costs only $O(p^2/M)$. Thus (2.18) still bounds $q_*$ by $1/2$ for each conditioned limit. But as $p\to\infty$, the weight attains its maximum only at $A=U$, so $q_*$ must tend to 1. This contradiction excludes every proper rotation.

For Hermitian matrices, the full antiunitary particle–hole transformation takes $\mathrm d\Gamma(B)$ to $\operatorname{tr}(B)-\mathrm d\Gamma(B)$. It preserves $W_m$, interchanges the two signs of $d$, and reverses all three spin components. The classical moments are real, so the complex conjugation induced by the antiunitary transformation leaves them unchanged. Thus the orientation is reversed for one extra electron, giving $\det A=+1$. For the normalized ground-state projection, invariance under global spin rotations makes $\pi$ left invariant and hence uniform on the corresponding component.

Conversely, the construction in [Eq. (4.4) for the trial states](../04-Charge-and-neutral-spectra/paper.md#sec-4) couples orbital angular momentum $m/2$ to spin $1/2$ and fills either the lower or the upper branch. For the two resulting Slater determinants, the spin expectation is $d(m/M)x$ with the corresponding sign, and the energies satisfy (2.1). In any Slater state, the variance of the one-body observable $X_m(f)=\mathrm d\Gamma(b)$ is at most $N\|b\|^2=O_f(M^{-1})$, since for occupation projection $\Pi$ the variance equals $\operatorname{Tr}\Pi b(I-\Pi)b$. Thus all moments of fixed order converge to the moments of the deterministic field. Applying global spin rotations and mixing the resulting states according to a prescribed probability distribution realizes any mixture on the corresponding component. This proves Theorem 2.2.

### 2.7 Nonradial states at the electrostatic scale

To see where rigidity fails, vary the relative weights of the two spin components in the radial Slater determinant. For $N=M-1=m$, use the orbital basis $|l\rangle$ quantized along the north polar axis and occupy the $m$ orthogonal states
$$
 \varphi_l=a_l |l,\downarrow\rangle-b_l |l+1,\uparrow\rangle,\qquad
 a_l^2=t_l=\frac{\lambda(m-l)}{\lambda(m-l)+l+1},
 \qquad b_l^2=1-t_l,\quad 0\le l<m,
 \tag{2.19}
$$
where $a_l,b_l$ are positive and $\lambda>0$ is fixed and different from 1. Write $\Pi$ for the occupation projection and set $t_{-1}=1,t_m=0$. Then
$$
 \frac{\langle S_{\rm tot}^z\rangle}{M}
 \ \longrightarrow\
 \frac12-\int_0^1\frac{\lambda(1-z)}{\lambda(1-z)+z}\,dz\ne0 .
$$
The integral is strictly increasing in $\lambda$ and equals $1/2$ at $\lambda=1$.

We now verify the energy upper bound. The orbital occupation differences between the fully polarized filled band and $\Pi$ are $h_l=t_{l-1}-t_l$. They are nonnegative, sum to 1, and satisfy $h_l\le C_\lambda/m$ by (2.19). Thus the electron deficit density $\rho(x)=M\sum_{l=0}^{m} h_l|\langle l|u_x\rangle|^2$ is uniformly bounded. The electrostatic contribution relative to the uniform density in [Eq. (5.5) for dilute charges](../04-Charge-and-neutral-spectra/paper.md#sec-5) is at most $C_\lambda/\sqrt m$, since the reciprocal chord distance is integrable on the unit sphere.

Let $J_i$ denote the orbital angular momentum components. Set $b_m=1,a_m=0$. The adjacent-orbital identity in Eq. (5.10) of the dilute-charge calculation gives
$$
 \sum_i\|[J_i,\Pi]\|_{\rm HS}^2
       =m+2E_- -2\sum_{l=0}^{m-1} t_l^2,\qquad
 E_-=\|(I-\Pi)J_-\Pi\|_{\rm HS}^2 .
$$
Project $J_-\varphi_l$ onto the direction orthogonal to $\varphi_{l+1}$ in the next pair. The absolute value of the amplitude is
$$
 b_lb_{l+1}\left|
 \sqrt{(m-l)(l+1)}\,\frac{a_l}{b_l}
 -\sqrt{(m-l-1)(l+2)}\,\frac{a_{l+1}}{b_{l+1}}
 \right|=\sqrt\lambda\, b_l b_{l+1}.
$$
For the final pair, take $|m,\downarrow\rangle$ directly as the unoccupied direction. Thus $E_-=\lambda\sum_{l=0}^{m-1}b_l^2 b_{l+1}^2$.

Let $D(z)=\lambda(1-z)+z$. Subtracting $\sum t_l^2$ from the preceding expression and using Riemann sums for smooth functions gives
$$
 E_- -\sum_l t_l^2
 =m\int_0^1\frac{\lambda z^2-\lambda^2(1-z)^2}{D(z)^2}\,dz
   +O_\lambda(1)=O_\lambda(1),
$$
because the integrand is $-\lambda\,d[z(1-z)/D(z)]/dz$. Hence the sum of the squared norms of the angular momentum commutators is $m+O_\lambda(1)$. By [Eqs. (5.5)–(5.7) for dilute charges](../04-Charge-and-neutral-spectra/paper.md#sec-5), the exchange contribution is at most $C_m/4+O_\lambda(m^{-1})$. Including the electrostatic energy gives $\langle W_m\rangle\le C_m/4+O_\lambda(m^{-1/2})$. The particle–hole transformation supplies the examples for the opposite charge. If a subsequence approached the ground-state energy at the precision in (2.1), Theorem 2.1 would force the total spin density to tend to zero, a contradiction. Thus the excess energy of these examples is $\Theta_\lambda(g/\sqrt m)$. This proves Theorem 2.3.

### 2.8 What the spin moments determine

Equations (2.3) and (2.4) concern macroscopic averages. The two-point function uses simultaneous spatial rotations, while the states themselves need not be rotationally invariant. These estimates imply neither pointwise convergence for each unaveraged pair nor convergence in norm to a Slater determinant. The coincident-point spin fluctuations remain quantum mechanical. The [small-sphere calculations](../../supplementary/Quantum-Hall-ferromagnets/checks/hedgehog/README.md) check finite-size coefficients, particle–hole signs and observable normalizations.

<a name="sec-3"></a>

## 3. Conformal textures and the magnetization curve

The nonradial determinants above have nonzero limiting magnetization at an excess energy of order $g/\sqrt m$. At this scale we determine the conditional charge density of a general state and the minimum energy at a given macroscopic shape. The same family of determinants attains the resulting lower bound. Projection onto spin multiplets then gives the minimum at an exact value of $S^z$.

### 3.1 Rescaled energy and admissible spin fields

[Early studies on the sphere](https://arxiv.org/pdf/cond-mat/9507054#page=2) predicted the angular momenta of charged spin textures. A [comparison of classical fields and microscopic trial states](https://arxiv.org/pdf/cond-mat/9705125#page=2) examined the competition among gradient, electrostatic and Zeeman energies. The [literature review](../../supplementary/Quantum-Hall-ferromagnets/静电尺度查新.md) discusses the scope of these results and the limits of the search. Here the lower bound must apply to all pure and mixed states with bounded rescaled energy.

Keep $N=M+d$ with $d=\pm1$ and start at zero splitting. After subtracting the uniform term and the leading cost of one charge, define the dimensionless excess energy by
$$
 \begin{split}
 C_m&=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\\
 W_m&=H_m(N)/g-\tfrac12(\sqrt{2/m}\,N^2-C_m N),\\
 \mathcal E_m&=\sqrt{2m}\,(W_m-C_m/4).
 \end{split}\tag{3.1}
$$
The [single-charge energy bound](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md) and the [radial trial states](../04-Charge-and-neutral-spectra/paper.md#sec-4) give $-O(m^{-1/4})\le\min\operatorname{spec}\mathcal E_m\le0$. Thus an upper bound on $\langle\mathcal E_m\rangle$ is equivalent to a total energy at most $O(g/\sqrt m)$ above the ground-state energy at the given particle number.

The limiting fields are angle-preserving bijections of the sphere. To describe a mixture of shapes we condition the charge on the spin field. This distinguishes the average of the electrostatic costs of individual shapes from the cost computed using only the mean charge density.

#### 3.1.1 Observables and convergence

Use the coherent projections $P_x$, the probability measure $d\sigma=d\Omega/(4\pi)$ and the centered orbital observable $T$ defined above. For a real vector field $F$ and a real scalar function $f$, the spin and charge observables are
$$
 \begin{aligned}
 \mathbf s(x)&=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),
 &X_m(F)&=\int F(x)\cdot\mathbf s(x)\,d\sigma(x),\\
 \mathcal T_m f&=M\int f(x)P_x\,d\sigma(x),
 &Q_m(f)&=d\,T(\mathcal T_m f).
 \end{aligned}\tag{3.2}
$$
Thus $\int\mathbf s\,d\sigma=2\mathbf S/M$, where $\mathbf S$ is the total spin. We count one unit of net charge as positive in either particle-number sector, so $Q_m(1)=I$. The operator $Q_m(f)$ need not be positive for $f\ge0$. Unless stated otherwise, all test functions below are continuous.

Let $P_m,R_m$ be any fixed ordered polynomials in finitely many observables $X_m(F)$. Replacing each $X_m(F)$ by $\int F\cdot w\,d\sigma$ gives the commutative polynomials $P(w),R(w)$. We say that the spin moments converge to a probability law $\pi$ if, for every such $P_m$,
$$
 \lim_m\langle P_m\rangle=\int P(w)\,d\pi(w).
 \tag{3.3}
$$
The law $\pi$ may be concentrated on a deterministic field or describe a mixture of many fields.

#### 3.1.2 Conditional charge and the variational limit

Let $\mathcal M_d$ denote the angle-preserving bijections of the unit sphere of topological degree $d$, allowing both orientations. In an orientation-preserving stereographic coordinate, the maps for $d=+1$ are $z\mapsto (az+b)/(cz+e)$ with $ae-bc\ne0$. For $d=-1$, replace $z$ by $\bar z$. For $w\in\mathcal M_d$, set
$$
 J_w=|\partial_1w\times\partial_2w|=\tfrac12|\nabla w|^2,\qquad
 \int J_w\,d\sigma=1,\qquad
 \mathcal C(w)=\iint\frac{(J_w(x)-1)(J_w(y)-1)}{|x-y|}
                  \,d\sigma(x)d\sigma(y),
 \tag{3.4}
$$
where the two derivatives are taken along orthonormal tangent vectors and the denominator is the chord distance on the unit sphere.

**Theorem 3.1 (Spin moments and electrostatic cost).** Every sequence of pure or mixed states in the full many-body space satisfying $\sup_m\langle\mathcal E_m\rangle<\infty$ admits a subsequence along which the spin moments converge. For any such subsequence, $\pi$ is concentrated on $\mathcal M_d$, and
$$
 \boxed{\begin{aligned}
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
    &=\int\overline{P(w)}R(w)
                 \left(\int f J_w\,d\sigma\right)d\pi(w),\\
 \liminf_m\langle\mathcal E_m\rangle&\ge\int\mathcal C(w)\,d\pi(w).
 \end{aligned}}\tag{3.5}
$$
Conversely, for any probability law on $\mathcal M_d$ for which the energy integral on the right is finite, there exists a sequence satisfying (3.3) and (3.5) whose energies converge to that integral. A single Slater determinant at each size suffices to realize a deterministic field.

If the energies converge to the lower bound, then for every smooth real function $f$ we also have
$$
 \lim_m\langle Q_m(f)^2\rangle
   =\int\left(\int fJ_w\,d\sigma\right)^2d\pi(w).
 \tag{3.6}
$$
Thus along optimal sequences the spin texture determines the low-order charge modes in mean square. More precisely, write $j_f(w)=\int fJ_w\,d\sigma$. By (3.5) and (3.6), $\lim_m\langle(Q_m(f)-P_m)^\dagger(Q_m(f)-P_m)\rangle=\|j_f-P\|_{L^2(\pi)}^2$, and the infimum over all spin polynomials is zero. We need no assertion of second-moment convergence for the separately constructed conditional states in (3.15). We impose no prescribed spin, orbital angular momentum, or rotational symmetry on the states.

#### 3.1.3 Magnetization and energy

Let $p(w)=|\int w\,d\sigma|$. Every $w\in\mathcal M_d$ is obtained from a standard axisymmetric field by independent rotations in spin space and physical space. After rotating a point of maximum density to the north pole, we have, for a unique $0\le r<1$,
$$
 J_r(x)=\frac{1-r^2}{(1-r x_3)^2},\qquad
 p=p(r)=\frac1r-\frac{1-r^2}{r^2}\operatorname{atanh}r .
 \tag{3.7}
$$
At $r=0$ we take the continuous extension $p=0$. The function $p(r)$ increases strictly to 1. Denoting the Legendre polynomials by $\mathsf P_\ell$, define
$$
 A_\ell(r)=\frac12\int_{-1}^1\frac{1-r^2}{(1-rt)^2}\mathsf P_\ell(t)\,dt,\qquad
 \Phi(p(r))=\sum_{\ell\ge1} A_\ell(r)^2,\qquad
 \Phi(1)=+\infty .
 \tag{3.8}
$$
Then $\mathcal C(w)=\Phi(p(w))$. The function $\Phi$ is smooth, strictly increasing, and strictly convex on $[0,1)$, with $\Phi(p)=p^2+O(p^4)$.

**Theorem 3.2 (Magnetization and angular momenta).** For any sequence of allowed spin magnetic quantum numbers $s_m$ such that $2s_m/M\to u\in[-1,1]$,
$$
 \boxed{\displaystyle\lim_m\min\operatorname{spec}
           \left.\mathcal E_m\right|_{S^z=s_m}=\Phi(|u|).}
 \tag{3.9}
$$
Now add a Zeeman term. For every fixed real $h$,
$$
 \boxed{\displaystyle
 \lim_m\min\operatorname{spec}(\mathcal E_m-2hS^z/M)
      =\Phi(p_h)-|h|p_h,\qquad
 p_h\in[0,1),\quad \Phi'(p_h)=|h| .}
 \tag{3.10}
$$
The signed Zeeman coefficient in physical units is $2h g/(M\sqrt{2m})$. For all states with energy $o(1)$ above the minimum on the left of (3.10) at the corresponding size, $2S^z/M\to\operatorname{sgn}(h)p_h$ in probability with respect to the spectral measures. In particular, the initial slope of the magnetization as a function of $h$ is $1/2$.

For near minimizers of (3.9) with $|u|<1$ and of (3.10), set $v=u$ and $v=\operatorname{sgn}(h)p_h$, respectively. Every limiting field satisfies $\int w\,d\sigma=v\hat z$. If $S,L$ denote the quantum numbers of total spin and total orbital angular momentum, respectively, then
$$
 \frac{2S}{M}\longrightarrow |v|,\qquad
 \frac{2L}{M}\longrightarrow |v|
 \tag{3.11}
$$
in probability. Thus the limiting magnitudes agree, even though the spin and orbital axes can be rotated independently at zero field.

### 3.2 Energy bounds and compactness of the spin moments

As in the radial case, the antiunitary particle–hole transformation on all modes sends $\mathrm d\Gamma(B)$ to $\operatorname{tr}B-\mathrm d\Gamma(B)$ for Hermitian $B$. It preserves $W_m$ and $Q_m$ in (3.2), reverses $d$ and all three spin components, and hence reverses the degree of the limiting field. Complex conjugation leaves its real moments unchanged. A spin rotation relates opposite Zeeman couplings. It therefore suffices to treat $d=-1$.

Write $D_x=T(P_x)$ and let $p_i(x)$ project onto states with exactly $i$ electrons in the coherent orbital $u_x$. Choose real orthonormal spherical harmonics $Y_{\ell a}$ in $L^2(d\sigma)$, with $Y_{00}=1$. Let $B\ge0$ be a uniform upper bound on $\langle\mathcal E_m\rangle$. The [harmonic energy bound at the electrostatic scale](../../supplementary/Quantum-Hall-ferromagnets/复核/静电尺度上的谐波能量下界.md) gives
$$
 \begin{aligned}
 M\int\langle D_x^2\rangle\,d\sigma
 &=1+2M\int\langle p_2(x)\rangle\,d\sigma=1+O_B(m^{-1/2}),\\
 \langle\mathcal E_m\rangle&\ge
 \sum_{\ell=1}^{J}\frac1{2\ell+1}\sum_a\langle Q_m(Y_{\ell a})^2\rangle
 -C(1+B)\big((J+1)^3/m\big)^{1/4}
 \qquad(J+1\le c m^{1/3}).
 \end{aligned}\tag{3.12}
$$
The first line uses $D_x^2=p_0(x)+p_2(x)$ and $M\int(p_0-p_2)\,d\sigma=I$. The second line retains the full second moment. Keeping only the square of the mean charge would underestimate the energy of mixtures of many shapes.

Using $\|X_m(F)\|\le\|F\|_1$ and $\|[X_m(F),X_m(G)]\|\le 2N\|F\|_\infty\|G\|_\infty/M^2$, the first part of [Section 1 of the construction of joint moments](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场的联合矩与手性.md) gives a subsequence satisfying (3.3). At this stage we know only that $w$ lies in the closed unit ball of $L^\infty(d\sigma;\mathbb R^3)$, with the law defined using the weak-* topology. We now show that $|w|=1$ almost everywhere.

Set $x\cdot z=t=1-2y$ and $E_{xz}=|u_x\rangle\langle u_z|$, and average with respect to Haar probability measure. The path bound for coherent orbitals and the spin identity give
$$
 \begin{aligned}
 F_m(y)&=\int\langle T(E_{Rx,Rz})^\dagger T(E_{Rx,Rz})\rangle\,dR
                   \le C_B(y+1/m),\\
 \int\langle\mathbf s(Rx)\cdot\mathbf s(Rz)\rangle\,dR
 &=1-2F_m(y)+2(1-y)^m
           -\int\langle D_{Rx}D_{Rz}\rangle\,dR .
 \end{aligned}\tag{3.13}
$$
See [Eqs. (2.9) and (2.13) for radial textures](#sec-2). The first estimate requires only the first line of (3.12), and the second identity follows from the fermionic anticommutation relations. Cauchy–Schwarz bounds the final term in absolute value by $O_B(1/M)$. We do not use the vanishing of the low-order charge modes, which holds only at a lower energy scale.

Expand the left-hand side of the second line as $\sum_{\ell=0}^m b_{m,\ell}\mathsf P_\ell(t)$. By the addition theorem,
$$
 b_{m,\ell}=\sum_{a,i}\langle X_m(Y_{\ell a}\hat e_i)^2\rangle\ge0,\qquad
 \sum_\ell b_{m,\ell}=\int\langle\mathbf s(x)^2\rangle\,d\sigma\le3 .
$$
By (3.3), for fixed $\ell$ we have $b_{m,\ell}\to b_\ell=\int\|\Pi_\ell w\|_2^2d\pi(w)$, where $\Pi_\ell$ is the projection onto spherical harmonics of degree $\ell$. For $-1<t<1$ we have $\mathsf P_\ell(t)\to0$, so the full expansion converges pointwise to $\sum b_\ell\mathsf P_\ell(t)$. This limiting series converges uniformly on the closed interval. Taking first $m\to\infty$ and then $y\downarrow0$ in (3.13) gives
$$
 \int\|w\|_2^2\,d\pi=\sum_\ell b_\ell=1 .
$$
Together with $|w|\le1$, this proves the unit-length assertion. Taking the limit first at distinct points avoids the quantum fluctuations of the spin squared at coincident points.

### 3.3 Recovering the charge from the spin field

#### 3.3.1 Conditioning on the macroscopic spin field

By (3.12), the mean double occupation multiplied by $M$ tends to zero, and the mean vacancy probability multiplied by $M$ tends to 1. The [construction of the conditional charge measure](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场与条件电荷测度.md) shows that any subsequence satisfying (3.3) has a further subsequence on which each field has an associated conditional probability measure $\mu_w$ such that
$$
 \begin{split}
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
 &=\int\overline{P(w)}R(w)\,\mu_w(f)\,d\pi(w),\\
 \liminf_m\langle Q_m(f)^2\rangle&\ge\int \mu_w(f)^2\,d\pi(w).
 \end{split}\tag{3.14}
$$
The key bound is $\sup_x\|[p_i(x),P_m]\|\le C_P/M$. Writing the commutator of the projection as $[p_i,P_m]p_i+p_i[p_i,P_m]$ gives an additional factor of $M^{-1/2}$ from the rarity of empty or doubly occupied orbitals. This allows us to disintegrate the mixed charge–spin moments using a positive vacancy measure. The second line is the lower bound obtained by projecting $Q_m(f)$ onto the span of all spin polynomials in the inner product induced by the state.

Section 3 of the same analysis also shows that, for almost every $w$, applying spin polynomials depending on $m$ on the left and right and normalizing produces a sequence of states $\omega_{m,w}$ such that
$$
 \omega_{m,w}(\mathbf s)\rightharpoonup w,\qquad
 M\int\omega_{m,w}(p_2)\,d\sigma\longrightarrow0,\qquad
 M\omega_{m,w}(p_0)\,d\sigma\rightharpoonup\mu_w .
 \tag{3.15}
$$
This step uses successively finer finite partitions and convergence of conditional expectations. We cannot assume that the new states satisfy the original energy bound.

#### 3.3.2 The contact constraint determines chirality and area

Using only (3.15) and $|w|=1$, the [derivation of the conformality equation from the contact constraint](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md) shows that $w$ has a smooth representative and that in a positively oriented orthonormal tangent frame,
$$
 \partial_2w=-w\times\partial_1w,\qquad
 \tfrac12|\nabla w|^2\,d\sigma\le\mu_w .
 \tag{3.16}
$$
A single orbital transition illustrates the mechanism. Take $|0\rangle=u_x$ and let $|1\rangle$ be the next-highest-weight orbital, choosing the phases so that $(\partial_1+i\partial_2)P_x=\sqrt m\,|0\rangle\langle1|$. Let $G_m(x)$ denote the $2\times2$ one-body spin density matrix on the coherent orbital, and write $\omega=\omega_{m,w}$. For unit spinors $a,b$,
$$
 |a^\dagger(\partial_1+i\partial_2)G_m\,b|
 =\sqrt m\,|\omega(c_{0b}^\dagger c_{1a})|
 \le\sqrt{m\omega(p_2)}+\sqrt{m\omega(p_0)}\sqrt{b^\dagger G_m b}.
$$
A successful transition either creates double occupation in the final state or starts with a vacancy and leaves an electron of spin $b$ in the orbital. The estimate gives a local $L^2$ bound on the derivatives. Choose $b$ in the kernel of the limiting projection $(I+w\cdot\boldsymbol\sigma)/2$. The $L^1$ norm of the right-hand side then tends to zero. Thus one off-diagonal entry of the complex derivative vanishes, while the squared modulus of the other is controlled by $\mu_w$. This gives exactly (3.16). The accompanying proof also establishes continuity of weak solutions from a logarithmic potential estimate for two-dimensional Jacobians and then obtains antiholomorphicity in stereographic coordinates.

Every nonconstant antiholomorphic map of the sphere to itself is an antirational function. Its covering multiplicity $\int|\nabla w|^2d\sigma/2$ is a positive integer. Since the right-hand side of (3.16) contains just one unit of charge, this multiplicity must be 1 and $\mu_w=J_w\,d\sigma$. It remains to exclude constant fields. Condition (3.15) alone cannot do so. For example, a mixture of single holes in the fully polarized filled band with an arbitrary distribution of hole positions can satisfy (3.15).

#### 3.3.3 Exclusion of complete polarization

First consider simultaneous eigenstates of the energy and total spin with $\mathcal E_m\le B$. The [bound excluding charge concentration at full polarization](../../supplementary/Quantum-Hall-ferromagnets/复核/排除满极化电荷集中.md) gives
$$
 \limsup_m (2S/M)^2\le1-\frac{1}{(1+B)(1+2B)} .
 \tag{3.17}
$$
Here we explain only the weaker version needed to exclude the endpoint. Write $q_{m,\ell}=\sum_a\langle Q_m(Y_{\ell a})^2\rangle/(2\ell+1)$ and take limits $q_\ell$ at each fixed degree. Equation (3.12) gives $\sum_{\ell\ge1}q_\ell\le B$. This sum alone does not exclude large charge fluctuations in a few degrees. The accompanying proof uses the double-commutator estimate $\langle[Q_m(f),[W_m,Q_m(f)]]\rangle=O_{B,f}(m^{-1/2})$ to show that the vector obtained by applying $Q_m(Y_{\ell a})$ still has vanishing integrated double occupation. Using $D_x^3=D_x$ and the addition theorem then gives the point-charge upper bound $q_\ell\le1$ at every degree.

On the other hand, the electron number in any consecutive block of orbitals starting at the highest weight along any axis has integer spectrum. Summing the resulting variance lower bound over directions and block lengths shows that if $2S/M\to1$, then
$$
 1\le\sum_{\ell\ge1}\frac{q_\ell}{\ell(\ell+1)} .
$$
This argument also uses (3.13). Full polarization implies $\int_0^1 F_m(y)\,dy\to0$, so orbital tensors of ranks comparable to $m$ cannot contribute. Section 4 of the accompanying proof treats the intermediate ranks. Since $\sum_{\ell\ge1}1/[\ell(\ell+1)]=1$, every $q_\ell$ must equal 1, contradicting finiteness of their sum.

For an arbitrary original state, consider the joint spectral measure of $\mathcal E_m,4\mathbf S^2/M^2$. On the part where $\mathcal E_m\le K$, (3.17) keeps the second quantity uniformly away from 1 in the limit. By the lower bound following (3.1), the limsup of the probability of the complementary part is at most $B/K$. Letting $K\to\infty$ shows that the limiting law has no atom at 1. By (3.3) and uniqueness of the moment problem on bounded supports, the limiting law of the second quantity is precisely the distribution of $|\int w\,d\sigma|^2$. Constant unit fields therefore have probability zero.

This proves $\pi(\mathcal M_{-1})=1$. The conditional measure must now be the area measure specified by (3.4). Hence the limit in the first line of (3.14) is already unique along the original subsequence satisfying (3.3), which gives the first line of (3.5).

### 3.4 The energy lower bound and fluctuations at equality

For a smooth density $J$ with $\int J\,d\sigma=1$, we have
$$
 \iint \frac{(J(x)-1)(J(y)-1)}{|x-y|}\,d\sigma(x)d\sigma(y)
     =\sum_{\ell\ge1}\frac1{2\ell+1}\sum_a
                     \left(\int Y_{\ell a}J\,d\sigma\right)^2.
 \tag{3.18}
$$
First take $0<t<1$ and replace the kernel by $(1-2t\,x\cdot y+t^2)^{-1/2}$. The generating function and the addition theorem for spherical harmonics insert a factor $t^\ell$ at each degree on the right. Let $t\uparrow1$. Domination by $t^{-1/2}/|x-y|$ on the left and monotone convergence on the right give (3.18). Smoothness of each $J_w$ suffices, with no uniform bound over $w$ required.

First fix $J$ in (3.12) and apply (3.14) along a subsequence attaining the energy liminf. Then let $J\to\infty$. Interchanging the nonnegative sum in (3.18) with integration against $\pi$ gives the second line of (3.5).

If the energy converges to this bound, then for any fixed finite collection of real spherical harmonics, the matrix of second charge moments converges to its classical counterpart. We use symmetrized products here. Applying (3.14) to every real linear combination shows that any subsequential matrix limit minus the classical matrix is positive semidefinite. If a strictly positive excess remained in any diagonal entry, retaining it in (3.12) and letting $J\to\infty$ would contradict equality. The constant term follows directly from $Q_m(1)=I$.

To extend this result to a smooth real function $f$, split the spherical harmonic expansion into the ranges $\ell\le K$, $K<\ell\le\lfloor m^{1/4}\rfloor$, and the remainder. For the middle part $f_{\rm mid}$, (3.12) and weighted Cauchy–Schwarz give
$$
 \langle Q_m(f_{\rm mid})^2\rangle
 \le (B+o(1))\sum_{\ell>K}(2\ell+1)\sum_a |f_{\ell a}|^2 .
$$
The $L^2$ norm of the remainder tends to zero faster than $m^{-1}$, while $\|Q_m(f)\|\le M\|f\|_1$. Finally let $K\to\infty$. On the classical side it suffices to use $\int J_w\,d\sigma=1$ and uniform convergence of the spherical harmonic expansion. This proves (3.6).

### 3.5 Slater determinants attaining the lower bound

Take $d=-1$. Write $\lambda=(1-r)/(1+r)$, $0<\lambda\le1$, and $D(z)=\lambda(1-z)+z$. Use the weight basis $|k\rangle$ of the orbital angular momentum component $J_3$, with eigenvalues $m/2-k$. Following [Eq. (2.19) for the single-charge trial family](#sec-2), occupy the $m$ orthonormal orbitals
$$
 \varphi_k=\sqrt{t_k}|k,\downarrow\rangle-\sqrt{1-t_k}|k+1,\uparrow\rangle,\qquad
 t_k=\frac{\lambda(m-k)}{\lambda(m-k)+k+1},\quad 0\le k<m .
 \tag{3.19}
$$
Substitute $z_x=(u,v)^{\mathsf T}$ and write $z=|v|^2=(1-x_3)/2$. Since $\langle u_x|k\rangle=\sqrt{\binom mk}\bar u^{m-k}\bar v^k$, every nonzero $\langle u_x|\varphi_k\rangle$ is parallel to $(-\bar v,\sqrt\lambda\,\bar u)^{\mathsf T}$. The spin directions therefore agree exactly, with unit vector
$$
 w_r(x)=\frac{(-\sqrt{1-r^2}\,x_1,-\sqrt{1-r^2}\,x_2,r-x_3)}{1-r x_3}.
 \tag{3.20}
$$
For $\lambda=1$ this is $-x$. In general, (3.20) dilates the stereographic coordinate by $1/\sqrt\lambda$ and then applies the antipodal map. Its Jacobian is given by (3.7). For an arbitrary anti-Möbius transformation, first apply the antipodal map in the target and then take a singular value decomposition of the two-by-two complex matrix representing the resulting Möbius transformation. The left and right unitary matrices give two rotations of the sphere, and the ratio of the two positive singular values gives the dilation. By interchanging the poles we may take this ratio to be at least 1. Thus independent orbital and spin rotations of (3.20) exhaust $\mathcal M_{-1}$. For $r\le1-1/n$, the two rotations and the dilation parameter range over a compact space, and the spin field and its Jacobian depend continuously on the parameters. Identical fields have identical Jacobians, so this family of fields is compact in the weak-* topology, and the map from the field to its Jacobian is continuous there. Taking a countable union gives the required Borel measurability.

Write $t_{-1}=1,t_m=0$ and $h_k=t_{k-1}-t_k$. The electron deficit density is
$$
 \begin{gathered}
 \rho_m(x)=M\sum_{k=0}^m h_k\binom mk z^k(1-z)^{m-k},\qquad
 Mh_k=\frac{\lambda}{D(k/M)D((k+1)/M)},\\
 \rho_m(x)=\frac{\lambda}{D(z)^2}+O_\lambda(m^{-1})
          =J_r(x)+O_\lambda(m^{-1}).
 \end{gathered}\tag{3.21}
$$
The last line is uniform. For $k\sim\operatorname{Bin}(m,z)$, both the mean and the second moment of $k/M-z$ are $O(1/M)$, so a second-order Taylor bound suffices. The spin expectation is $(1-\rho_m/M)w_r$. For each fixed $F$, in the Slater state with occupation projection $\Pi$, the variance of $X_m(F)=\mathrm d\Gamma(b)$ is given by $\operatorname{Tr}\Pi b(I-\Pi)b\le N\|b\|^2=O_F(1/M)$. Replacing the factors one at a time from right to left by their limiting expectations and using Cauchy–Schwarz and the norm bounds on the remaining factors gives all the moments of the deterministic field $w_r$.

We calculate the energy using [Eqs. (5.5)–(5.7) for dilute charges](../04-Charge-and-neutral-spectra/paper.md#sec-5). For the orbital angular momentum components $J_i$, we have
$$
 \begin{aligned}
 \langle\mathcal E_m\rangle&=
 \iint\frac{(\rho_m(x)-1)(\rho_m(y)-1)}{|x-y|}\,d\sigma(x)d\sigma(y)
      +\sqrt{2m}\,(X_m^{\rm ex}-C_m/4),\\
 X_m^{\rm ex}&\le\frac{C_m}{4(m+2)}
                       \sum_i\|[J_i,\Pi]\|_{\rm HS}^2 .
 \end{aligned}\tag{3.22}
$$
The [orbital-by-orbital calculation](#sec-2) gives $m+O_\lambda(1)$ for the sum of squared commutator norms. One can also use the [exact expression](../../supplementary/Quantum-Hall-ferromagnets/checks/conformal/README.md) $M-\sum_{k=0}^m h_k^2$. Hence the second term in (3.22) is bounded above by $O_\lambda(m^{-1/2})$. By (3.21) and integrability of the reciprocal chord distance on the sphere, the first term converges to $\mathcal C(w_r)$. Together with the lower bound of Section 3.4 this gives convergence of the energy. Rotations leave this conclusion unchanged.

For a general law $\pi$, first approximate it by finitely supported distributions that simultaneously approximate the integral of the cost and all spin moments. For example, draw independent samples from $\pi$ and use their empirical distributions. The strong law of large numbers holds simultaneously for the cost and all moments of a countable dense family of tests. Choose one such realization. Realize each finite distribution by the corresponding mixture of Slater states. A diagonal choice in which the number of atoms increases sufficiently slowly in steps with $m$ ensures convergence of the energy and of every fixed moment. The first line of (3.5) then gives the mixed moments with a single charge insertion automatically. This proves Theorem 3.1.

### 3.6 Spin projection and angular momenta in a weak field

#### 3.6.1 Reduction to one real variable

Direct integration of (3.20) or its antipodal field gives
$$
 p(r)=\frac12\int_{-1}^1\frac{r-t}{1-rt}\,dt
     =\frac12\int_{-1}^1 tJ_r(t)\,dt=A_1(r).
 \tag{3.23}
$$
The derivative of the first integral with respect to $r$ is the average of $(1-t^2)/(1-rt)^2$, which is strictly positive. Together with (3.18), this yields (3.7) and (3.8). In particular, the spatial charge dipole moment and the mean spin have equal lengths,
$$
 \left|\int xJ_w(x)\,d\sigma(x)\right|=p(w).
 \tag{3.24}
$$
Their directions can be rotated independently.

The [analysis of the electrostatic energy and magnetization curve for conformal textures](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md) proves that $\Phi(p)-p^2$ is nondecreasing and convex. The proof expands $A_\ell'(r)$ and $p'(r)$ in power series and uses Rodrigues' formula to compare ratios of coefficients of like powers. It follows that $d A_\ell/dp$ is nonnegative and nondecreasing. Thus the first term of (3.8) is $p^2$, and the sum of the remaining terms is convex. Moreover, as $r\uparrow1$, the measure $J_r\,d\sigma$ converges weakly to a point mass at the north pole, so $A_\ell\to1$ for each fixed degree and hence $\Phi(p)\to\infty$. This suffices to establish existence and uniqueness of the solution in (3.10).

#### 3.6.2 Fixed $S^z$

For states with $S^z=s_m$, the first and second moments in (3.3) imply $\int w_3\,d\sigma=u$ almost surely. Equation (3.5) then gives the lower bound in (3.9). If $|u|=1$, any subsequence with bounded energy would contradict the exclusion of constant fields, so the energy must tend to infinity.

For $|u|<1$, first fix $|u|<p'<1$ and rotate the state in (3.19) suitably so that the expectation of $2S^z/M$ tends to $p'$. The variance tends to zero, so the probability of finding total spin $S\ge|s_m|$ tends to 1. We do not require $S$ to equal $|s_m|$ exactly. The projection onto these total spin sectors commutes with $\mathcal E_m$, and $\mathcal E_m\ge-o(1)$, so the limsup of the energy after projection and normalization is at most $\Phi(p')$. Within each total spin multiplet the energy is independent of the magnetic quantum number, and spin parity ensures that every retained multiplet contains the magnetic quantum number $s_m$. Thus the limsup of the minimum energy in the desired sector is also at most $\Phi(p')$. Taking $p'\downarrow|u|$ proves (3.9), including $u=0$.

This argument avoids the potentially tiny probability of projecting (3.19) onto a single exact value of $S^z$. For near minimizers of (3.9), strict monotonicity of $\Phi$ forces $\int w\,d\sigma=u\hat z$ almost surely. Equality here also gives (3.6).

#### 3.6.3 Adding a field and determining both angular momenta

The field term is a bounded spin average. Taking $p(r)=p_h$ in (3.19) and rotating the mean spin to $\operatorname{sgn}(h)p_h\hat z$ gives the upper bound in (3.10) by Section 3.5. Consequently, $\langle\mathcal E_m\rangle$ is bounded for near minimizers. On any subsequence satisfying (3.3), use (3.5) as a lower bound and write $\mathbf u_w=\int w\,d\sigma$ to obtain
$$
 \int[\Phi(|\mathbf u_w|)-h(\mathbf u_w)_3]\,d\pi(w)
 \ \ge\ \min_{0\le p<1}\{\Phi(p)-|h|p\}.
$$
The right-hand side is the optimal trial upper bound. Equality requires $\mathbf u_w=\operatorname{sgn}(h)p_h\hat z$ almost surely and again gives (3.6). By convergence of the spin moments of all orders, the spectral measures of $2S^z/M$ and $4\mathbf S^2/M^2$ converge to the corresponding point masses. This proves convergence of the magnetization and the spin assertion in (3.11).

To control the orbital angular momentum, note that $\mathcal T_m x_i=J_i/(m/2+1)$. For $i=3$, this follows from the mean value $(m-2k)/(m+2)$ of $x_3$ in orbital $k$. Rotations give the remaining components. Let $\mathbf L$ be the total orbital angular momentum. Combining (3.6) and (3.24) gives
$$
 \frac{\langle\mathbf L^2\rangle}{(m/2+1)^2}
 =\sum_{i=1}^3\langle Q_m(x_i)^2\rangle\ \longrightarrow\ v^2 .
 \tag{3.25}
$$
For simultaneous eigenstates, this already implies $2L/M\to|v|$. For general near minimizers, suppose the probability of $|2L/M-|v||\ge\epsilon$ stays bounded away from zero along a subsequence. Project onto this spectral subspace and normalize. The projection commutes with the energy, the spin projection, and the field term. Since the excess above the minimum energy is nonnegative, the projected states are still near minimizers. Choosing a simultaneous eigenstate of lowest energy in each such subspace contradicts the eigenstate conclusion from (3.25). This proves Theorem 3.2.

### 3.7 Endpoint asymptotics of the magnetization curve

We use the [endpoint expansions of the classical integrals](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md). Let $h\ge0$ and $e(h)=\Phi(p_h)-hp_h$. As $h\downarrow0$,
$$
 \Phi(p)=p^2+\frac{81}{100}p^4+O(p^6),\qquad
 p_h=\frac h2-\frac{81}{400}h^3+O(h^5),\qquad
 e(h)=-\frac{h^2}4+\frac{81}{1600}h^4+O(h^6).
$$
As $h\to\infty$, setting $b=3^{1/3}\pi^{4/3}/16$ gives
$$
 1-p_h\sim b\,h^{-2/3}(\log h)^{1/3},\qquad
 e(h)+h\sim3b\,(h\log h)^{1/3}.
$$
The leading charge self-energy in the large-$h$ limit is twice the residual Zeeman cost $h(1-p_h)$. Both expansions describe the curve obtained by first letting $m\to\infty$ at fixed $h$. They determine neither the individual spin transitions on a finite sphere nor the response at fixed physical splitting.

The [numerical checks and data tables](../../supplementary/Quantum-Hall-ferromagnets/checks/conformal/README.md) evaluate the determinant energies separately from two-body matrix elements and from the angular momentum decomposition, and compute the limiting curve using two integral representations. For $h=1,4,16$, the values of $p_h$ are approximately $0.385508,0.694431,0.866725$, respectively. These checks concern only trial states and classical integrals. The lower bound in the full many-body space rests on (3.12)–(3.18).

<a name="sec-4"></a>

## 4. Fixed charge and binding at the electrostatic scale

For a single charge, the local bound on the Jacobian forces any nonconstant limiting field to cover the sphere exactly once. When $N=M+dk$ with $k>1$, the local differential inequality also allows maps of smaller degree. Such a loss of charge would change both the electrostatic cost and the comparison with separated textures. We first formulate this comparison at fixed $h$, then use integer electron counts to determine the degree.

### 4.1 Energy difference on two identical spheres

Keep the same flux, radius and orbital magnetic field on each sphere. For a fixed $h\ge0$ define the ground energy in each particle-number sector by
$$
 E_{m,h}(N)=\min\operatorname{spec}
      \left(H_m(N)-\frac{2hg}{M\sqrt{2m}}S^z\right).
 \tag{4.1}
$$
For either sign $d=\pm1$, measure the energy of placing both charges on one sphere relative to placing one on each, in units of $g/\sqrt{2m}$,
$$
 B_{m,d}(h)=\frac{\sqrt{2m}}g
       \big[E_{m,h}(M+2d)+E_{m,h}(M)-2E_{m,h}(M+d)\big].
 \tag{4.2}
$$
Each configuration in this comparison can be realized on two identical, noninteracting spheres infinitely far apart. Both configurations have $2M+2d$ electrons in total, so a common chemical potential and a fixed uniform background have no effect on the comparison. Adjusting the background separately for each electron number to keep each sphere neutral would change the difference.

**Theorem 4.1 (Binding).** Taking $m\to\infty$ first at each fixed $h$, we obtain a limit $B(h)$ of $B_{m,d}(h)$ independent of $d$. It is continuous and satisfies
$$
 \begin{gathered}
 B(h)>0\quad(0\le h\le1),\qquad B(h)<-\tfrac1{20}(h/100)^{1/3}\quad(h\ge100),\\
 \boxed{\displaystyle B(h)\sim-6b\,(h\log h)^{1/3}
       \quad(h\to\infty),\qquad b=\frac{3^{1/3}\pi^{4/3}}{16}.}
 \end{gathered}\tag{4.3}
$$
Thus, for any chosen $h\ge100$, we have the strict inequality $B_{m,d}(h)<0$ on all sufficiently large spheres. The physical splitting in (4.1) tends to zero as the sphere grows. The large-$h$ asymptotic applies to the limiting function obtained after this first limit.

[Effective field theory and Hartree–Fock calculations](https://arxiv.org/pdf/cond-mat/9704121#page=2) predicted two-charge binding and traced the logarithm to the far field of a degree-one texture. A [field theory of multiple skyrmions](https://arxiv.org/pdf/cond-mat/9705224#page=2) also addressed pairing. To determine the sign in (4.2) for the three exact many-body energies, the upper bound for one configuration must be compared with a lower bound for the other.

#### 4.1.1 Total and nonuniform electrostatic energies

Let $\mathcal R_{d,k}$ denote the set of rational or antirational maps $w:S^2\to S^2$ of topological degree $dk$, where $k\ge1$ is a fixed integer. In orientation-preserving stereographic coordinates these maps take the form $P(z)/Q(z)$ or $P(\bar z)/Q(\bar z)$, where $P,Q$ are coprime and the larger of their degrees is $k$. In this comparison $\mathcal C$ acts on a charge measure. With the same normalization of $d\sigma$ as before, write
$$
 \begin{gathered}
 J_w=\tfrac12|\nabla w|^2,\qquad
 p(w)=\left|\int w\,d\sigma\right|,\qquad
 \mathcal C(\nu)=\iint\frac{d\nu(x)d\nu(y)}{|x-y|},\\
 \Psi_k(h)=\min_{w\in\mathcal R_{d,k}}
       \big\{\mathcal C(J_w\,d\sigma)+h(1-p(w))\big\},\qquad \Psi_0(h)=0 .
 \end{gathered}\tag{4.4}
$$
Reversing orientation leaves the minimum unchanged. The unsigned area Jacobian $J_w$ integrates to $k$. For $k=1$, the cost previously denoted by $\mathcal C(w)$ is $\mathcal C((J_w-1)d\sigma)$ in this notation. Since a uniformly distributed unit charge generates potential 1 on the unit sphere, we have
$$
 \mathcal C(J_w\,d\sigma)=k^2+\mathcal C((J_w-k)d\sigma).
 \tag{4.5}
$$

Define
$$
 \gamma_m=\sqrt{2/m},\quad C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),
 \quad A_m(N)=\frac{\gamma_m M^2-C_m M}{2}
                 +(\gamma_m M-C_m/2)(N-M).
$$
The energy $g A_m$ is an affine reference energy at filling factor one. The operator $\mathcal K=H_m/g-A_m(N)$ used in the [proof of the single-charge energy formula](../04-Charge-and-neutral-spectra/paper.md#sec-3) satisfies $\mathcal K\ge |N-M|C_m/4$. In the absence of a Zeeman field, the fully polarized filled band at $N=M$ attains equality. For $h\ge0$, polarization along the positive spin axis also minimizes the field term.

**Theorem 4.2 (Energy at each fixed charge number).** For each fixed $k\ge0$ and $h\ge0$, with $N=M+dk$, we have
$$
 \boxed{\displaystyle
 \frac{E_{m,h}(N)}g=A_m(N)+\frac{k C_m}{4}
            +\frac{\Psi_k(h)-h+o(1)}{\sqrt{2m}} .}
 \tag{4.6}
$$
The error is uniform on compact intervals of $h$. In particular,
$$
 B(h)=\Psi_2(h)-2\Psi_1(h).
 \tag{4.7}
$$
At zero field, $\Psi_1(0)=1$ and $\Psi_k(0)>k^2$ for every $k\ge2$. Even after subtraction of the uniform charge contribution, multiple charges therefore give a strictly positive electrostatic correction on the sphere at zero field.

#### 4.1.2 Spin moments at fixed charge

In (4.6) the affine reference leaves the uniform net charge energy in the comparison. To describe the shape dependence alone, subtract this term and rescale as in the single-charge problem,
$$
 W_m=H_m/g-\tfrac12(\gamma_m N^2-C_m N),\qquad
 \mathcal E_{m,k}=\sqrt{2m}\,(W_m-kC_m/4)
      =\sqrt{2m}\,(\mathcal K-kC_m/4)-k^2 .
 \tag{4.8}
$$
In terms of the same coherent projections $P_x$, the charge convention for general $k$ gives
$$
 \begin{aligned}
 \mathbf s(x)&=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),&
 X_m(F)&=\int F(x)\cdot\mathbf s(x)\,d\sigma(x),\\
 D_x&=\mathrm d\Gamma(P_x\otimes I_2)-1,&
 Q_m(f)&=dM\int f(x)D_x\,d\sigma(x).
 \end{aligned}\tag{4.9}
$$
Here $Q_m(1)=kI$ for either sign of $d$. For any fixed ordered spin polynomial $P_m$, write $P(w)$ for the result of replacing each $X_m(F)$ by $\int F\cdot w\,d\sigma$. In general, our tests are continuous real-valued functions or continuous real vector fields.

**Theorem 4.3 (Variational limit for arbitrary fixed $k\ge1$).** Suppose a sequence of pure or mixed states satisfies $\sup_m\langle\mathcal E_{m,k}\rangle<\infty$. There is a subsequence along which the spin moments converge. For every such subsequence, there is a probability law $\pi$ on $\mathcal R_{d,k}$ such that
$$
 \boxed{\begin{aligned}
 \lim_m\langle P_m\rangle&=\int P(w)\,d\pi(w),\\
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
   &=\int\overline{P(w)}R(w)\left(\int fJ_w\,d\sigma\right)d\pi(w),\\
 \liminf_m\langle\mathcal E_{m,k}\rangle
   &\ge\int\mathcal C((J_w-k)d\sigma)\,d\pi(w).
 \end{aligned}}\tag{4.10}
$$
Conversely, for every probability law for which the cost on the right is finite, there is a sequence realizing these moments whose energy converges to the lower bound. For a deterministic $w$, one can use a single Slater determinant at each size and obtain an error of $O_w(m^{-1/2})$ in the rescaled energy. If, along a subsequence with convergent spin moments as above, the energy expectation converges to the right-hand side of the third line of (4.10), then for every smooth real-valued $f$ we also have along this subsequence
$$
 \lim_m\langle Q_m(f)^2\rangle
     =\int\left(\int fJ_w\,d\sigma\right)^2d\pi(w).
 \tag{4.11}
$$

The distinction between covering multiplicity $k$ and multiplicity at most $k$ is essential here. Only equality identifies the entire conditional charge measure with the area swept out by the spin field.

### 4.2 Conservation of the covering multiplicity

We first prove compactness and the lower bound in (4.10). The antiunitary particle–hole transformation on the full space leaves $W_m$ and $Q_m(f)$ invariant, reverses the spin, and changes the sign of $d$. A global spin rotation restores the reversed external field to its original direction. To characterize the shapes, it therefore suffices to treat the electron-deficient case.

#### 4.2.1 From local double occupancy to rational maps

[Harmonics and conditional measures for multiple charges](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md) extends the first three steps of the [single-charge proof](#sec-3) to fixed $k$. We recall the results we need. Let $p_i(x)$ project onto states with exactly $i$ electrons in the coherent orbital, and let $Y_{\ell a}$ be real spherical harmonics orthonormal with respect to the probability measure on the sphere. For $d=-1$, we have
$$
 \begin{aligned}
 M\int\langle p_2(x)\rangle\,d\sigma&\to0,&
 M\int\langle p_0(x)\rangle\,d\sigma&\to k,\\
 \langle\mathcal E_{m,k}\rangle
 &\ge\sum_{\ell=1}^J\frac{\sum_a\langle Q_m(Y_{\ell a})^2\rangle}{2\ell+1}
                  -o(1) &&(J\text{ fixed}).
 \end{aligned}\tag{4.12}
$$

The bounded spin averages commute in the limit. Estimates on transitions between coherent orbitals control the two-point correlations and show that the limiting random spin field $w$ satisfies $|w|=1$. Taking the conditional mean of the charge given the spin field yields a positive measure $\mu_w$ of mass $k$. By the [contact constraint](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md), the smooth representative of $w$ satisfies
$$
 \partial_2 w=-w\times\partial_1w,\qquad
 J_w\,d\sigma=\tfrac12|\nabla w|^2d\sigma\le\mu_w ,
 \tag{4.13}
$$
where we use a positively oriented orthonormal tangent frame. Each realization is therefore either constant or antirational, with covering multiplicity $a(w)=\int J_w\,d\sigma$ in the range $0,\dots,k$. At this stage the last two lines of (4.10) already hold with $\mu_w$ in place of $J_w\,d\sigma$. To identify $\mu_w$, it remains to prove $\int a(w)\,d\pi\ge k$.

#### 4.2.2 Gradient energy from integer electron counts

We give the key two-sided estimates from [Small spherical caps and conservation of covering multiplicity](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md). Take the $i+1$ orbitals with the highest angular momentum components along a common axis and rotate the projection onto them uniformly at random. We now include the sign $d$ in $Z_i$, defining it as $d$ times the electron count in this subspace relative to $i+1$. Write $\alpha_i=(i+1)/M$ and $\eta_i=\min(\alpha_i,1-\alpha_i)$. The mean of $Z_i$ is $k\alpha_i$, and the complementary charge is $k-Z_i$. Both measurements have integer outcomes, each bounded above by its square. Thus the variance over both rotations and quantum measurements satisfies
$$
 V_i\ge k\eta_i-k^2\eta_i^2 .
$$
To emphasize caps of small area, for a positive integer $n$ we use the weights $(1-2\alpha_i)^{2n}$ and obtain
$$
 I_{m,n}=\frac1m\sum_{i=0}^{m-1}(1-2\alpha_i)^{2n}
     \frac{V_i}{\alpha_i(1-\alpha_i)},\qquad
 \liminf_m(2n+1)I_{m,n}\ge k-\frac{k(k-1)}{2n+2}.
 \tag{4.14}
$$

For the opposite bound we must relate the variance of the electron count to the actual spatial variation of the spin. Let $\Pi_j$ denote the projection onto spherical harmonics of degree $j$, and set
$$
 b_j=\int\|\Pi_j w\|_2^2\,d\pi,\qquad
 F(y)=\tfrac12\sum_{j\ge0}b_j[1-\mathsf P_j(1-2y)] .
$$
The function $F$ is the limiting transition strength between two coherent orbitals at angular separation $2\arcsin\sqrt y$, with the filled-band contribution subtracted and the result averaged over common rotations. Since $\sum j(j+1)b_j=2\int a(w)\,d\pi$, we have
$$
 0\le F(y)/y\le k,\qquad
 F'(0+)=\int a(w)\,d\pi .
$$
Decomposing the variance in (4.14) by orbital angular momentum rank $\ell$ and using the [three-term recurrence for adjacent angular momenta](../../supplementary/Quantum-Hall-ferromagnets/复核/累计轨道投影的角动量分布.md), we obtain
$$
 \limsup_m(2n+1)I_{m,n}
 \le O_{k,B}((n+1)^{-1/3})+
 \int_0^1\frac{F(y)}y\,
 \frac{y^{-1/2}(1-y)^n}{\mathrm B(1/2,n+1)}\,dy ,
 \tag{4.15}
$$
where $B$ is any nonnegative upper bound on the energy expectation.

We explain how the coefficients arise. Equation (4.12) and the weighted moments of the recurrence control the low ranks $\ell\le\sqrt m$. After multiplication by $2n+1$, the limit superior in $m$ of their contribution is $O_B((n+1)^{-1/3})$, which vanishes only in the subsequent limit $n\to\infty$. The intermediate range $\sqrt m<\ell<\delta m$ contributes at most $C_{k,B}\delta$ to $I_{m,n}$. When $\ell/m\to r>0$, closed paths of length $2n$ yield a limiting weight of $4^{-n}\binom{2n}n(1-r^2)^n$. The mean under the normalized coherent-orbital transition kernel tends precisely to $r^2$. Jensen's inequality for the convex function $(1-y)^n(y+\varepsilon)^{-3/2}$ then gives the bound in terms of $F$. We take $m\to\infty$, $\varepsilon\downarrow0$, and $\delta\downarrow0$ in that order, avoiding integration of the singular factor $y^{-3/2}$ at finite $m$. The constant $(2n+1)4^{-n}\binom{2n}n/2$ is exactly the reciprocal of the beta function in (4.15). Rigorous estimates for each range appear in [Sections 3–4 of the proof of conservation of covering multiplicity](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md).

The probability distribution in (4.15) has mean $1/(2n+3)$. Taking $n\to\infty$ and combining with (4.14) gives $k\le F'(0+)=\int a(w)\,d\pi$. Since $a(w)\le k$ for every realization, equality must hold almost surely. The two sides of (4.13) now have equal mass, so
$$
 a(w)=k,\qquad d\mu_w=J_w\,d\sigma
 \quad\text{for }\pi\text{-almost every field}.
 \tag{4.16}
$$
This proves all three lines of (4.10). Uniqueness of the conditional measure makes further extraction from the subsequence with convergent spin moments unnecessary.

For (4.11), [Section 3.4 of the single-charge proof](#sec-3) shows that, for any finite set of spherical harmonics, the matrix of symmetrized second moments minus its classical counterpart is positive semidefinite in the limit. Equality in the energy bound forces every diagonal entry of the difference to vanish. Thus the expectation of the square of the charge tested against any finite sum of spherical harmonics converges to its classical value. For smooth functions the same argument allows truncation at $\ell\le m^{1/4}$. The energy error in (4.12) remains $o(1)$, and the bound $\|Q_m(f)\|\le M\|f\|_1$ controls the remainder.

### 4.3 The upper bound and existence of minimizers

#### 4.3.1 Realization of rational maps by Slater determinants

Given $w\in\mathcal R_{-1,k}$, homogenize the two coprime polynomials to a pair $A$ of degree $k$ so that the spin direction of $A(\bar z_x)$ is $w(x)$. Multiplying each orbital amplitude at flux $m-k$ by this spinor gives a two-component orbital at flux $m$. Filling the image of the multiplication map produces a Slater determinant with $M-k$ electrons. Let $\Pi$ be the projection onto the occupied subspace. The [many-body realization of arbitrary rational textures](../../supplementary/Quantum-Hall-ferromagnets/复核/任意有理纹理的多体实现.md) gives
$$
 \begin{aligned}
 p(x)&=(I+w(x)\cdot\boldsymbol\sigma)/2,\qquad
 G_m(x)=\langle u_x|\Pi|u_x\rangle=(1-\rho_m(x)/M)p(x),\\
 \|\rho_m-J_w\|_\infty&=O_w(m^{-1}),\qquad
 \sum_i\|[J_i,\Pi]\|_{\rm HS}^2=kM+O_w(1),
 \end{aligned}
$$
where $G_m$ is a matrix in the spin indices and $J_i$ are the orbital angular momentum operators. To compute the first error, it suffices to rotate an arbitrary point to the north pole and inspect the amplitudes of the two highest-weight orbitals. The second estimate uses the fact that $\mathcal T_m(p)=M\int P_x\otimes p(x)\,d\sigma$ acts as the identity on the occupied subspace. Thus $\mathcal T_m(p)-\Pi$ is a positive operator of trace $k$. Its contribution to the sum of squared angular momentum commutator norms is only $O_w(1)$, and the leading term is exactly $M\int J_w\,d\sigma$.

Substituting these quantities into the [decomposition of the Slater-state energy into electrostatic and exchange terms](../04-Charge-and-neutral-spectra/paper.md#sec-5) and using the first two factorial moments of the weights for individual spin waves gives
$$
 \langle\mathcal E_{m,k}\rangle
      =\mathcal C((J_w-k)d\sigma)+O_w(m^{-1/2}).
 \tag{4.17}
$$
The variance of each bounded spin average is $O(1/M)$, so all spin moments converge to those of this deterministic field. Rotations and the particle–hole transformation give the other orientation. For a general probability law, first approximate all moments for a countable dense family of tests and the cost integral simultaneously by finitely supported distributions. Then take a diagonal sequence of the corresponding mixed states. Uniqueness in the second line of (4.10) automatically gives the required mixed moments involving charge. This proves Theorem 4.3.

#### 4.3.2 The original energy and the classical minimum

By (4.8), minimizing (4.1) in units of the Coulomb energy after subtracting $A_m$ and $kC_m/4$ and rescaling by $\sqrt{2m}$ amounts to minimizing
$$
 k^2+\mathcal E_{m,k}-2hS^z/M .
$$
A trial state of any fixed shape gives a uniform upper bound. Since the field term has absolute value at most $h$, every sequence of minimizing states satisfies the hypothesis of Theorem 4.3. By (4.10) and (4.5), the limit inferior is bounded below by
$$
 \int\left[\mathcal C(J_w\,d\sigma)-h\int w_3\,d\sigma\right]d\pi(w)
 \ \ge\ \inf_{w\in\mathcal R_{d,k}}
                  [\mathcal C(J_w\,d\sigma)+h(1-p(w))]-h .
 \tag{4.18}
$$
Conversely, for each fixed field, rotate its mean spin into alignment with the external field and use (4.17) to obtain an upper bound parametrized by that field. Thus both inequalities in (4.18) must be equalities in the limit for minimizing states. Almost every realization attains the final infimum, proving in particular that the minimum in (4.4) exists. For $k=0$, the fully polarized filled band gives (4.6) directly. On compact intervals of $h$, the rescaled finite-sphere energies have Lipschitz constant at most 1 in $h$, so pointwise convergence implies uniform convergence. This proves (4.6) and (4.7) of Theorem 4.2.

For $k=1$, a spherical isometry has $J_w=1$, giving $\Psi_1(0)=1$. If $\Psi_k(0)=k^2$ for $k\ge2$, the spherical harmonic expansion of the electrostatic energy would force a minimizing field to satisfy $J_w=k$ everywhere. Such a map has no branch points and is a local diffeomorphism of the sphere onto itself. Compactness makes it a covering map. Since the target sphere is simply connected, a connected covering has multiplicity 1, a contradiction. This proves the strict inequality.

### 4.4 Bounds on the binding energy

#### 4.4.1 Sufficient conditions for separation and binding

A single-charge isometry gives $\Psi_1(h)\le1+h$. On the other hand, $\Psi_2(h)\ge\Psi_2(0)>4$, so (4.7) is strictly positive for $0\le h\le1$. The function $\Psi_k$ is nondecreasing in $h$ and, by (4.4), is 1-Lipschitz. Thus $B$ is continuous.

To establish strict negativity, we use the [explicit sufficient condition for two-charge binding](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷束缚的显式充分条件.md). In stereographic coordinates $z$, let $D_k(a)$ denote the full electrostatic energy of the map $z\mapsto(z/a)^k$, and set $\delta_k(a)=1-p(w)$ for $0<a\le1$. Reflecting the domain allows us to restrict attention to orientation-preserving maps. Independent rotations of the domain and target spheres reduce every single-charge shape to this form. For two charges it is only a trial family. Integrating the chord-distance kernel on the sphere gives
$$
 \begin{array}{ll}
 D_1(a)>0.462/a,&
 \displaystyle\delta_1(a)=\frac{2a^2(2\log(1/a)-1+a^2)}{(1-a^2)^2},\\[4pt]
 D_2(a)<2.115/a+2.47a,&\delta_2(a)\le\pi a^2.
 \end{array}\tag{4.19}
$$
At $a=1$ we take the continuous extension. Put $\rho=(h/100)^{1/3}\ge1$. The choice $a=1/(7\rho)$ gives $\Psi_2(h)<21.58\rho$. For every single-charge parameter $a$ with $a\ge1/(6\rho)$, the magnetization deficit alone gives $h\delta_1(a)>10.815\rho$. If $a<1/(6\rho)$, set $y=1/(a\rho)>6$. Then
$$
 \frac{D_1(a)+h\delta_1(a)}{\rho}
    \ge0.462y+200(2\log y-1)/y^2>10.815 .
$$
The function on the right is strictly convex on $[6,\infty)$ and has its minimum between $14$ and $15$. Its tangent at $14$ suffices for the bound. All terminating decimals represent strict rational bounds. The [verification script](../../supplementary/Quantum-Hall-ferromagnets/checks/binding_certificate/verify.py) checks the constants using rational arithmetic. Thus $B(h)<-0.05\rho$. There is at least one zero in $(1,100)$. We do not require uniqueness of the zero or identify 100 as the critical value.

#### 4.4.2 Large-field asymptotics for one and several coverings

The [endpoint analysis of the single-charge curve](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md) gives
$$
 \Psi_1(h)=1+\min_{0\le p<1}\{\Phi(p)+h(1-p)\}
            \sim3b(h\log h)^{1/3}.
 \tag{4.20}
$$
Here $\Phi(p)=D_1(a(p))-1$, where $a(p)$ is determined by $1-\delta_1(a)=p$. The logarithm arises because when a single charge concentrates on angular scale $a$, the far-field contribution to the magnetization contains a term of order $a^2\log(1/a)$. For two charges, (4.19) already gives the upper bound $O(h^{1/3})$, and the full electrostatic energy is nonnegative. Substitution into (4.7) yields the asymptotic formula in (4.3). This proves Theorem 4.1.

For each fixed $k\ge2$, the same comparison in fact yields
$$
 \boxed{\displaystyle
 \Psi_k(h)\asymp_k h^{1/3},\qquad
 \Psi_k(h)-k\Psi_1(h)\sim-3kb(h\log h)^{1/3}.}
 \tag{4.21}
$$
For the upper bound, again take $(z/a)^k$. The magnetization deficit in the direction of the south pole of the spin sphere is
$2a^2\int_0^\infty(1+u^k)^{-1}(1+a^2u)^{-2}du=O_k(a^2)$.
In the coordinates $z=a x$, the charge density with respect to planar area is $f_k(x)=k^2|x|^{2k-2}/[\pi(1+|x|^{2k})^2]$. The reciprocal of the spherical chord distance is
$\sqrt{(1+a^2|x|^2)(1+a^2|y|^2)}/(2a|x-y|)$.
Since $(1+|x|)f_k(x)$ is bounded and integrable, the electrostatic energy is $O_k(a^{-1})$. Taking $a=h^{-1/3}$ gives the upper bound.

For the lower bound, rotate so that $\int w_3\,d\sigma=p(w)$, and set $f=1-w_3$ and $\delta=\int f\,d\sigma$. Since the pushforward of $J_wd\sigma$ under $w$ is $k\,d\sigma$, we have $\int fJ_w\,d\sigma=k$. The spherical harmonic expansion of the full electrostatic energy and two applications of the Cauchy–Schwarz inequality give
$$
 \begin{aligned}
 k^2
 &\le\mathcal C(J_w\,d\sigma)\sum_{\ell\ge0}(2\ell+1)\|\Pi_\ell f\|_2^2\\
 &\le\mathcal C(J_w\,d\sigma)\,
       \|f\|_2\big(\|f\|_2^2+4\|\nabla f\|_2^2\big)^{1/2}\\
 &\le\mathcal C(J_w\,d\sigma)\sqrt{2\delta}\sqrt{2\delta+8k}.
 \end{aligned}
$$
The last step uses $0\le f\le2$ and $\|\nabla w\|_2^2=2k$. Hence $\mathcal C(J_w\,d\sigma)\ge c k^{3/2}\delta^{-1/2}$, and adding $h\delta$ gives a lower bound of $c'k h^{1/3}$. This also shows that every minimizing field for $k\ge2$ must satisfy $1-p(w)\asymp_k h^{-2/3}$. Comparison with $k$ separated unit charges leaves open whether a state of charge $k$ can split further into clusters each carrying at least two charges.

#### 4.4.3 The two-charge profile at the concentration scale

The [planar limit for two charges in the strong-field regime](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷在强场端的平面极限.md) further establishes
$$
 \lim_{h\to\infty}h^{-1/3}\Psi_2(h)=e_2\in(0,\infty).
$$
Let $d^2z$ denote ordinary planar area, and set
$$
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 f(z)=\frac{A}{(z-z_0)^2+B},\qquad A\ne0.
$$
Then
$$
 e_2=\min_{A,B,z_0}
 \left\{\iint_{\mathbb C^2}\frac{q_f(z)q_f(v)}{|z-v|}\,d^2z\,d^2v
        +\frac1{2\pi}\int_{\mathbb C}\frac{|f|^2}{1+|f|^2}\,d^2z\right\}.
 \tag{4.22}
$$
Center the rescaling at a point where the norm of the differential is maximal and use the angular length scale $h^{-1/3}$. After suitable choices of orientation, classical near-minimizers converge smoothly along a subsequence to a minimizer of (4.22). The key is that charge self-energy precludes concentration on smaller scales, while finiteness of the planar Zeeman integral requires the rational function to vanish to at least second order at infinity. Thus the entire degree-two map remains in one rescaled region and cannot split into two degree-one maps infinitely far apart. At the optimum, the two terms in (4.22) have ratio $2:1$. [Equation (4) of Nazarov and Khaetskii](https://arxiv.org/pdf/cond-mat/9703159#page=2) used the same two-pole family to explain far-field cancellation, and the authors reported a numerical optimum at zero separation. Formula (4.22) shows that the rescaled limit must lie in this family. This reduction alone does not determine the optimal pole separation.

### 4.5 The order of limits in the energy comparison

A negative sign in (4.2) favors a common sphere at fixed total charge. Equation (4.10) describes pure and mixed states through the joint moments of macroscopic averages. It requires neither a restriction to the zero modes of a contact interaction nor convergence of the wave function in norm to a Slater determinant.

Equations (4.21) and (4.22) describe the large-$h$ endpoint after taking the large-sphere limit. A comparison at fixed physical splitting requires bounds in which $h$ can grow as $m^{3/2}$. A planar bound state also requires a spectral comparison with every dissociation channel.

The [numerical checks for multiple charges](../../supplementary/Quantum-Hall-ferromagnets/checks/multiple/README.md) cover four shapes, including two without axial symmetry, 33 finite-sphere samples, 34 comparisons of the original two-body matrix elements and an independent check of the angular momentum recurrence. These checks test the coefficients. The full-space bounds (4.10) and (4.14)–(4.16) are analytic.

<a name="sec-5"></a>

## 5. Binding at fixed Zeeman splitting

At fixed cost $\tau g$ per spin flip, the number of orbitals in a texture can be much smaller than the number on the sphere. Counting electrons in caps of fixed angular size no longer resolves the relevant transitions. We let the caps shrink with the spin-flip scale and obtain a lower bound for a single charge that holds uniformly as the sphere grows.

### 5.1 The physical splitting and the binding energy

Measure the energy difference in units of $g$ and use the dimensionless Zeeman coupling $\tau$ as the independent variable. The ground energy is
$$
 E_m(N,\tau)=\min\operatorname{spec}\big(H_m(N)-\tau g S^z\big),\qquad \tau\ge0 ,
$$
which equals $E_{m,h}(N)$ for $h=\tau M\sqrt{2m}/2$. For either sign $d=\pm1$, define
$$
 B_m^d(\tau)=
 \frac{E_m(M+2d,\tau)+E_m(M,\tau)-2E_m(M+d,\tau)}g .
 \tag{5.1}
$$
Thus $B_{m,d}(h)=\sqrt{2m}\,B_m^d(\tau)$. The same magnetic flux, radius and Zeeman splitting enter all three particle-number sectors. As before, a common chemical potential and a fixed uniform background cancel, while the uniform net charge energy is retained.

**Theorem 5.1 (Binding of like charges).** There exists $\tau_0>0$ such that for every fixed $0<\tau<\tau_0$,
$$
 \boxed{\displaystyle
   \limsup_{m\to\infty} B_m^d(\tau)<0 .}
 \tag{5.2}
$$
More strongly, in any joint limit satisfying
$$
 \tau\downarrow0,\qquad M\tau^{2/3}\longrightarrow\infty
 \tag{5.3}
$$
we have
$$
 \boxed{\displaystyle
 \frac{-B_m^d(\tau)}{\tau^{1/3}}\longrightarrow+\infty,\qquad
 -B_m^d(\tau)=O\big((\tau\log(1/\tau))^{1/3}\big).}
 \tag{5.4}
$$
Thus $\log(-B_m^d(\tau))/\log\tau\to1/3$. The factor multiplying $\tau^{1/3}$ diverges. The second estimate limits its growth to order $(\log(1/\tau))^{1/3}$, without determining its leading coefficient.

[Nazarov and Khaetskii](https://arxiv.org/pdf/cond-mat/9703159#page=2) proposed cancellation of the far fields of two textures. [Lilliehöök et al.](https://arxiv.org/pdf/cond-mat/9704121#page=2) predicted different weak-splitting laws for one and two charges on the plane using effective field theory and Hartree–Fock methods. A proof of (5.2) must allow correlated single-charge states with energies below the trial-state values. We isolate the part of the energy for which a lower bound is needed.

#### 5.1.1 Affine subtraction and spin-flip sectors

Write $k=|N-M|$ and denote the affine reference $A_m(N)$ by $a_m(N)$ to distinguish it from the scale $A$ introduced below. With the [charge-gap bound](../04-Charge-and-neutral-spectra/paper.md#sec-3) we have
$$
 \begin{gathered}
 C_m=\frac{M}{\sqrt{2m}}\,\mathrm B(m+1,\tfrac12),\qquad
 \gamma_m=\sqrt{2/m},\\
 a_m(N)=\tfrac12(\gamma_m M^2-C_m M)
                  +(\gamma_m M-C_m/2)(N-M),\\
 \mathcal K=H_m(N)/g-a_m(N),\qquad
 \mathcal V_{m,k}=\mathcal K-kC_m/4\ \ge0 .
 \end{gathered}\tag{5.5}
$$
The last inequality holds on the full space. In terms of $W_m$, which excludes the uniform net charge contribution, we have $\mathcal K=W_m+k^2/\sqrt{2m}$. Define
$$
 e_{m,k}(\tau)=\min\operatorname{spec}_{N=M-k}
          [\mathcal V_{m,k}+\tau K],\qquad
 K=N_\downarrow=(M-k)/2-S^z .
 \tag{5.6}
$$
Both terms are nonnegative and commute. For $N=M+k$, the antiunitary particle–hole transformation on all modes followed by a half-turn in spin space gives exactly the same joint spectrum of $\mathcal K$ and $S^z$ as for $N=M-k$. Hence for both signs we have the exact identity
$$
 \frac{E_m(M+dk,\tau)}g
 =a_m(M+dk)+\frac{k C_m}{4}-\tau\frac{M-k}{2}+e_{m,k}(\tau).
 \tag{5.7}
$$
The spin-up filled band at $k=0$ gives $e_{m,0}=0$. It follows that
$$
 B_m^+(\tau)=B_m^-(\tau)=e_{m,2}(\tau)-2e_{m,1}(\tau).
 \tag{5.8}
$$

#### 5.1.2 The additional cost of a single charge

**Theorem 5.2 (Energy and optimal spin-flip count).** In the regime (5.3), write
$$
 A=\tau^{-2/3},\qquad T=M/A,\qquad
 \Lambda=1+\log\min\{T,\sqrt A\}.
$$
Then
$$
 \begin{aligned}
 &\sqrt A\,e_{m,1}\longrightarrow+\infty,\qquad
      e_{m,1}\le C\Lambda^{1/3}/\sqrt A ,\\
 &c_k/\sqrt A\le e_{m,k}\le C_k/\sqrt A\qquad(k\ge2\text{ fixed}).
 \end{aligned}\tag{5.9}
$$
For any eigenstate of $K$ in the ground-state space of (5.6), we have
$$
 \begin{aligned}
 &\frac{K}{A\Lambda^{-2/3}}\longrightarrow+\infty,\qquad
       K\le C A\Lambda^{1/3} &&(k=1),\\
 &c_k A\le K\le C_k A &&(k\ge2\text{ fixed}).
 \end{aligned}\tag{5.10}
$$
In particular, for each fixed $k\ge1$, we have $\log K/\log(1/\tau)\to2/3$. On the side with excess electrons, (5.10) refers to the number of spin flips $(M-k)/2-S^z$ relative to the maximum allowed magnetization.

The key to (5.9) is the single-charge lower bound. It follows from the next result, which has no Zeeman term.

**Theorem 5.3 (Single-charge energy at prescribed spin-flip number).** For every sequence of real numbers $A\to\infty$ with $T=M/A\to\infty$ and every fixed $C_0>0$,
$$
 \boxed{\displaystyle
 \sqrt A\min_{\substack{N=M-1,\ \|\psi\|=1\\
              K\psi=j\psi,\ 0\le j\le C_0 A}}
      \langle\psi,\mathcal V_{m,1}\psi\rangle
                  \longrightarrow+\infty .}
 \tag{5.11}
$$
Since $\mathcal V_{m,1}$ commutes with $K$, the same lower bound holds for every state supported on $K\le C_0 A$. There is no further restriction on the relative rates at which $A$ and $T$ tend to infinity. This freedom will ultimately allow us to fix the physical splitting first and take the sphere arbitrarily large.

### 5.2 Proof of the single-charge lower bound

Suppose to the contrary that there is a sequence of unit vectors $\psi$ with spin-down electron number $K\le C_0 A$ such that, for some fixed $B$,
$$
 \langle\mathcal V_{m,1}\rangle\le B/\sqrt A .
 \tag{5.12}
$$
In the proof of this bound we use $K$ for the operator and for its eigenvalue in a fixed sector. Set $d\mu=M d\sigma$ so that the measure of a window counts orbitals. To avoid confusion with the scale ratio $T=M/A$, denote the centered orbital observable formerly written $T(H)$ by $\mathscr D(H)$. Using the coherent orbital $u_x$ and its projection $P_x$, write
$$
 \begin{gathered}
 \mathscr D(H)=\mathrm d\Gamma(H\otimes I_2)-\operatorname{tr}H,\qquad
 n_{xa}=c_{xa}^\dagger c_{xa},\qquad
 D_x=\mathscr D(P_x)=n_{x\uparrow}+n_{x\downarrow}-1,\\
 p_2(x)=n_{x\downarrow}n_{x\uparrow},\qquad
 p_0(x)=(1-n_{x\downarrow})(1-n_{x\uparrow}),\qquad
 s_x^+=c^\dagger_{x\uparrow}c_{x\downarrow}.
 \end{gathered}
$$
The central quantity in the comparison is the transition strength for moving an electron between two coherent orbitals after subtracting the filled-band contribution,
$$
 F_m(y)=\int\|\mathscr D(|u_{Rx}\rangle\langle u_{Rx'}|)\psi\|^2dR,
 \qquad y=(1-x\cdot x')/2 ,
 \tag{5.13}
$$
where $dR$ is Haar probability measure on $SO(3)$. We will show that (5.12) implies both estimates in (5.14).
$$
 \begin{array}{ll}
 \displaystyle T^2\int_0^{L/T}F_m(y)\,dy\ge c>0
       &\text{for some fixed }L\text{ and all sufficiently large }m,\\[4pt]
 \displaystyle T^2\int_0^{L/T}F_m(y)\,dy\longrightarrow0
       &\text{for every fixed }L>0 .
 \end{array}\tag{5.14}
$$
The first line follows from charge counting and the second from the spin fields allowed for a single charge. Their incompatibility rules out (5.12).

#### 5.2.1 Vanishing total double occupancy

Write $\delta_m=\int\langle p_2(x)\rangle\,d\mu(x)$. The expected total number of vacancies is $1+\delta_m$, and $\int\langle D_x^2\rangle d\mu=1+2\delta_m$. Let $X=-\Delta_{S^2}/m$, and use $d\mu$ for the inner product of the vector-valued functions $D_x\psi$. Write
$$
 G(s)=\langle D\psi,(X+s)^{-1}D\psi\rangle_{L^2(\mu)}
         -(P,X(X+s)^{-1}P)_{\rm sp},
$$
where the second term uses the Hilbert–Schmidt inner product and the probability measure $d\sigma$ for the function $x\mapsto P_x$. [Equations (3.6)–(3.9) of the charge-gap proof](../04-Charge-and-neutral-spectra/paper.md#sec-3) and equation (5) of the [estimate retaining the first positive term](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md) give $G(s)\ge0$ for every state and $G(s)\ge(2\delta_m)/8$ for $1\le s\le2$. Retaining the constant spherical harmonic and using the resolvent integral for the Coulomb kernel gives
$$
 \langle\mathcal V_{m,1}\rangle
   =\frac{M}{2\sqrt2\,\pi m}
     \int_0^\infty G\left(\frac1{4m}+t\right)\frac{dt}{\sqrt t}
   \ge\frac{\delta_m}{16\pi}.
 \tag{5.15}
$$
Thus $\delta_m=O_B(A^{-1/2})$. This step requires only the energy accuracy in (5.12), without the stronger energy hypothesis at the electrostatic scale of the sphere.

#### 5.2.2 Local transitions forced by integer occupations

Rescale the sphere in stereographic coordinates and write the rotated window as
$$
 X_0(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \quad x_R(z)=R X_0(z/\sqrt T),\quad
 f_R(x_R(z))=f(z),\quad
 d\mu(x_R(z))=\frac{A\,d^2z}{\pi(1+|z|^2/T)^2}.
 \tag{5.16}
$$
Here $f$ is a smooth compactly supported function on the plane. A fixed window covers a number of orbitals of order $A$. Define the local charge $Q(f_R)=-\int f_R D_x\,d\mu$.

The [scale-dependent lower bound for local charges and small spherical caps](../../supplementary/Quantum-Hall-ferromagnets/复核/局部电荷与小球冠的尺度下界.md) establishes the first line of (5.14) from (5.12) and also gives
$$
 T\int\|Q(f_R)\psi\|^2dR\le C_{B,f}.
 \tag{5.17}
$$
We explain two steps that differ from the argument at a fixed scale on the sphere. Take the spherical harmonics $Y_{\ell a}$ to be a real orthonormal basis with respect to $d\sigma$. Positivity in (5.15) and the Jensen bound after removal of the low degrees give, for every $J\ge1$,
$$
 \sum_{\ell=1}^{\min(J,m)}\frac{\sum_a\|Q(Y_{\ell a})\psi\|^2}{2\ell+1}
 \le C(B\sqrt T+1+J^3/m).
 \tag{5.18}
$$
We have retained $J^3/m$ so that $J$ may exceed $m^{1/3}$. For the smooth window in (5.16), the projection onto degree $\ell$ has squared norm at most $C_f(2\ell+1)T^{-2}(1+\ell(\ell+1)/T)^{-4}$. Orthogonality under rotations and summation over dyadic intervals of $\ell$ yield (5.17).

Next take the $i+1$ orbitals with the highest angular momentum components along a given direction. Write $\alpha_i=(i+1)/M$ and let $V_i$ be the variance, over both rotations and measurements, of the electron count relative to the filled band. This deviation has integer spectrum and mean $-\alpha_i$, so $V_i\ge\alpha_i(1-\alpha_i)$. Take $n=\lceil DT\rceil$, where $D$ is a sufficiently large fixed number. Then
$$
 \frac n m\sum_{i=0}^{m-1}(1-2\alpha_i)^{2n}
             \frac{V_i}{\alpha_i(1-\alpha_i)}
       \ge\frac12-o(1).
 \tag{5.19}
$$
Decompose the left-hand side by angular momentum rank $\ell$. Equation (5.18) and the [moment bound valid for all $n$](../../supplementary/Quantum-Hall-ferromagnets/复核/累计轨道投影的角动量分布.md) bound the contribution of $\ell\le\sqrt m$ by $CB/\sqrt D+o(1)$. For the remaining ranks, use
$$
 F_m(y)\le C_{B,C_0}\min\{y+1/m,1/T\}.
 \tag{5.20}
$$
The first bound follows from the path estimate between coherent orbitals and (5.15). The second follows directly from the counts of $K$ spin-down electrons and $K+1$ spin-up holes. For each $\ell$, the coherent transition kernel is positive, and after normalization the mean of $y$ is $1/(m+2)+\ell(\ell+1)/(m+2)^2$. Using this fact to estimate successive ranges of $\ell>\sqrt m$ shows that the ranks $\ell\asymp m/\sqrt T$ must contribute at least a positive constant to (5.19). This gives the first line of (5.14). The large-sphere limit formula obtained at fixed $n$ does not apply directly here.

#### 5.2.3 Spin density in a single window

Let
$$
 Y_R(f)=A^{-1}\int f_R(x)n_{x\downarrow}\,d\mu(x).
$$
The [local spin limit at finite spin-flip density](../../supplementary/Quantum-Hall-ferromagnets/复核/有限翻转密度的局部自旋极限.md) establishes
$$
 \sup_R|\langle Y_R(f)\rangle|\longrightarrow0
 \tag{5.21}
$$
for every sequence of states with vanishing total double occupancy and support in $K\le C_0 A$. This result requires no additional energy upper bound. We will shortly apply it to modified states.

The main step is to use the first bound in (5.20) and the two-point spin identity to show that, for any choice of centers, the local limiting spin field $w$ satisfies $|w|=1$. Here both points lie in a fixed window. Since the squared transition norm is nonnegative, one can enlarge the set of nearby local pairs to include all pairs on the sphere at the same separation. The estimate averaged over common rotations therefore suffices. Conditioning on the limiting field and using the single-occupancy constraint on coherent orbitals gives
$$
 \partial_2w=-w\times\partial_1w,\qquad
 \frac1{8\pi}\int_{\mathbb C}|\nabla w|^2\,d^2z\le1,\qquad
 \frac1{2\pi}\int_{\mathbb C}(1-w_3)\,d^2z\le C_0.
 \tag{5.22}
$$
The constant 1 in the gradient energy bound comes from the single net vacancy. The last bound comes from the presence of at most $C_0 A$ spin-down electrons. A logarithmic cutoff extends the field of finite gradient energy across infinity. By [regularity for the weak anticonformal equation](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md), any nonconstant field must then be an antirational map of degree one in absolute value. It must approach the north pole at infinity, so for some $b$ and $c\ne0$,
$$
 1-w_3(z)=\frac{2|c|^2}{|\bar z-b|^2+|c|^2}.
$$
The area integral diverges logarithmically, contradicting (5.22). Only the constant field at the north pole remains, proving (5.21). This is where a single charge differs from multiple charges. A degree-two map can approach the north pole to second order at infinity.

#### 5.2.4 Control of the total contribution from dilute windows

The sphere accommodates about $T$ windows, and $T$ can even exceed $e^A$. We cannot simply multiply (5.21) by $T$. We must also exclude the possibility that individually small signals in all the windows add up to the lower bound in the first line of (5.14).

The [mean-square estimates for local minority spins and complex derivatives](../../supplementary/Quantum-Hall-ferromagnets/复核/局部少数自旋与复导数的均方估计.md) use (5.17), (5.21), and $\delta_m\to0$ to prove
$$
 \begin{aligned}
 T\int\|Y_R(f)\psi\|^2dR&\longrightarrow0 ,\\
 T\int\left\|\int_{\mathbb C}(\partial_z f)(z)
                         s^+_{x_R(z)}\psi\,d^2z\right\|^2dR
      &\longrightarrow0 .
 \end{aligned}\tag{5.23}
$$
The first line involves a change of state. For nonnegative $f$, if the left-hand side fails to vanish, select a center with weight $\|Y_R(f)\psi\|^2$ and normalize $Y_R(f)\psi$ to obtain a new state. By the Cauchy–Schwarz inequality relating the first three moments, the new state can retain a nonzero spin-flip density in that window. At the same time, it stays in the same $K$ sector, and its double occupancy still tends to zero. Indeed, on the original state,
$$
 T\iint\|[p_2(x),Y_R(f)]\psi\|^2\,d\mu(x)dR=O_f(1/A).
$$
This contradicts (5.21). Replacing this estimate on the state by a bare operator norm bound would lose the factor representing the minority-spin fraction.

The second line controls a vector norm. In a state of definite $K$, the expectation of $s_x^+$ is identically zero, so the expectation alone reveals no constraint. Integrating by parts in (5.23) gives a derivative $\partial_z s^+_{x_R(z)}$ proportional to $c^\dagger_{1\uparrow}c_{0\downarrow}$, where $0,1$ label the highest- and next-highest-weight orbitals at that point, respectively. Moving the derivative to the other side of the inner product turns the transition into one that adds a spin-down electron to the highest-weight orbital. A successful transition either produces double occupancy in the final state or takes a vacancy in the initial state to a minority spin in the final state. Equation (5.15) controls the former case. In the latter we must apply both (5.17) and the first line of (5.23) to the vector obtained by acting with the local spin-raising operator. Equations (10)–(14) of the mean-square estimates give the corresponding operator ordering and integral estimates.

#### 5.2.5 From transverse spin back to transitions

Regard $V_m(z)(R)=\sqrt T\,s^+_{x_R(z)}\psi$ as a vector in $L^2(dR;\mathcal H_m)$, where $\mathcal H_m$ is the $N$-electron space. Its squared norm is identically $(K-\delta_m)/A$. By the second line of (5.23), for any choice of a unit vector $u_m$ that may depend on $m$ but is fixed in the plane, every weak-star limit of the scalar functions $\langle u_m,V_m(z)\rangle$ is a bounded antiholomorphic function and hence constant. Thus for every smooth compactly supported function $f$ of integral zero,
$$
 \left\|\int_{\mathbb C} f(z)V_m(z)\,d^2z\right\|\longrightarrow0 .
$$
Otherwise, choosing $u_m$ parallel to the integral would give a contradiction.

To eliminate short-wavelength oscillations that weak convergence might miss, we use the exact formula from [The transverse spin identity and planar rigidity](../../supplementary/Quantum-Hall-ferromagnets/复核/横向自旋恒等式与平面刚性.md). For $x=x_R(z)$, $x'=x_R(v)$, and $y=(1-x\cdot x')/2$, write
$$
 P_d(y)=\int\|c_{x\downarrow}c_{x'\downarrow}\psi\|^2dR,\qquad
 P_h(y)=\int\|c^\dagger_{x'\uparrow}c^\dagger_{x\uparrow}\psi\|^2dR .
$$
Then
$$
 TF_m(y)=\|V_m(z)-V_m(v)\|^2
        +\frac{1+2\delta_m}{A}-T(P_d(y)+P_h(y)).
 \tag{5.24}
$$
The coherent orbitals overlap, so treating them as orthogonal would introduce an error. In (5.24) the anticommutation relations cancel the corresponding trace terms exactly before we take the limit.

By the first line of (5.23), the integral of $T(P_d+P_h)$ over pairs of points in a fixed planar window tends to zero. Average (5.24) independently over $z,v$ with a smooth nonnegative weight $g$ of integral one. Here $g$ denotes a test function, distinct from the Coulomb energy unit. The mean squared norm of the vector difference is
$2(K-\delta_m)/A-2\|\int gV_m\|^2$.
Since the difference of any two such weights has integral zero, switching to an arbitrarily small fixed window changes this expression by only $o(1)$. If the window has radius $r$, then (5.20) gives $TF_m(y)\le C(r^2+1/A)$, so the limit superior of the mean squared norm of the vector difference is at most $C r^2$. Letting $r\downarrow0$ and substituting back into (5.24) shows that the integral of $TF_m$ over pairs of points in any fixed window tends to zero.

Fix $L>0$. Let the first point range over $|z|\le1$ and the second over a disk of radius greater than $1+\sqrt L$. For all sufficiently large $T$, the disk includes, for each first point, every second point with $y\le L/T$. Moreover, $d^2v\ge\pi T d\sigma(x_R(v))$, and with the first point fixed and the second uniform on the sphere, $y$ is uniform on $[0,1]$. Thus the integral over pairs is at least $\pi^2 T^2\int_0^{L/T}F_m(y)dy$. The second line of (5.14) follows as well, giving the desired contradiction. This proves Theorem 5.3.

### 5.3 Energy and optimal spin-flip number for multiple charges

#### 5.3.1 A lower bound on the spin-flip count

We now use $\mathcal V_{m,k}$ from (5.5) for arbitrary fixed $k\ge1$. Take $N=M-k$. If $A,T\to\infty$ and an eigenstate of $K$ satisfies $\langle\mathcal V_{m,k}\rangle\le B/\sqrt A$, then
$$
 K\ge c_{k,B} A\qquad\text{for sufficiently large }A,T .
 \tag{5.25}
$$
For $k=1$, Theorem 5.3 gives the stronger conclusion $K/A\to\infty$. To prove (5.25) in general, it suffices to examine $K\le A$, since the bound is immediate otherwise.

The argument establishing the first line of (5.14) in the [proof for local charges and small spherical caps](../../supplementary/Quantum-Hall-ferromagnets/复核/局部电荷与小球冠的尺度下界.md) extends to fixed $k$. We detail the required changes.

- In equations (5)–(7) of the [integral bounds for multiple charges](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md), the contribution of the constant spherical harmonic changes from 1 to $k^2$ and the one-particle term in the resolvent comparison changes from $v$ to $kv$. Equation (5.15) still gives $\delta_m\le16\pi B/\sqrt A$. In equation (7) of the integral bounds, set the lower interval length to zero and the upper parameter to $b^2(J+1)^2/m$, where $b$ is a sufficiently large fixed constant. Using $M\Omega_J\le k^2+(2J+1)U_{m,J}$ to absorb the terms containing $U_{m,J}$ yields (5.18) with a constant that may depend on $k$.
- The variance $V_i$ is now at least $k\eta_i-k^2\eta_i^2$, where $\eta_i=\min(\alpha_i,1-\alpha_i)$, by [equation (6) of the small-cap proof](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md). After division by $\alpha_i(1-\alpha_i)$ the lower bound is $k-k(k-1)\eta_i/(1-\eta_i)$. The function obtained by multiplying by $(1-2\alpha_i)^{2n}$ has total variation $O_k(1)$, so even after multiplication by $n$ the Riemann sum error is $O_k(n/m)=o(1)$. The integral in equation (8) of the small-cap proof changes the lower bound in (5.19) to $k/2-o(1)$.
- The first bound in (5.20) requires only that $M\int\langle D_x^2\rangle d\sigma=k+2\delta_m$ remain bounded. The spin-up hole count becomes $K+k$, so the second bound can be written directly as $2(2K+k)/M$. The identities relating tensors of each positive rank to the transition kernel are unchanged. Thus Sections 4 and 5 of the proof cited in Section 5.2.2 still control the low and high ranks. First take $D$ sufficiently large, then choose an interval containing the ranks $\ell\asymp m/\sqrt T$.

Consequently, for some fixed $L,c>0$,
$$
 c\le T^2\int_0^{L/T}F_m(y)\,dy\le 2L(2K+k)/A .
$$
This proves (5.25). For $k\ge2$ the argument never invokes the logarithmic divergence due to a single covering in (5.22).

#### 5.3.2 Trial states attaining the $A^{-1/2}$ scale for multiple charges

The following construction and error estimates are from [Exact commutators and upper bounds for shrinking axisymmetric textures](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md). Take $N=M-k$ and use the $J_3$ weight basis $|l\rangle$, counting from the highest weight. Occupy the orbitals
$$
 \varphi_l=\sqrt{t_l}|l,\downarrow\rangle
     -\sqrt{1-t_l}|l+k,\uparrow\rangle,\qquad
 \frac{t_l}{1-t_l}=(A/m)^k\frac{\binom m{l+k}}{\binom ml},
 \quad 0\le l\le m-k .
 \tag{5.26}
$$
Set $t_l$ equal to 1 below the indicated range and to 0 above it. Denote the occupied projection by $\Pi$. The orbital angular momentum raising and lowering operators give the exact identity
$$
 \sum_{i=1}^3\|[J_i,\Pi]\|_{\rm HS}^2
      = kM-k^2\sum_{l=-1}^{m-k}(t_l-t_{l+1})^2 .
$$
It follows that the exchange term in the Slater determinant energy is at most $kC_m/4$. The electron deficit density with respect to $d\sigma$ has mass $k$ and lies between 0 and $C_k M/A$ everywhere. Use the density bound for chord distances up to $\sqrt{A/m}$ and the total mass for larger distances. The direct electrostatic energy is then at most $C_k/\sqrt A$. Hence $\langle\mathcal V_{m,k}\rangle\le C_k/\sqrt A$.

For $k\ge2$, we have $t_l\le\min(1,(A/(l+1))^k)$, and summation gives $\langle K\rangle\le C_k A$. Taking $A=\tau^{-2/3}$ yields the upper bound in the second line of (5.9). Since both terms in (5.6) are nonnegative, every eigenstate of $K$ in the ground-state space satisfies $\langle\mathcal V_{m,k}\rangle\le C_k/\sqrt A$ and $\tau K\le C_k/\sqrt A$. Combining with (5.25) gives $K\asymp_k A$, and the term $\tau K$ then gives the energy lower bound. This proves the second lines of (5.9) and (5.10).

#### 5.3.3 Two cutoff scales for a single charge

Again take $A=\tau^{-2/3}$. If $\sqrt A\,e_{m,1}$ were bounded along a subsequence, an eigenstate of $K$ in the ground-state space would satisfy $\langle\mathcal V_{m,1}\rangle=O(1/\sqrt A)$ and $K=O(A)$, contradicting (5.11). This proves the divergence in the first line of (5.9).

For the upper bound, write $A'=A\Lambda^{-2/3}$. In both cases below, $A'\to\infty$ and $M/A'=T\Lambda^{2/3}\to\infty$. If $T\ge\sqrt A$, [Section 5 on truncated trial states](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md) gives $e_{m,1}\le C(\tau\log(1/\tau))^{1/3}$ directly, and here $\Lambda=1+\tfrac13\log(1/\tau)$. If $T<\sqrt A$, set $k=1$ in (5.26) and replace $A$ there by $A'$. We then have $1\ll A'\ll M$, and the same estimates on the exchange and direct terms as above give $\langle\mathcal V_{m,1}\rangle\le C/\sqrt{A'}$. Moreover,
$$
 \langle K\rangle=\sum_l t_l\le C A'(1+\log(M/A'))
 \le C' A'\Lambda.
$$
Since $\tau=A^{-3/2}$, we obtain $e_{m,1}\le C\Lambda^{1/3}/\sqrt A$. The inequality $\tau K\le e_{m,1}$ then gives the upper bound on the spin-flip number. If $K=O(A')$ along a subsequence, the bound $\langle\mathcal V_{m,1}\rangle\le C/\sqrt{A'}$ would again contradict (5.11), now with parameter $A'$. This proves Theorem 5.2.

### 5.4 Returning to fixed physical splitting

By (5.8) and (5.9), along every sequence satisfying (5.3),
$$
 -B_m^d(\tau)=2e_{m,1}(\tau)(1+o(1)),\qquad
 \frac{-B_m^d(\tau)}{\tau^{1/3}}\longrightarrow+\infty.
$$
Together with the upper bound, this gives (5.4). [Section 5 of the calculation for shrinking textures](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md) also gives the explicit bound
$$
 \limsup_{\substack{\tau\downarrow0\\ M\tau^{2/3}\to\infty}}
 \frac{-B_m^d(\tau)}{(\tau\log(1/\tau))^{1/3}}
 \le\frac{(3\pi)^{4/3}}{16}.
 \tag{5.27}
$$

The quantifiers in (5.3) are important. For each fixed $D>0$, there exist $a_D,t_D$ such that whenever $\tau^{-2/3}\ge a_D$ and $M\tau^{2/3}\ge t_D$,
$$
 B_m^d(\tau)\le -D\tau^{1/3}.
 \tag{5.28}
$$
Otherwise, taking both thresholds equal to an integer tending to infinity would yield a sequence violating (5.4). Set $D=1$, then fix $\tau$ at any sufficiently small positive value. The second threshold holds for all sufficiently large spheres, proving (5.2). The argument does not assume the existence of any infinite-volume limit. This proves Theorem 5.1.

#### 5.4.1 Uniform comparison with the spherical scale

Let $h=\tau M\sqrt{2m}/2$. At fixed $h$, the [variational formula at the spherical scale](#sec-4) gives
$$
 \sqrt{2m}\,B_m^d(\tau)\longrightarrow\Psi_2(h)-2\Psi_1(h).
$$
The right-hand side is positive for $0\le h\le1$ and strictly negative for $h\ge100$. We can now make the large-sphere conclusions uniform over the entire weak-splitting regime.

**Corollary.** There exist $\tau_*>0$ and $m_*$ such that for $m\ge m_*$,
$$
 \begin{array}{ll}
 B_m^d(\tau)>0, & 0\le\tau\le 2/(M\sqrt{2m}),\\[2pt]
 B_m^d(\tau)<0, & 200/(M\sqrt{2m})\le\tau\le\tau_* .
 \end{array}\tag{5.29}
$$
Indeed, first choose $\tau_*$ so that the first threshold in (5.28) always holds. If $T=M\tau^{2/3}\ge t_1$, negativity follows immediately. Otherwise $h=T^{3/2}\sqrt{m/(2M)}$ is uniformly bounded. The spherical variational limit is uniform on compact intervals of $h$, and the limit is bounded strictly away from zero on the negative side for $h\ge100$ and on the positive side for $0\le h\le1$. This proves both lines.

#### 5.4.2 Large splitting and at least two sign changes

When $\tau\ge C_m/2+1/\sqrt{2m}$, we have
$$
 B_m^d(\tau)\ge\frac1{\sqrt{2m}},\qquad
 \sqrt{2m}\, B_m^d(\tau)\longrightarrow1
 \tag{5.30}
$$
where $\tau$ may vary with $m$ in the limit subject only to the stated condition.

To prove this, take the electron-deficient side and first restrict to $K=0$. Apply the particle–hole transformation relative to the filled spin-up band. By [equation (2.5) of the projected density representation](../04-Charge-and-neutral-spectra/paper.md#sec-2), $\mathcal K$ is then the two-body Coulomb repulsion of $k$ holes with the same spin plus $kC_m/2$. More precisely, $D_x$ becomes the negative of the hole density. Integrating the same-particle term in the product of two densities gives $C_m/2$ per hole, and the remaining terms form the orthogonal compression of the chord-distance potential. Thus $\mathcal V_{m,1}=C_m/4$ for $k=1$, and $\mathcal V_{m,2}\ge C_m/2+1/\sqrt{2m}$ for $k=2$ because the chord distance on the unit sphere is at most 2. For states with $K\ge1$, the term $\tau K$ alone is at least $C_m/2+1/\sqrt{2m}$. Equation (5.8) yields the lower bound in (5.30).

For the upper bound, place one coherent-state hole at each of two opposite poles. The two orbitals are orthogonal. The exchange term is subtracted from the direct term and is nonnegative because the chord-distance kernel is positive definite. The direct term divided by $\sqrt{2/m}$ is the expected reciprocal chord distance between two independent points with respective probability densities $M[(1\pm x_3)/2]^m$ relative to $d\sigma$. This expectation tends to $1/2$. Indeed, on the product of two fixed disjoint polar caps the kernel is bounded, and the two distributions converge weakly to point masses at the respective poles. The contribution from either point lying outside its cap is $O(M e^{-cm})$, since this bounds the density there and the kernel integrates to 1 in that variable. Substitution into (5.8) completes the proof.

On every sufficiently large sphere, as $\tau$ increases from zero to 1, the sign is therefore positive, negative, and positive on three successive intervals. The ground-state energy in finite dimension is continuous and piecewise affine, so there are at least two distinct zeros. We have neither proved that there are exactly two zeros nor determined the exact upper critical splitting.

#### 5.4.3 Separation of a single charge from a larger complex

For every fixed integer $k\ge2$, equations (5.7) and (5.9) give, in the regime (5.3),
$$
 \begin{aligned}
 &\frac{E_m(M+dk,\tau)+E_m(M,\tau)
           -E_m(M+d(k-1),\tau)-E_m(M+d,\tau)}g\\
 &=e_{m,k}-e_{m,k-1}-e_{m,1}
 \ \sim\
 \begin{cases}
   -2e_{m,1},& k=2,\\
   -e_{m,1},& k\ge3 .
 \end{cases}
 \end{aligned}
$$
Thus, for each such $k$ and every sufficiently small fixed positive splitting, separating one unit of charge from $k$ units on sufficiently large spheres costs positive energy. This conclusion compares only the two distributions shown. It leaves open whether four charges favor splitting into two pairs and which charge number minimizes the energy per charge.

### 5.5 From the energy inequality to a spectral criterion

Inequality (5.2) compares three ground energies without assuming that any of them has a planar limit after subtraction. The bounds use the projected Coulomb interaction at zero thickness, without screening, disorder or Landau-level mixing. Equation (5.4) alone determines neither an asymptotic formula for the logarithmic factor nor a critical splitting to compare with [earlier numerical estimates](https://arxiv.org/pdf/cond-mat/9809267#page=8).

The [finite-size checks](../../supplementary/Quantum-Hall-ferromagnets/checks/bulk/README.md) cover 28 shrinking textures and 60 combinations of many-body states and angular separations. They check the commutators, electron deficit, direct energy, same-spin contractions and normalization of (5.24). The full-space lower bound follows from the incompatible estimates in (5.14).

To pass from the binding inequality to an isolated internal level, we must prove convergence at fixed $\tau$ and account for dissociation into both charged and neutral clusters.

<a name="sec-6"></a>

## 6. Bound states and dissociation on the infinite plane

The [weak-splitting bound on the sphere](#sec-5) controls the cost of separating a unit charge. In the plane a charged complex can also move as a whole without any change in energy. This freedom gives infinite degeneracy even to a bound state. We separate the simultaneous magnetic translations before testing whether the ground energy is an isolated eigenvalue of finite multiplicity.

The [early energy comparison for doubly charged complexes](https://arxiv.org/pdf/cond-mat/9704121#page=2) concerns the channel with two like charges. On the infinite plane a neutral spin wave can also escape. At sufficiently small positive splitting and net charge of magnitude two or three, this neutral channel sets the essential threshold well below the cost of separating the net charge.

### 6.1 The electron–hole Hamiltonian and its internal spectrum

We take as the vacuum the lowest Landau level with the spin-up component filled and the spin-down component empty. One spin flip adds a spin-down electron and a spin-up hole. Consider $a$ spin-down electrons and $b$ spin-up holes, where $a,b$ are arbitrary nonnegative integers. We impose fermionic antisymmetry within each species. We use the signed electric charge $q$ in units of $e>0$. It corresponds to $q=M-N=-dk$ on the sphere. With $n$ the total number of electrons and holes relative to the vacuum, we have

$$
 q=b-a,\qquad n=a+b .
$$

Keep $\tau>0$ fixed and measure energies in units of $g=e^2/(\epsilon\ell_B)$. A spin flip costs $\tau g$ in physical units. For physical position $\sqrt2\,\ell_B(\operatorname{Re}z,\operatorname{Im}z)$ and measure $d^2z/\pi$, the electron and hole projection kernels are

$$
 P_-(z,w)=\exp\big[-(|z|^2+|w|^2)/2+\bar z w\big],\qquad
 P_+(z,w)=\overline{P_-(z,w)} .
$$

Let

$$
 \mathcal H_{a,b}=\bigwedge^a\operatorname{Ran}P_-
                  \otimes\bigwedge^b\operatorname{Ran}P_+,\quad
 \Pi_{a,b}\text{ be the orthogonal projection onto this space}.
$$

For the first $a$ particles set $q_i=-1$, and for the last $b$ particles set $q_i=+1$. Define

$$
 \begin{aligned}
 V_{a,b}&=\Pi_{a,b}\left(\sum_{i<j}\frac{q_i q_j}{\sqrt2\,|z_i-z_j|}\right)\Pi_{a,b},
 &C_\infty&=\sqrt{\pi/2},\\
 H_{a,b}(\tau)&=\frac{C_\infty+\tau}{2}(a+b)I+V_{a,b},
 &u(a,b)&=\inf\sigma(V_{a,b}).
 \end{aligned}\tag{6.1}
$$

We define all compressions of the Coulomb interaction as quadratic forms. On the range of the relevant projection, we integrate the potential directly between the two wave functions. [Section 2 of the comparison with large spheres](../../supplementary/Quantum-Hall-ferromagnets/复核/从大球面到平面各扇区的谱底.md) proves that this form is bounded. The wave function need not vanish when oppositely charged particles coincide, so multiplication by the Coulomb potential alone need not preserve square integrability. The electron–hole transformation in Section 6.2 gives both the self-energies and the attraction between opposite charges directly from the original electron repulsion. Allowing all spin-flip numbers at fixed net charge gives

$$
 H_q(\tau)=\bigoplus_{b-a=q}H_{a,b}(\tau),\qquad
 \mathcal E_q(\tau)=\inf\sigma(H_q(\tau)).
 \tag{6.2}
$$

The space $\mathcal H_q$ is the fixed-charge subspace of the electron–hole Fock space relative to the planar filled band. It is the Hilbert direct sum over all finite spin-flip numbers. We set the vacuum energy to zero. The result concerns this vacuum representation. Here $\mathcal E_q$ denotes the planar spectral infimum in Coulomb units, distinct from the rescaled spherical excess energy $\mathcal E_{m,k}$.

For $q\ne0$, simultaneous magnetic translations give the decomposition

$$
 \mathcal H_q\simeq\mathcal G_q\otimes\mathcal H_q^{\rm int},\qquad
 H_q(\tau)\simeq I_{\mathcal G_q}\otimes H_q^{\rm int}(\tau),
 \tag{6.3}
$$

where $\mathcal G_q$ carries the irreducible representation of simultaneous magnetic translations. The second factor describes the internal motion of the charged complex. We construct this decomposition in Section 6.3.

**Theorem 6.1 (Internal binding on the plane).** There exists $\tau_0>0$ such that for $0<\tau<\tau_0$ and $|q|=1,2,3$,

$$
 \boxed{\displaystyle
 \sigma_{\rm ess}(H_q^{\rm int}(\tau))
     =[\,\mathcal E_q(\tau)+\tau,\infty).}
 \tag{6.4}
$$

Thus $\mathcal E_q(\tau)$ is an isolated eigenvalue of finite multiplicity of the internal operator. A positive gap separates it from the next higher point of the internal spectrum. Equation (6.4) specifies the distance to the essential spectrum and allows for discrete excitations in the intervening interval. Restoring the overall magnetic translations leaves the spectral gap unchanged and gives the ground state infinite multiplicity.

Let $D(Z)=\max_{i,j}|z_i-z_j|$, with value zero for a single particle. Every normalized ground state of the full Hamiltonian satisfies

$$
 \sum_{b-a=q}\int e^{c D(Z)}|\psi_{a,b}(Z)|^2
                  \prod_{i=1}^{a+b}\frac{d^2z_i}\pi\le C
 \tag{6.5}
$$

where $c>0,C<\infty$ may depend on $q,\tau$. The complex as a whole need not be localized near any fixed point.

**Theorem 6.2 (Dissociation criterion).** For all $\tau>0$, we have $\mathcal E_{-q}=\mathcal E_q$ and

$$
 \begin{array}{ll}
 \inf\sigma_{\rm ess}(H_1^{\rm int})=\mathcal E_1+\tau,\\
 \inf\sigma_{\rm ess}(H_2^{\rm int})=\min\{\mathcal E_2+\tau,\ 2\mathcal E_1\},\\
 \inf\sigma_{\rm ess}(H_3^{\rm int})=\min\{\mathcal E_3+\tau,\ \mathcal E_2+\mathcal E_1\}.
 \end{array}\tag{6.6}
$$

In particular, the bottom of the internal spectrum for a doubly charged complex is separated from the essential spectrum if and only if $\mathcal E_2<2\mathcal E_1$. For a triply charged complex the corresponding condition is $\mathcal E_3<\mathcal E_2+\mathcal E_1$. For sufficiently small positive $\tau$,

$$
 2\mathcal E_1-\mathcal E_2\gg\tau^{1/3},\qquad
 \mathcal E_1+\mathcal E_2-\mathcal E_3\gg\tau^{1/3}.
 \tag{6.7}
$$

Here $\gg$ means that the ratio tends to positive infinity as $\tau\downarrow0$. In the direct sum over spin-flip numbers, a charged ground state and a distant neutral spin wave can approach $\mathcal E_q+\tau$. The construction adds one spin flip to the original ground state and thus cannot describe decay within the same sector of fixed spin-flip number. For $q=2,3$ and $\tau\ge q C_\infty/4$, the bottom of the internal spectrum is $q(C_\infty+\tau)/2$ and is not an eigenvalue.

### 6.2 Convergence of spherical energies to the planar spectrum

#### 6.2.1 The electron–hole transformation and its constants

To fix the energy zero for the electron–hole Hamiltonian, use the [projected density formula on the sphere](../04-Charge-and-neutral-spectra/paper.md#sec-2). For $M=m+1$ and $N=M-q$ the affine subtraction is given by

$$
 \begin{gathered}
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\qquad
 \gamma_m=\sqrt{2/m},\\
 a_m(N)=\tfrac12(\gamma_m M^2-C_mM)
              +(\gamma_m M-C_m/2)(N-M).
 \end{gathered}
$$

Here $a_m$ is the reference energy and $a$ counts spin-down electrons. In the coherent-state notation above, with $d\mu=M\,d\sigma$ and $D_x=\mathrm d\Gamma(P_x\otimes I_2)-1$, the original Coulomb operator satisfies

$$
 \mathcal K=H_m(N)/g-a_m(N)
   =\frac12\iint\frac{D_xD_y}{\sqrt2\,d_m(x,y)}\,d\mu(x)d\mu(y),
 \qquad d_m(x,y)=\frac{\sqrt m}{2}|x-y| .
 \tag{6.8}
$$

Apply the particle–hole transformation to the filled spin-up component. In the weight basis set $h_j^\dagger=c_{j\uparrow}$ and $h_j=c_{j\uparrow}^\dagger$, retaining the original creation and annihilation operators for spin-down electrons. Then

$$
 \mathrm d\Gamma_\uparrow(P_x)=\operatorname{tr}(P_x)I-
                                  \mathrm d\Gamma_h(P_x^{\mathsf T}),\qquad
 D_x=\mathrm d\Gamma_\downarrow(P_x)-\mathrm d\Gamma_h(\overline{P_x}).
$$

On the space of $a$ electrons and $b$ holes, $S^z=M/2-(a+b)/2$. In the expansion of (6.8), terms involving distinct particles give the compressed two-body potential $V^{(m)}_{a,b}$ with the signs in (6.1) and distance $d_m$. Terms involving the same particle are all positive because $q_i^2=1$. The one-particle matrix $\iint P_x P_y/(\sqrt2\,d_m(x,y))\,d\mu(x)d\mu(y)$ commutes with all rotations. Computing its trace shows that it equals $C_m I$. Complex conjugation gives the same result for holes. This yields the exact identity

$$
 H_m(N)/g-\tau S^z-a_m(N)+\tau M/2
   =\frac{C_m+\tau}{2}(a+b)I+V^{(m)}_{a,b}.
 \tag{6.9}
$$

#### 6.2.2 Convergence of the bottom of the spectrum in each sector

Write $u_m(a,b)=\inf\sigma(V^{(m)}_{a,b})$. The [comparison between large spheres and the plane](../../supplementary/Quantum-Hall-ferromagnets/复核/从大球面到平面各扇区的谱底.md) shows that for each fixed pair $a,b$,

$$
 |u_m(a,b)-u(a,b)|\le C_{a+b}m^{-1/5}.
 \tag{6.10}
$$

The proof must allow some particles to be far from the others. One cannot assume at the outset that the entire wave function on the sphere fits into a single small coordinate chart. We outline the argument.

- Use the product projection $P$ for labeled particles and choose a constant $B$ larger than the norms of both compressed potentials. Extend the shifted operator to the full antisymmetric space as $P(V-B)P$. The bottom of its spectrum is the desired spectral infimum minus $B$. The Gaussian projection kernels make the Coulomb singularity integrable, and the extended kernel decays as a Gaussian. This extension allows direct comparison of localized vectors before projecting them back to the lowest Landau level.
- Localize each coordinate with a window of radius $R$. To preserve antisymmetry, take the root mean square of the windows obtained by permuting particles of the same species. The Gaussian bounds give a change of $O_{a+b}(R^{-2})$ in the average energy.
- Merge neighboring windows into blocks. Distinct blocks are at least $R$ apart, and distances within each block are $O_{a+b}(R)$. Transfer the blocks separately to widely separated locations in the other space. On the union of the blocks, apply the same one-particle coordinate and phase transformations to all particles of a given species. In local coordinates $z$, the spherical electron kernel contains the factor $(1+\bar z w/m)^m$. Together with the normalizations at both endpoints and the area element, this gives a relative error of $O_{a+b}(R^4/m)$ compared with the planar kernel. The interblock potential is $O_{a+b}(R^{-1})$. Comparing in both directions and taking $R=m^{1/5}$ gives (6.10).

Equations (6.9) and (6.10), together with the [full-space lower bound at each charge](../04-Charge-and-neutral-spectra/paper.md#sec-3), give

$$
 \frac{C_\infty}{2}(a+b)+u(a,b)\ge\frac{C_\infty}{4}|b-a|.
 \tag{6.11}
$$

Thus the interaction energy plus self-energy is nonnegative at zero splitting in neutral sectors. For $\tau>0$, the additional term $\tau(a+b)/2$ ensures that only finitely many sectors of the self-adjoint direct sum (6.2) contribute to any bounded energy window.

#### 6.2.3 Allowing all spin-flip numbers

The same nonnegativity bound holds for $\mathcal K$ on the sphere. Fix $\tau>0$ and $q$. Taking just $|q|$ particles of the same sign gives a trial energy bounded uniformly in $m$, since the potential has a uniform norm bound in each fixed sector. On both the sphere and the plane, we may therefore restrict the search for the lowest energy to $a+b\le n_0(q,\tau)$. The same cutoff works for all $\tau$ in a compact subinterval of $(0,\infty)$. Using $C_m=C_\infty+O(1/m)$ and applying (6.10) term by term gives

$$
 \boxed{\displaystyle
 \frac{E_m(M-q,\tau)}g-a_m(M-q)+\frac{\tau M}{2}
       =\mathcal E_q(\tau)+O_{q,\tau}(m^{-1/5}).}
 \tag{6.12}
$$

Here $E_m$ is the physical ground energy on the sphere. The error is uniform for $\tau$ in a compact subinterval of $(0,\infty)$, with no uniformity assumed at zero.

Interchanging electrons and holes and conjugating the wave function gives $\mathcal E_{-q}=\mathcal E_q$. Write $k=|q|$ and define

$$
 F_k(\tau)=\mathcal E_q(\tau)-k(C_\infty/4+\tau/2).
$$

By (6.11), (6.12) and the [finite-sphere energy decomposition (5.6)–(5.7) at fixed splitting](#sec-5),

$$
 F_k(\tau)=\lim_{m\to\infty}e_{m,k}(\tau)\ge0,\qquad F_0(\tau)=0 .
$$

Equations (5.9) and (5.10) bound the spherical energy correction $e_{m,k}$ and the optimal spin-flip number $K$, respectively, along every sequence with $\tau\downarrow0$ and $M\tau^{2/3}\to\infty$. Applying (5.9) along a suitable sequence gives the following bounds on the planar energy correction,

$$
 \begin{aligned}
 &F_1(\tau)/\tau^{1/3}\longrightarrow\infty,\qquad
 F_1(\tau)\le C(\tau\log(1/\tau))^{1/3},\\
 &c_k\tau^{1/3}\le F_k(\tau)\le C_k\tau^{1/3}
       \quad(k\ge2\text{ fixed}).
 \end{aligned}\tag{6.13}
$$

More precisely, given any $\tau_j\downarrow0$, choose each $m_j$ large enough that $M_j\tau_j^{2/3}\ge j$ and $|e_{m_j,k}(\tau_j)-F_k(\tau_j)|\le\tau_j^{1/3}/j$. Then apply the joint limit. This argument avoids interchanging two nonuniform limits. Since

$$
 2\mathcal E_1-\mathcal E_2=2 F_1-F_2,\qquad
 \mathcal E_1+\mathcal E_2-\mathcal E_3=F_1+F_2-F_3 ,
$$

we obtain (6.7).

### 6.3 Overall motion and internal dissociation

#### 6.3.1 Translational degrees of freedom and compactness

Factoring out simultaneous magnetic translations in charged systems is a standard method. See [Theorem 5.3 of Avron, Herbst, and Simon](https://math.caltech.edu/SimonPapers/90.pdf#page=16) and the [treatment of two-dimensional electron–hole complexes](https://arxiv.org/pdf/cond-mat/0001312#page=2). For the projected space, the [proof of internal compactness](../../supplementary/Quantum-Hall-ferromagnets/复核/整体磁平移与内部紧性.md) gives an explicit unitary transformation.

For a single charge $s=\pm1$, map the coherent vector $P_s(\cdot,z)$ into $L^2(\mathbb R)$ by sending it to $W_s(z)g_0$, where

$$
 (W_s(x+iy)f)(t)=e^{2isy(t+x/2)}f(t+x),
 \qquad g_0(t)=(2/\pi)^{1/4}e^{-t^2}.
$$

The inner products agree, and the vectors span dense subspaces on both sides. In the product space, replace $t_1,\dots,t_n$ by

$$
 t=\frac{\sum_i q_i t_i}{q},\qquad t_j-t_1\quad(2\le j\le n).
$$

Simultaneous translations act only on $t$, precisely as $W_q$, an irreducible projective unitary representation of the group of planar translations. The antisymmetrizer for particles of the same species commutes with simultaneous translations and hence acts only on the second factor. All sectors at fixed $q$ share the same first factor, proving (6.3).

Compressing $\mathbf1_{\{D\le R\}}$ to $\mathcal H_{a,b}$ gives $I\otimes C_R$. Use the coherent-state resolution of the identity and change coordinates to an overall translation and the displacements relative to the first particle. Integration over the overall translation amounts to taking the partial trace over $\mathcal G_q$ and multiplying the resulting internal operator by $1/|q|$. The displacements range over a bounded region. Antisymmetrization gives two Gram determinants, yielding

$$
 0\le C_R\uparrow I\quad\text{strongly},\qquad
 \operatorname{Tr}C_R\le\frac{R^{2(n-1)}}{|q|a!b!}.
 \tag{6.14}
$$

Thus a cutoff to bounded relative diameter defines a compact operator on the internal space. The bound is even summable over all sectors at fixed net charge.

#### 6.3.2 Essential spectrum of each charged sector

Write $\Sigma_{a,b}=\sigma(H_{a,b}(\tau))$. For $q\ne0$, let $h_{a,b}$ be the internal sector operator in (6.3), including the constant term in (6.1). The [proof of the dissociation threshold formula](../../supplementary/Quantum-Hall-ferromagnets/复核/平面投影相互作用的解离阈值.md) identifies the entire essential spectrum as the union

$$
 \boxed{\displaystyle
 \sigma_{\rm ess}(h_{a,b})=
    \bigcup_{\substack{a_1+a_2=a,\ b_1+b_2=b\\a_i+b_i>0}}
     \left(\Sigma_{a_1,b_1}+\Sigma_{a_2,b_2}\right).}
 \tag{6.15}
$$

The sum of two sets consists of all pairwise sums of their elements. Either part may be any nonempty group of particles, including a neutral cluster. The constant term is additive in the particle numbers, so it suffices to prove (6.15) for the interaction alone. In a one-particle sector the right-hand side is empty.

By (6.14), points of the internal essential spectrum correspond to sequences of approximate eigenvectors in the full space for which the probability of finding the relative diameter below any fixed bound tends to zero. Translating the entire state to infinity does not meet this condition. When the diameter is large, divide the particles into two clusters according to their distances, preserving fermionic antisymmetry within each cluster. Let $\chi$ be the corresponding smooth partition function, with the two clusters at least $R$ apart. Multiplication can take a vector out of the lowest Landau level, so we use $P\chi P$ to map it into the two-cluster space. By the Gaussian kernel bounds and local integrability of the Coulomb potential, the errors in the approximate eigenvalue equation from the projection commutator and the intercluster potential are both $O_n(R^{-1})$. No such sequence can exist at an energy separated from the spectral sums for all bipartitions.

Conversely, given approximate eigenstates for two clusters, apply a common magnetic translation to move one cluster far away, then antisymmetrize over all particles of each species. Different groupings become orthogonal in the limit, so the norm after antisymmetrization is bounded away from zero. The intercluster interaction tends to zero, and the relative diameter escapes every bounded set. This proves the reverse inclusion in (6.15). The translation construction itself also works at zero total charge. Thus spectral sums for more than two clusters are already included in the union over bipartitions.

### 6.4 Comparison of all dissociation channels

#### 6.4.1 Minimum cost of a nonempty neutral cluster

By (6.11), a system with $j\ge1$ electrons and the same number of holes has total energy at least $j\tau$. For $j=1$,

$$
 \Sigma_{1,1}=[\tau,\tau+C_\infty] .
 \tag{6.16}
$$

The [calculation for a neutral electron–hole pair on the plane](../../supplementary/Quantum-Hall-ferromagnets/复核/平面中性电子空穴对的连续谱.md) gives a direct proof. With lengths measured in magnetic lengths, compressing a plane wave to the one-particle space gives the Gaussian form factor $e^{-|p|^2/4}$ times a displacement operator. The phases of the two charges cancel, giving an ordinary representation of two-dimensional translations. Its joint spectral support is the entire plane. The magnitude of the Coulomb attraction corresponds to the function

$$
 v(t)=\int_{\mathbb R^2} e^{ip\cdot t}e^{-|p|^2/2}\frac{d^2p}{2\pi |p|},
 \qquad v(0)=C_\infty,\quad v(t)\to0\quad (|t|\to\infty).
$$

This function is nonnegative and bounded above by $C_\infty$, giving (6.16). No normalized planar eigenvector attains the bottom of the neutral-pair spectrum, but it can be approached arbitrarily closely.

#### 6.4.2 Minimization at fixed total charge

By (6.11), only finitely many pairs $(a,b)$ occur in any bounded spectral window. Hence the internal essential spectrum at fixed net charge is the union of (6.15) over the sectors, with no additional limit points from diverging particle numbers. For $q\ne0$, take the infimum on both sides of (6.15) and then minimize over all $b-a=q$. If one cluster is neutral, the vacuum must be excluded, so its minimum cost is exactly $\tau$ by (6.16). If both clusters are charged, their spin-flip numbers can be optimized independently. Thus

$$
 \boxed{\displaystyle
 \inf\sigma_{\rm ess}(H_q^{\rm int})=
 \min\left\{\mathcal E_q+\tau,\
      \inf_{j\in\mathbb Z\setminus\{0,q\}}
                 (\mathcal E_j+\mathcal E_{q-j})\right\}.}
 \tag{6.17}
$$

By (6.11), the sum in the second term on the right grows as $|j|\to\infty$, so this infimum is also attained.

Write $c=C_\infty$. Combining (6.11) with the upper bound obtained by separating $j$ like-charged particles arbitrarily far from one another gives

$$
 |j|(c/4+\tau/2)\le\mathcal E_j\le |j|(c+\tau)/2 .
 \tag{6.18}
$$

We now restrict attention to $q=1,2,3$. If the clusters have opposite charges, we can order them so their charges are $-l,q+l$ with $l\ge1$.

- For $q=1$, the sum of their energies is at least $3(c/4+\tau/2)>\mathcal E_1+\tau$.
- For $q=2$, the sum is at least $4(c/4+\tau/2)\ge\mathcal E_2+\tau$.
- For $q=3$ and $l=1$, the bound $\mathcal E_4\ge c+2\tau\ge\mathcal E_2+\tau$ puts the sum $\mathcal E_1+\mathcal E_4$ above the like-charge threshold $\mathcal E_1+\mathcal E_2$. For $l\ge2$, the sum is at least $7(c/4+\tau/2)>\mathcal E_3+\tau$.

It remains to compare the like-charge bipartitions with the neutral channel, which proves (6.6). Together with (6.7), this shows that for sufficiently small $\tau>0$, the lower edge of the essential spectrum is $\mathcal E_q+\tau$ for all three values of the net charge. The bottom of the spectrum of a self-adjoint operator belongs to its spectrum. Here it lies strictly below the essential spectrum and is therefore an isolated eigenvalue of finite multiplicity.

#### 6.4.3 The half-line above the neutral threshold

For any $q\ne0$, choose a sector whose spectral infimum equals the lowest energy and add $j$ neutral electron–hole pairs. The translation construction in (6.15) and the spectrum (6.16) give, for every integer $j\ge1$,

$$
 [\mathcal E_q+j\tau,\ \mathcal E_q+j(\tau+c)]
       \ \subset\ \sigma_{\rm ess}(H_q^{\rm int}).
 \tag{6.19}
$$

There is no need to assume that the original spectral infimum is an eigenvalue. At fixed net charge, the bottom of the spectrum is the spectral infimum of some finite-particle sector and belongs to the spectrum of that sector. Each added neutral pair leaves the total charge unchanged, so the reverse inclusion in (6.15) applies repeatedly. When $\tau\le c$, adjacent intervals overlap, and the internal essential spectrum contains the entire half-line $[\mathcal E_q+\tau,\infty)$. Together with Section 6.4.2, this proves (6.4).

#### 6.4.4 Absence of a ground-state eigenvector at large Zeeman splitting

Let $q=k\ge2$. In the fully polarized sector $a=0,b=k$, the potential between any two holes is strictly positive. Moving the holes arbitrarily far apart makes the potential energy tend to zero. The bottom of the spectrum in this sector is therefore $k(c+\tau)/2$, but no eigenvector attains it. By (6.11), the energy in any sector with $a\ge1$ is at least

$$
 kc/4+\tau(k+2)/2.
$$

When $\tau>kc/4$, this bound strictly exceeds the spectral infimum of the fully polarized sector. No other sector attains that infimum at equality either. Indeed, for each fixed $a$ we have $(2a+k)c/2+u(a,a+k)-kc/4>0$. If the left-hand side vanished, then for all $\tau>0$ we would have $F_k(\tau)\le a\tau$, contradicting the small-splitting lower bound in (6.13). Hence the full charge sector has no ground-state eigenvector in this regime. For negative charge, conjugate the wave function and interchange the species. This proves Theorem 6.2.

We also obtain a structural result on the critical splittings. For $k=2,3$, the set of parameters in $(0,\infty)$ for which the bottom of the internal spectrum lies strictly below the essential spectrum is a finite union of open intervals, one of which has left endpoint zero. Indeed, on each compact interval $[\tau_1,\tau_2]\subset(0,\infty)$, (6.11) gives a common finite cutoff on the number of spin flips. Each $\mathcal E_j(\tau)$ is the minimum of finitely many affine functions, so the strict inequalities arising from (6.6) define only finitely many intervals. The behavior near zero and at sufficiently large splittings has already been established. This argument allows for several transitions at intermediate splittings.

### 6.5 Exponential decay in the relative distances

By Section 6.4, the internal ground eigenspace is finite-dimensional for weak positive splitting. [Exponential localization of internal bound states](../../supplementary/Quantum-Hall-ferromagnets/复核/内禀束缚态的指数局域性.md) uses this fact to deduce (6.5). The proof addresses two difficulties.

First, multiplication by $e^{tD}$ generally takes a state out of the lowest Landau level. We therefore extend the operator to the full antisymmetric space by assigning to the orthogonal complement a constant separated from the eigenvalue of interest. The projected Coulomb term has a Gaussian-decaying integral kernel. Conjugation by $e^{t\min(D,s)}$ changes the operator by only $O_n(t)$ in norm, uniformly in the cutoff $s$. Integrating the resolvent around a small circle enclosing the eigenvalue then bounds the corresponding weighted spectral projection.

Second, the full eigenspace is infinite-dimensional. Nevertheless, by (6.3) and (6.14), the compression of $\mathbf1_{\{D\le R\}}$ to the eigenspace is the identity on the overall translation factor tensored with a finite-dimensional compression that tends to the identity matrix. For sufficiently large $R$ this compression is invertible. Thus every normalized eigenstate is the spectral projection of a vector of bounded norm supported on $D\le R$. Applying the preceding weighted bound and removing the cutoff $s$ gives (6.5). Since only finitely many sectors contribute, the constants can be chosen uniformly. This proves Theorem 6.1.

### 6.6 Sector thresholds and spin-flip transitions

The neutral threshold concerns the direct sum over all sectors of fixed net charge. The threshold at fixed spin-flip number can be higher, and crossings between different spin-flip sectors need not close the gap to the essential spectrum.

The [finite calculations and reproduction scripts](../../supplementary/Quantum-Hall-ferromagnets/checks/plane/README.md) check every matrix element of the electron–hole transformation in 86 sectors on small spheres. They also compare planar matrix elements, spherical limits and the bottom of the neutral-pair spectrum. Formula (6.15) follows independently from the localization argument. The weak-splitting criterion gives no numerical critical value, and the exponential decay estimate need not be uniform at $\tau=0$.

Let $q=1,2,3$ and take $\tau>0$ sufficiently small. Among the sectors attaining $\mathcal E_q$, choose one with the smallest $a$. The lower edge of its internal essential spectrum lies strictly above $\mathcal E_q+\tau$, with the possibility that the essential spectrum is empty. By (6.7) and (6.18), the cost of splitting into two charged clusters strictly exceeds this value. Separating off a nonempty neutral cluster costs at least $\tau$. The remaining charged cluster has fewer spin-down electrons, so the bottom of its spectrum is strictly above $\mathcal E_q$. At fixed $a,b$ there are only finitely many bipartitions, and (6.15) gives the strict inequality.

For each fixed $q\ge1$, the optimal spin-flip number $a$ tends to infinity as $\tau\downarrow0$. The fixed-$a$ argument of Section 6.4.4 applies also to $q=1$, since $F_1(\tau)\le a\tau$ would contradict the single-charge lower bound. The positive lower bound at each fixed $a$, together with $F_q(\tau)\to0$, rules out bounded $a$. On the other hand, only finitely many sectors are needed on any compact interval bounded away from zero, and $F_q$ is the lower envelope of affine functions with nonnegative integer slopes. Thus infinitely many crossings at which the optimal spin-flip number changes must accumulate at zero. For $q=1,2,3$, all such crossings sufficiently close to zero occur within the isolated ground eigenspace. They do not require the essential spectrum to reach the ground-state energy. For negative net charge, it suffices to interchange the two species.

<a name="sec-7"></a>

## 7. Conclusions

Integer electron counts constrain the spin texture on two scales. On the full sphere they force the field to carry the entire net charge, yielding the electrostatic variational problem and the single-charge magnetization curve. On shrinking caps the count bounds, combined with the long tail of a degree-one field, exclude a single charge with both the low energy and the spin-flip count attainable by higher-degree textures. Two like charges therefore bind at sufficiently small fixed positive splitting. If the splitting decreases with the radius so that $0\le h\le1$, they instead favor separate spheres.

On the infinite plane the binding criterion compares the ground energy with every dissociation threshold after removal of overall magnetic translations. For $|q|=1,2,3$ and sufficiently small $\tau>0$, a neutral spin wave puts the essential threshold at $\mathcal E_q+\tau$ in units of $g$, with exponential localization of the ground states in relative distances. This threshold refers to the direct sum over spin-flip numbers. It permits lower discrete excitations and can differ from the threshold in a single sector. The comparison for charge three leaves the energy per charge of a pair versus a triple undetermined, as well as the stability of charge four against separation into two pairs.
