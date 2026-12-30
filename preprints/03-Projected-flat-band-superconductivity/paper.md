# Many-body gaps and finite-flux response in two projected flat-band superconductors

**Abstract.** We study two attractive Hubbard models projected onto a dispersionless band on an $L\times L$ torus. One uses a topological checkerboard band and the other has tunable quantum geometry with fixed $\xi\ne0$. For all sufficiently large $L$ and every even electron number $2k$ with $1\le k<L^2$, the zero-flux many-body gap equals the single-pair gap exactly. Pseudospin raising from the four shortest nonzero pair momenta generates the entire first excited space. Writing $g$ for the attraction strength and $ga$ for the quadratic coefficient of the pair dispersion, we find a gap of $4\pi^2ga/L^2+O(gL^{-4})$. In fixed windows of $L^2E/g$ with upper endpoints outside the limiting spectrum, the levels converge uniformly in filling to sums of $4\pi^2a|n|^2$ with Bose multiplicities. A discrete gradient estimate rules out concentration near pair collisions. For the sum of squared projected spin-density differences, comparison of paths with different winding numbers bounds the energy cost of every electronic twist $\theta$ above and below by constant multiples of $g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2$, where $\nu=k/L^2$. On odd checkerboard tori the directly projected four-fermion interaction has lower energy at $\theta=\pi$ than at zero.

<a name="sec-1"></a>

## 1. Introduction

In a dispersionless band, the energy of an electron pair can depend on its total momentum even though the energy of either electron alone is constant. The interaction retains the momentum dependence of the Bloch orbitals through the band projector. For an attractive interaction with an exact pairing symmetry, the dispersion of one pair gives a branch of neutral excitations at every partial filling. A central spectral question is whether the bottom of that branch is the first excitation of the entire system. States involving several pairs could have lower energy or add to the degeneracy of the first level.

We consider two square-lattice models with two orbitals per cell and time-reversed spin bands. Model I retains the lower-band projector of a topological checkerboard model and discards its residual dispersion. Model II has an exactly flat band with a tunable geometric parameter $\xi$, held fixed and nonzero. On an $L\times L$ torus each spin has $M=L^2$ lower-band states. We fix $k$ electrons of each spin, write $\nu=k/M$, and take $1\le k<M$. The Hamiltonian $H$ is $g/2$ times the sum of the squares of the local differences between the two projected spin densities, with $g=|U|$. At zero flux this differs from the directly projected on-site attraction by the constant $gk/2$.

For both models, the first positive energy above the unique zero-flux ground state is exactly the single-pair gap for every sufficiently large finite torus. The size threshold is independent of $k$. The four states at pair momenta $\pm(2\pi/L)e_j$, $j=1,2$, generate the whole first excited space under the pseudospin raising operator. This remains true if only the total electron number $2k$ is fixed. In units of $g$ the gap is $4\pi^2a/L^2+16\pi^4b/L^4+O(L^{-6})$, where $a$ and $b$ are the quadratic and quartic coefficients of the pair dispersion along a lattice axis. In primitive-cell coordinates, $4\pi^2a$ is approximately $1.69372343$ in model I and equals $\pi^2\xi^2/4$ in model II.

The exact pair branch obtained from the pairing matrix of Herzog-Arbeitman et al. supplies an upper bound on the many-body gap. To compare it with all other states, we use the total pseudospin $M/2-r$. The local density differences control hopping between distant projected orbitals by successive unitary reflections along a path of nonzero overlaps. At zero flux this gives a lower bound $cgr/L^2$ throughout the sector of pseudospin deficit $r$. Thus only a bounded number of sectors can contribute below any fixed cutoff in $L^2E/g$, even when $k$ grows with the area.

At fixed $r$ we construct multipair states from long-wavelength single-pair modes. Antisymmetrizing the two spin species separately makes the pair momenta enter as an unordered multiset. To prove completeness, we bound the weight of configurations in which two occupied orbitals approach one another on the scale of the torus. Away from these configurations the low-energy matrices reduce, up to a controlled error, to symmetric functions of position with small discrete gradients. This yields the limiting energies $4\pi^2a\sum_{i=1}^r|n_i|^2$ with $n_i\in\mathbb Z^2\setminus\{0\}$ and $0\le r\le\min(k,M-k)$. In particular, the limiting minimum at $r=2$ is twice that at $r=1$. The resulting separation, together with exact pseudospin symmetry, gives equality of the finite-size gaps.

The same comparison of hopping operators also controls the response to a flux through the torus. Both spins acquire the same phase $e^{i\theta}$ on winding once around the first direction. Comparing two paths whose winding numbers differ by one detects the pair phase $e^{2i\theta}$ in an arbitrary many-body state. The minimum energy of $H$ is comparable to $g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2$ throughout the electronic flux period. This bound allows the state to readjust at each angle, a question left open by the curvature at zero twist. In applying it to the four-fermion interaction one must track the diagonal of the twisted projector. In model I at odd $L$, an exponentially small change of orbital weights shifts the energy at a half flux quantum.

<a name="sec-2"></a>

## 2. Band projectors and the two projected interactions

The [two models](../../supplementary/Flat-band-superconductivity/选题.md) differ in their Bloch orbitals. Once we flatten the lower band, the projector onto these orbitals contains all the single-particle information needed to compute the interaction. Two features of its kernel enter the many-body argument. Off-diagonal entries connect projected orbitals in different cells and determine the phases accumulated along a path. Diagonal entries fix the one-body term generated when the square of a projected density is expanded.

We first work in a gauge with the twist distributed uniformly over the torus. This makes the orbital weights and the effect of winding explicit, including an even–odd effect for the checkerboard lattice.

### 2.1 Bloch Hamiltonians and periodic embedding

We use the periodic embedding of [Gao, Han, and Khalaf, Appendix B, Eqs. (B1)–(B6)](https://arxiv.org/pdf/2506.18969v4#page=10). We Fourier transform in the integer unit-cell coordinate $R$, using the same phase for both orbitals $a=A,B$ in the Bloch basis, namely $e^{iq\cdot R}$. Below, $P(q)$ denotes the spin-up lower-band projector. The spin-down projector is $\overline{P(-q)}$, where the bar denotes entrywise complex conjugation.

#### Model I. Checkerboard band

Let $h_{\rm I}(q)=B_0(q)I+\boldsymbol B(q)\cdot\boldsymbol\sigma$, where $\boldsymbol\sigma$ acts on the orbital index. We use the checkerboard parameters $t_1=1,\ t_2=1/\sqrt2,\ t_5=(1-\sqrt2)/4$. Write
$$
\begin{aligned}
 W(q)&=B_x+iB_y
 =-e^{i\pi/4}(1+e^{i(q_1+q_2)})
   -e^{-i\pi/4}(e^{iq_1}+e^{iq_2}),\\
 B_z(q)&=\sqrt2(\cos q_1-\cos q_2),\\
 B_0(q)&=-2t_5(\cos 2q_1+\cos 2q_2).
\end{aligned}
$$
The identity $|W|^2=4(1+\cos q_1\cos q_2)$ gives
$$
 D^2=|\boldsymbol B|^2=4+2\cos^2 q_1+2\cos^2 q_2
     =6+\cos 2q_1+\cos 2q_2,\qquad
 P(q)=\frac12\begin{pmatrix}
 1-B_z/D & -\overline W/D\\
 -W/D & 1+B_z/D
 \end{pmatrix}.
 \tag{2.1}
$$
For real momenta we take the positive root for $D$. The term $B_0$ shifts both energy levels at a given momentum equally and leaves the projector unchanged. Here we retain the projector in (2.1) and discard the entire lower-band dispersion $B_0-D$.

This band comes from the [topological narrow-band model of Hofmann, Berg, and Chowdhury, Eqs. (1)–(3)](https://arxiv.org/pdf/1912.08848#page=2), whose square-lattice flux model goes back to [Neupert et al.](https://arxiv.org/abs/1012.4723). To recover the expressions above from [Eqs. (8)–(10) of the Supplemental Material of Hofmann, Berg, and Chowdhury](https://arxiv.org/pdf/1912.08848#page=8), set $q_1=k_x-k_y,\ q_2=k_x+k_y$ and multiply the $BA$ entry by $e^{iq_2}$. This shifts the unit-cell label of the $B$ orbital by one cell. The original narrow-band model retains a nonzero bandwidth at these parameters.

#### Model II. Tunable quantum geometry

For fixed real $\xi\ne0$, let $\alpha(q)=\xi(\cos q_1+\cos q_2)$. Setting $t=1,\ \mu=0$ in (B2) gives
$$
 h_{\rm II}(q)=-\sigma_x\sin\alpha-\sigma_y\cos\alpha,\qquad
 P(q)=\frac12\begin{pmatrix}
 1 & -i e^{i\alpha}\\
 i e^{-i\alpha} & 1
 \end{pmatrix}.
 \tag{2.2}
$$
This is exactly the spin-up block of [Hofmann, Berg, and Chowdhury’s model with a tunable quantum metric, Eq. (1)](https://arxiv.org/pdf/2204.02994#page=2). Their parameter $\zeta$ corresponds to our $\xi$, and we set the lattice constant to one. They attribute the model to [earlier work by Hofmann, Chowdhury, Kivelson, and Berg](https://arxiv.org/abs/2105.09322). We study only the projected interaction in (B3), with no additional nearest-neighbor coupling.

### 2.2 Electronic twists and matrix elements of the projector

Set $M=L^2$ and $\Gamma_L=(2\pi/L)(\mathbb Z/L\mathbb Z)^2$. For a twist in the first direction, the prescription following (B5) evaluates the Bloch functions for both spins at $q+\mathbf A$, where $\mathbf A=\theta e_1/L$. In the position representation this gives
$$
 \begin{aligned}
 P^\uparrow_\theta((R,a),(R+d,b))
 &=\frac1M\sum_{q\in\Gamma_L}e^{-iq\cdot d}P_{ab}(q+\mathbf A),\\
 P^\downarrow_\theta&=\overline{P^\uparrow_{-\theta}}.
 \end{aligned}
 \tag{2.3}
$$
The second identity follows by changing the summation variable $q\mapsto-q$. The electronic twists have the same sign for both spins. Only after complex conjugation of the spin-down space do the two projectors being compared carry twists $\theta$ and $-\theta$, respectively. We abbreviate $P_\theta=P^\uparrow_\theta$.

Define the infinite-lattice Fourier coefficients and the Brillouin-zone average by
$$
 K_{ab}(d)=\langle e^{-iq\cdot d}P_{ab}(q)\rangle,\qquad
 \langle f\rangle=\int_{[0,2\pi]^2} f(q)\,\frac{d^2q}{(2\pi)^2}.
$$
Equation (2.1) is analytic in the complex strip $|\operatorname{Im}q_j|\le\rho$ provided $2\cosh(2\rho)<6$, which ensures $\operatorname{Re}D^2>0$. We extend $\overline W$ analytically using the coefficients and exponents of the trigonometric polynomial obtained by conjugating on the real axis. Equation (2.2) is entire. Both projectors are bounded on any fixed closed strip of the indicated width. Shift the integration contour in each coordinate by $-i\rho\,\operatorname{sgn}d_j$. Periodicity cancels the integrals along the sides, giving
$$
 |K_{ab}(d)|\le C e^{-\rho |d|_1}.
 \tag{2.4}
$$
This argument uses only the projector and requires no globally smooth choice of normalized Bloch eigenvector.

Substituting the absolutely convergent Fourier series into (2.3) gives, for any integer lift $d$,
$$
 P_\theta((R,a),(R+d,b))
 =e^{i\theta d_1/L}\sum_{n\in\mathbb Z^2} e^{in_1\theta}K_{ab}(d+Ln).
 \tag{2.5}
$$
Choosing $|d_j|\le L/2$ gives uniform exponential decay in the torus distance. Indeed, in each coordinate the sum of exponentials is bounded by a constant times the exponential corresponding to the shortest distance. For any fixed $r$ and $|d|_1\le r$, the sum of the absolute values of the terms with $n\ne0$ is at most $C_r e^{-\rho L}$. The same bound holds after inserting a factor of $|n_1|$ or $n_1^2$. In particular, for $x=(R,a),\ y=(R+d,b)$,
$$
 |P_\theta(x,y)-e^{2i\theta d_1/L}P_{-\theta}(x,y)|
 \le C_r e^{-\rho L}|\sin\theta|.
 \tag{2.6}
$$
Here we used $|\sin(n_1\theta)|\le |n_1||\sin\theta|$. This factor makes the error vanish exactly at $\theta\in\pi\mathbb Z$.

#### Norms of the projected orbitals

Write $p_x(\theta)=\|P_\theta|x\rangle\|^2=P_\theta(x,x)$. The diagonal entries in (2.1) and (2.2) are invariant under $q\mapsto-q$, so $p_x(\theta)=p_x(-\theta)$ and the two spins give the same value. In model II, $p_x=1/2$ identically. In model I, write
$$
 p_{(R,A)}=\tfrac12+\delta_L(\theta),\qquad
 p_{(R,B)}=\tfrac12-\delta_L(\theta),\qquad
 \delta_L(\theta)=-\frac1{\sqrt2 M}\sum_{q\in\Gamma_L}
 \frac{\cos(q_1+\theta/L)-\cos q_2}{D(q+\mathbf A)}.
 \tag{2.7}
$$
At zero twist, exchanging the momentum coordinates reverses the sign of the summand, so $\delta_L(0)=0$. Similarly, $K_{aa}(0)=1/2$. For even $L$, the grid is invariant under simultaneous translation by $(\pi,\pi)$, which reverses the sign of the numerator and leaves the denominator unchanged. Thus for every $\theta$ we have $\delta_L(\theta)=0$.

For arbitrary $L$, take the even part of the diagonal entry in (2.5), subtract its value at $\theta=0$, and use $|1-\cos(n_1\theta)|\le 2n_1^2\sin^2(\theta/2)$ to obtain
$$
 |\delta_L(\theta)|\le C e^{-\rho L}\sin^2(\theta/2).
 \tag{2.8}
$$
For the path estimates, (2.8) ensures $1/4\le p_x\le3/4$ for all sufficiently large $L$. A separate sign calculation below shows that for odd $L\ge3$ the deviation is nonzero at every $\theta\notin2\pi\mathbb Z$.

### 2.3 Short edges and winding phases

Let $v_x^\theta=P_\theta|x\rangle/\sqrt{p_x(\theta)}$. By idempotence of the projector,
$$
 g_\theta(x,y)=\langle v_x^\theta,v_y^\theta\rangle
 =\frac{P_\theta(x,y)}{\sqrt{p_x(\theta)p_y(\theta)}}.
$$
We retain only three types of undirected edges connecting $(R,B)$ and $(R+d,A)$, together with their translates. Their displacements are $d_0,\ d_1=d_0+e_1,\ d_2=d_0+e_2$. Below, $d_j$ denotes the displacement of type $j$, and $(d)_1$ denotes the first component of a vector $d$.

**In model I, take $d_0=0$.** The function $1/D$ has period $\pi$ in each coordinate separately, so a Fourier coefficient can be nonzero only if both components of its index are even. The four monomials of $-W$ in (2.1) have distinct parity patterns. Hence
$$
 K_{BA}(0)=\tfrac12 e^{i\pi/4}\langle D^{-1}\rangle,\qquad
 K_{BA}(e_1)=K_{BA}(e_2)=\tfrac12 e^{-i\pi/4}\langle D^{-1}\rangle.
$$
On the infinite lattice all three normalized overlaps have magnitude $\langle D^{-1}\rangle$, which lies between $1/\sqrt8$ and $1/2$.

**In model II with $\xi=1$, again take $d_0=0$.** For general fixed $\xi\ne0$, choose an integer $m\ge0$ satisfying $4(m+1)>\xi^2$ and put $d_0=(m,m)$. Expanding the two exponential factors gives, for $u,v\ge0$,
$$
 K_{BA}((u,v))=\frac i2(-i)^{u+v}J_u(\xi)J_v(\xi),\qquad
 J_n(\xi)=\sum_{j=0}^{\infty}
 \frac{(-1)^j(\xi/2)^{n+2j}}{j!(n+j)!}.
$$
For $n=m,m+1$, the ratio of the absolute values of successive terms is $\xi^2/[4(j+1)(n+j+1)]<1$, so the alternating series has a nonzero sum. Since $e^{-i\xi\cos q_1}$ has constant modulus one, Parseval's identity and these two nonzero coefficients imply $|J_m|,|J_{m+1}|<1$. Thus the magnitudes $|J_m|^2,\ |J_mJ_{m+1}|,\ |J_mJ_{m+1}|$ of the three normalized overlaps all lie strictly between zero and one. This choice accommodates accidental zeros of lower-order Bessel functions. If $\xi=0$, no edges connect different cells, and connectivity indeed fails.

Only finitely many displacements occur here. By (2.5) and (2.8), the overlap modulus on each selected edge converges to $2|K_{BA}|$ uniformly in $\theta$. Thus there is a model-dependent $c>0$ such that $c\le |g_\theta|\le1-c$ on all three edge types for every angle and sufficiently large $L$. This constant and the size threshold may depend on $\xi$ in model II. Equation (2.3) gives the same bounds for spin down.

**Paths.** On the infinite lattice, following $d_j$ and then $-d_0$ takes us from $B_R$ to $B_{R+e_j}$. Following $-d_0$ and then $d_j$ takes us from $A_R$ to $A_{R+e_j}$. Reversing these paths generates the negative unit translations. To switch orbitals within a cell, take a $d_0$ edge and then return to the original cell in at most $2|d_0|_1$ additional steps. This proves connectivity and specifies a fixed route in each coordinate direction.

Given two points on the torus, choose a centered integer representative $\Delta$ of the displacement from the initial to the final point, breaking ties consistently to the same side. On the infinite lattice, move first in the second coordinate and then in the first, switching orbitals at the end if necessary. This procedure realizes either displacement $\Delta$ or $\Delta+Le_1$. Projecting back to the torus gives two paths of length at most $CL$ each. For fixed initial and final orbital types and fixed $\Delta$, changing the initial cell simply translates the entire path. Thus, counting both paths for all ordered pairs of points, each vertex is visited at most $CML$ times, including repeated visits.

**Path phases.** For each oriented edge $x\to y$ with displacement $d$ on the infinite lattice, define
$$
 z_\theta(x,y)=
 \frac{g_\theta(x,y)}{|g_\theta(x,y)|}
 \frac{\overline{g_{-\theta}(x,y)}}{|g_{-\theta}(x,y)|}.
$$
Equation (2.6), the evenness of the norms, and the lower bound on the edge overlaps give
$$
 \big|z_\theta(x,y)-e^{2i\theta (d)_1/L}\big|
 \le C e^{-\rho L}|\sin\theta|.
$$
When we multiply these unit complex numbers along a path, the total error is at most the sum of the individual edge errors. Denoting the products along the two paths above by $Z_0,Z_1$, we have
$$
 |Z_1-e^{2i\theta}Z_0|\le CL e^{-\rho L}|\sin\theta|,
 \qquad
 |Z_1-Z_0|\ge (2-CL e^{-\rho L})|\sin\theta|.
 \tag{2.9}
$$
The factor $|\sin\theta|$ keeps the relative error under control even for angles approaching $\pi\mathbb Z$ as $L$ grows. To use this phase difference in a many-body lower bound we will also have to compare the starting orbital with intermediate points along the path.

### 2.4 Orbital weights and the projected attraction

On the lower-band Fock space, $\bar c_{x\sigma}$ annihilates an electron in the unnormalized orbital $P^\sigma_\theta|x\rangle$, and $\bar n_{x\sigma}=\bar c^\dagger_{x\sigma}\bar c_{x\sigma}$. The anticommutation relations give $\bar n_{x\sigma}^2=p_x\bar n_{x\sigma}$ and $\sum_x\bar n_{x\sigma}=N_\sigma$. The on-site attraction is normal ordered, so its direct projection is $H_4=-|U|\sum_x\bar n_{x\uparrow}\bar n_{x\downarrow}$. Expanding the squares in $H=(|U|/2)\sum_x(\bar n_{x\uparrow}-\bar n_{x\downarrow})^2$ of [Eq. (B3)](https://arxiv.org/pdf/2506.18969v4#page=10) gives
$$
 H(\theta)=H_4(\theta)+\frac{|U|}{2}\sum_{x,\sigma}p_x(\theta)\bar n_{x\sigma}.
 \tag{2.10}
$$
In the sector $N_\uparrow=N_\downarrow=k$, the condition $p_x=1/2$ gives $H=H_4+|U|k/2$. Thus the zero-twist gap results are identical for the two Hamiltonians. In model II and in model I with even $L$, the changes in ground-state energy from zero twist also agree at every twist. In the remaining cases we have
$$
 \big\|H(\theta)-H_4(\theta)-|U|k/2\big\|
 \le |U|k|\delta_L(\theta)|.
 \tag{2.11}
$$
Positivity of the projected densities and their fixed sum give this absolute error bound. Its importance depends on how close the twist energy is to zero.

**The paired state at zero and half a flux quantum.** At $\theta=0,\pi$, let $D_\theta|R,a\rangle=e^{2i\theta R_1/L}|R,a\rangle$. Relabeling momenta in (2.3) gives $P_{-\theta}=D_\theta P_\theta D_\theta^\dagger$. Thus the antiunitary map $T\phi=\overline{D_\theta\phi}$ maps the spin-up lower band onto the spin-down lower band and sends each projected orbital to the corresponding orbital up to a phase. Choose any orthonormal basis of the spin-up lower band, let $|I\rangle$ denote the resulting $k$-particle Slater basis, and set
$$
 |\Omega_\theta\rangle=\binom Mk^{-1/2}
 \sum_{|I|=k}|I\rangle\otimes(\wedge^k T)|I\rangle .
$$
In these paired bases, the matrices of the local density operators for the two spins are Hermitian and complex conjugates of one another. By $(X\otimes I)\sum_i|i,i\rangle=(I\otimes X^{\mathsf T})\sum_i|i,i\rangle$, every density difference annihilates $|\Omega_\theta\rangle$, so the sum of squares has ground-state energy zero. The reduced state of either spin is the uniform mixture on its $k$-particle space. Each single-particle mode has mean occupation $\nu=k/M$, so $\langle\bar n_{x\sigma}\rangle=\nu p_x$.

Let $E_4(\theta)$ be the lowest energy of $H_4$ in this sector. At zero twist, $E_4(0)=-|U|k/2$. At $\theta=\pi$, using the state above as a trial state in (2.10) gives
$$
 E_4(\pi)\le -|U|\nu\sum_x p_x(\pi)^2
 =-|U|k\big(\tfrac12+2\delta_L(\pi)^2\big).
$$
Thus for every odd $L\ge3$ and every $1\le k<M$, model I satisfies
$$
 E_4(\pi)-E_4(0)\le -2|U|k\delta_L(\pi)^2<0 .
 \tag{2.12}
$$
At half a flux quantum, the energy shift is zero for $H$ but strictly negative for $H_4$, despite the small norm bound in (2.11). It cannot be treated as a relative error in a uniform bound for the twist energy.

### 2.5 Sign of the orbital imbalance for odd side lengths

We now prove the nonvanishing used in (2.12) and determine the sign throughout the period. Let $L=2m+1\ge3$ and $s=(-1)^m$. Then
$$
 s\,\delta_L(\theta)>0\qquad(\theta\notin 2\pi\mathbb Z).
 \tag{2.13}
$$
Let $[f(x)]_\theta$ denote the average over $x=(2\pi j+\theta)/L$ for $0\le j<L$. For $b\ge5$, set
$$
 A_\theta(b)=\left[\frac{\cos x}{b+\cos 2x}\right]_\theta,\qquad
 C_\theta(b)=\left[\frac{1}{b+\cos 2x}\right]_\theta.
$$
We first control the sign of a weighted grid average, then compare two shifted grids and integrate the resulting rational functions to recover (2.7).

1. **A weighted average at zero twist.** Suppose a smooth function $F$ on $[b-1,b+1]$ satisfies $sF^{(m)}\ge0$. Then
   $$
   s[\cos y\,F(b+\cos 2y)]_0\ge0.
   $$
   If the derivative inequality is strict, the conclusion is also strict. Indeed, on the zero-twist grid, $\cos y=T_m(\cos 2y)$, where $T_j(\cos u)=\cos(ju)$. For polynomials of degree less than $m$, denoted by $Q$, we have $[\cos y\,Q(\cos 2y)]_0=0$, since the absolute values of the frequencies that occur lie between $1$ and $2m-1$. The roots of $T_m$ supply $m$ interpolation nodes. At these nodes choose a polynomial of degree less than $m$ that agrees with $F(b+z)$. The interpolation remainder is $2^{1-m}T_m(z)F^{(m)}(b+\eta)/m!$ for some $\eta\in[-1,1]$. Multiplying by $T_m(z)$ and averaging gives the claimed sign. At $y=0$ we have $T_m(1)\ne0$. In particular, taking $F(u)=1/u$ gives $s A_0(b)>0$.

2. **Shifting the grid.** Since $L$ is odd, $2j$ runs through all residues modulo $L$. The roots and leading coefficient of the Chebyshev polynomial give
   $$
   \prod_{j=0}^{L-1}\big(b+\cos(2(2\pi j+\theta)/L)\big)
   =2^{1-L}\big(T_L(b)+\cos 2\theta\big).
   $$
   The case of repeated roots follows by continuity. Taking the logarithmic derivative with respect to $b$ and dividing by $L$ yields
   $$
   C_\theta(b)-C_0(b)=C_0(b)\frac{1-\cos 2\theta}{T_L(b)+\cos 2\theta}.
   $$
   The right-hand side is a nonnegative linear combination of products of reciprocals of positive linear factors. Thus for every $j\ge0$ we have $(-1)^j\partial_b^j(C_\theta-C_0)\ge0$. On the other hand, multiplying $A_\theta$ by the product above gives an even trigonometric polynomial in $\theta/L$ with only odd frequencies, the largest at most $2L-1$. Invariance under $\theta\mapsto\theta+2\pi$ leaves only the $\cos\theta$ term. Evaluating at $\theta=0$ to fix its coefficient gives
   $$
   A_\theta(b)=A_0(b)\frac{(T_L(b)+1)\cos\theta}{T_L(b)+\cos2\theta}.
   $$
   The denominator minus the numerator of the fraction is $(1-\cos\theta)(T_L(b)-1-2\cos\theta)$. Since $T_L(b)\ge b\ge5$, whenever $\theta\notin2\pi\mathbb Z$ we have $s A_\theta(b)<s A_0(b)$.

3. **Restoring the square root.** Use the identity $u^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(u+t)^{-1}\,dt$. For each $t\ge0$, the grid average of the numerator in (2.7) divided by $D^2+t$ is
   $$
   \big[A_\theta(6+t+\cos 2y)-\cos y\, C_\theta(6+t+\cos 2y)\big]_0.
   $$
   At $\theta=0$ this vanishes by exchange of coordinates. After multiplication by $s$, the first term strictly decreases as the grid shifts from zero twist to $\theta\notin 2\pi\mathbb Z$. Applying step 1 to $F=C_\theta-C_0$ shows that the second term, which is subtracted, does not decrease after multiplication by $s$. Thus the entire average multiplied by $s$ is strictly negative. Integrating over $t$ and accounting for the minus sign in (2.7) gives (2.13).

<a name="sec-3"></a>

## 3. Pseudospin sectors and the energy of a boundary twist

The short paths constructed above have two uses. At zero twist, summing a hopping estimate over all endpoints gives an energy penalty for reducing the total pseudospin. At nonzero twist, subtracting the hopping operators for two paths with the same endpoints and different winding numbers isolates the phase of a winding pair. We derive both bounds for arbitrary many-body states.

### 3.1 Uniform energy bounds

For the [two lower-band models of Gao, Han, and Khalaf, Appendix B, Eqs. (B1)–(B3)](https://arxiv.org/pdf/2506.18969#page=10), write the sum of squares as
$$
 H(\theta)=\frac{g}{2}\sum_x
   \bigl(\bar n_{x\uparrow}(\theta)-\bar n_{x\downarrow}(\theta)\bigr)^2,
 \qquad g=|U|>0. \tag{3.1}
$$
Here $x$ labels a cell and an orbital. Each projected density uses the band at the specified electronic twist $\theta$. An electron of either spin acquires the phase $e^{i\theta}$ on one circuit, so a pair acquires $e^{2i\theta}$.

**Theorem 3.1 (Uniform bounds).** Fix model I or model II with real $\xi\ne0$. For all sufficiently large $L$, take $k$ particles of each spin, $1\le k\le M-1$, and set $\nu=k/M$. At zero flux the ground state is unique, has energy zero, and is separated from its orthogonal complement by a gap satisfying
$$
 \boxed{c\,g L^{-2}\le\Delta_k(0)\le C\,g L^{-2}.} \tag{3.2}
$$
Let $E_k(\theta)$ be the minimum energy of (3.1) at these particle numbers. For every $\theta\in\mathbb R$,
$$
 \boxed{c\,g\,\nu(1-\nu)\,d(\theta)^2
 \le E_k(\theta)\le C\,g\,\nu(1-\nu)\,d(\theta)^2,\qquad
 d(\theta)=\operatorname{dist}(\theta,\pi\mathbb Z).} \tag{3.3}
$$
The constants depend only on the model and are independent of the twist, particle numbers, system size, and $g$. Equations (3.2) and (3.3) also hold when only the total particle number $2k$ is fixed and the spin populations may vary.

The proof of (3.2) will also bound the minimum energy at each fixed pseudospin. That stronger estimate is the ingredient we need to identify the first excited space. For (3.1), the zeros in (3.3) occur precisely at integer multiples of half an electronic flux quantum. At fixed interior filling and at fixed positive distance from these points, the energy cost remains bounded away from zero as the area grows, even after minimizing over all states.

[Herzog-Arbeitman, Khalaf, and Han](https://arxiv.org/abs/2608.27446) and [Wu, Li, and Yao](https://arxiv.org/abs/2608.26245) obtained exact results for the second derivative at zero twist. Our lower bound uses the winding phase at the specified angle. The paired trial state enters only in the upper bound.

**Size dependence.** The bounds (3.2)–(3.3) hold for all $L\ge2$ in model I and for all $L\ge3$ in model II at $\xi=1$. The [finite-size winding argument](../../supplementary/Flat-band-superconductivity/复核/绕环比较.md) treats the remaining sizes in these ranges. Connectivity of the finite graphs also gives uniqueness at zero twist, so the finitely many positive gaps can be absorbed into the constants in (3.2). In model II at $L=2$ the zero-field grid has only $k_x=0,\pi$. Then $\cos(k_x+\theta/2)=\cos(k_x-\theta/2)$, and the paired state has zero energy for every $\theta$. For any other fixed $\xi\ne0$, we use the large-$L$ bounds. These size statements concern the estimates (3.2)–(3.3) and do not specify the threshold for exact equality of the gaps.

### 3.2 The spin-density difference as a matrix action

We put the entire twist at the seam of the torus so that the phase on a path can be read off from the lift of its endpoint. In this gauge we write the Fourier coefficients of the zero-field projector with the displacement reversed, $p(n)=K(-n)$ in the notation of the projector calculation. With $k$ here a momentum variable,
$$
 p(n)=\int_{\mathbb T^2} e^{i k\cdot n}P(k)\frac{d^2k}{(2\pi)^2}.
$$
Write $x=(r,\alpha),y=(s,\beta)$, choosing cell coordinates $r,s$ in the standard fundamental domain. The momentum in the first direction is $(2\pi j+\theta)/L$. We continue to denote the projector in this gauge by $P_\theta$. Discrete Fourier summation gives
$$
 (P_\theta)_{xy}=\sum_{n\in\mathbb Z^2}e^{-in_1\theta}
                 p_{\alpha\beta}(r-s+Ln). \tag{3.4}
$$
The spin-down projector at the same electronic twist is $\overline{P_{-\theta}}$. Thus the opposite signs on the two sides of the matrix representation arise from complex conjugation of the spin-down space.

Let $\mathcal K_\pm=\operatorname{ran}P_{\pm\theta}$, $f_x^\pm=P_{\pm\theta}|x\rangle$, $p_x^\pm=\|f_x^\pm\|^2$, and $u_x^\pm=f_x^\pm/\sqrt{p_x^\pm}$. The orbitals are generally nonorthogonal but satisfy
$$
 \sum_x |f_x^\pm\rangle\langle f_x^\pm|=I_{\mathcal K_\pm},
 \qquad \langle f_x^\pm,f_y^\pm\rangle=(P_{\pm\theta})_{xy}. \tag{3.5}
$$
On $\bigwedge^k\mathcal K_+\otimes\bigwedge^k\overline{\mathcal K_-}$, write $\mathrm d\Gamma(A)=\sum_{ij} A_{ij}a_i^\dagger a_j$ and define
$$
 R(A,B)=\mathrm d\Gamma_\uparrow(A)-\mathrm d\Gamma_\downarrow(B^{\mathsf T}).
$$
The transpose takes operators on $\mathcal K_-$ to operators on the conjugate space. In particular, $(|v\rangle\langle w|)^{\mathsf T}=|\bar w\rangle\langle\bar v|$. Since transposition reverses the order of multiplication,
$$
 [R(A,B),R(C,D)]=R([A,C],[B,D]),\qquad
 \|R(A,B)\|\le\|A\|_1+\|B\|_1. \tag{3.6}
$$
Here $\|\cdot\|_1$ is the trace norm. In a singular value decomposition the second quantization of each normalized rank-one term is a product of one creation and one annihilation operator and has norm at most 1. This gives a bound independent of the particle number.

Fix any unit vector $\psi$ and write $F_x^\pm=|f_x^\pm\rangle\langle f_x^\pm|$ and
$$
 b_x=\|R(F_x^+,F_x^-)\psi\|,\qquad
 \mathcal D=\sum_x b_x^2=2\langle\psi,H(\theta)\psi\rangle/g .\tag{3.7}
$$
Our aim is to use these local quantities to control hopping between any two orbitals.

### 3.3 Matching the local phases along a path

The [projector and overlap estimates](#sec-2) give the two inputs to the path construction.

1. On the infinite lattice, $\|p(n)\|\le C e^{-\mu|n|}$ and $p_{\alpha\alpha}(0)=1/2$. Thus $p_x^\pm$ are bounded below uniformly for large $L$.
2. Three translation classes of edges with $p_{\alpha\beta}(r-s)\ne0$ generate unit translations and allow a change of orbital type within a cell in a bounded number of steps. The normalized overlap moduli on these edges stay bounded away from zero at every twist for large $L$.

Starting at $x$, lift each point visited along the path to the infinite lattice. Write the lift of point $i$ as $\tilde r_i=r_i+L\ell_i$, with $\ell_x=0$. Repeated visits to one physical point can give different lifts. At each visit choose the unit vectors
$$
 v_i^+=u_i^+,\qquad v_i^-=e^{2i\theta\ell_{i,1}}u_i^- . \tag{3.8}
$$
These phase choices leave all individual orbital projectors unchanged.

Suppose a pair of lifted points satisfies
$$
 \min_{n\in\mathbb Z^2\setminus\{0\}}
   |\tilde r_i-\tilde r_j+Ln| \ \ge\ \delta L,
 \qquad |\tilde r_i-\tilde r_j|\le 3L, \tag{3.9}
$$
for fixed $\delta>0$. In (3.4), the phases of the two terms with $n=\ell_i-\ell_j$ agree exactly after (3.8). The exponential tail and the inequality $|\sin(m\theta)|\le |m|\,|\sin\theta|$ control the difference of the remaining terms. The same estimate holds for the difference of the diagonal normalization factors. More explicitly, replacing the summation variable in (3.4) by $\ell_i-\ell_j+n$ bounds the unnormalized difference by
$$
 2|\sin\theta|\sum_{n\ne0}|n_1|\,
    |p_{\alpha_i\alpha_j}(\tilde r_i-\tilde r_j+Ln)|.
$$
Hence
$$
 |\langle v_i^+,v_j^+\rangle-\langle v_i^-,v_j^-\rangle|
       +|p_i^+-p_i^-|\le C e^{-cL}|\sin\theta|=:\varepsilon_L . \tag{3.10}
$$
Retaining the factor $|\sin\theta|$ is essential. An exponentially small error independent of the angle would not yield a lower bound down to arbitrarily small angular distances from $\theta=0,\pi$.

### 3.4 Moving one endpoint of a hopping operator along a path

Write $E_{ij}^\pm=|v_i^\pm\rangle\langle v_j^\pm|$ and $B_{ij}=R(E_{ij}^+,E_{ij}^-)$. Let $\gamma$ be a path using only the finitely many edge types selected in Section 3.3. Require (3.9) for each pair of adjacent points and for each pair consisting of the starting point $x$ and any point visited. We will prove
$$
 \boxed{\|B_{xy}\psi\|\le C\sum_{i\in\gamma}(b_i+\varepsilon_L).} \tag{3.11}
$$
The path determines the phase at the endpoint $y$. The sum counts each visit separately.

#### 3.4.1 Adjacent endpoints

Equations (3.7) and (3.10) give $\|B_{ii}\psi\|\le C(b_i+\varepsilon_L)$. Consider a selected edge $ij$. For either family of vectors, suppress the superscript $\pm$ and put $P_i=E_{ii}$ and $z=\langle v_i,v_j\rangle$. Direct multiplication gives
$$
 \begin{aligned}
 [P_i,P_j]&=z E_{ij}-\bar z E_{ji},\\
 [P_i,[P_i,P_j]]&=zE_{ij}+\bar zE_{ji}-2|z|^2P_i .
 \end{aligned} \tag{3.12}
$$
By (3.6), the commutators for the two families combine under the matrix representation to give exactly the corresponding commutators of $B_{ii}, B_{jj}$. Since $\|B_{ii}\|\le2$, both the single and the double commutator applied to $\psi$ have norm at most $C(b_i+b_j+\varepsilon_L)$. The two values of $z$ differ by only $O(\varepsilon_L)$. By the trace norm bound in (3.6), replacing both by $z_+$ introduces an error of the same order. Taking the sum and difference of the two identities and using $|z_+|\ge c$ gives
$$
 \|B_{ij}\psi\|+\|B_{ji}\psi\|
     \le C(b_i+b_j+\varepsilon_L). \tag{3.13}
$$
Consequently, consider two matrices formed from the four operators $E_{ab}^\pm$ with $a,b\in\{i,j\}$ in their respective families, using bounded coefficients. If corresponding coefficients differ by $O(\varepsilon_L)$, the associated operator $R$ applied to $\psi$ satisfies the same bound.

#### 3.4.2 Unitary transport of an endpoint

For an edge $ij$, set $\alpha_\pm=\overline{z_\pm}/|z_\pm|$ and
$$
 w_\pm=\frac{v_i^\pm+\alpha_\pm v_j^\pm}{\sqrt{2+2|z_\pm|}},
 \qquad S_\pm=I-2|w_\pm\rangle\langle w_\pm|.
$$
These are unitary reflections satisfying $S_\pm v_i^\pm=-\alpha_\pm v_j^\pm$. Define
$$
 \mathcal U=\exp\bigl(i\pi R([w_+],[w_-])\bigr),\qquad
 [w]=|w\rangle\langle w|.
$$
Since $|z_\pm|\ge c$, the corresponding coefficients in the expansions of $[w_\pm]$ in the four rank-one operators above differ by $O(\varepsilon_L)$. The spectral theorem and (3.13) give
$$
 \|(\mathcal U^{\pm1}-I)\psi\|
   \le\pi\|R([w_+],[w_-])\psi\|
   \le C(b_i+b_j+\varepsilon_L).
$$
By (3.6), or directly by second quantization,
$$
 \mathcal U B_{xi}\mathcal U^\dagger
   =R(S_+E_{xi}^+S_+,S_-E_{xi}^-S_-).
$$
The first matrix on the right is $-\bar\alpha_+ E_{xj}^++2\bar\alpha_+\langle w_+,v_x^+\rangle|w_+\rangle\langle v_j^+|$, and the second has the same decomposition. The second summand involves only the endpoints $i,j$. Since (3.10) also applies to the pairs formed by $x$ with $i,j$, the corresponding expansion coefficients of these summands on the two sides differ by $O(\varepsilon_L)$. We can therefore use (3.13) to subtract the second summand and then use $|\alpha_+-\alpha_-|\le C\varepsilon_L$ to obtain
$$
 \begin{aligned}
 \|B_{xj}\psi\|&\le\|\mathcal U B_{xi}\mathcal U^\dagger\psi\|
                  +C(b_i+b_j+\varepsilon_L)\\
 &\le \|B_{xi}\psi\|+C'(b_i+b_j+\varepsilon_L).
 \end{aligned}
$$
The last line uses only unitarity and $\|B_{xi}\|\le2$. The coefficient of the previous error is exactly 1. Iterating from $i=x$ gives (3.11). Repeated use of commutator norm bounds alone could introduce an extra constant factor at each step, precluding (3.2) and (3.3) after $O(L)$ steps.

### 3.5 Summing over all paths

For each ordered pair $x,y$, first choose a representative $d=(d_1,d_2)$ of the displacement with $|d_i|\le L/2$, breaking ties consistently to the same side. Follow a vertical segment and then a horizontal one, with displacements $d_2,d_1$, respectively. Implement each unit translation and the orbital changes at the endpoints using the fixed short paths from Section 3.3. The resulting path stays within a neighborhood of constant width around the two segments, has length at most $CL$, and remains at distance at least $L/2-O(1)$ from every nontrivial periodic image of the starting point. It therefore satisfies (3.9).

Now set
$$
 \mathcal F=\{(x,y): |d_2|\ge L/32\}.
$$
For each of these pairs, choose a second path by changing only the horizontal displacement to $d_1+L$. The entire horizontal segment stays at vertical distance at least $L/32-O(1)$ from all periodic images of the starting point. Thus the second path also satisfies (3.9), and we may take $\delta=1/64$ uniformly. The paths reach the same physical point, with the first coordinates of their lifted endpoints differing by $L$.

Let $B_{xy}^{(j)}$ denote the endpoint operator defined along path $j$, where $j=0,1$. Let $\mathcal F_0$ consist of all ordered pairs and put $\mathcal F_1=\mathcal F$. Squaring (3.11) and summing gives
$$
 \sum_{(x,y)\in\mathcal F_j}\|B_{xy}^{(j)}\psi\|^2
 \le C M L^2 \mathcal D + C M^2 L^2\varepsilon_L^2 . \tag{3.14}
$$
Indeed, Cauchy–Schwarz first supplies a path-length factor $CL$. For fixed endpoint orbital types and displacement, the paths from all starting cells are translates of one another. Thus the total number of visits to any physical point is at most the number of points on a single path of that type, bounded by $CL$ even when visits are repeated. There are $M$ displacements and a fixed number of orbital types, so the coefficient of each $b_i^2$ is at most $CML^2$. The constant error is counted over at most $CM^2$ pairs. This proves (3.14).

Estimate (3.14) holds on the full Hilbert space at fixed spin populations. At zero twist we use the estimate for all pairs. At finite twist we use both paths for pairs in $\mathcal F$.

### 3.6 The energy cost of a pseudospin deficit

Now $\mathcal K_+=\mathcal K_-=\mathcal K$, the two families of projected orbitals coincide, and $\varepsilon_L=0$. Choose any orthonormal basis of $\mathcal K$. Let $a_i,c_i$ be the annihilation operators for this spin-up basis and the conjugate spin-down basis, respectively. Set
$$
 T_{ij}=a_i^\dagger a_j-c_j^\dagger c_i,\qquad
 \mathcal C=\sum_{i,j=1}^M T_{ij}^\dagger T_{ij}.
$$
By (3.5), the operators $|f_x\rangle\langle f_y|$ form a Parseval frame for the matrix space. Replacing the unit vectors on the left of (3.14) by the corresponding vectors $f$ can only decrease the left-hand side. Expanding in the orthonormal basis and using (3.5) twice gives
$$
 \langle\psi,\mathcal C\psi\rangle=
 \sum_{x,y}\|R(|f_x\rangle\langle f_y|,|f_x\rangle\langle f_y|)\psi\|^2
 \le CML^2\mathcal D. \tag{3.15}
$$

**Pseudospin decomposition.** Let $\eta^+=\sum_i a_i^\dagger c_i^\dagger$, $\eta^-=(\eta^+)^\dagger$, and $\eta^z=(N_\uparrow+N_\downarrow-M)/2$. These three operators satisfy the spin commutation relations. Direct expansion using the anticommutation relations gives
$$
 \mathcal C=N_\uparrow(M+1-N_\uparrow)+N_\downarrow(M+1-N_\downarrow)
                     -2\eta^+\eta^- .\tag{3.16}
$$
For example, the same-spin sum of squares is $\sum_{ij}a_j^\dagger a_i a_i^\dagger a_j=N_\uparrow(M+1-N_\uparrow)$. Each cross term summed over the indices gives $\eta^+\eta^-$. In the $(k,k)$ sector, $\eta^z=k-M/2$. Writing the total pseudospin quantum number as $j=M/2-r$ and substituting into $\eta^+\eta^-=j(j+1)-\eta^z(\eta^z-1)$ gives
$$
 \mathcal C=2r(M+1-r),\qquad 0\le r\le\min(k,M-k). \tag{3.17}
$$
The maximal pseudospin representation occurs only once because its lowest-weight space is spanned by the unique vacuum. Hence $r=0$ gives just one direction in the specified sector,
$$
 |\Omega_k\rangle=\frac{(\eta^+)^k|0\rangle}{k!\sqrt{\binom{M}{k}}}.
$$
By (3.16), or by $[T_{ij},\eta^+]=0$, every $T_{ij}$ annihilates this state, so (3.1) annihilates it as well. On the orthogonal complement, $\mathcal C\ge2M$. Combining this with (3.7) and (3.15) proves uniqueness and the lower bound in (3.2).

In operator form, (3.15) gives $H(0)\ge c g\mathcal C/(ML^2)$. Since the $T_{ij}$ commute with the three pseudospin generators, $H(0)$ preserves the pseudospin decomposition. Equations (3.16)–(3.17) therefore give the lower bound $cgr/L^2$ in every sector of pseudospin $M/2-r$. In a fixed window of $L^2E/g$ the allowed deficits are bounded independently of the filling.

#### 3.6.1 A long-wavelength trial state and the filling factor

We use the fact that the reduced state of $\Omega_k$ on the spin-up space is exactly $\binom{M}{k}^{-1}I$. Expanding the one- and two-site occupation probabilities for a uniformly random $k$-element subset gives, in any orthonormal basis,
$$
 \|\mathrm d\Gamma_\uparrow(A)\Omega_k\|^2
   =\frac{k(M-k)}{M(M-1)}\operatorname{tr}(A^\dagger A)
     +\frac{k(k-1)}{M(M-1)}|\operatorname{tr}A|^2 . \tag{3.18}
$$
For off-diagonal matrix elements, only a hop back in the reverse direction gives a nonzero trace. Its coefficient is the probability that one specified mode is occupied and the other empty. The diagonal contribution follows from the probability that two specified modes are both occupied. The derivation also holds for non-Hermitian $A$.

On the physical orbitals take $D_{xx}=\exp(2\pi i r_1/L)$, and within the band take $A=P_0 D P_0|_{\mathcal K}$. Translation symmetry gives $\operatorname{tr}A=0$. Exponential decay in (3.4) yields
$$
 \|[D,P_0]\|_{\rm HS}^2
 =\sum_{x,y}|D_{xx}-D_{yy}|^2 |(P_0)_{xy}|^2
 \le C M/L^2 .
$$
Here we used a Lipschitz bound in the distance around the circle. Thus $\|A\|_{\rm HS}^2=M-\|(I-P_0)DP_0\|_{\rm HS}^2\ge M/2$. Moreover, putting $F_x=|f_x\rangle\langle f_x|$, we have
$$
 \sum_x\|[F_x,A]\|_{\rm HS}^2\le C M/L^2 .
$$
Indeed, $(A-D_{xx})f_x=P_0[D,P_0]|x\rangle$, and the analogous identity holds for $A^\dagger$. It therefore suffices to expand $[F_x,A]$ into two rank-one terms.

Now $\psi_A=\mathrm d\Gamma_\uparrow(A)\Omega_k$ is nonzero and orthogonal to the ground state, and $R(F_x,F_x)\psi_A=\mathrm d\Gamma_\uparrow([F_x,A])\Omega_k$. Applying (3.18) cancels all filling factors exactly between the numerator and denominator, giving
$$
 \frac{\langle\psi_A,H(0)\psi_A\rangle}{\|\psi_A\|^2}
 =\frac{g}{2}\,\frac{\sum_x\|[F_x,A]\|_{\rm HS}^2}{\|A\|_{\rm HS}^2}
 \le C g/L^2 .
$$
This proves (3.2) in the balanced sector. The trace identity (3.18) will also give the filling dependence of the variational energy at finite twist.

### 3.7 A two-path lower bound over the full flux range

For $(x,y)\in\mathcal F$, both phases in (3.8) at the starting point are 1. The first family of vectors is identical along the two paths at common physical points. The two endpoint vectors in the second family differ by exactly the phase $e^{2i\theta}$. Subtracting the two operators $B_{xy}^{(j)}$ cancels the hopping term from the first family exactly and leaves a coefficient of magnitude $2|\sin\theta|$ on the hopping term from the second. Replacing the unit vectors at the two endpoints by the corresponding vectors $f^-$ and using (3.14) gives
$$
 \sin^2\theta\sum_{(x,y)\in\mathcal F}
   \|\mathrm d\Gamma_\downarrow(|\bar f_y^-\rangle
               \langle\bar f_x^-|)\psi\|^2
 \le CML^2\mathcal D+CM^2L^2 e^{-cL}\sin^2\theta . \tag{3.19}
$$
No restriction on the number of pairs rearranged by the twist enters (3.19). Its usefulness depends on how much hopping weight lies in $\mathcal F$.

**A lower bound on the hopping weight between distant points.** Set $v_x=\bar f_x^-$ and $A_{yx}=c^\dagger(v_y)c(v_x)$. Summing over all pairs and using (3.5) and the single-spin calculation in (3.16) gives
$$
 \sum_{x,y}\|A_{yx}\psi\|^2=k(M-k+1).
$$
If $k\le M/2$, the right-hand side is at least $Mk/2$. For fixed $x$, the number of pairs outside $\mathcal F$ as $y$ varies is at most $2L(2L/32+1)\le M/4$ for sufficiently large $L$. Each corresponding term is at most $\|c(v_x)\psi\|^2$. Since $\sum_x\|c(v_x)\psi\|^2=k$, the selected pairs retain a sum of at least $Mk/4$.

If $k>M/2$, use the anticommutation relation
$$
 c^\dagger(v_y)c(v_x)=\langle v_x,v_y\rangle I-c(v_x)c^\dagger(v_y).
$$
The second term on the right describes the same type of hopping for $M-k$ holes, with indices reversed and the conjugate frame. A direct calculation also gives $\sum_x\|c(v_x)c^\dagger(v_y)\psi\|^2=(k+1)\|c^\dagger(v_y)\psi\|^2$, which sums over $y$ to $(k+1)(M-k)$. The set $\mathcal F$ is symmetric under exchange of the two points. By the preceding paragraph, the sum of squared norms of the retained hole terms is at least $M(M-k)/4$. On $\mathcal F$, (3.4) bounds the first term by $C e^{-cL}$, and its total sum of squared norms is at most $CM^2e^{-cL}$. Using $\|a-b\|^2\ge\|b\|^2/2-\|a\|^2$, we obtain in both cases
$$
 \sum_{\mathcal F}\|A_{yx}\psi\|^2
 \ge c M\min(k,M-k). \tag{3.20}
$$

Insert (3.20) into (3.19). Since $\min(k,M-k)\ge1$ at every allowed filling, the exponentially small remainder can be absorbed uniformly, even at angles arbitrarily close to $\pi\mathbb Z$. Together with (3.7), this gives
$$
 \langle\psi,H(\theta)\psi\rangle
 \ge c g\,\frac{\min(k,M-k)}{L^2}\sin^2\theta .
$$
The desired lower bound follows from $M=L^2$, $\min(k,M-k)/M\asymp\nu(1-\nu)$, and $|\sin\theta|\asymp d(\theta)$.

### 3.8 A variational upper bound at every angle

Write $\theta=\pi n+\delta$ with $|\delta|=d(\theta)\le\pi/2$. Apply the site-dependent phase transformations $e^{\mp i\delta r_1/L}$ to the two single-particle spaces, respectively. This changes only the single-particle bases and an irrelevant overall phase of each $f_x^\pm$, leaving the many-body energy levels unchanged. Both projectors decompose into blocks on the same momentum grid $(2\pi j+\pi n e_1)/L$, with corresponding blocks $P(p\pm\delta e_1/L)$. The transformed orthogonal projectors $P',P''$ therefore satisfy
$$
 \|P'-P''\|\le C|\delta|/L .
$$
We can map $\operatorname{ran}P''$ onto $\operatorname{ran}P'$ by a unitary $W$ satisfying $\|W-I\|\le C|\delta|/L$. Indeed, set $K=P'P''+(I-P')(I-P'')$. Then $K-I=(P'-P'')(2P''-I)$ and $K^\dagger K=I-(P'-P'')^2$. For large $L$, the operator $K$ is invertible and its modulus commutes with $P''$. Taking $W=K(K^\dagger K)^{-1/2}$ gives the stated norm bound and mapping property.

In this gauge, use $W$ to identify the two spaces. Write
$$
 A_x=P'|x\rangle\langle x|P'-W P''|x\rangle\langle x|P'' W^\dagger .
$$
This is a matrix of rank at most two on the common band space. The preceding estimates and (3.10) imply
$$
 \|A_x\|_{\rm HS}\le C|\delta|/L,\qquad
 |\operatorname{tr} A_x|=|p_x^+-p_x^-|\le C e^{-cL}|\sin\theta|.
$$
Take $\Omega_k$ as a trial state in the two identified spaces. Since $R(B,B)\Omega_k=0$, applying each density difference to the trial state gives $\mathrm d\Gamma_\uparrow(A_x)\Omega_k$. Substituting into (3.18) yields
$$
 E_k(\theta)\le C g\left[
   \nu(1-\nu)\frac{M\delta^2}{L^2}+M e^{-cL}\sin^2\theta\right].
$$
Using $M=L^2$ and $\nu(1-\nu)\ge (M-1)/M^2$ to absorb the second term gives the upper bound in (3.3). In particular, at $\delta=0$ the trial state is an exact zero mode. The proof requires no globally smooth single-band gauge on the infinite lattice.

### 3.9 Spin imbalance, direct projection, and pair order

**Fixing only the total particle number.** In the two models considered here, the diagonal entries of the band projector are invariant under momentum inversion, so $p_x^+=p_x^-=p_x$. Set $p_{\min}=\min_x p_x$. The possible eigenvalues of the local density difference $D_x$ are $0,\pm p_x$. Hence $D_x^2=p_x|D_x|\ge p_{\min}|D_x|$, and by (3.5),
$$
 H(\theta)\ \ge\ \frac{g p_{\min}}2 |N_\uparrow-N_\downarrow|
 \tag{3.21}
$$
in each sector of fixed particle numbers. For each $D_x$ separately, apply $|D_x|\ge\pm D_x$ with the same choice of sign and then sum. The density differences need not commute. For large $L$, $p_{\min}\ge c>0$. Thus at fixed total particle number $2k$, every imbalanced sector has energy at least $c g$. The scale in (3.3) is at most a constant times $g$, so decreasing the constant in the lower bound extends it to all sectors. The balanced sector still supplies the upper bound. The same argument applies to (3.2). This proves Theorem 3.1. ∎

At zero field, $p_x=1/2$, and (3.21) also gives the exact minimum energy $g|N_\uparrow-N_\downarrow|/4$ in each sector. Start with just the excess particles of one spin, leaving the other spin empty. Equality then follows from $\bar n_x^2=p_x\bar n_x$. Since $H(0)$ commutes with $\eta^+$, we can add pairs by repeated application of the latter until the desired particle numbers are reached. The initial state can be a Slater determinant occupying specified orbitals of an orthonormal basis. As long as each final spin population is at most $M$, there are enough empty orbitals for the resulting state to be nonzero. Thus the lowest spin-imbalanced excitation and the neutral collective excitation in (3.2) have different energy scales.

**Energy shifts for the directly projected attraction.** To apply the bounds at fixed total particle number, recall the one-body correction for $H_4(\theta)=-g\sum_x\bar n_{x\uparrow}\bar n_{x\downarrow}$,
$$
 H(\theta)=H_4(\theta)+\frac g2\sum_x p_x
                    (\bar n_{x\uparrow}+\bar n_{x\downarrow}).
$$
For $p_x\equiv1/2$ the last term on the $2k$-electron space is $gk/2$. This proves (3.2) for both directly projected models. It also transfers (3.3) to $E_4(\theta)-E_4(0)$ in model II and in model I with even $L$. Here $E_4$ denotes the ground energy of $H_4$ in the chosen particle-number sector.

In model I at odd $L$ the [orbital imbalance](#sec-2) satisfies $|\delta_L|\le C e^{-cL}$ and $\delta_L(\pi)\ne0$. Consequently $|E_4(\theta)-E_4(0)-E_k(\theta)|\le gk|\delta_L(\theta)|$. At $\theta=\pi$ the paired zero mode of $H$ has mean local occupation $\nu p_x$ per spin, so the variational bound derived above gives
$$
 E_4(\pi)-E_4(0)\le -2g k\,\delta_L(\pi)^2<0.
$$
The right side of (3.3) vanishes at this angle, as does its lower bound. Hence the absolute error cannot be absorbed by changing the constants in (3.3).

**Long-range pair order and zero-temperature stiffness.** At zero flux let $\bar a_x^\dagger,\bar c_x^\dagger$ denote the creation operators for the two spins in the projected physical orbitals. By (3.5), $\sum_x\bar a_x^\dagger\bar c_x^\dagger=\eta^+$. Hence the expectation of the pair correlation matrix $\langle\bar a_x^\dagger\bar c_x^\dagger\bar c_y\bar a_y\rangle$ in the normalized constant vector is
$$
 \frac{\langle\eta^+\eta^-\rangle}{2M}=\frac{k(M-k+1)}{2M}.
$$
At fixed filling strictly between zero and one, this grows with the area. This is the off-diagonal long-range order of the known paired state. On a finite torus the zero-field ground state is unique, the projectors depend analytically on the angle, and the single-particle spaces can be identified analytically near zero. Therefore $E_k''(0)$ exists. Equation (3.3) gives $E_k''(0)\asymp g\nu(1-\nu)$. Taking derivatives with respect to the pair twist divides the result by a further factor of 4. We consider the static energy cost of a twist at zero temperature and fixed particle number. This result alone neither determines a finite-temperature critical point nor establishes the same behavior in models with arbitrary residual dispersion and interband scattering.

The [small-torus calculations](../../supplementary/Flat-band-superconductivity/checks/README.md) compare the two choices of twist for the physical spins. Opposite twists keep the bands complex conjugate and give a paired zero mode at every angle. For the common electronic twist used here, only the zeros in (3.3) survive. To determine the exact curvature at the origin and the energy of the first neutral mode, we now calculate the pair dispersion.

<a name="sec-4"></a>

## 4. Single-pair dispersion and the first excited momenta

At zero twist the sector with pseudospin deficit one can be studied with a single electron of each spin. Denote its gap above the paired ground state by $\Delta_1(0)$. We use the primitive-cell coordinates of [Gao, Han, and Khalaf, Appendix B, Eqs. (B1)–(B3)](https://arxiv.org/pdf/2506.18969v4#page=10). Here $q$ denotes the total momentum of the pair, so translation by the $j$th primitive lattice vector gives the phase $e^{iq_j}$, with $q\in\Gamma_L=(2\pi/L)(\mathbb Z/L\mathbb Z)^2$. In the [alternative checkerboard coordinates](#sec-2), $q_1=p_x-p_y,\ q_2=p_x+p_y$, and hence $|q|^2=2|p|^2$. The momentum grid transforms along with the coordinates.

For model I and for model II at $\xi=1$, the single-pair gap is attained by one state at each of the four shortest nonzero momenta for every $L\ge3$. These momenta form the first star,

$$
 q=\pm(2\pi/L)e_1,\quad \pm(2\pi/L)e_2 .
$$

Write $g\varepsilon_L(q)$ for the lower-branch energy. The infinite-volume dispersion in units of $g$ has the expansion

$$
 \varepsilon(q)=a|q|^2+b(q_1^4+q_2^4)+c q_1^2q_2^2+O(|q|^6).
 \tag{4.1}
$$

The error from the finite momentum grid is exponentially small. Thus the two axial coefficients determine the gap through order $L^{-4}$,

$$
 \boxed{\displaystyle
 \frac{\Delta_1(0)}g
 =\varepsilon_L(2\pi e_1/L)
 =\frac{4\pi^2 a}{L^2}+\frac{16\pi^4 b}{L^4}+O(L^{-6}).}
 \tag{4.2}
$$

| Model | $a$ | $b$ | $c$ | $4\pi^2 a$ | $16\pi^4 b$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | $0.0429025156443$ | $-0.0030391694380$ | $-0.0033837746794$ | $1.6937234288841$ | $-4.7366837192066$ |
| II, $\xi=1$ | $1/16$ | $-7/768$ | $-1/64$ | $\pi^2/4$ | $-7\pi^4/48$ |

In model I, $a=\mathbf K(1/9)/(12\pi)$, where the argument of the complete elliptic integral is the parameter. We derive exact series for the three coefficients below. For other fixed $\xi\ne0$ in model II the same four momenta minimize the positive energy once $L$ is sufficiently large. By [pseudospin symmetry](#sec-3), raising these states preserves their energy at every $1\le k<M$. We will also need estimates on their eigenmatrices to compare them with states of larger pseudospin deficit.

### 4.1 Reduction to the two-orbital pairing matrix

With $P=P_0$ and $\mathcal K=\operatorname{ran}P$, retain $f_x=P|x\rangle$ and $F_x=|f_x\rangle\langle f_x|$ for $x=(R,\alpha)$. Identify $v\otimes\bar w$ with $|v\rangle\langle w|$ and give $\operatorname{End}\mathcal K$ the inner product $(A|B)=\operatorname{tr}(A^\dagger B)$. The density difference now acts by commutation with $F_x$. Since $P_{xx}=1/2$ and $\sum_x F_x=I$,

$$
 \frac{H(0)}g A=\frac12\sum_x[F_x,[F_x,A]]
 =\frac12 A-\sum_x F_x(F_x|A).
$$

Define $Vv=\sum_x v_x F_x$. Then $H(0)/g=I/2-VV^\dagger$, and $G=V^\dagger V$ has entries $|P_{xy}|^2$ and row sums $1/2$. On lattice amplitudes of the form $v_{R,\alpha}=e^{iq\cdot R}v_\alpha$, the symbol of $G$ is

$$
 \begin{aligned}
 h_{\alpha\beta,L}(q)
 &=\sum_d e^{iq\cdot d}|P_{(0,\alpha),(d,\beta)}|^2\\
 &=\big\langle P_{\alpha\beta}(p+q)P_{\beta\alpha}(p)\big\rangle_L,\qquad
 \langle f\rangle_L=M^{-1}\sum_{p\in\Gamma_L} f(p).
 \end{aligned}
 \tag{4.3}
$$

The second line uses $P_{(0,\alpha),(d,\beta)}=\langle e^{-ip\cdot d}P_{\alpha\beta}(p)\rangle_L$. This is precisely the pairing matrix in [Eqs. (12)–(14) of Herzog-Arbeitman et al.](https://arxiv.org/pdf/2209.00007#page=3). The diagonal entries coincide because $P_{BB}(p)=1-P_{AA}(p)$ and the two functions have the same average. We write

$$
 h_L(q)=\begin{pmatrix}u_L(q)&\overline{z_L(q)}\\z_L(q)&u_L(q)\end{pmatrix},
 \quad \lambda_{\pm,L}=u_L\pm|z_L|,\qquad
 \varepsilon_L=\tfrac12-\lambda_{+,L},\quad
 \varepsilon_L^{\rm hi}=\tfrac12-\lambda_{-,L}.
 \tag{4.4}
$$

Each total-momentum block has dimension $M$. Its spectrum consists of these two energies and $M-2$ copies of $1/2$, all in units of $g$. If either $\lambda$ vanishes, the corresponding energy also equals $1/2$. This follows immediately from the fact that $V$ has only two columns in each momentum block. At $q=0$, we have $\lambda_+=1/2$, and the zero-energy state is $I/\sqrt M$.

### 4.2 The lower-branch wave function and the orbital phases

For the two models we choose

$$
 \omega_A=0,\qquad
 \omega_B=\omega=
 \begin{cases}
 (1/2,1/2)&\text{model I},\\
 (0,0)&\text{model II}.
 \end{cases}
$$

Set $U(p)=\operatorname{diag}(1,e^{ip\cdot\omega})$ and write the projector as

$$
 \widetilde P(p)=U(p)^\dagger P(p)U(p)
 =\tfrac12(I-\boldsymbol n(p)\cdot\boldsymbol\sigma).
$$

Write $p=(x,y)$ and $c_x=\cos(x/2),\ s_x=\sin(x/2)$, with $c_y,s_y$ defined analogously. Substitution of the [two Bloch projectors](#sec-2) gives the following expressions, where $\boldsymbol B$ for model I is now written in the transformed orbital basis.

$$
 \begin{aligned}
 \boldsymbol B&=\sqrt2(-2c_xc_y,\,2s_xs_y,\,\cos x-\cos y),\\
 D^2&=|\boldsymbol B|^2=6+\cos 2x+\cos 2y,\qquad
 \boldsymbol n_{\rm I}=\boldsymbol B/D,\\
 \boldsymbol n_{\rm II}&=(-\sin\alpha,-\cos\alpha,0),\qquad
 \alpha=\xi(\cos x+\cos y).
 \end{aligned}
 \tag{4.5}
$$

In model I, the first two components change sign when either coordinate is shifted by $2\pi$. In every expression involving $p+q$ below, we use a consistent lift to real coordinates, adding the momenta before substituting into (4.5). The full inner product $\boldsymbol n(p+q)\cdot\boldsymbol n(p)$ remains periodic in $p$.

Set $r_L(q)=e^{-iq\cdot\omega}z_L(q)$. Then $r_L$ is real. Indeed, $\widetilde P_{BA}(-p)=\widetilde P_{BA}(p)$, so the substitution $p\mapsto-p-q$ takes the product in (4.3), with the phase removed, to its complex conjugate. Whenever $r_L(q)\ge0$, we may take $(1,e^{iq\cdot\omega})/\sqrt2$ as an eigenvector for the largest eigenvalue. Consequently,

$$
 \boxed{\displaystyle
 \varepsilon_L(q)=\frac12-\frac12
 \big\langle\operatorname{tr}\widetilde P(p+q)\widetilde P(p)\big\rangle_L
 =\frac18\big\langle|\boldsymbol n(p+q)-\boldsymbol n(p)|^2\big\rangle_L .}
 \tag{4.6}
$$

If $r_L(q)<0$, the right side gives the other branch. We show below that $r_L(q)\ge0$ throughout $|q_j|\le\pi$ for model I and model II at $\xi=1$ when $L\ge3$. For arbitrary fixed $\xi\ne0$ the lower-branch formula holds near the origin.

**Normalized eigenmatrices.** Let $\mathcal D(q)_{xx}=e^{iq\cdot(R_x+\omega_{\alpha_x})}$. When $r_L(q)\ge0$ and $\lambda_{+,L}>0$, a normalized eigenmatrix for the lower branch is

$$
 A_L(q)=\frac{P\mathcal D(q)P|_{\mathcal K}}{\sqrt{2M\lambda_{+,L}(q)}} .
 \tag{4.7}
$$

We obtain this matrix by applying $V$ to the orbital eigenvector and normalizing. The matrices $A_L(q)$ at distinct momenta are mutually orthogonal, and $A_L(0)=I/\sqrt M$. For $q=2\pi n/L$, put $Q_n=P\operatorname{diag}(e^{iq\cdot R_x})P|_{\mathcal K}$. Uniformly near the origin,

$$
 \|A_L(q)\|_{\rm op}\le C M^{-1/2},\qquad
 \|\sqrt M A_L(q)-Q_n\|_{\rm op}\le C|q|,\qquad
 \|A_L(q)-Q_n/\sqrt M\|_{\rm HS}\le C|q|.
$$

These estimates use only the bound $C|q|$ on the differences between the two sets of phases and the relation $2\lambda_{+,L}=1-O(|q|^2)$ from (4.6). In model I, $Q_n/\sqrt M$ approximates $A_L(q)$ in Hilbert–Schmidt norm. Using its Rayleigh quotient directly to compute the quadratic dispersion coefficient would miss the first-order relative phase between the two orbitals.

### 4.3 Isolation of the first momentum star

Set $t=2\pi/L$, $s=\sin(\pi/L)$, and $S_q=\sin^2(q_1/2)+\sin^2(q_2/2)$. For $L\ge3$, we have $S_q\ge2s^2$ outside the origin and the first star. This is immediate if both coordinates are nonzero. If only one coordinate is nonzero and it lies at least two grid steps from the origin, then $L\ge4$ and $\sin^2(2\pi/L)=4s^2\cos^2(\pi/L)\ge2s^2$.

#### Model I

We first determine where (4.6) applies. With $Y_j=\cos(p_j+q_j/2)$, the product-to-sum identities for the half angles give

$$
 r_L(q)=\left\langle
 \frac{\cos(q_1/2)\cos(q_2/2)+Y_1Y_2}{D(p)D(p+q)}
 \right\rangle_L .
 \tag{4.8}
$$

For even $L$, the second term changes sign under $p_1\mapsto p_1+\pi$ and hence averages to zero. For odd $L$, expand the two factors of $1/[D(p)D(p+q)]$ in powers of $(\cos2p_1+\cos2p_2)/6$ and its translate, respectively. The contribution of total degree $j$ has absolute value at most $3^{-j}/6$, since the convolution of the coefficients of two copies of $(1-z)^{-1/2}$ is identically 1. After multiplication by $Y_1Y_2$, both frequencies are odd and the sum of their absolute values is at most $2j+2$. For the grid average to be nonzero, both frequencies must be multiples of $L$, which requires $j\ge L-1$. The total contribution of the second term is therefore at most $3^{1-L}/4$ in absolute value. The first term is at least $\sin^2(\pi/(2L))/8$, which is strictly larger. For $L=3$, compare $1/32$ with $1/36$. For $L\ge5$, use $\sin(\pi/(2L))\ge1/L$ and $3^{L-1}>2L^2$. This proves $r_L\ge0$, with strict positivity on the first star. The symmetries of (4.5)–(4.6) under coordinate interchange and reflection in either coordinate give exactly equal energies at all four momenta.

**Excluding the other momenta.** In this estimate $K_{\alpha\beta}(d)=P_{(0,\alpha),(d,\beta)}$ denotes the finite-torus kernel. In the quadratic form of $I/2-G$, each undirected edge contributes the weight $|K_{\alpha\beta}(d)|^2$ times the squared modulus of the difference between the amplitudes at its endpoints. Retain only the nearest-neighbor edges of the square lattice within each orbital and the four types of edges from $B$ to $A$ with displacements in $\{0,1\}^2$. Denote the respective weights per edge by $\kappa_A,\kappa_B$.

By symmetry and the bound $D\le\sqrt8$,

$$
 \sqrt{\kappa_A}
 =|K_{AA}(e_1)|=\frac1{2\sqrt2}
 \left\langle\frac{(\cos x-\cos y)^2}{D}\right\rangle_L
 \ge\frac18.
$$

Here we used the fact that for $L\ge3$, $\langle(\cos x-\cos y)^2\rangle_L=1$. Let $I_0,I_1,I_2$ be the grid averages of $1,\cos x,\cos x\cos y$, respectively, each divided by $D$ before averaging. Substituting the four monomials of the periodic projector entry $P_{BA}$ gives

$$
 \kappa_B=(I_0+I_2)^2/4+I_1^2>1/24 .
$$

The four displacements give the same modulus because the two phases $e^{\pm i\pi/4}$ are orthogonal. The strict form of Jensen’s inequality gives $I_0>1/\sqrt6$, since $D^2$ is nonconstant and has mean 6. Moreover, $D^2=4+2\cos^2x+2\cos^2y$. In the Laplace integral representation of $1/D$, the integrand for $I_2$ is a positive weight times $\langle\cos x\,e^{-2u\cos^2x}\rangle_{x,L}^2$. Thus $I_2\ge0$.

The retained intraorbital edges contribute $4\kappa_A S_q I$ to each momentum block. The four types of interorbital edges contribute diagonal entries $4\kappa_B$ and off-diagonal entries of modulus $4\kappa_B\cos(q_1/2)\cos(q_2/2)$. The arithmetic–geometric mean inequality yields $1-\cos(q_1/2)\cos(q_2/2)\ge S_q/2$. Hence

$$
 \varepsilon_L(q)\ge(4\kappa_A+2\kappa_B)S_q>\tfrac7{48}S_q
 \quad(q\ne0),\qquad
 \varepsilon_L^{\rm hi}(q)\ge4\kappa_B .
 \tag{4.9}
$$

At $q=0$, the upper branch satisfies the stronger bound $\varepsilon_L^{\rm hi}(0)\ge8\kappa_B>1/3$.

We next bound the energy on the first star from above. Using $D\ge2$ and $|\boldsymbol B'-\boldsymbol B|^2=(D'-D)^2+D'D|\boldsymbol n'-\boldsymbol n|^2$, where primes denote a momentum shift by $te_1$, we obtain

$$
 \begin{aligned}
 \varepsilon_L(te_1)
 &\le\frac1{32}\big\langle|\boldsymbol B'-\boldsymbol B|^2\big\rangle_L\\
 &=\frac{16\sin^2(t/4)+4\sin^2(t/2)}{32}
 =\frac{1+\sec^2(t/4)}8\,s^2\le\frac7{24}s^2 .
 \end{aligned}
$$

The second line follows by averaging (4.5) separately over $y$ and $x$. This upper bound is less than $1/3$ and lies strictly below the lower bound in (4.9) for every other nonzero momentum. The lowest eigenvalue at each momentum of the first star is simple, so the total multiplicity is four.

#### Model II

Equation (4.3) separates in the two coordinates. For arbitrary $\xi$,

$$
 \begin{aligned}
 F_L(v)&=\frac1L\sum_{j=0}^{L-1}
 \cos\!\left(2\xi\sin(v/2)\sin(2\pi j/L+v/2)\right),\\
 u_L&=\tfrac14,\quad z_L=\tfrac14 F_L(q_1)F_L(q_2),\qquad
 \varepsilon_L(q)=\tfrac14(1-|F_L(q_1)F_L(q_2)|).
 \end{aligned}
 \tag{4.10}
$$

The substitution $p\mapsto-p-v$ cancels the imaginary part of the exponential sum. Take $\xi=1$ and $L\ge3$. The mean square of the sine on this grid is $1/2$. For $|w|\le2$, the bounds $\tfrac12\sin^2(1)w^2\le1-\cos w\le w^2/2$ give

$$
 \sin^2(1)\sin^2(v/2)\le 1-F_L(v)\le\sin^2(v/2).
$$

The upper bound is strict when $v\ne0$, so $0<F_L(v)<1$ for such momenta. If $v$ lies at least two grid steps from the origin, then $1-F_L(v)\ge2\sin^2(1)s^2>s^2$. If both coordinates are nonzero, the product is strictly smaller than either factor. Thus the largest nontrivial product is attained only on the first star, and the upper branch is bounded below by $1/4$. This proves the exact identification of the gap in (4.2) and its fourfold degeneracy.

**The smallest size.** For $L=2$, the two branches of model I at $q=0,(\pi,0),(0,\pi),(\pi,\pi)$ have values $(0,1/4),(1/4,1/4),(1/4,1/4),(3/8,3/8)$, respectively. Thus the gap is $g/4$ with multiplicity five. In model II with $\xi=1$, the identity $F_2(\pi)=\cos2$ gives a gap of $g(1-|\cos2|)/4$ with multiplicity two.

### 4.4 Quadratic and quartic coefficients from momentum integrals

Let $\langle\cdot\rangle$ denote integration over $[0,2\pi]^2$ divided by $(2\pi)^2$. Replacing the grid average in (4.3) by this integral introduces an error of $O(e^{-\mu L})$ in each eigenvalue, uniformly over all allowed $q$. Indeed, [analyticity of the projector](#sec-2) gives a uniform bound in a fixed complex strip, and a real shift by $q$ preserves this bound. The only additional Fourier coefficients retained by the grid average are those for which both frequencies are multiples of $L$. Summing the exponential tail and applying the eigenvalue perturbation bound for Hermitian matrices gives the assertion.

Expand (4.6) in a Taylor series near the origin. In integration by parts, the two factors acquire the same sign at the boundary, so the boundary terms cancel. Reflection symmetry and symmetry under coordinate interchange then give

$$
 \begin{aligned}
 \varepsilon(q)&=\tfrac18\langle|(q\cdot\nabla)\boldsymbol n|^2\rangle
 -\tfrac1{96}\langle|(q\cdot\nabla)^2\boldsymbol n|^2\rangle+O(|q|^6),\\
 a&=\tfrac18\langle|\boldsymbol n_x|^2\rangle,\qquad
 b=-\tfrac1{96}\langle|\boldsymbol n_{xx}|^2\rangle,\qquad
 c=-\tfrac1{16}\langle|\boldsymbol n_{xy}|^2\rangle .
 \end{aligned}
 \tag{4.11}
$$

Subscripts denote partial derivatives. For the mixed term we used $\langle\boldsymbol n_{xx}\cdot\boldsymbol n_{yy}\rangle=\langle|\boldsymbol n_{xy}|^2\rangle$.

**Reduction of the integrals for model I.** Set $X=\cos 2x,\ Y=\cos 2y,\ S=6+X+Y$ and write $J=\langle S^{-1}\rangle,\ Q=\langle S^{-2}\rangle$. We obtain

$$
 \boxed{\displaystyle
 a=\frac J4,\qquad b=-\frac{39Q/2-7J/4}{96},\qquad
 c=-\frac{29Q/2-9J/4}{16}.}
 \tag{4.12}
$$

First, (4.5) gives

$$
 |\boldsymbol n_x|^2
 =\frac{2-X-\cos x\cos y}{S}-\frac{1-X^2}{S^2}.
$$

The term containing $\cos x\cos y$ averages to zero by the shift $x\mapsto x+\pi$. Applying the identity

$$
 \langle(1-X^2)\partial_X f(X,Y)\rangle=\langle X f(X,Y)\rangle
 \tag{4.13}
$$

to the last term gives $\langle|\boldsymbol n_x|^2\rangle=2J$. Integrating $\partial_x[\sin(2x)f(X,Y)]$ gives (4.13).

For the quartic terms, put $U=1-X^2,\ V=1-Y^2$. Differentiating $\boldsymbol n=S^{-1/2}\boldsymbol B$ twice and dropping terms that change sign when either $x$ or $y$ is shifted by $\pi$ gives

$$
 \begin{aligned}
 \langle|\boldsymbol n_{xx}|^2\rangle
 &=\left\langle\frac{5/4+X}{S}+\frac{4X^2-16X}{S^2}
       +\frac{(2X-20)U}{S^3}-\frac{3U^2}{S^4}\right\rangle,\\
 \langle|\boldsymbol n_{xy}|^2\rangle
 &=\left\langle\frac1{4S}+\frac{(2-Y)U+(2-X)V}{S^3}
       -\frac{3UV}{S^4}\right\rangle .
 \end{aligned}
$$

To derive the first line, take $f=S^{-1/2}$, expand the square, and integrate the term containing $\partial_x|\boldsymbol B_x|^2$ by parts. This gives $\langle f^2|\boldsymbol B_{xx}|^2+(2f_x^2-4ff_{xx})|\boldsymbol B_x|^2+f_{xx}D_{xx}\rangle$. Repeated use of (4.13) then reduces the two lines above, respectively, to

$$
 \left\langle\frac{5/4+X}{S}+\frac{5/2-6X-X^2}{S^2}\right\rangle,\qquad
 \left\langle\frac1{4S}+\frac{-2X+XY/2}{S^2}\right\rangle .
$$

Substituting $\langle X/S^2\rangle=(J-6Q)/2$, $\langle X^2/S^2\rangle=Q+\langle X/S\rangle$, and $\langle XY/S^2\rangle=17Q-3J$ gives (4.12). The last identity follows from $(X+Y)^2=(S-6)^2$.

Both integrals can also be evaluated by series with positive terms. The constant term of $(X+Y)^{2j}$ is $\binom{2j}{j}^2/4^j$, and odd powers have zero average. Thus

$$
 w_j=\frac{\binom{2j}{j}^2}{144^j},\qquad
 J=\frac16\sum_{j\ge0}w_j=\frac{\mathbf K(1/9)}{3\pi},\qquad
 Q=\frac1{36}\sum_{j\ge0}(2j+1)w_j .
$$

Here $\mathbf K(m)=\int_0^{\pi/2}(1-m\sin^2 u)^{-1/2}\,du$. Termwise expansion gives the formulas above, with $w_{j+1}/w_j<1/9$.

**The full limiting dispersion of model II.** Let $J_0(z)=\langle\cos(z\sin x)\rangle_x$ be the Bessel function of order zero. By (4.10),

$$
 \begin{aligned}
 \varepsilon(q)&=\tfrac14\left(1-
 \left|J_0(2\xi\sin(q_1/2))J_0(2\xi\sin(q_2/2))\right|\right),\\
 a&=\xi^2/16,\qquad b=-\xi^2/192-\xi^4/256,\qquad c=-\xi^4/64.
 \end{aligned}
$$

Fix $\xi\ne0$. We have $|J_0(z)|<1$ for every real $z\ne0$ because the unit complex number $e^{iz\sin x}$ has nonconstant phase. Thus the limiting dispersion vanishes only at the origin. In a small neighborhood of the origin, $\varepsilon(q)$ lies between the two bounds $(1\pm1/4)a|q|^2$. Outside this neighborhood it has a uniform positive lower bound. From the second star onward, $|q|^2\ge2t^2$. Even after accounting for the exponentially small grid error, (4.2) and the fourfold degeneracy therefore hold for every fixed $\xi\ne0$ and all sufficiently large $L$.

**Single-pair levels at bounded rescaled energy.** Both models satisfy $\varepsilon_L(q)\ge c_0|q|^2$ and $\varepsilon_L^{\rm hi}(q)\ge c_0$ for $|q_j|\le\pi$, with $c_0>0$ independent of all sufficiently large $L$. The first bound follows from (4.9) in model I and from the preceding division into two regions in model II. Thus single-pair levels with bounded $L^2 E/g$ can arise only from $q=2\pi n/L$ with bounded integer vectors $n$. Each such $n$ contributes one state. By (4.1),

$$
 L^2\varepsilon_L(2\pi n/L)
 =4\pi^2a |n|^2+\frac{16\pi^4}{L^2}
 \big[b(n_1^4+n_2^4)+c n_1^2n_2^2\big]+O_n(L^{-4}).
$$

In the limiting spectrum, the multiplicity of $4\pi^2 a\,m$ is therefore the number of ordered, signed integer solutions of $n_1^2+n_2^2=m$. For any fixed upper endpoint outside the limiting spectrum, this sequence accounts for all levels below that endpoint, including their multiplicities. At finite size, the quartic terms can split the energies of distinct symmetry orbits with the same $m$.

### 4.5 Quantum metric, inverse pair mass, and stiffness

For one lower band per spin, the Brillouin-zone average of the minimal quantum metric is

$$
 \mathcal G_{ij}^{\min}
 =\tfrac12\left\langle\operatorname{tr}
    (\partial_i\widetilde P)(\partial_j\widetilde P)\right\rangle
 =\tfrac14\langle\partial_i\boldsymbol n\cdot\partial_j\boldsymbol n\rangle
 =2a\delta_{ij}.
$$

The chosen embedding attains the minimum. Replacing $\omega$ by $\omega+d$ multiplies the $BA$ entry by $e^{-ip\cdot d}$. The linear correction to the metric integrates to zero because $\widetilde P_{BA}(p)$ is even. The remaining increment is the positive semidefinite matrix $\langle|\widetilde P_{BA}|^2\rangle d_i d_j$. A change of embedding acts on the pairing matrix by unitary conjugation and leaves its eigenvalues unchanged. In model I, using the metric of the periodic embedding in place of the minimum would overestimate the curvature along the coordinate axes.

According to [Eqs. (E18)–(E23) of Herzog-Arbeitman et al.](https://arxiv.org/pdf/2209.00007#page=40), the quadratic coefficient of the pair energy is $g\mathcal G^{\min}/N_L$, where the effective number of orbitals is $N_L=2$ here. The inverse mass is the Hessian with respect to the total pair momentum, so

$$
 (m_{\rm pair}^{-1})_{ij}=2ga\,\delta_{ij}=g\mathcal G^{\min}_{ij}.
$$

In model I, $(m_{\rm pair}^{-1})_{11}/g=0.0858050312886\ldots$, in agreement with the [numerical value reported after Fig. 2 by Gao et al.](https://arxiv.org/pdf/2506.18969v4#page=4). In model II, the corresponding value is $\xi^2/8$ in each direction, and the trace over both directions is $\xi^2/4$.

**Curvature with respect to the electronic twist.** Write $C_{k,L}=E_k''(0)$ for the curvature of the minimum energy of the sum of squares in the balanced sector. We differentiate with respect to the phase angle acquired by an electron on one circuit. For a single pair with a simple zero-field ground state, the exact finite-size formula is

$$
 C_{1,L}=\frac g{L^2}\langle|\boldsymbol n_x|^2\rangle_L .
 \tag{4.14}
$$

To verify (4.14), set $A=\theta/L$ and $\delta=Ae_1$. The ground state at zero twist is simple, so for fixed $L$ it remains in the zero-total-momentum block near the origin. Replace the two projectors in (4.3) by $P(p+\delta),P(p-\delta)$. After removing the phase $2\delta\cdot\omega$, the substitution $p\mapsto-p$ shows that the off-diagonal entry is real. It is positive near zero. The diagonal entries differ by $O_L(A^2)$ because the orbital weights are even functions of $A$ and coincide at zero field. This difference affects the largest eigenvalue only at order $O_L(A^4)$.

We must also include the [one-body term in the sum of squares](#sec-2). Its deviation from $gI/2$ is $O_L(A^2)$. The quadratic term has zero expectation in the zero-field single-pair ground state because the two orbital weights always sum to 1 and the ground state has equal mean occupation on the two orbitals. Thus, through second order, the ground-state energy is given by $g\langle|\boldsymbol n(p+\delta)-\boldsymbol n(p-\delta)|^2\rangle_L/8$, which immediately yields (4.14). This argument also covers model I for odd $L$.

Finally, we use the [finite-size formula (S3) of Wang, Braunstein, and Wang](https://arxiv.org/pdf/2610.24877#page=16). At full filling the two spins have equal local weights, so $C_{M,L}=0$. In each balanced sector with a unique ground state, setting $\nu=k/M$ gives

$$
 C_{k,L}=g\frac{M}{M-1}\nu(1-\nu)\langle|\boldsymbol n_x|^2\rangle_L
 \ \longrightarrow\ 8ga\nu(1-\nu)
 =4\nu(1-\nu)(m_{\rm pair}^{-1})_{11}.
$$

The limit is taken along sequences for which the filling converges. [Herzog-Arbeitman, Khalaf, and Han, Eqs. (5), (27), and (54)](https://arxiv.org/pdf/2608.27446#page=5) define the stiffness as $\lim C_{k,L}/4$, whereas [Wu, Li, and Yao, Eqs. (S112)–(S114)](https://arxiv.org/pdf/2608.26245v2#page=26) use $\lim C_{k,L}$. The two formulas for quantum geometric nesting agree once the twist convention is specified. Differentiating twice with respect to the pair twist $2\theta$ gives one quarter of the curvature with respect to the electronic twist $\theta$.

### 4.6 Numerical checks of the dispersion and curvature

From the repository root, run `python -B supplementary/Flat-band-superconductivity/checks/dispersion/verify.py`. The only dependency is NumPy. Starting from the periodic projector, the [script](../../supplementary/Flat-band-superconductivity/checks/dispersion/verify.py) performs two discrete Fourier transforms and scans 17 sizes for each model, counting the multiplicity of the lowest positive energy at each size. It cross-checks the results by direct momentum summation in (4.3) and, where applicable, by (4.6) at every momentum for $2\le L\le8$ and at four representative points for larger sizes. It also recomputes (4.11) independently by Fourier differentiation over a period of $4\pi$ and checks (4.14) by finite differences using the full single-pair block at zero total momentum for $L=2,3,4,5$.

In this calculation the maximum absolute discrepancy between the two methods was below $4\times10^{-15}$ for energies and matrix entries and below $10^{-17}$ for the three dispersion coefficients. For the curvature with respect to $A$, the maximum discrepancy was below $3\times10^{-10}$. All calculations used $g=1$. In the [results table](../../supplementary/Flat-band-superconductivity/checks/dispersion/gaps.csv), `L4_after_leading` gives $L^4[\Delta_1(0)/g-4\pi^2a/L^2]$ for comparison with $16\pi^4b$ in the `quartic` column. The analytic bounds establish the single-pair multiplicities in the stated size ranges. To decide whether these account for the full first excited space, we must still control all sectors of pseudospin deficit at least two.

<a name="sec-5"></a>

## 5. The many-body gap and the complete low-energy spectrum

The energy bound at fixed pseudospin reduces the comparison to a finite set of deficits. For each such deficit we can count the low-energy states at a fixed number of electron pairs, then use the exact raising operator to recover the spectrum at arbitrary filling.

### 5.1 Gap equality and the limiting spectrum

Let $H_k$ denote the [sum of squared density differences](#sec-3) at zero twist with $k$ electrons of each spin. To emphasize the dependence on the side length, we now write $\Delta_k(L)$ for the zero-twist gap previously denoted by $\Delta_k(0)$. The statements below apply to model I and to model II for any fixed real $\xi\ne0$.

**Theorem 5.1 (Exact equality of gaps at finite size).** There is a threshold $L_0$ depending only on the model such that

$$
 \boxed{\ \Delta_k(L)=\Delta_1(L)
 \qquad(L\ge L_0,\quad 1\le k\le M-1).\ } \tag{5.1}
$$

At the first positive energy the entire eigenspace is the image of the single-pair eigenspace under $(\eta^+)^{k-1}$. In particular the multiplicity is four, with one state for each momentum in the first star. Both the equality and the eigenspace statement hold at fixed total electron number $2k$ when the spin populations are allowed to vary. The compactness argument gives no explicit value for $L_0$.

We prove the equality by counting all levels in a fixed window on the scale $g/L^2$. Write $P_{0\alpha,d\beta}$ for the infinite-lattice projector kernel, with $\alpha,\beta$ the orbital labels. Let $K(q)$ be the infinite-volume limit of the pairing matrix $h_L(q)$, and let $Q(n)$ denote the quadratic energy on the integer momentum lattice. In terms of the Hessian of the dimensionless dispersion,

$$
 K_{\alpha\beta}(q)=\sum_{d\in\mathbb Z^2}
 |P_{0\alpha,d\beta}|^2 e^{iq\cdot d},\qquad
 \varepsilon(q)=\tfrac12-\lambda_{\max}(K(q)),\qquad
 Q(n)=2\pi^2 n^{\mathsf T}\nabla^2\varepsilon(0)n .
 \tag{5.2}
$$

For the two bands the dispersion calculated above gives $Q(n)=4\pi^2a|n|^2$, a positive definite quadratic form. Thus $\omega_*=\min_{n\in\mathbb Z^2\setminus\{0\}}Q(n)=4\pi^2a$ and $L^2\Delta_1(L)/g\to\omega_*$.

**Theorem 5.2 (The full low-energy window).** Measure energies in units of $g/L^2$. Fix $0<B<\infty$ outside the set of finite sums of values of $Q$ at nonzero integer momenta. In $[0,B]$, the spectrum of $H_k$ converges, uniformly in $k$ and with multiplicities, to

$$
 \left\{\ \sum_{i=1}^{r}Q(n_i):
 0\le r\le \min(k,M-k),\
 n_i\in\mathbb Z^2\setminus\{0\},\
 \sum_i Q(n_i)\le B\ \right\}. \tag{5.3}
$$

Momenta are counted as **unordered multisets with repetitions allowed**. Distinct multisets count separately even if they have the same energy. The empty multiset corresponds to the unique zero-energy state. Uniform convergence means that for every admissible $k$ the two counts agree once $L$ is sufficiently large, with a common size threshold, and the maximum discrepancy between levels paired in increasing order tends to zero uniformly over these fillings. In particular, $k$ may grow with $L$.

At fixed pseudospin $M/2-r$, only the terms of (5.3) with exactly $r$ nonzero momenta occur. For each fixed $r$ the minimum energy is $(r\omega_*+o(1))g/L^2$. This gives a strict ordering of the sector minima for any fixed finite range of deficits and sufficiently large $L$.

#### The comparison with multipair states

[Herzog-Arbeitman et al.](https://arxiv.org/pdf/2209.00007#page=3) derived the effective Hamiltonians for a single pair and for density excitations. The exact raising operator puts this branch at every interior filling and yields $\Delta_k\le\Delta_1$. For the spin-$1/2$ Heisenberg ferromagnet, [Nachtergaele, Spitzer, and Starr](https://arxiv.org/abs/1509.00907) proved asymptotic ordering of the sector minima in large boxes and counted low-energy spin waves. Here the states are matrices on exterior powers of a band spanned by nonorthogonal projected orbitals. Restricting to configurations with paired occupations in an orthonormal basis would omit part of that space, as discussed in the [comparison with related spectral results](../../supplementary/Flat-band-superconductivity/低能谱查新.md).

We first form approximate eigenmatrices from products of the single-pair modes. To show that they account for every low-energy direction, we need a uniform estimate on configurations where two pairs approach each other. After this estimate, a compactness argument reduces the counting problem to finitely many Fourier modes.

### 5.2 From pseudospin deficit to fixed particle number

In the zero-field band $\mathcal K=\operatorname{ran}P$, put $p=\|f_x\|^2=1/2$ and $u_x=f_x/\sqrt p$. With $F_x=|f_x\rangle\langle f_x|$, the [projector estimates](#sec-2) give

$$
 \sum_x F_x=I,\quad
 |\langle u_x,u_y\rangle|\le C e^{-c\,d(x,y)}, \tag{5.4}
$$

where $d$ is the distance between unit cells on the torus. Moreover, a finite set of short edge types with overlap moduli uniformly bounded away from zero connects the two orbital types and generates unit translations.

First fix $r\ge1$ and let $L\to\infty$. In the intermediate problem $H_r$ there are $r$ electrons of each spin. Its pseudospin deficits range from zero to $r$ for $L$ sufficiently large. We will isolate deficit $r$ by subtracting the multiplicities for $H_{r-1}$. The identification $\bigwedge^r\mathcal K\otimes\overline{\bigwedge^r\mathcal K}\simeq\operatorname{End}(\bigwedge^r\mathcal K)$ represents each state by a matrix $A$ with Hilbert–Schmidt norm $\|\cdot\|_2$. In this representation,

$$
 \mathscr H_r A=\frac{H_r}{g}A=
 \frac12\sum_x [\mathrm d\Gamma(F_x),[\mathrm d\Gamma(F_x),A]],
 \qquad
 \mathcal E(A)=\tfrac12\sum_x\|[\mathrm d\Gamma(F_x),A]\|_2^2. \tag{5.5}
$$

Let $N_x=\mathrm d\Gamma(|u_x\rangle\langle u_x|)$ be the occupation projector and set $b_x=\|[N_x,A]\|_2$. Then $\sum_x b_x^2=2\mathcal E(A)/p^2$.

We need the [zero-field hopping estimate along a path](#sec-3) at a specified displacement. Define

$$
 B_{xy}(A)=[\mathrm d\Gamma(|u_x\rangle\langle u_y|),A].
$$

For any cell displacement $d$, choose coordinate representatives of minimal absolute value. With the orbital types fixed at both endpoints, we have

$$
 \sum_{x\ {\rm of\ fixed\ type}}\|B_{x,x+d}(A)\|_2^2
 \le C(1+|d|)^2\mathcal E(A). \tag{5.6}
$$

The notation $x+d$ includes the prescribed final orbital type. Choose a path of short edges of length at most $C(1+|d|)$ and take all its translates. Cauchy–Schwarz supplies one factor of the length, and summing the visits over the translates supplies the other. At zero twist the two families of projected orbitals coincide, so the path can visit periodic images of its starting point. No lower bound on the overlap of the two endpoints is required.

### 5.3 Commutator bounds for long-wavelength pair modes

Write $T$ for the map from orbital amplitudes to single-pair matrices, denoted by $V$ in the dispersion calculation. Since $F_x^2=p F_x$,

$$
 \mathscr H_1 C=pC-\sum_x F_x\operatorname{tr}(F_x C)
              =p C-TT^\dagger C,\qquad Tz=\sum_x z_x F_x.
$$

With $K_L(q)=h_L(q)$, the momentum blocks of $T^\dagger T$ satisfy $K_L(q)=K(q)+O(e^{-cL})$ on the allowed grid. Equivalently, when the periodized kernel is squared in modulus, products of distinct periodic images are exponentially small and the squares of the individual images sum to the symbol in (5.2).

The row sum of $T^\dagger T$ is $p$. At $q=0$ the largest eigenvalue of $K(0)$ is $p$, simple with eigenvector $(1,1)^{\mathsf T}$. By (5.4), $K(q)$ is analytic near zero and $K(-q)=\overline{K(q)}$, so the corresponding dispersion is real analytic and even. A useful lower bound follows from the overlap graph alone. For a unit vector $v$ in the two-dimensional orbital space,

$$
 v^\dagger(pI-K(q))v=
 \frac12\sum_{\alpha,\beta,d}|P_{0\alpha,d\beta}|^2
     |v_\alpha-e^{iq\cdot d}v_\beta|^2 . \tag{5.7}
$$

Starting from a component $v_\alpha$ of largest modulus, follow the short paths to the same orbital type in each of the two neighboring cells. Telescoping the differences gives the lower bound $c\sum_j|1-e^{iq_j}|^2$ on the right side. Thus the graph also explains the positivity of $Q$ and the absence of other zero momenta. For fixed $n\in\mathbb Z^2$ and $q_n=2\pi n/L$, write $\epsilon_{n,L}=\varepsilon_L(q_n)$. Then

$$
 \epsilon_{n,L}=p-\lambda_{\max}(K_L(q_n)),\qquad
 L^2\epsilon_{n,L}\longrightarrow Q(n).
$$

For the many-body construction denote the normalized lower-branch eigenmatrix $A_L(q_n)$ by $C_n$, so that $\mathscr H_1 C_n=\epsilon_{n,L} C_n$. Its expansion in the projected densities is

$$
 C_n=M^{-1/2}\sum_x e^{iq_n\cdot r_x}v_{\alpha_x,L}(q_n)F_x,\qquad
 v_{\alpha,L}(q_n)=1+O_n(L^{-1}). \tag{5.8}
$$

Here $r_x,\alpha_x$ are the cell and orbital labels. To obtain the coefficients, take a unit eigenvector of $K_L$ for its largest eigenvalue, choose its phase so that it is close to $(1,1)^{\mathsf T}/\sqrt2$, and divide by $\sqrt{\lambda_{\max}(K_L)}$, using $p=1/2$. For any fixed finite set of distinct $n$ and all sufficiently large $L$, the matrices $C_n$ are pairwise orthogonal, and $C_0=I/\sqrt M$.

Let $D_n$ be the diagonal operator on the physical space with entries $e^{iq_n\cdot r_x}$. By (5.8) and compression,

$$
 \|C_n\|\le C_n'/\sqrt M,\qquad
 \|C_n-M^{-1/2}PD_nP\|_2=O_n(L^{-1}). \tag{5.9}
$$

An unsubscripted norm denotes the operator norm. We also need a sharper bound on commutators. Write $Z_{x,n}=[F_x,C_n]$. For any complex array $a$,

$$
 \left\|\sum_x a_x Z_{x,n}\right\|_2
    \le \frac{C_n'}{L\sqrt M}\|a\|_{\ell^2}. \tag{5.10}
$$

Indeed, $(C_n-M^{-1/2}e^{iq_n\cdot r_x})f_x$ and the corresponding vector for the adjoint both have norm at most $C_n'/(L\sqrt M)$. The coefficients in (5.8) differ from 1 by at most $C_n'/L$, and for the remaining term we use $\|(D_n-e^{iq_n\cdot r_x})f_x\|\le C_n'/L$, which follows from (5.4). Write $Z_{x,n}$ as the difference of $|f_x\rangle\langle z_x|$ and $|z'_x\rangle\langle f_x|$, where both small vectors satisfy the bound just obtained. The matrix with columns $f_x$ has operator norm 1, and the other matrix has Hilbert–Schmidt norm at most $\|a\|_{\ell^2}\max_x\|z_x\|$. This proves (5.10).

### 5.4 Multipair eigenstates to leading order

Let $\Pi$ be the orthogonal projection onto the antisymmetric subspace of $\mathcal K^{\otimes r}$. Until we isolate the lowest-weight subspace, we include zero momenta. For an unordered multiset $\mathbf n=(n_1,\ldots,n_r)$ define

$$
 W_{\mathbf n}
  =\left.\Pi(C_{n_1}\otimes\cdots\otimes C_{n_r})\Pi
                    \right|_{\wedge^r\mathcal K}. \tag{5.11}
$$

Simultaneously permuting the factors on the left and right cancels the two antisymmetry signs, so (5.11) depends only on the multiset. For fixed $\mathbf n,\mathbf m$,

$$
 \langle W_{\mathbf n},W_{\mathbf m}\rangle_{\rm HS}
 =\mathbf1_{\{\mathbf n=\mathbf m\}}
       \frac{\prod_b k_b!}{(r!)^2}+O_{\mathbf n,\mathbf m}(M^{-1}), \tag{5.12}
$$

where $k_b$ is the multiplicity of the label $b$ in $\mathbf n$.

To prove (5.12), expand both copies of $\Pi$ in the trace defining the inner product. This gives two permutations $\sigma,\tau$. If $\sigma\tau=1$, contracting the factors individually gives a product of single-pair inner products. A nonzero contribution requires the two label lists to agree after permutation, and its sign is positive. If $\sigma\tau\ne1$, decompose the product into traces along cycles. Each cycle of length $l$ contains $2l$ matrices, so (5.9) bounds the absolute value of its trace by $C M^{1-l}$. At least one cycle then has length greater than 1, and the total contribution is $O(M^{-1})$.

For the residual of each product state we claim the bound

$$
 \left\|\left(\mathscr H_r-\sum_{j=1}^r\epsilon_{n_j,L}\right)
                         W_{\mathbf n}\right\|_2
       \le C_{\mathbf n} L^{-2} M^{-1/2}. \tag{5.13}
$$

Write $\mathrm d\Gamma(F_x)$ as a sum of one-body operators on the tensor product. This sum commutes with $\Pi$. When the two commutators act on the same factor, they give precisely the single-pair energy. When they act on distinct factors, we must bound the Hilbert–Schmidt norm of $\sum_x Z_{x,n_i}\otimes Z_{x,n_j}$. Expanding the second factor in any orthonormal basis and applying (5.10) column by column gives the upper bound

$$
 \frac{C}{L\sqrt M}\Big(\sum_x\|Z_{x,n_j}\|_2^2\Big)^{1/2}
 =\frac{C\sqrt{2\epsilon_{n_j,L}}}{L\sqrt M}.
$$

The remaining factors have norm 1, and compression on the left and right cannot increase the norm. This proves (5.13).

Equations (5.12)–(5.13) show that each fixed momentum multiset contributes one approximate eigendirection. These directions are asymptotically orthogonal, and the error tends to zero even after multiplication by $L^2$. We must now prove that there are no additional low-energy directions.

### 5.5 Low-energy states cannot concentrate near collisions

The product construction could miss a low-energy state whose weight is concentrated at separations small compared with $L$. We estimate this weight directly on the projected orbitals. Throughout the argument $r$ is fixed, $\|A\|_2=1$, and $L^2\mathcal E(A)\le B$. Unless indicated otherwise the constants may depend on the model, $r$, and $B$.

#### 5.5.1 A discrete gradient estimate for two occupied orbitals

We first show that for $x\ne y$,

$$
 1-|\langle u_x,u_y\rangle|^2\ge c>0\qquad(L\ \text{sufficiently large}). \tag{5.14}
$$

By (5.4), it suffices to check finitely many displacements on the infinite lattice. For orbitals of the same type in different cells, proportional columns would force a nonconstant translation phase to be constant on an open set where the corresponding diagonal entry of the projector is nonzero. This is impossible. For orbitals of different types in model I, the ratio of the two diagonal entries of the Bloch projector is nonconstant. In model II, proportionality would require $e^{i\xi(\cos q_1+\cos q_2)}$ to be a single Fourier monomial of constant modulus, contradicting $\xi\ne0$. This proves (5.14).

For $x\ne y$, write

$$
 v_{y|x}=\frac{u_y-\langle u_x,u_y\rangle u_x}
                  {\sqrt{1-|\langle u_x,u_y\rangle|^2}},\qquad
 G(x,y)=\|a(v_{y|x})a(u_x) A\|_2 .
$$

Here $a(v)$ annihilates a particle on the output side of $A$. Define $G(x,x)$ to equal $G(x,\hat x)$, where $\hat x$ is the other orbital in the same cell. Using (5.14), the identity $a(u_x)^2=0$, and two applications of (5.4), we obtain

$$
 \sum_{x,y}G(x,y)^2\le C_r. \tag{5.15}
$$

Indeed, $\sum_{x\ne y}\|a(u_y)a(u_x)A\|_2^2=r(r-1)/p^2$, and the additional diagonal terms satisfy $\sum_x G(x,x)^2\le\sum_{x\ne y}G(x,y)^2$.

**Lemma 5.3.** In the second coordinate, let $y\sim z$ denote either a change of orbital type within a cell or a step between neighboring cells at fixed orbital type. Then

$$
 \sum_x\sum_{y\sim z}|G(x,y)-G(x,z)|^2
          \le C_r\mathcal E(A). \tag{5.16}
$$

**Proof.** If $y=x$ or $z=x$, replace that endpoint by $\hat x$. It therefore suffices to consider $y,z\ne x$ at bounded distance from each other. If the points coincide, there is nothing to estimate. Choose a unit phase $\alpha$ so that $\langle v_{y|x},\alpha v_{z|x}\rangle$ is real and nonnegative, and let $w$ be the unit vector obtained by normalizing $v_{y|x}+\alpha v_{z|x}$. This sum has norm at least $\sqrt2$. The reflection $S=I-2|w\rangle\langle w|$ fixes $u_x$ and sends $v_{y|x}$ to $-\alpha v_{z|x}$. Let $U=\exp(i\pi \mathrm d\Gamma(|w\rangle\langle w|))$ be its action on the $r$-particle space. Moving the reflection past the two annihilation operators and using unitary invariance of the norm gives

$$
 \begin{aligned}
 |G(x,y)-G(x,z)|
 &\le \|a(u_x)(UAU^\dagger-A)\|_2\\
 &\le \pi\,\|a(u_x)[\mathrm d\Gamma(|w\rangle\langle w|),A]\|_2 .
 \end{aligned} \tag{5.17}
$$

The last line follows by integration along the one-parameter unitary group. Since $w\perp u_x$, the operator $a(u_x)$ in the integrand passes through the unitary on the left, which then acts on the space of $r-1$ particles without changing the norm.

It is essential to retain $a(u_x)$ in (5.17) until we sum over $x$. By (5.4) and (5.14), we can write

$$
 w=c_y u_y+c_z u_z+c_x u_x,\qquad
 |c_y|+|c_z|\le C,\quad |c_x|\le C e^{-c d(x,y)}.
$$

All coefficients in the expansion of the rank-one projector in (5.17) are bounded. For the four terms without an $x$ index, fix $i,j\in\{y,z\}$. Then

$$
 \sum_x\|a(u_x)B_{ij}(A)\|_2^2
       =\frac r p\|B_{ij}(A)\|_2^2 .
$$

This bounds the required subsum. Applying (5.6) to the finitely many local displacements gives a total of at most $C_r\mathcal E(A)$. The possible endpoint pairs after substitution of $\hat x$ still involve only finitely many displacements, with bounded multiplicity for fixed $x$.

For the terms with an $x$ index we can use $\|a(u_x)\|\le1$ directly. Their coefficients are exponentially small. Summing over the displacement $y-x$ and applying (5.6) separately to $B_{xy},B_{yx},B_{xz},B_{zx},B_{xx}$ bounds the total contribution by

$$
 C_r\mathcal E(A)\sum_{d\in\mathbb Z^2}(1+|d|)^2 e^{-c|d|}.
$$

Adding the two groups proves (5.16) and completes the proof.

#### 5.5.2 Excluding concentration by averaging over translations

By (5.16) and telescoping along coordinate paths, for any integer translation $h$ we have

$$
 \sum_{x,y}|G(x,y+h)-G(x,y)|^2
             \le C_r |h|_1^2\mathcal E(A).
$$

Take $0<\delta<a<1/4$. Bound $G(x,y)^2$ by twice the square of its translate plus twice the square of the difference. Sum over $d(x,y)\le\delta L$ and then average over $|h|_\infty\le aL$. For fixed $x$ and fixed translated endpoint, at most $C(1+\delta L)^2$ translations place the original point in this small neighborhood. By (5.15),

$$
 \limsup_{L\to\infty}\sum_{d(x,y)\le\delta L} G(x,y)^2
       \le C_{r,B}\left(a^2+\delta^2/a^2\right).
$$

Choosing $a=\sqrt\delta$ for sufficiently small $\delta$ gives the upper bound $C_{r,B}\delta$. The same conclusion holds for $A^\dagger$ because (5.5) is invariant under taking adjoints.

Now let $X=(x_1,\ldots,x_r)$ be an ordered tuple of orbitals and define

$$
 w_X=f_{x_1}\wedge\cdots\wedge f_{x_r}.
$$

We normalize the exterior product of orthonormal vectors to have norm 1. By (5.4),

$$
 \sum_X |w_X\rangle\langle w_X|=r!\,I .
 \tag{5.18}
$$

If two cells in $X$ are at distance at most $\delta L$ from one another, we say that $X$ belongs to $\mathcal B_\delta$. For $r\ge2$, fix the first two points $x,y$ and sum over the remaining indices. Using the version of (5.18) for $r-2$ gives

$$
 \sum_{X:\ x_1=x,x_2=y}\|A w_X\|^2
 =(r-2)!\,\|a(f_y)a(f_x)A^\dagger\|_2^2 .
$$

The right-hand side vanishes when $x=y$ and otherwise is at most $(r-2)!\,p^2 G_{A^\dagger}(x,y)^2$. A union bound over all pairs of indices yields

$$
 \limsup_{L\to\infty}
 \sum_{X\in\mathcal B_\delta}\bigl(\|A w_X\|^2+\|A^\dagger w_X\|^2\bigr)
       \le C_{r,B}\delta. \tag{5.19}
$$

For $r=1$ the collision set is empty, so (5.19) holds trivially.

### 5.6 Compactness of low-energy matrices

The collision estimate lets us discard a small neighborhood of coincident cells. On the remaining configurations the occupied orbitals are almost orthogonal, and the commutator energy controls the variation of the matrix elements between neighboring configurations.

**Lemma 5.4.** Given $r,B$ and $\tau>0$, there is a finite integer $J$ such that for all sufficiently large $L$, every matrix satisfying $\|A\|_2=1$ and $L^2\mathcal E(A)\le B$ obeys

$$
 \operatorname{dist}_2\left(A,\operatorname{span}
 \{W_{\mathbf n}:\max_i|n_i|_\infty\le J\}\right)<\tau .
 \tag{5.20}
$$

#### 5.6.1 Reduction to a scalar away from collisions

Fix $\delta>0$ and first consider configurations outside $\mathcal B_\delta$. The Gram matrix of the vectors $u_{x_i}$ is exponentially close to the identity, so $\|w_X\|^2$ is uniformly close to $p^r$. Set

$$
 a_X=\frac{\langle w_X,A w_X\rangle}{\|w_X\|^2},\qquad
 e_X=A w_X-a_X w_X,\qquad
 e'_X=A^\dagger w_X-\bar a_X w_X .
$$

The scalar $a_X$ is symmetric under permutations of the indices.

Since $N_{x_i} w_X=w_X$, we have $(I-N_{x_i})A w_X=[A,N_{x_i}]w_X$. The kernel of $\sum_{i=1}^r(I-N_{x_i})$ is exactly the line spanned by $w_X$, and the operator is bounded below by $1/2$ on its orthogonal complement. Indeed, $\sum_i N_{x_i}$ is the second quantization of the one-body matrix $\sum_i |u_{x_i}\rangle\langle u_{x_i}|$. Its $r$ nonzero one-body eigenvalues sum to $r$, and the smallest is at least $1/2$. Occupying all these modes gives energy $r$, and leaving any one of them unoccupied lowers the energy by at least $1/2$.

Once we fix one index $x_i=x$, the frame operator for the remaining indices is $(r-1)!\,\mathrm d\Gamma(F_x)$ and has norm at most $(r-1)!p$. Summing separately for $A,A^\dagger$ gives

$$
 \sum_{X\notin\mathcal B_\delta}
  (\,\|e_X\|^2+\|e'_X\|^2\,)\le C_r\mathcal E(A).
 \tag{5.21}
$$

This estimate holds for every fixed positive $\delta$. The required size threshold may depend on $\delta$.

#### 5.6.2 Approximation by finitely many plane waves

Suppose that $X,Y$ differ only by moving one orbital along a selected short edge and that both lie outside $\mathcal B_\delta$. Then $|\langle w_Y,w_X\rangle|\ge c_r>0$. Indeed, the leading term in the overlap determinant is $p^{r-1}$ times the inner product of the orbitals at the two ends of the move. All other terms are exponentially small. Expanding the same matrix element $\langle w_Y,A w_X\rangle$ from the two sides gives

$$
 |a_X-a_Y|\le C_r(\|e_X\|+\|e'_Y\|).
$$

By (5.21), the sum of squared differences over such edges is therefore at most $C_r\mathcal E(A)$.

Choose a symmetric cutoff $\chi$ depending on the minimum pairwise distance in a configuration. It vanishes for distances at most $2\delta L$, equals 1 for distances at least $3\delta L$, and is linear in between. For $r=1$ it is identically 1. Define $b_X=\chi(X)a_X$ and set it to zero wherever $a_X$ is undefined. By (5.18), the bound $\|w_X\|^2\ge p^r/2$, and (5.19),

$$
 \begin{split}
 &\sum_X |b_X|^2\le C_r,\qquad
 \limsup_{L\to\infty}\sum_X\|Aw_X-b_X w_X\|^2\le C_{r,B}\delta,\\
 &\sum_{X\sim Y}|b_X-b_Y|^2\le C_{r,B,\delta}L^{-2}.
 \end{split}\tag{5.22}
$$

In the last line, adjacent configurations differ in one coordinate by a unit step along a cell axis or by a change of orbital type within the same cell. On the selected short edges, first combine the preceding difference estimate with the bound on the slope of $\chi$, which is at most $C/(\delta L)$. If either endpoint has a nonzero value after the cutoff, then for large $L$ both endpoints lie outside $\mathcal B_\delta$. Next decompose each unit translation and each change of orbital type into a fixed short path. The multiplicities are bounded. This proves (5.22).

The last line shows that averaging over the orbital types within each cell incurs an $\ell^2$ error of $O_{r,B,\delta}(L^{-1})$. Take the discrete Fourier transform in the cell coordinates. If the centered representative of any frequency component exceeds $J$ in absolute value, the sum of squared moduli of the difference multipliers is at least $cJ^2/L^2$. Discarding these frequencies thus incurs an $\ell^2$ error of at most $C_{r,B,\delta}/J$. The retained part is a linear combination of finitely many functions

$$
 M^{-r/2}\prod_{i=1}^r e^{2\pi i n_i\cdot r_{x_i}/L},
       \quad |n_i|_\infty\le J
$$

with a uniform bound on the sum of the squared moduli of the coefficients.

#### 5.6.3 Reconstruction of the original matrix

Define

$$
 \mathcal R(b)=\frac1{r!}\sum_X b_X|w_X\rangle\langle w_X|.
$$

By (5.18) and the norm bound for matrix products,

$$
 \|A-\mathcal R(b)\|_2^2\le\frac1{r!}\sum_X\|A w_X-b_Xw_X\|^2,\qquad
 \|\mathcal R(b)\|_2^2\le\frac1{r!}\sum_X |b_X|^2\|w_X\|^2 .
$$

For the first inequality, write the difference as the matrix with columns $A w_X-b_Xw_X$ times the frame analysis operator, divided by $r!$. Since $w_X=\sqrt{r!}\Pi(f_{x_1}\otimes\cdots\otimes f_{x_r})$, the image under $\mathcal R$ of each plane wave in the preceding subsection is precisely (5.11) with $C_{n_i}$ replaced by $M^{-1/2}P D_{n_i}P$. By (5.9), for fixed $J$ the total error in restoring $C_{n_i}$ is $o(1)$. Choosing first $\delta$ small, then $J$ large, and finally $L$ sufficiently large gives (5.20) from (5.22). This proves Lemma 5.4.

### 5.7 Exhaustion of the low-energy spectrum

We first show that for fixed $r$ with $r$ particles of each spin, the limiting spectrum of $L^2\mathscr H_r$ in any fixed bounded window is

$$
 \sum_{i=1}^r Q(n_i),\qquad
 n_i\in\mathbb Z^2\quad\text{with zeros allowed, counted as multisets}. \tag{5.23}
$$

Take a bounded interval $I$ whose endpoints lie outside (5.23). For $[0,B]$, nonnegativity allows us to use $(-1,B]$ instead. Since $Q$ is positive definite, only finitely many multisets have energies in the interval. By (5.12)–(5.13), projecting each corresponding approximate eigenmatrix onto the range of the spectral projection $\mathbf1_I(L^2\mathscr H_r)$ changes it by only $o(1)$. This gives the required lower bound on the dimension.

If the upper bound failed for infinitely many sizes, we could choose a unit state $A_L$ in this spectral subspace such that for every limiting energy in $I$ it is orthogonal to all corresponding $W_{\mathbf n}$. Apply Lemma 5.4 with $\tau=1/2$, taking the upper endpoint of $I$ as $B$. If the limiting energy of a retained $\mathbf n$ lies outside $I$, then by (5.13) and the positive distance of that energy from $I$, the spectral projection of $W_{\mathbf n}$ onto $I$ has norm $o(1)$. Thus the inner product of $A_L$ with each retained $W_{\mathbf n}$ tends to zero. By (5.12), the Gram matrix of this finite family indexed by distinct multisets is uniformly invertible. The distance from $A_L$ to their span therefore tends to 1, contradicting (5.20). Shrinking the intervals to arbitrarily small neighborhoods of the individual limiting energies proves convergence with multiplicities.

#### From fixed pair number to arbitrary filling

Let $\mathcal P_j$ be the kernel of $\eta^-$ in the $(j,j)$ sector for $j\le M/2$. This is the space of lowest-weight vectors of pseudospin $M/2-j$. The [pseudospin decomposition at zero twist](#sec-3) gives the following identity of spectra with multiplicities at every finite size.

$$
 \operatorname{spec} H_k
 =\biguplus_{j=0}^{\min(k,M-k)}
       \operatorname{spec}\bigl(H_j|_{\mathcal P_j}\bigr). \tag{5.24}
$$

Raising and lowering preserve the zero difference between the two particle numbers, and each pseudospin representation contributes exactly one direction at the specified weight. The raising map between particle-number sectors, multiplied by the normalization constant for that representation, is an energy-preserving isometry.

For fixed $r\ge1$, the window count at $k=r$ minus that at $k=r-1$ gives exactly the contribution of $\mathcal P_r$. In (5.23), the same subtraction removes all multisets containing one or more zero momenta, since appending a zero label to a multiset of length $r-1$ gives a bijection onto this family. Thus the limiting spectrum of $\mathcal P_r$ involves only nonzero momenta, and its minimum is $r\omega_*$.

The [lower bound at fixed pseudospin](#sec-3) holds uniformly for $0\le j\le M/2$ and gives

$$
 \left.\frac{L^2}{g}H_j\right|_{\mathcal P_j}\ge c j .
$$

Reduce $c$ if necessary so that it is at most $\omega_*/2$. For $j>B/c$, both the exact and limiting spectra then lie above the window. Thus, for a given upper energy cutoff $B$, we need to treat only finitely many $j\le B/c$. There is no need to extrapolate convergence estimates for fixed $r$ to growing pair numbers. By (5.24), the same size threshold works for all fillings. This proves Theorem 5.2.

Choose an upper cutoff strictly between $\omega_*$ and $2\omega_*$ and outside (5.23). For every sufficiently large $L$ and every interior filling, the excited subspace in this window is nonempty and comes entirely from $\mathcal P_1$ by exact raising. The single-pair calculation identifies its lowest level with the four first-star modes. Their energy and multiplicity are therefore preserved exactly at finite size. This proves Theorem 5.1. At fixed total number $2k$, the spin-imbalance bound gives a minimum of at least $g/2$ in every imbalanced sector, so these sectors lie outside every fixed rescaled window for large $L$.

The argument uses the zero-twist pseudospin decomposition. At finite twist the [bounds from winding paths](#sec-3) apply directly to the variational minimum over the full space, without assigning the minimizing state to a particular zero-field branch.

<a name="sec-6"></a>

## 6. Conclusions

For these two projected bands the four longest-wavelength single-pair modes fix both the many-body gap and its multiplicity at every interior filling once the torus is sufficiently large. The proof gives no explicit threshold for this equality. The additive spectrum with Bose multiplicities holds in the limit at bounded $L^2E/g$. It leaves room for smaller finite-size interaction energies and does not rule out binding at a prescribed total momentum.

The zero-temperature twist energy of the sum of squares in (3.1) vanishes at $\theta\in\pi\mathbb Z$. These zeros do not imply $\pi$-periodicity of the entire finite-size spectrum. The energy change of the directly projected attraction agrees with that of the sum of squares in model II and on even checkerboard tori. On odd checkerboard tori it is strictly negative at $\theta=\pi$. These conclusions concern the dispersionless lower band and do not determine a transition temperature or the effect of interband mixing.
