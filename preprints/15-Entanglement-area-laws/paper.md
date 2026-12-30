# A real-space entanglement area law for the densest zero modes of fractional quantum Hall models

**Abstract.** We prove two-sided perimeter bounds for the real-space von Neumann entropy of the densest zero modes of the Read–Rezayi and Haffnian contact Hamiltonians in the lowest Landau level. The first family includes the Laughlin and Moore–Read states. On the sphere the bounds are uniform in the latitude of any sufficiently long circular cut. On a flat torus they hold for every pure state in the full zero-mode space and every sufficiently large disk whose diameter does not exceed the shortest period. For Laughlin states on the sphere, the limsup of the entropy per unit perimeter is at most $1/\sqrt{24}$ in magnetic-length units with natural logarithms. We bound the multiplicity and mean excess degree of local holomorphic wave functions and obtain the lower bound from entanglement between modes on opposite sides of the cut. Disk averaging extends the upper bound to dilations of fixed Lipschitz domains with piecewise $C^{1,\alpha}$ boundary under uniform geometric bounds, allowing corners, holes and noncontractible boundary components. One regular arc gives the matching lower bound. No spectral gap or screening assumption is required.

<a name="sec-1"></a>

## 1. Introduction

A spatial cut through a quantum Hall fluid splits each one-particle orbital between two regions. The reduced state on either side includes fluctuations in the number of particles there. For a filled Landau level one can compute the entropy from the one-particle projection restricted to the region. [Rodriguez and Sierra](https://arxiv.org/abs/0811.2188) used this reduction to compute the entropy for several geometries. [Charles and Estienne](https://arxiv.org/abs/1803.03149) proved an area law for smooth cuts on compact Kähler manifolds. At fractional filling, even exact knowledge of the one-particle density matrix generally leaves the many-body entanglement spectrum undetermined. This raises the question of how much information about that spectrum is needed to establish an area law.

We consider two families of positive contact Hamiltonians in the lowest Landau level at the flux of their densest zero modes. The Read–Rezayi family includes the Laughlin and Moore–Read states. In the Haffnian family, the ground-state degeneracy on the torus can grow with the particle number $N$. For a pure zero mode at the specified flux we prove $c\,\operatorname{Per}(E)\le S(E)\le C\,\operatorname{Per}(E)$ for sufficiently long cuts in the classes described below. Here $S(E)$ is the real-space von Neumann entropy, and lengths are measured in magnetic lengths. The constants are independent of $N$ and of the pure state chosen from the zero-mode space. [Dubail, Read and Rezayi](https://arxiv.org/abs/1207.7119) relate the real-space entanglement spectrum of conformal-block states to edge excitations under a generalized screening assumption. Our entropy bounds require neither screening nor a spectral gap.

Circular cuts separate two ingredients of the upper bound. The zeros imposed at particle coincidences constrain the number of independent polynomials at fixed particle number $n$ and total degree $J$ inside the cut. Such restrictions enter the particle-cut rank estimates of [Sterdyniak, Regnault and Bernevig](https://arxiv.org/abs/1006.5435) and the angular momentum counting of [Chandran et al.](https://arxiv.org/abs/1102.2218). For a nondegenerate spherical cap, [Sterdyniak et al.](https://arxiv.org/abs/1111.2810) showed that the real-space and particle cuts have equal ranks in corresponding blocks. Rank bounds alone leave open how much probability lies at high degree. Subtracting the minimum allowed degree $d_n$ and accounting for fluctuations of $n$ gives a nonnegative operator whose mean can be computed from the one-particle density. On a spherical cap of area fraction $p$, the terms of order $N^2p^2$ cancel exactly. The remaining mean is proportional to $Np(1-p)$, and a Gibbs variational bound gives an entropy of order at most $\sqrt{Np(1-p)}$. This also bounds the entropy of a block of consecutive angular momentum orbitals starting at a pole.

The same counting argument applies in a disk on a flat torus after averaging the reduced state over rotations of the disk. A torus need not have continuous rotational symmetry, and a superposition of zero modes need not have a definite magnetic translation momentum. Certain discrete magnetic translations nevertheless act by the same phase on the entire zero-mode space. They suppress density variations exponentially in the square of the shortest period and recover the cancellation needed for the disk estimate.

For a noncircular cut the restricted monomials need no longer be orthogonal. Instead we bound the average entropy of a family of level sets that locally trace translates of the boundary. Disk estimates at successively smaller radii control this average. A rotation on the sphere or a discrete magnetic translation on the torus then aligns a selected level set with the prescribed cut, up to a small error in the latter case. The argument applies to fixed shapes with corners and holes and to strips winding around a torus.

The lower bound uses the local structure of the wave function along a regular arc. For fermions, local number measurements on suitably paired modes detect entanglement across the cut. For bosons, the vanishing conditions bound the occupancy of a coherent mode and force a positive amount of conditional mutual information between nearby modes on opposite sides. The contributions can be summed even when the modes along the boundary are correlated.

<a name="sec-2"></a>

## 2. Degree counting and spherical caps

On the sphere, rotational invariance fixes the mean occupation of every orbital. This makes it possible to compare the two cuts directly and to isolate the part of the entropy estimate that depends only on local zeros.

### 2.1 Densest zero modes and two cuts

On a sphere threaded by $L\ge1$ flux quanta, the lowest Landau level is a one-particle space of dimension $D=L+1$. Setting the conventional magnetic length to one gives the sphere radius $\sqrt{L/2}$. In affine coordinates, the holomorphic part of an $N$-particle wave function is a polynomial of degree at most $L$ in each variable. We consider the densest zero-energy states of the following two families of positive contact Hamiltonians, with all model parameters fixed. A zero of order at least $b$ when a cluster of particles coincides means that, at fixed cluster center and spectator coordinates, all terms of total degree below $b$ in the relative coordinates vanish.

| Model | Vanishing conditions at coincidences | Admissible particle numbers and fluxes | $\nu,\gamma$ |
|---|---|---|---|
| Read–Rezayi, integers $k\ge1,M\ge0$ | A zero of order at least $M$ for every pair. After division by $\Delta_N^M$, the polynomial vanishes whenever any $k+1$ particles coincide. | $k\mid N$, $L=M(N-1)+2(N/k-1)$ | $\nu=k/(kM+2)$, $\gamma=M/2+1$ |
| Haffnian, integer $R\ge2$ | A zero of order at least $R-2$ for every pair and at least $3R-2$ for every triple. | $N$ even, $L=R(N-1)-2$ | $\nu=1/R$, $\gamma=R/2+1$ |

Here $\Delta_N=\prod_{i<j}(z_i-z_j)$. The exchange signs are $(-1)^M$ and $(-1)^R$, respectively. In the first family, $k=1$ gives the Laughlin model with pair exponent $M+2$, and $k=2$ gives the Moore–Read series. Both families satisfy
$$
 L=N/\nu-2\gamma .
 \tag{2.1}
$$
The [proof for zero modes on the sphere](../../supplementary/Quantum-Hall-area-laws/复核/球面致密磁通的唯一零能态.md) establishes uniqueness and rotational invariance under these conditions. The one-particle density matrix is therefore exactly $(N/D)I$.

Let the spherical cap occupy an area fraction $p\in[0,1]$. The real-space cut embeds the one-particle space isometrically into the direct sum of the two $L^2$ spaces on the cap and its complement, restricting each particle coordinate to the two regions. Tracing out the complement gives $\rho_A$, and we write $S_{\rm real}(p)=-\operatorname{Tr}\rho_A\log\rho_A$. For fermions we order the Fock modes with those on the cap first. The particle number in the cap generally fluctuates, and the entropy includes the entropy of its probability distribution.

For the orbital cut, we use the normalized monomials $1,z,\ldots,z^L$ as the one-particle basis, ordered from the north pole. We retain the orbitals $0\le j<r$ and trace out the rest, denoting the resulting entropy by $S_{\rm orb}(r)$. We set $p=r/D$ for the orbital cut throughout. Both entropies use natural logarithms.

**Theorem 2.1 (spherical caps).** Let
$$
 B=2\pi\sqrt{2L p(1-p)}
$$
be the boundary length of the corresponding spherical cap. There are positive constants depending only on the model parameters such that, for all sufficiently large $B$,
$$
 \boxed{\displaystyle c B\le S_{\rm real}(p)\le C B,\qquad
          S_{\rm orb}(r)\le C B .} \tag{2.2}
$$
For the orbital bound, we evaluate $B$ at $p=r/D$. The area fraction of the cap may tend to zero or one as $N$ increases. We do not determine a limiting entropy per unit length or compute the constant term.

### 2.2 Ranks at fixed particle number and degree

Let $n$ be the particle number on the retained side and $J$ the sum of the monomial degrees on that side. Since the full state has fixed particle number and is invariant under rotations about the polar axis, the reduced state is block diagonal in $n,J$. This decomposition holds for both cuts. Let $d_n$ denote the minimum total degree of a nonzero homogeneous polynomial satisfying the same coincidence conditions for $n$ particles, with no bound on the degree in each variable. Explicitly,
$$
 d_n=\begin{cases}
 M\binom n2+2\sum_{i=0}^{n-1}\lfloor i/k\rfloor,&\text{first family},\\
 R\binom n2-2\lfloor n/2\rfloor,&\text{second family}.
 \end{cases}
$$
In particular,
$$
 d_n\ge \frac{n^2}{2\nu}-\gamma n,\qquad
 d_N=\frac{NL}{2}.
 \tag{2.3}
$$

In the $n$-particle sector, first consider the polynomial obtained by fixing the other $N-n$ variables. It still satisfies all the original coincidence conditions in the first $n$ variables. By linearity of the conditions, the same holds if we contract the remaining variables against an arbitrary vector. Taking the homogeneous component of total degree $J$ also preserves the conditions, since they are invariant under simultaneous scaling.

The last step of the real-space cut restricts the first $n$ variables to the cap. The last step of the orbital cut projects each of these $n$ particles onto the span of the first $r$ monomials. Both operations commute with rotations about the polar axis and hence preserve the degree decomposition. Even if the projection destroys some of the coincidence conditions, the dimension of the image cannot exceed that of the original space. Thus, for $\rho_A$, the rank of the $(n,J)$ block is bounded by the dimension of the space of all homogeneous $n$-particle polynomials of that degree with the prescribed exchange symmetry and coincidence conditions. Denote this dimension by $h_n(J)$. The same reasoning applies to the orbital reduced state.

The [dimension count by polynomial degree](../../supplementary/Quantum-Hall-area-laws/复核/分次数的多项式维数.md) gives, for every $n$ and every $\lambda>0$,
$$
 \sum_{e\ge0} h_n(d_n+e)e^{-\lambda e}
 \le \prod_{j=1}^\infty(1-e^{-j\lambda})^{-s},
 \qquad
 s=\begin{cases}k,&\text{first family},\\2,&\text{second family}.\end{cases}
 \tag{2.4}
$$
In fact the count is coefficientwise. At excess degree $e$ the multiplicity is bounded by the number of partitions of $e$ with $s$ colors. In the Read–Rezayi case the admissible partitions of [Feigin, Jimbo, Miwa and Mukhin](https://arxiv.org/abs/math/0112127) obey $\lambda_i-\lambda_{i+k}\ge2$ after the common pair factors are removed. Separating the indices into residue classes modulo $k$ and subtracting the minimum staircase in each class leaves $k$ ordinary partitions of total size $e$. For Laughlin states the quotient by all pair factors is simply a symmetric polynomial. For the Haffnian, the count separates paired and unpaired particles, giving the two colors in (2.4).

### 2.3 Mean particle number and total degree

Center the cap at the north pole. For the real-space cut, denote the probability that a particle in orbital $j$ lies in the cap by $\lambda_j$. Using the area fraction $u=\sin^2(\theta/2)$ measured from the north pole as the radial coordinate gives
$$
 \lambda_j=(L+1)\binom Lj\int_0^p u^j(1-u)^{L-j}du
 =\mathbb P\{\operatorname{Bin}(D,p)>j\}.
 \tag{2.5}
$$
To verify the second equality, differentiate both sides with respect to $p$ and compare their values at zero. The restrictions of orbitals with different $j$ are orthogonal on each side. Thus the mean occupation of angular momentum orbital $j$ on the retained side is $\lambda_j N/D$. The first two falling factorial moments of the binomial distribution yield
$$
 \mathbb E n=Np,\qquad
 \mathbb E J=\frac ND\sum_{j=0}^{D-1} j\lambda_j
             =\frac{NL}{2}p^2 \quad\text{(real space)}. \tag{2.6}
$$
For the orbital cut we set $\lambda_j=\mathbf1_{j<r}$ and obtain
$$
 \mathbb E n=Np,\qquad
 \mathbb E J=\frac{N r(r-1)}{2D}
   =\frac{NL}{2}p^2-\frac N2 p(1-p)\quad\text{(orbital cut)}. \tag{2.7}
$$

The excess degree $e=J-d_n$ is a nonnegative integer. Substituting (2.3) and using (2.1), (2.6), and (2.7) gives
$$
 \boxed{\displaystyle
 \mathbb E e+\frac{\operatorname{Var} n}{2\nu}
 \le \gamma_* Np(1-p),\qquad
 \gamma_*=\begin{cases}
 \gamma,&\text{real space},\\
 \gamma-1/2,&\text{orbital cut}.
 \end{cases}} \tag{2.8}
$$
The two contributions quadratic in particle number cancel exactly. Knowing only that $\mathbb E J$ is of order $N^2p^2$ would not suffice to obtain (2.8).

### 2.4 A variational entropy bound

We incorporate particle-number fluctuations into the same auxiliary operator. Write
$$
 x=Np,\quad a=Np(1-p),\qquad
 G(n,J)=J-d_n+\delta_n+\frac{(n-x)^2}{2\nu},\quad
 \delta_n=d_n-\frac{n^2}{2\nu}+\gamma n .
$$
Adding $\mathbb E\delta_n$ to the left-hand side of (2.8) gives equality, so $\mathbb E G=\gamma_* a$. For every real center $x$, the operator $G$ takes a constant nonnegative value on each $(n,J)$ block. For any $\lambda>0$, write $q=e^{-\lambda}$. By (2.4), the trace over the support of the reduced state satisfies
$$
 \operatorname{Tr}q^G\le
 P(q)^s\sum_{n\ge0} q^{\delta_n+(n-x)^2/(2\nu)},\qquad
 P(q)=\prod_{j\ge1}(1-q^j)^{-1}.
$$
For the Read–Rezayi family, $s=k$. Split $n$ as evenly as possible into $k$ integers $r_1\ge\cdots\ge r_k\ge0$. Since $\delta_n=(n\bmod k)(k-(n\bmod k))/k$, we have
$$
 \delta_n+\frac{(n-x)^2}{2\nu}
 =\sum_{i=1}^k (r_i-x/k)^2+\frac M2(n-x)^2 .
$$
Drop the last term, halve the coefficients of the remaining squares, and extend the sum to all integer vectors. For the Haffnian family, $\delta_n\ge0$ and $\nu\le1$, so it suffices to retain $(n-x)^2/2$. The periodized Gaussian has nonnegative Fourier coefficients, giving $\sum_{l\in\mathbb Z} q^{(l-y)^2/2}\le\sum_l q^{l^2/2}$. The right-hand side is at least one, so in both cases
$$
 \operatorname{Tr}q^G\le\left(P(q)\sum_{l\in\mathbb Z}q^{l^2/2}\right)^s .
$$

We apply the Jacobi triple product identity and use the fact that the value of the convex function $\log(1+e^{-u})$ at the midpoint of each interval is at most its average over that interval. This gives
$$
 \begin{aligned}
 \log\left(P(q)\sum_{l\in\mathbb Z}q^{l^2/2}\right)
 &=2\sum_{j=1}^\infty\log(1+e^{-\lambda(j-1/2)})\\
 &\le\frac2\lambda\int_0^\infty\log(1+e^{-u})du
 =\frac{\pi^2}{6\lambda}.
 \end{aligned}
$$
The last step follows by expanding the logarithm and summing the alternating series of reciprocal squares. The Gibbs variational principle yields $S\le\lambda\gamma_* a+s\pi^2/(6\lambda)$. Optimizing gives the explicit bound, valid at every system size,
$$
 \boxed{\displaystyle S\le\pi\sqrt{\tfrac23 s\gamma_* Np(1-p)} .} \tag{2.9}
$$
For the Read–Rezayi family, Eq. (14) of the [estimate using affine characters](../../supplementary/Quantum-Hall-area-laws/复核/仿射特征标与熵的上界.md) further shows that we can replace $s=k$ by $s=3k/(k+2)$ in (2.9) and in the perimeter bound below, uniformly over all system sizes. This refinement uses a joint sum over particle-number sectors. Equation (2.4) still uses the original value of $s$. The refinement uses the [presentation of the principal subspace](https://arxiv.org/pdf/0710.1527#page=7) and the [modular transformation of affine characters](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/24732/0000154.pdf#page=74).

By (2.1), $N/L\to\nu$, so the upper bound scales with the perimeter. In real space we obtain
$$
 \limsup_{B\to\infty}\frac{S_{\rm real}}{B}
 \le\sqrt{\frac{s\gamma\nu}{12}} .
$$
In particular, $1/\sqrt{24}$ is an upper bound for all the Laughlin states considered here. This value uses the conventional magnetic length and natural logarithms for entropy. We make no claim that the bound is saturated.

### 2.5 Real-space lower bound for fermions

The degree count cannot by itself give a lower bound on entropy, since a state of large rank can put almost all its weight on one eigenvector. We instead identify pairs of orbitals from which a local measurement extracts entanglement with positive probability.

Here we require only that the one-particle density matrix be $\eta I$ with $\eta=N/D$ bounded below by a fixed positive constant, and that the full state be a pure fermionic state with fixed particle number. By (2.5), the real-space cut acts on global orbital $j$ as
$$
 c_j^*\longmapsto\sqrt{\lambda_j}a_j^*
                 +\sqrt{1-\lambda_j}\,b_j^* ,
$$
where $a_j,b_j$ correspond to orthonormal modes inside and outside the cap, respectively. For sufficiently large $v=Dp(1-p)$, at least $c\sqrt v$ indices satisfy $1/4\le\lambda_j\le3/4$. Indeed, the distribution function of the standardized binomial random variable in (2.5) differs from the standard normal distribution function by at most $C/\sqrt v$. This follows from the Berry–Esseen inequality because the sum of the third absolute central moments of the summands is at most $v$. It suffices to take $|j-Dp|\le\sqrt v/4$.

Let $m$ be the number of these transition orbitals and $Y$ their total occupation in the full state. Since $\mathbb E Y=\eta m$, we have
$$
 \sum_{i<j}\langle n_i n_j\rangle=
 \tfrac12\mathbb E[Y(Y-1)]\ge\tfrac12(\eta^2 m^2-\eta m).
$$
Pair the $m$ indices uniformly at random, leaving one uniformly chosen index unpaired if their number is odd. Each pair occurs with probability at least $1/m$, so there is a matching $\mathcal M$ of disjoint pairs satisfying $\sum_{\{i,j\}\in\mathcal M}\langle n_i n_j\rangle\ge c' m$.

For each pair $(i,j)$, each side measures the total particle number in its two modes without distinguishing the modes. If both sides find exactly one particle, both original global orbitals must have been occupied, since Fermi statistics exclude all other ways to distribute two particles. The success probability is
$$
 [\lambda_i(1-\lambda_j)+\lambda_j(1-\lambda_i)]
        \langle n_i n_j\rangle\ge\tfrac18\langle n_i n_j\rangle .
$$
Upon success, the pair is left in a pure state across the cut proportional to
$$
 \sqrt{\lambda_i(1-\lambda_j)}\,a_i^* b_j^*|0\rangle
 -\sqrt{\lambda_j(1-\lambda_i)}\,a_j^* b_i^*|0\rangle .
$$
Both normalized Schmidt weights lie in $[1/10,9/10]$. This state factors from the remaining modes, and the states of any number of successful pairs also factor from one another. To see how the fermionic signs enter, first order the global orbitals so that the two indices of each pair are adjacent. After expanding the orbitals on the two sides, move all modes inside the cap to the front. Signs from exchanges between different pairs depend only on the total particle numbers of each pair on the two sides. Once the measurement outcomes are fixed, these signs are independent of which of the two terms occurs within a successful pair. Placing all unpaired modes last likewise leaves the factorization intact.

Each successful pair therefore contributes at least a fixed positive binary entropy. The average entanglement of the pure states after a local measurement is at most the entanglement before the measurement. This follows by applying concavity of entropy to the reduced state on the opposite side and then repeating the argument for measurements on the other side. Taking the expected number of successes gives
$$
 S_{\rm real}\ge c'' m\ge c'''\sqrt{Dp(1-p)} .
$$
The lower bound uses the fact that individual modes carry appreciable weight on both sides of a real-space cut. We make no corresponding claim for an orbital cut with a sharp cutoff.

### 2.6 Real-space lower bound for bosons

Bosons allow double occupancy, so the preceding measurement cannot establish that each global orbital held one particle. We use the result on [local entanglement across the cut for bosons](../../supplementary/Quantum-Hall-area-laws/复核/玻色子的跨界局部纠缠.md). It requires a one-particle density matrix $\eta I$ with a uniform positive lower bound and a fixed upper bound on the occupation of each coherent mode associated with point evaluation. The latter bound follows directly from the prescribed zeros. For a Read–Rezayi state with $M=0$, annihilating $k+1$ particles at the same point gives zero. For bosonic states with $M\ge2$, annihilating two particles at that point already gives zero. For Haffnian states the result is zero by the third annihilation at the same point.

At least $c B$ disjoint pairs of small disks fit along the cut, with the two members of each pair on opposite sides. In each disk truncate the coherent mode at its center and normalize it. The two resulting physical modes are orthogonal by disjointness of their supports. Their projections onto the lowest Landau level are proportional to coherent modes at nearby points. It is these projections that enter products of annihilation operators on the state.

To see why a finite moment detects entanglement, write $\Psi$ for the normalized zero mode and $K$ for the occupation bound. Divide the coherent-mode annihilation operator at a point $x$ by $\sqrt K$ and denote it by $c_x$. The moments $M_j=\|c_x^j\Psi\|^2$ belong to $[0,1]$, with $M_1$ bounded below by a positive constant and $M_j=0$ for $j>K$. Let $h=\lceil\log_2(K+1)\rceil$. If $M_d^2-M_{2d}\le\epsilon$ for every $d=2^j$ with $0\le j<h$, iteration gives $0=M_{2^h}\ge M_1^{2^h}-(2^h-1)\epsilon$. Thus one of these differences has a uniform positive lower bound.

On the span of the state and all its annihilation descendants the occupation ceiling still holds. Thus the normalized coherent annihilators are contractions there. In a local holomorphic frame the Cauchy estimate on a fixed disk bounds their variation in operator norm by a constant times the distance between centers, after a choice of phases. The estimate is independent of $N$ precisely because it holds on this smaller invariant space. Angular averaging on each small disk gives a factor bounded away from zero at fixed disk radius. Hence for sufficiently close centers, normalized powers $X,Y$ of the two physical annihilators, restricted to occupations $0,\ldots,K$, are contractions with a uniform positive [Hillery–Zubairy witness](https://arxiv.org/abs/quant-ph/0507168)
$$
 W(\rho)=|\langle X^\dagger Y\rangle_\rho|^2-
      \langle X^\dagger X Y^\dagger Y\rangle_\rho\ge\varepsilon>0 .
$$

Here is the quantitative step from this witness to entropy. Let $U,V$ be the modes, let $\omega_{UVE}$ extend their state $\rho$, and put $I=I(U:V\mid E)_\omega$ in nats. The [Fawzi–Renner recovery theorem](https://arxiv.org/pdf/1410.0664#page=15) gives a channel $E\to VE$ recovering $\omega_{UVE}$ from $\omega_{UE}$ with trace-norm error at most $2\sqrt I$. Starting with $V_1=V$, apply the channel repeatedly on $E$ to produce $V_2,\ldots,V_q$ as in the [extension argument of Li and Winter](https://arxiv.org/abs/1410.4184). Earlier $UV_j$ marginals are unchanged. Contractivity bounds the error in the $j$th marginal by $2(j-1)\sqrt I$, so their average $\bar\rho$ differs from $\rho$ in trace norm by at most $(q-1)\sqrt I$.

For $\bar Y=q^{-1}\sum_jY_j$ acting on the copies, operators on distinct copies commute. Thus
$$
 [\bar Y,\bar Y^\dagger]\le q^{-1}\mathbf 1,\qquad
 \bar Y^\dagger\bar Y\le q^{-1}\sum_j Y_j^\dagger Y_j .
$$
Cauchy–Schwarz in the extended state gives $|\langle X^\dagger\bar Y\rangle|^2\le\langle X^\dagger X\bar Y\bar Y^\dagger\rangle$. The two operator bounds imply $W(\bar\rho)\le1/q$. As the witness changes by at most three times the trace-norm distance,
$$
 \varepsilon\le 1/q+3(q-1)\sqrt I .
$$
Choosing $q=\lceil 2/\varepsilon\rceil$ gives $I\ge\varepsilon^2/[36(q-1)^2]$ for every finite-dimensional extension.

The relevant modes and the restrictions of the lowest Landau level span a finite-dimensional one-particle space on each side, and the total particle number is fixed. Thus we may condition each pair on all preceding pairs. The chain rule and strong subadditivity bound the sum of these conditional mutual informations by the mutual information of the two sides, equal to $2S_{\rm real}$ by purity. This gives $S_{\rm real}\ge c' B$ without assuming independence and proves Theorem 2.1. $\square$

<a name="sec-3"></a>

## 3. Local rotations and magnetic translations on the torus

The sphere entered the upper bound twice. Rotations made the reduced state block diagonal, and the scalar one-particle density matrix determined the mean degree. For a disk in a flat torus we can replace the first use by averaging over local rotations and the second by a pointwise estimate on the density. Both replacements work throughout the degenerate zero-mode space.

Use the oscillator coordinate $z=(x_{\rm phys}+iy_{\rm phys})/\sqrt2$ and measure $d\mu=d^2z/\pi$, with the conventional magnetic length set to one. The flat torus $X=\mathbb C/\Lambda$ has flux $L=\mu(X)$ and shortest nonzero period of length $a$. All particles have the same arbitrary unitary boundary twists. We retain the [coincidence conditions and exchange symmetries](#sec-2) of the two families. At their respective dense fillings the torus fluxes are
$$
 L=(M+2/k)N,\quad k\mid N
 \qquad\text{or}\qquad L=RN .
$$
Thus $\nu=N/L$, and $\gamma$ retains the value in the table for the sphere. For the Haffnian family the result also applies if adding positive terms to the Hamiltonian leaves a nonzero kernel at the same particle number and flux.

Here the flux is minimal among zero modes at fixed $N$ for $N>k$ in the Read–Rezayi family and $N>2$ in the Haffnian family. These conditions are automatic for sufficiently large disks. To see the finite-size restriction, note that for $N=k$ and $M=0$, or $N=2$ and $R=2$, the cluster constraint is empty and flux one already suffices.

We give the degree argument for minimality. Write $J_N$ for the product of odd theta functions of the pair differences, with a simple zero on each diagonal. At a candidate flux $L'$ divide the wave function by $J_N^m$, with $m=M$ or $m=R-2$. The quotient is symmetric and holomorphic. By the [translation multipliers, Eq. (3)](../../supplementary/Quantum-Hall-area-laws/复核/环面零空间的共同平移周期.md), its bundle has degree $b=L'-mN$ in each factor apart from a line bundle pulled back by the sum of the coordinates. Let $i$ be the greatest number of particles that can coincide without making the quotient identically zero. Then $i\le k$ or $i\le2$, respectively. Start with a nonzero value at $(u^i,y_1,\ldots,y_{N-i})$ with distinct centers. Translate the cluster by $(N-i)t$ and each other point by $-it$, with $t\in X$. The sum stays fixed. The nonzero pullback has degree $bNi(N-i)$, since multiplication by an integer $j$ has degree $j^2$.

Each equation $Nt=y_j-u$ has $N^2$ distinct solutions, disjoint for different $j$. At each such collision the quotient vanishes to order at least $q=2$ by symmetry and maximality of $i$. Indeed, the first derivatives in the coinciding variables agree and sum to zero. For the Haffnian with $i=2$, the residual triple zero has order at least $q=3R-2-3(R-2)=4$. Thus
$$
 bNi(N-i)\ge qN^2(N-i),\qquad L'\ge (m+q/i)N .
$$
This proves the two lower bounds. At equality, the Haffnian constraint admits $J_N^R$ times a degree-$R$ theta function of the sum. For Read–Rezayi, multiply $J_N^M$ and a degree-$M$ theta factor of the sum by the symmetrized product of $k$ Laughlin factors $J_A^2\Theta_2(\sum_{j\in A}z_j)$ on groups $A$ of size $N/k$. Use the constant factor for $M=0$ and put the remaining twist in the same degree-two section $\Theta_2$ for every group. After division by $J_N^M$, evaluate on $N/k$ generic clusters of size $k$. Each surviving grouping takes one particle from each cluster, so the nonzero summands coincide. For target multipliers $(\alpha,\beta)$, take the Haffnian center-of-mass twist to be $(-1)^{R(N-1)}(\alpha,\beta)$. In the Read–Rezayi construction take the degree-$M$ factor with trivial twist and the degree-two factors with twist $(-1)^{M(N-1)}(\alpha,\beta)$, as follows from the odd theta multipliers. Positive-degree sections exist by Riemann–Roch on the torus.

**Theorem (torus disks).** Let $\Psi$ be any normalized pure state in the full zero-energy subspace of the corresponding model. Let $A$ be an open disk with arbitrary center and radius $r$ in oscillator coordinates, with $2r\le a$. For sufficiently large $r$, the von Neumann entropy of the real-space cut satisfies
$$
 \boxed{\ c r\ \le\ S_A(\Psi)\ \le\ C r .\ } \tag{3.1}
$$
The constants depend only on the fixed model parameters. There is no need to fix a magnetic translation momentum. In particular, for even particle number the [Haffnian parent Hamiltonian](../../supplementary/Haffnian-low-energy-spectrum/复核/留数层和碰撞系数.md) has $R(N/2+4)$ zero modes, and (3.1) holds for any superposition of them. The physical perimeter is $2\pi\sqrt2 r$.

### 3.1 Local rotations and degree blocks

Use a planar holomorphic coordinate centered on the disk and a frame of squared norm $e^{-|z|^2}$. Expand the wave function inside the disk by particle number $n$ and total Taylor degree $J$ in all the interior variables. Monomials are orthogonal on the disk, and each $n,J$ block is finite dimensional. Removing the off-diagonal blocks of the reduced state on the disk gives a state $\rho_{\rm diag}$ of entropy at least $S_A(\Psi)$. Equivalently, we can average over rotations inside the disk alone. This average uses only the circular geometry of the disk.

More precisely, the reduced state is supported on the Fock space of square-integrable holomorphic sections on the disk. Each $n,J$ block is supported on the subspace satisfying the coincidence conditions. Indeed, fix the positions of the remaining particles outside the disk. The local holomorphic function has the prescribed zeros at coincidences inside the disk. Scaling all interior variables together and comparing homogeneous terms shows that the conditions hold at each degree. They continue to hold after contracting the spectator variables against other vectors. Local polynomial identities for the resulting homogeneous polynomials hold on the entire plane. Thus the rank of the block is at most $h_n(J)$ from the [dimension count by degree](../../supplementary/Quantum-Hall-area-laws/复核/分次数的多项式维数.md). There is no bound on the degree in each variable, and $J$ is unbounded.

Write
$$
 G(n,J)=J+\gamma n-\frac{x}{\nu}n+\frac{x^2}{2\nu},
 \qquad x=\nu r^2 .
$$
Substituting the definition of $\delta_n$ in the [variational bound for a cap](#sec-2) gives this same nonnegative operator with center $x$. Its trace estimate holds for every real $x$. Applying it to $\rho_{\rm diag}$ yields
$$
 S_A(\Psi)\le \lambda\,\mathbb E G+\frac{\pi^2 s}{6\lambda},
 \qquad \lambda>0,\quad
 s=\begin{cases}k&\text{first family},\\2&\text{second family}.\end{cases} \tag{3.2}
$$
We need not assume in advance that the entropy is finite after removing the off-diagonal blocks. The Gibbs bound applies directly to the direct sum of all admissible homogeneous subspaces because the auxiliary partition function is finite and the density estimate below gives a finite first moment. Removing the off-diagonal blocks leaves the expectation of the operator unchanged.

### 3.2 Computing the total degree from the local density

Let $\rho(z)d\mu(z)$ be the expected particle-number measure in position space. For sufficiently large $a$, the [common translation periods](../../supplementary/Quantum-Hall-area-laws/复核/环面零空间的共同平移周期.md) give
$$
 \|\rho-\nu\|_\infty\le C e^{-c a^2} . \tag{3.3}
$$
For each period $\omega\in\Lambda$, simultaneous magnetic translation of all particles by $b\omega/L$ acts by a scalar on the entire zero-mode space. One can take $b=kM+2$ for Read–Rezayi states and $b=2R$ for Haffnian states of either parity. In the first case, after division by the common pair factors, restriction to configurations of complete $k$-particle clusters is injective. The translation phase can then be read off on these configurations. In the second case the scalar action follows from the Haffnian momentum classification. Thus even an arbitrary superposition has density periodic under $(b/L)\Lambda$. Its nonconstant Fourier modes have wave numbers at least $2a/b$, and the Gaussian form factor of the lowest Landau level gives (3.3). An error of order $O(a^{-3})$ suffices for (3.1), whereas the $o(1)$ remainder in (3.5) uses the exponential estimate.

Let $\bar\rho(t)$ denote the angular average at oscillator radius $t$. Decompose the one-particle density matrix into positive rank-one terms and expand each term in the holomorphic chart. Angular averaging eliminates the cross terms, giving
$$
 \bar\rho(t)=e^{-t^2}\sum_{j\ge0} c_j t^{2j},\qquad c_j\ge0 .
$$
Although this series need not terminate, the holomorphic sections lift to the entire covering plane, so we can differentiate and integrate term by term on any bounded range of radii. Thus
$$
 \begin{aligned}
 \mathbb E n &= \int_0^r 2t\bar\rho(t)\,dt,\\
 \mathbb E J &= \int_0^r 2t e^{-t^2}\sum_j j c_j t^{2j}dt\\
 &= r^2\bar\rho(r)+\int_0^r 2t(t^2-1)\bar\rho(t)\,dt .
 \end{aligned} \tag{3.4}
$$
The second line sums the occupation of each monomial on the disk weighted by its degree. The last line follows by using $t\bar\rho'(t)/2$ and integrating by parts.

Substituting (3.3) gives $\mathbb E n=\nu r^2+O(r^2 e^{-ca^2})$ and $\mathbb E J=\nu r^4/2+O(r^4 e^{-ca^2})$. The quartic terms in $G$ cancel exactly, so
$$
 \mathbb E G=\gamma\nu r^2+O(r^4 e^{-ca^2}) .
$$

Since $a\ge2r$, optimizing (3.2) yields
$$
 S_A(\Psi)\le\pi r\sqrt{2s\gamma\nu/3}+o(1).
 \tag{3.5}
$$
For the Read–Rezayi family, Eqs. (1) and (14) of the [estimate using affine characters](../../supplementary/Quantum-Hall-area-laws/复核/仿射特征标与熵的上界.md) allow the improved value $s=3k/(k+2)$ in (3.2) and (3.5), since the trace bound there holds for every real charge center $x$.

The remainder in (3.5) is uniform in the twists, torus shape, disk center and choice of pure state.

### 3.3 Local modes at the boundary

The density bound (3.3) gives a positive local occupation uniformly in the zero mode. For bosons, combining this fact with the occupation ceiling at a point gives the [two-mode lower bound on the torus](../../supplementary/Quantum-Hall-area-laws/复核/环面上的玻色下界.md). Angular averaging on a small disk extracts the point-evaluation field exactly, so the moment and conditional mutual information estimates used on the sphere apply with the torus normalization.

For fermions we cannot assume that the one-particle density matrix is scalar, as it was when selecting transition orbitals on the sphere. We instead choose physical modes supported on disjoint disks on either side of the boundary. They will also be useful when the cut is not circular.

Choose $m\ge c r$ points $x_i$ on the circumference of the disk with pairwise torus distances at least four. For example, use only a short arc subtending $1/2$ radian and place points eight units apart along it. The chord between any two of the points has length less than $r/2$, so other lattice translates cannot come close. Fix a small constant $\delta>0$ and move each point by $2\delta$ along the inward and outward normals to obtain $x_i^-,x_i^+$. The small disks of radius $\delta$ about these points must lie on their respective sides of the boundary. If $2r$ is very close to $a$, we must also avoid directions of tangency with neighboring periodic images.

To do so, remove small neighborhoods of finitely many directions before choosing the short arc. Specifically, we need only consider nonzero periods of length $\le 3r$. Their mutual separation is at least $2r$, so there are at most sixteen. Removing all directions within angular distance $1/100$ of any of them leaves an interval of length at least $1/4$ radian. We can take a subarc of angular length $1/5$ and still have $m\ge c r$. For each selected direction $e$, the law of cosines gives $|re-\lambda|\ge r+c_0 r$ uniformly over all nonzero periods $\lambda$. Thus for sufficiently large $r$, the small disks constructed above are pairwise disjoint and lie on their prescribed sides.

Take the center $p$ of each small disk as the origin. In the holomorphic frame centered there, take the constant section, restrict it to the disk of radius $\delta$, normalize it, and extend it by zero outside the disk. Denote this physical orbital by $f_p$. For any lowest Landau level section $v$, angular averaging gives
$$
 \langle f_p,v\rangle=\sqrt{w}\,v(p),
 \qquad w=1-e^{-\delta^2}.
$$
Here $v(p)$ is evaluated in a unit frame at that point. Let $a_i,b_i$ be the annihilation operators for these orthogonal physical modes centered at $x_i^-,x_i^+$, respectively, and let $d_i$ be the point-evaluation annihilation operator at the boundary point $x_i$. We can choose local phases so that, on inputs entirely in the lowest Landau level and on all states obtained from them by annihilation, $a_i,b_i$ both take the form
$$
 \sqrt w\,(d_i+O_{\rm op}(\delta)).
 \tag{3.6}
$$
This follows from the Cauchy estimate for holomorphic one-particle functions on the unit disk and the fermionic anticommutation relations. We use this substitution only in products consisting entirely of annihilation operators. The physical modes themselves remain mutually orthogonal.

### 3.4 Matching boundary points and detecting a singlet

Write $Y=\sum_i d_i^*d_i$ and $K_{ij}=\{d_i,d_j^*\}$. The evaluation map $Tv=(v(x_i))_i$ on the lowest Landau level satisfies $K=TT^*$. Take the normalized constant modes $h_i$ on the unit disks centered at $x_i$ as in the preceding construction. These disks are disjoint. Angular averaging and Bessel's inequality give
$$
 (1-e^{-1})\sum_i |v(x_i)|^2=\sum_i|\langle h_i,v\rangle|^2\le\|v\|^2 .
$$
Consequently $\|K\|\le(1-e^{-1})^{-1}$. By (3.3), $\langle Y\rangle\ge\nu m/2$. Normal ordering gives
$$
 \sum_{i,j}\|d_j d_i\Psi\|^2
 =\langle Y^2\rangle-\sum_{i,j}K_{ij}\langle d_i^*d_j\rangle
 \ge\langle Y\rangle^2-C\langle Y\rangle\ge c m^2 .
$$

Each summand is bounded above by a constant and vanishes for $i=j$. Thus at least $c' m^2$ pairs satisfy $\|d_jd_i\Psi\|\ge c_1>0$. Each time we select one pair and discard all other pairs incident to either endpoint, we discard at most $2m$ pairs. We can therefore select $c_2m$ disjoint pairs satisfying this bound.

For one such pair $(i,j)$, the two sides separately measure the total occupations of $(a_i,a_j)$ and $(b_i,b_j)$. Success means finding one particle on each side. Let $P_0$ be the common vacuum projection for the four physical modes. In the success sector, each of the two qubits has one occupied mode. The vectors of the remaining system corresponding to the four basis states can be written as
$$
 P_0 b_v a_u\Psi,\qquad u,v\in\{i,j\}.
$$
Here the four modes come first, with the interior modes preceding the exterior modes. To use the tensor product ordering by side, we must move the exterior modes of the pair past the remaining interior modes. In the success sector the pair has exactly one particle outside, so this reordering merely introduces a parity operator on the remaining system and leaves all inner products among the four vectors unchanged.

Write $\xi=d_jd_i\Psi$. By (3.6), the two vectors with $u=v$ have norm $O(w\delta)$, and the other two are
$$
 wP_0\xi+O(w\delta),\qquad -wP_0\xi+O(w\delta).
$$
Moreover, $I-P_0$ is bounded above by the sum of the four occupation numbers, and applying (3.6) to $\xi$ gives $\|(I-P_0)\xi\|^2\le C w\|\xi\|^2$. Hence the success probability is at least $c_3w^2$, and the trace norm distance between the reduced state of the two qubits upon success and the pure singlet $(|i\rangle_A|j\rangle_{A^c}-|j\rangle_A|i\rangle_{A^c})/\sqrt2$ is at most $C\delta$. Fixing $\delta$ sufficiently small and using continuity of entropy in fixed dimension, we obtain
$$
 -S(A_{ij}\mid B_{ij})\ge(\log 2)/2. \tag{3.7}
$$

### 3.5 Conditional entropy of the selected pairs

Perform the local measurements above on all selected pairs. Conditional on any complete set of outcomes, the state remains pure. Denote the successful qubit pairs by $A_l,B_l$ and the remaining interior modes by $A_{\rm rest}$. On each side, we can order the modes of each pair consecutively in advance. Each successful pair has fixed particle number on each side, so the sign from moving its modes to the front is independent of the two alternatives within the pair. We can therefore compute its reduced state as for an ordinary tensor factor.

Let $B_{\rm all}$ denote the entire exterior. The entropy identity for pure states and strong subadditivity give
$$
 S(A)\ge -S((A_l)_l\mid B_{\rm all})
 = S(A)-S(A_{\rm rest}),\qquad
 -S((A_l)_l\mid B_{\rm all})\ge\sum_l -S(A_l\mid B_l).
$$
The last step uses the chain rule for conditional entropy and then reduces the conditioning system in each term. Now average over all outcomes. For each pair, averaging over the other measurement outcomes conditional on its own success gives exactly the local state obtained by measuring that pair alone. Since conditional entropy is concave, the mean negative conditional entropy is at least the lower bound in (3.7). Local measurements cannot increase the average entanglement of pure states, so
$$
 S_A(\Psi)\ge c_2 m\, c_3w^2(\log 2)/2\ge c r .
$$
This lower bound and the uniform estimate (3.5) establish the two-sided bound for disks. $\square$

<a name="sec-4"></a>

## 4. From disks to piecewise smooth boundaries

For a square or an ellipse, restriction to the interior generally destroys orthogonality of the monomials. The estimates on [spherical caps](#sec-2) and [torus disks](#sec-3) still control the entropies of disks of every relevant size. To use them for a prescribed cut, we first average the entropy over translates of a local boundary graph, then move a suitable translate back into place. The lower bound comes directly from modes supported along the graph.

### 4.1 Geometric hypotheses and perimeter bounds

Let $S(E)$ be the real-space von Neumann entropy of a region $E$ in the unique spherical zero mode or in any pure torus zero mode at the respective fluxes specified above. We keep the model parameters fixed. In this section $R$ denotes a geometric length scale, independent of the Haffnian exponent previously denoted by $R$. Either oscillator units or conventional magnetic lengths can be used consistently in the perimeter estimates, since their ratio is fixed.

**Theorem 4.1 (fixed shapes).** Let $\Omega$ be a fixed bounded planar Lipschitz domain with nonempty interior. Assume that its boundary is locally a Lipschitz graph consisting of finitely many $C^{1,\alpha}$ pieces, with $\alpha>0$. We allow corners, multiple boundary components, and holes. Examples include any fixed simple polygon, an ellipse, or a rectangle with finitely many disjoint smooth holes. Dilate the domain by a factor $R$, with $R\to\infty$, and place it in an embedded planar chart on a flat torus or a normal coordinate chart on a round sphere. In coordinates rescaled by $R$, require that the domain and a neighborhood of fixed width remain in the chart, that the metric be nondegenerate, and that the geometric bounds through second order be uniform. Also require that $R$ be at most a fixed multiple of the injectivity radius. Then
$$
 \boxed{\displaystyle c_\Omega\operatorname{Per}(E)
       \le S(E)\le C_\Omega\operatorname{Per}(E) .} \tag{4.1}
$$
Here $E$ is the resulting region. The constants may depend on the reference shape, the geometric bounds, and the model parameters. They are independent of the state, twists, and size.

The same conclusion holds for a fixed Lipschitz domain on the full round sphere or on a flat torus of fixed shape, provided that its complement also has nonempty interior and the boundary satisfies the same local graph condition. Scale all lengths on the surface and in the region by $R$ and take the limit along compatible fluxes. In particular, one may take a strip on the torus bounded by two parallel noncontractible closed geodesics. The ratio of its width to the corresponding transverse period may be any fixed number strictly between zero and one.

In both formulations $\operatorname{Per}(E)\asymp R$. It therefore suffices to obtain an upper bound of order $R$ from a fixed number of boundary patches and a lower bound of the same order from one regular arc.

### 4.2 Local boundary graphs and disk averages

The [small-region estimate](../../supplementary/Quantum-Hall-area-laws/复核/任意微小区域的熵.md) and the estimates for circular cuts give, for all centers and all $0<u\le c_0R$,
$$
 S(B(x,u))\le C u. \tag{4.2}
$$
Choose $c_0$ small enough that this radius is at most half the injectivity radius. In this range, the perimeter of a spherical disk is comparable to its radius. For disks below a fixed size we use the small-region estimate. For arbitrary measurable sets we have
$$
 S(A\cup B)\le S(A)+S(B),\quad
 S(A\cap B)\le S(A)+S(B),\quad
 |S(A)-S(B)|\le S(A\triangle B). \tag{4.3}
$$
These inequalities follow from strong subadditivity and equality of the entropies of complementary regions in a pure state. In applying them, we also use the small-region estimate for irregular fragments. If $F$ lies in a unit disk and $t$ is its area divided by $2\pi$ in magnetic-length units, then $S(F)\le C t(1+\log_+(1/t))$, with the right side set to zero at $t=0$. This controls a fragment without requiring entropy to be monotone under inclusion.

After dividing lengths by $R$, choose finitely many coordinate patches along the boundary and smaller disks $D$ in the patches so that the disks cover the entire boundary. In physical units, the radius of each $D$ is a fixed multiple of $R$. On each patch we can choose coordinates $x$ and $y$ with the following properties.

1. On $D$ and in a neighborhood of width at least $c_1R$ around it, the region has the form $y<g(x)$, where $g$ has uniform piecewise $C^{1,\alpha}$ and Lipschitz bounds after rescaling.
2. An isometry of the entire surface realizes any small constant shift in $y$ within the patch.

On the torus we use parallel coordinates. On the sphere of radius $R_s$, choose an equator through the center of the patch with the direction along the equator transverse to the graph. Use the parametrization
$$
 R_s\big(\cos(x/R_s)\cos(y/R_s),\
          \cos(x/R_s)\sin(y/R_s),\ \sin(x/R_s)\big).
$$
A shift in $y$ then corresponds to a rotation about the polar axis. To check that the local graph condition persists, take the direction of increasing graph parameter in the original chart as horizontal and the other coordinate direction as vertical. Align the new $y$ direction at the patch center with the old vertical direction and choose the sign of $x$ accordingly. Along the graph, the derivative of the new $x$ with respect to the old horizontal coordinate has a uniform positive lower bound near the patch center. Indeed, the partial derivative of the new $x$ in the old vertical direction vanishes at the center, the coordinate change has uniform second-order bounds, and the slope of the graph is bounded. Apply the chain rule on each piece. The choice of patches and the reduction of disk radii require only fixed scale factors, even at corners. Compactness of the reference boundary gives a uniform bound on the number of disks.

In each patch choose a smooth cutoff $\chi$ equal to one on $D$ and on a slightly smaller neighborhood than the one above, and zero outside the patch, with derivatives through second order bounded after rescaling. Set
$$
 f(x,y)=\chi(x,y)\frac{g(x)-y}{R}
$$
and extend by zero. Equation (6) of the [disk averaging lemma](../../supplementary/Quantum-Hall-area-laws/复核/层集熵和圆盘平均.md), with maximum scale $c_0R$, gives
$$
 \int_{\mathbb R} S(\{f>t\})\,dt\le C R . \tag{4.4}
$$
The role of the boundary regularity in (4.4) can be seen from the proof of the lemma. Denote the integral on the left by $\mathcal J(f)$. The level-set extension of a submodular set function, due to Lovász, gives the triangle inequality for $\mathcal J$ by strong subadditivity. Complement symmetry gives absolute homogeneity. For a normalized, smooth, radially decreasing averaging kernel of radius $u$, every positive superlevel set is a disk. Thus (4.2) bounds the corresponding averaging operator $T_u$ by $\mathcal J(T_u f)\le C\|f\|_1/u$.

The radial averages commute on both surfaces. At successive scales $u$ and $u/2$, factor the difference $T_{u/2}^2-T_u^2$ as $(T_{u/2}+T_u)(T_{u/2}-T_u)$. Apply the disk bound to the first factor. For the second, away from the interfaces of the smooth pieces, angular averaging cancels the linear term in the expansion of $f$. The remainder is $O((u/R)^{1+\alpha})$, taking $0<\alpha\le1$ by decreasing the exponent if necessary. Within distance $u$ of an interface the Lipschitz bound gives $O(u/R)$ on an area of order at most $Ru$. Together these estimates give $\|T_u f-f\|_1\le C R^2(u/R)^{1+\alpha}$. Starting at $u=c_0R$ and halving the radius, the successive differences contribute at most $C R\,2^{-j\alpha}$ at step $j$. Their sum and the initial average are both $O(R)$, which yields (4.4).

It follows that for some $|t|\le c_2$, the set $F=\{f>t\}$ satisfies $S(F)\le C R/(2c_2)$. We choose $c_2>0$ in advance, small enough that shifting any point of $D$ in the $y$ direction by a distance $\le 2c_2R$ keeps it in the region where $\chi=1$.

### 4.3 Moving a level set to the prescribed cut

Let $U$ be the isometry that shifts the $y$ coordinate by the signed amount $Rt$. Testing whether $U^{-1}(x,y)$ belongs to $F$ gives
$$
 D\cap UF=D\cap E.
$$
On the sphere, the full state is rotationally invariant, and changing gauge under a rotation introduces only a pointwise phase. Hence $S(UF)=S(F)$. Combining this with (4.2) and (4.3) gives $S(D\cap E)\le C R$.

On the torus let $a$ be the shortest period length. By the [translation periods of the full zero-energy subspace](../../supplementary/Quantum-Hall-area-laws/复核/环面零空间的共同平移周期.md), a bounded positive integer $B$ can be chosen so that translations by $B\lambda/L$ preserve the entropy for every $\lambda\in\Lambda$. Here $B$ is the integer denoted by $b$ in the density argument. These magnetic translations act by scalars on the full zero-mode space, and in real space they induce separate unitary maps from each side of the cut to its translate. Periodicity of the density alone would not imply this entropy invariance.

This translation lattice has covering radius at most $C/a$. Indeed, take a shortest period as the first basis vector. It is primitive. The component of the second basis vector along the first can be reduced to at most $a/2$ in absolute value. The absolute value of its normal component is $\pi L/a$ in oscillator coordinates, which is at least $\sqrt3 a/2$ by minimality of the first vector. Thus both basis vectors have length at most $C L/a$. Among the allowed translations, choose the one closest to $U$ and denote it by $U'$. The displacement error is $O(1/a)$, and
$$
 S(D\cap U'F)\le S(D)+S(F)\le C R .
$$
The symmetric difference $(D\cap U'F)\triangle(D\cap E)$ lies in a neighborhood of the graph of length $O(R)$ and width $O(1/a)$. This follows directly from the Lipschitz bound on $g$ and the margin provided by the cutoff. Subdividing the graph by arc length, we can cover this neighborhood by $O(1+R)$ small disks of fixed diameter. Partition the symmetric difference into disjoint pieces by assigning each point to the first disk covering it. The [small-region estimate](../../supplementary/Quantum-Hall-area-laws/复核/任意微小区域的熵.md) bounds the entropy of each piece uniformly. Equation (4.3) again gives $S(D\cap E)\le C R$.

We can choose the boundary cover so that the disks still cover the boundary after the radius of each $D$ is halved. The interior left uncovered by the original disks is then at distance at least $c_3R$ from the boundary. Since the area is $O(R^2)$ and disks of sufficiently small fixed rescaled radius have area bounded below by a positive multiple of $R^2$, a bounded number of disks of radius $c_4R$ lying entirely in the interior suffice to cover this remainder. For example, one may first choose a maximal separated set of points. Taking the union of these disks with all the sets $D\cap E$ and using (4.2) and (4.3) proves the upper bound in (4.1).

### 4.4 A lower bound from a single regular boundary arc

Choose a $C^{1,\alpha}$ boundary arc of positive length away from the corners and take a closed subarc in its interior. By the rescaled geometric bounds, we can choose the subarc to have length at least $c_5 R$, with arc length between points uniformly comparable to their distance in the chart and with the subarc well separated from the rest of the boundary outside the chart. Fix a small $\delta>0$. Along the arc place $m\ge c_6 R$ points $x_i$ at mutual distances of at least four. From each point move $2\delta$ along both the inward and outward normals and center disks of radius $\delta$ at the resulting points. All disks are pairwise disjoint, and the two disks of each pair lie on opposite sides. For the latter assertion, it suffices that within a radius of $4\delta$ the local arc deviate from its tangent by $o(\delta)$. The uniform rescaled $C^{1,\alpha}$ and metric bounds give this estimate without any assumption of a positive lower bound on the radius of curvature.

For bosons, the two-mode arguments on the [sphere](../../supplementary/Quantum-Hall-area-laws/复核/玻色子的跨界局部纠缠.md) and the [torus](../../supplementary/Quantum-Hall-area-laws/复核/环面上的玻色下界.md) give a lower bound on the conditional mutual information for each pair of small disks at fixed $\delta$. In the last step use the disk pairs constructed here in place of those along the circle of latitude or circular arc. All other steps remain unchanged, giving $S(E)\ge c m$.

For fermions, apply the [matching and measurement procedure for a torus disk](#sec-3) to these $m$ points. The argument needs three estimates. The first is a positive lower bound on the occupation at a point. The second is an upper bound on the norm of the Gram matrix of coherent states at separated points. Third, on lowest Landau level states, the annihilation operators of the two orthogonal physical modes in each disk pair must both equal $\sqrt w$ times the annihilation operator of the same boundary mode up to $O(\sqrt w\,\delta)$, with $w\asymp\delta^2$. All three estimates have already been established on the torus. On the sphere use normalized coherent modes $u_{x_i}$, whose mean occupations are $N/(L+1)$ and whose overlaps satisfy
$$
 |\langle u_{x_i},u_{x_j}\rangle|
 =\cos^L\!\left(\frac{d(x_i,x_j)}{2R_s}\right)
 \le e^{-d(x_i,x_j)^2/4}.
$$
Since the separation is at least four, the number of points within distance $j+1$ of a given point is at most $C(j+1)^2$. Hence the absolute row sums are uniformly bounded. For the two small disks on either side of a given point, truncate the coherent mode at each disk center to its disk and normalize it. Orthogonal projection back to the lowest Landau level gives exactly the corresponding coherent mode multiplied by $\sqrt w$, where $w=1-\cos^{2(L+1)}(\delta/(2R_s))\asymp\delta^2$, as shown in [Eqs. (2)–(3) of the two-mode proof on the sphere](../../supplementary/Quantum-Hall-area-laws/复核/玻色子的跨界局部纠缠.md). After a suitable choice of phases, each of the two coherent modes at the disk centers differs from the boundary mode by $O(\delta)$, by the same overlap formula. The fermionic anticommutation relations transfer this estimate to the operator norm of the difference of the annihilation operators. Thus the same argument gives $S(E)\ge c m$ on the sphere as well. This proves Theorem 4.1. $\square$

### 4.5 A shape-independent upper bound for convex cuts

**Corollary 4.2.** On the flat torus above, let $K$ be any planar convex body of diameter $R\ge1$. Suppose that some point of $K$ is the center of an isometric planar chart of radius $20R$ that embeds in the torus. Then
$$
 S(K)\le C R\le C'\operatorname{Per}(K)
$$
with constants depending only on the model. This includes sequences with interior angles tending to zero, progressively flatter shapes, or unbounded numbers of corners. We make no claim of a corresponding uniform lower bound for arbitrarily thin convex bodies.

First consider $1\le R\le R_0$, where $R_0$ depends only on the model. By the embedding condition, the shortest period has length at least $40R$. At each point, [angular averaging over the unit disk](../../supplementary/Quantum-Hall-area-laws/复核/环面上的玻色下界.md) gives mean occupation $(1-e^{-1})\rho(z)$ for the normalized physical mode. For fermions this is at most one. For bosons the occupation has a fixed upper bound because repeated annihilation at the same point gives zero. We can therefore apply the [fixed-diameter estimate](../../supplementary/Quantum-Hall-area-laws/复核/任意微小区域的熵.md) directly to $K$ to obtain $S(K)\le C_{R_0}R$. For the rest of the proof, take $R_0$ large enough that the error in aligning the level set by translation is less than the cutoff margin and the shortest period meets the threshold for the density estimate.

Translate coordinates so that the chosen point is the origin. Group the outward normals according to the nearest of the four signed coordinate directions. For each group, rotate the local coordinates so that the chosen direction points upward. The supporting half-planes then have the form $y\le mx+b$, with $|m|\le1$ and $0\le b\le\sqrt2 R$. The upper boundary of their intersection is the graph of
$$
 g(x)=\inf_{(m,b)}(mx+b)
$$
which is concave and 1-Lipschitz. Intersecting the four groups gives $K$. The boundary has zero area and does not affect the entropy.

Take $D=B(0,2R)$ and a cutoff equal to one within radius $3R$ and zero outside radius $5R$, with derivatives through second order scaled according to length. As above, set $f(x,y)=\chi(x,y)(g(x)-y)/R$ with this cutoff $\chi$. After rescaling, the first derivative of $g(Rx)/R$ is monotone and bounded in absolute value by one, so its distributional second derivative has total variation at most two. After multiplication by the cutoff, the distributional Hessian of $f$ has total variation bounded by an absolute constant. In two dimensions this bound is unchanged upon scaling back. The variant in [Section 3 of the disk averaging lemma](../../supplementary/Quantum-Hall-area-laws/复核/层集熵和圆盘平均.md) gives (4.4) with a constant independent of the convex body. Repeating the translation and intersection argument for each of the four groups gives $S(D\cap\{y<g(x)\})\le C R$. Taking the intersection of the four sets proves the claim. $\square$

<a name="sec-5"></a>

## 5. Conclusions

The two-sided bounds show that the real-space entropy grows in proportion to perimeter at the specified dense fluxes. A common degree count controls the spherical and torus estimates, even when the state on the torus is a superposition of different momenta. For a general fixed shape, symmetry and disk averaging control the upper bound, whereas a single regular arc of length comparable to the perimeter supplies the lower bound.

The constants for such shapes may depend on their geometry. The shape-independent estimate for convex bodies in a sufficiently large embedded torus chart is an upper bound only, as is the estimate for a sharp orbital cut on the sphere. The perimeter bounds do not establish convergence of the entropy per unit length or determine a constant or corner contribution.
