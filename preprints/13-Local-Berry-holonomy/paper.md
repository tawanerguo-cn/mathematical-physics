# Local Berry holonomy and path lengths for a moving Moore–Read quasihole on a torus

**Abstract.** We study Berry transport in the fermionic Moore–Read model on a finite flat torus with $N\ge3$ electrons and $2N+1$ flux quanta. We fix the electronic boundary twists and one of two quasiholes. Loops of the other quasihole in any coordinate disk whose closure avoids the fixed quasihole realize exactly $U(8)$ on the full zero-mode space. The proof uses the physical inner product to extend local parallel splittings over the position torus, where the odd degree of the indecomposable zero-mode bundle constrains the holonomy group. For disks of radius $\rho$ about a fixed point, the supremum over targets of the infimal loop length grows as $\Theta(\rho^{-(m+1)})$. Here $m$ is the least Taylor order through which the curvature coefficients in a radially parallel frame generate $\mathfrak u(8)$ under real linear combinations and commutators. The bundle degree gives $1\le m\le4(4N+(-1)^N)-2$. Generically the length grows as $\Theta(\rho^{-3})$ for three electrons and $\Theta(\rho^{-2})$ for four. We allow repeated loops and take the adiabatic limit separately for each path.

<a name="sec-1"></a>

## 1. Introduction

Moving a quasihole around a small circle on a torus can change a many-electron state even when no other quasihole lies inside the circle. In a degenerate ground space the change is a matrix, and traversing two such circles in opposite orders can change an occupation probability. This observation leaves two questions open. Which matrices can be obtained by varying a single quasihole position in a disk? How far must the quasihole travel to produce a prescribed rotation as the disk shrinks?

Chung and Stone (arXiv:cond-mat/0611754) obtained the analytic continuation of two Moore–Read quasiholes around the fundamental cycles of a torus. Prodan and Haldane (arXiv:1001.1930) computed Berry curvature from projections onto pinned zero modes on a sphere. The distinction between analytic continuation and transport matters even on a contractible disk. A single-valued holomorphic frame $J$ of zero modes returns to itself after a circuit. The coefficients of a parallel state in this frame evolve with the connection form $G^{-1}\partial G$, where $G=J^*J$ is the Gram matrix in the physical inner product. The variation of $G$ can therefore affect the transport.

Mean pumped charge probes a different quantity. For one positive winding around a torus cycle in the pinned model considered here, equal weighting of the zero modes and averaging over the corresponding boundary twist give $e/4$ in the adiabatic limit, where $-e$ is the electron charge. This traced response leaves the action on individual states at fixed twists undetermined.

We consider the fermionic Moore–Read three-body Hamiltonian with two pinning sites. For any fixed boundary twists and torus modulus, moving one site around loops in an arbitrarily small disk whose closure avoids the other gives the full unitary group on the eight-dimensional kernel. In particular, inserting a contractible loop into a prescribed path can change its transport to any unitary map between the same endpoint fibers. The path may have to traverse parts of the disk many times.

To determine the group, we extend the kernel holomorphically across the excluded collision point by imposing a double zero on the pair constraint. A local parallel splitting would give a fixed orthogonal projection in the many-body Hilbert space and hence a splitting over the entire position torus. The bundle has rank eight and odd degree, and the slope bound on its subbundles excludes such a splitting. Applying the extension argument to tensor powers lets us use the global degree to identify the closure of the local group. Smooth contractions of loops then give exact reachability. With more pinned quasiholes the same extension argument still yields pairs of transports that fail to commute even modulo phase.

The length estimate uses successively higher Taylor coefficients of the curvature at the disk center. Truncating just before the order $m$ at which these coefficients generate $\mathfrak u(8)$ confines the transport to a proper closed subgroup. The omitted part bounds how far a path of given length can move away from this subgroup. Conversely, products of circular arcs and their reversals at two radii cancel lower orders. Repetition produces a fixed neighborhood of the identity. Together the two estimates give a worst-case length of order $\rho^{-(m+1)}$ for disk radius $\rho$ at fixed system size, without a uniform assumption on the time needed for adiabatic evolution.

<a name="sec-2"></a>

## 2. Berry transport in the pinned zero-mode space

Only the position of a pin varies during a local circuit. Keeping the electronic boundary conditions fixed places all the zero-mode spaces in the same Hilbert space, a property used both to define the transport and to identify its group.

### 2.1 Microscopic model

Let $X$ be a flat torus of arbitrary complex modulus. Take $N\ge3$ fully polarized electrons and $L=2N+1$ flux quanta. For any fixed boundary twists, the one-electron lowest Landau level is the space of holomorphic sections of a magnetic line bundle $\mathcal L$ of degree $L$. The many-electron Hilbert space is
$$
 \mathcal H=\bigwedge^N H^0(X,\mathcal L).
$$
We use the physical inner product throughout, with no orthogonality assumption on the pairing basis. The three-electron term $H_3$ penalizes the cubic alternating coefficient at triple coincidence. Fix one pin at $a$ and let the other move with position $w$. In a local frame the map
$$
 B_x(f\wedge g)=(fg'-f'g)(x)
$$
extracts the term linear in the relative coordinate of an electron pair. Taking adjoints with the induced norm on the target fiber gives the Hamiltonian
$$
 H(w)=H_3+\lambda_a(B_a^*B_a)^{[N]}
              +\lambda_w(B_w^*B_w)^{[N]},\qquad \lambda_a,\lambda_w>0 .
$$
The superscript denotes the sum over unordered electron pairs. For $H_3$ we may use either the [contact quadratic form or the sum of the corresponding orthogonal projectors](../11-Gaps-and-compression/paper.md#sec-2). Only the common kernel of the positive terms enters the Berry connection.

Let $P(w)$ be the orthogonal projection in $\mathcal H$ onto $\mathcal Z_w=\ker H(w)$. A state transported parallel to the zero-mode space satisfies
$$
 P(w)\,d\psi=0,\qquad P(w)\psi=\psi .
 \tag{2.1}
$$
Equivalently, $\dot\psi=[\dot P,P]\psi$ along the path, with derivatives in the fixed space $\mathcal H$. All physical paths considered here avoid the collision $w=a$.

### 2.2 The local holonomy group

**Theorem 2.1.** For every open coordinate disk $D$ whose closure avoids $a$ and every $w_0\in D$,
$$
 \boxed{\displaystyle
 \{U_\gamma:\ \gamma(0)=\gamma(1)=w_0,\ \gamma\subset D,\ \gamma\text{ piecewise smooth}\}
       =U(\mathcal Z_{w_0})\simeq U(8).}
 \tag{2.2}
$$
Here $U_\gamma$ denotes transport by (2.1) around the loop. The equality holds in any orthonormal basis of the initial fiber. On rays the group is $PU(8)$.

**Proof.** The [count and construction of the full kernel](../12-Zero-modes-and-transport/paper.md#sec-2) give dimension eight with one extra flux quantum and two prescribed positions. To use the degree of the bundle we extend the family over the entire torus of positions. Locally, impose $B_a=0$ and replace the second constraint by the divided difference $(B_w-B_a)/(w-a)$ in a common trivialization. At $w=a$ this requires the linear pair coefficient and its first derivative with respect to the pair center to vanish. These holomorphic constraints have constant rank, so their kernels form a holomorphic subbundle $\mathcal Z\subset X\times\mathcal H$. Simply repeating the same physical pinning term at coincidence could introduce extra zero modes.

The [slope calculation for the zero-mode bundle](../../supplementary/Quasihole-Berry-holonomy/复核/单个位置的零模丛与斜率.md) gives
$$
 \operatorname{rank}\mathcal Z=8,\qquad
 \deg\mathcal Z=
 \begin{cases}
 -4N-1,&N\text{ even},\\
 -4N+1,&N\text{ odd}.
 \end{cases}
$$
Under a finite multiplication cover of the torus the bundle splits into eight line bundles of equal degree. For a subbundle of rank $h$, its pulled-back determinant maps nontrivially to at least one line summand of the $h$th exterior power. Comparing degrees and dividing by the degree of the cover bounds the slope of the subbundle by $\deg\mathcal Z/8$. In a direct sum, both summands would have to attain this bound since their ranks and degrees add. The degree is odd, so equality requires a rank divisible by eight. This excludes any nontrivial holomorphic direct-sum decomposition.

We give the argument relating this global obstruction to transport in $D$, following the [fixed-inner-product criterion for parallel transport](../../supplementary/Quasihole-Berry-holonomy/复核/固定内积与局部平行输运.md). Write $H_D$ and $H_X$ for the holonomy groups on the disk and on the extended position torus, respectively. Put $K=\overline{H_D}$. Contraction of loops in $D$ makes $K$ connected.

**Extension of parallel splittings.** An $H_D$-invariant subspace and its orthogonal complement transport to well-defined parallel subbundles on the disk. They are holomorphic because $P\,d$ is the Chern connection of the induced metric. For holomorphic sections $f$ and $g$ of the two subbundles, expand $\langle f(z),g(z)\rangle=0$ in $\bar z$ and $z$. Each coefficient vanishes, so $\langle f(z),g(w)\rangle=0$ for independent points, first locally and then throughout the disk by continuation. This polarization argument uses a single ambient inner product, as in Cowen and Douglas, *Complex geometry and operator theory* (1978), Proposition 1.18.

The ambient orthogonal projection onto the span of all fibers of the first subbundle thus realizes the splitting in each fiber. Composed with the quotient by $\mathcal Z$, its restriction to $\mathcal Z$ is a holomorphic map vanishing on the disk. It vanishes everywhere. The fixed projection preserves every fiber and commutes with $P$, so the splitting extends as a parallel splitting over $X$. Indecomposability now implies that $K$ acts irreducibly.

**The global structure group.** The determinant image of $K$ is the full circle. Otherwise it would be trivial by connectedness, and the determinant curvature would vanish on the disk. The formula $P=J(J^*J)^{-1}J^*$ in a holomorphic frame makes this curvature real analytic. Its vanishing would extend over $X$, contrary to the nonzero degree. The Lie algebra of $K$ therefore has a central element of nonzero trace, since its commutator algebra is traceless. By irreducibility this element is scalar, so $K$ contains the scalar circle.

The same extension of parallel splittings applies to every tensor power. Thus each $U\in H_X$ preserves every $K$-invariant subspace in the corresponding tensor representation. For each positive integer $p$, averaging an arbitrary endomorphism under conjugation by $k^{\otimes p}$ with Haar measure on $K$ gives an operator commuting with $U^{\otimes p}$, as follows by taking spectral projections of its self-adjoint parts. Applied to matrix units, this gives equality of the moments of Haar measure and its left translate by $U$ for monomials with equal numbers of matrix entries and conjugates. All other moments vanish by scalar invariance. Density of these polynomials in the continuous functions on $U(8)$ implies equality of the measures. Their supports satisfy $UK=K$, so $H_X\subset K$. Transporting a base frame along paths in $X$ and allowing right multiplication by $K$ now reduces the unitary frame bundle to $K$.

**Determination of the group.** By the [determinant winding lemma](../../supplementary/Quasihole-Berry-holonomy/复核/不可约群的行列式绕数.md), the degree $d=\deg\mathcal Z$ occurs as the determinant winding of a loop in $K$. Indeed, a frame over the one-skeleton of the torus and a frame over its two-cell differ on the boundary by a loop whose determinant has winding $\pm d$. Lift the loop of winding $d$ to the product of the central torus and the simply connected semisimple cover. The central torus acts by scalars. The semisimple factor must therefore end at $e^{-2\pi i d/8}I$, a scalar of order eight.

In an irreducible tensor product the order of such a scalar divides the least common multiple of the factor dimensions. Neither $2\times4$ nor $2\times2\times2$ permits order eight. A single simple factor remains. Its rank $\ell$ is at most seven since its image lies in $SU(8)$ with finite kernel. The classification of simply connected compact simple groups bounds the center order by $\ell+1$, with equality only in type $A_\ell$. Order eight forces type $A_7$, whose image has the full dimension of $SU(8)$. Including the scalar circle gives $K=U(8)$.

Finally, velocities at the identity of smooth curves in $H_D$ form a real subspace of $\mathfrak u(8)$, invariant under conjugation by $H_D$ and hence by its closure. This subspace is an ideal. Every element of $H_D$ is joined smoothly to the identity by contracting its loop. If all velocities were traceless, the determinant would be constant along each contraction. If all were scalar, the projective image would be constant. Both possibilities contradict density. Simplicity of $\mathfrak{su}(8)$ then gives the entire Lie algebra. Multiplying curves whose velocities form a basis and applying the inverse function theorem gives a neighborhood of the identity in $H_D$. Connectedness of $U(8)$ proves (2.2) without taking a closure. $\square$

### 2.3 Adiabatic dynamics and the charge response

On each prescribed loop the finite-dimensional Hamiltonian has an eight-dimensional kernel. With smooth positive pinning strengths the positive spectrum stays a positive distance from zero by compactness. Set $t=T\lambda$ with $0\le\lambda\le1$. An initial zero mode evolves by (2.1) as $T\to\infty$, with no dynamical phase.

To see the error estimate, let primes denote derivatives in $\lambda$, put $A=[P',P]$, and introduce an auxiliary evolution generated by $H+i(\hbar/T)A$. Since $[A,P]=P'$, this evolution intertwines the kernels and restricts to (2.1) on them. Let $S$ be the inverse of $H$ on its positive spectral subspace and zero on its kernel. Then $[H,SAP-PAS]=A$. One integration by parts in the relative evolution operator gives an operator-norm error of $O(T^{-1})$ on the initial kernel, as in the [finite-system adiabatic and charge-transport estimate](../../supplementary/Torus-zero-modes/复核/混合陈数与有限体系的绝热输运.md). Piecewise smooth paths admit reparametrizations with vanishing derivatives at the joins, which leave parallel transport unchanged.

The charge estimate uses the equal mixture of all eight initial states and averages the time integral of the current conjugate to the flux over the corresponding boundary twist. Each run holds both twists fixed. For winding number $n_j$ along cycle $j$, the result is $\overline{\mathcal Q}_j=e n_j/4+O(T^{-1})$. Thus a disk loop gives zero pumped charge under these averages in the adiabatic limit. Equation (2.2) concerns the entire matrix at a single pair of twists. Neither taking a trace nor analytically continuing the pairing functions alone determines this matrix.

### 2.4 Contractible changes of a prescribed path

Fix a collision-free path from $w_0$ to $w_1$ with transport $U_0$. For any unitary isomorphism $V$ between the endpoint fibers, first traverse a loop with transport $U_0^{-1}V$ in an arbitrarily small disk around $w_0$, then follow the prescribed path. The new path is homotopic to the original relative to its endpoints and has transport $V$. The same insertion works at the start of an exchange path along which both quasiholes move.

Such an insertion can be long. In a radially parallel frame centered at $w_0$ the connection coefficients are $O(\rho)$ on a disk of radius $\rho$, whence
$$
 \|U_\gamma-I\|\le C\rho\,\operatorname{length}(\gamma).
$$
A smooth loop scaled down proportionally changes the state by only $O(\rho^2)$ in norm. For transport a fixed distance from the identity the length must diverge. The [sharp length estimate](#sec-3) below depends on the orders at which independent matrix directions become available. Even for the same rank, the [curvature calculations for three and four electrons](../../supplementary/Quasihole-Berry-holonomy/checks/jets/README.md) give different generic powers of $\rho$.

A [numerical example with three electrons](../../supplementary/Quasihole-Berry-holonomy/checks/sample/README.md) illustrates the observable effect of the order of two contractible circles. Start with the normalized projection of the Slater determinant $|0,1,2\rangle$ onto the initial kernel. Using 1024 steps per circle gives final occupation probabilities for orbital zero of approximately $27.79\%$ in one order and $33.07\%$ in the reverse order. An overall phase cannot account for this difference. The numbers come from discretized transport, whereas the group identification in (2.2) follows independently from the bundle argument.

### 2.5 More than two quasiholes

The extension of parallel splittings also constrains larger zero-mode spaces. Take $s\ge1$, $N>s$, $N\ge3$, and flux $2N+s$. Fix $2s-1$ of the $2s$ quasiholes at distinct sites and move the last one in a disk whose closure avoids them. Every nonzero invariant subspace of the disk holonomy group has dimension at least
$$
 \min_{\substack{0\le d\le s\\d\equiv N\ (2)}}
             \frac{8s}{\gcd(8s,s+2d)}\ \ge\ 3 .
$$
Here $d$ counts unpaired electrons in the residue filtration. A parallel splitting still extends over the whole position torus, so the [rank bound for direct summands of the zero-mode bundle](../../supplementary/Quasihole-Berry-holonomy/复核/单个位置的零模丛与斜率.md) applies.

If all transports commuted modulo phase, each group commutator would be scalar. Its determinant is one, so the scalar belongs to a finite set of roots of unity. Contracting one loop continuously to a point would force the commutator to be the identity. A commuting family of unitaries admits simultaneous diagonalization, in contradiction with the rank bound. Thus every such disk contains two loops whose transports fail to commute even projectively. For $s>1$ this argument leaves the full group undetermined.

<a name="sec-3"></a>

## 3. The length of a loop in a shrinking disk

Return to the [two-quasihole setting](#sec-2) and fix the system and the center $w_0\ne a$. Every target is reachable for each radius $\rho$ small enough to exclude the other pin. To compare radii we count the actual distance traveled on the torus, with multiplicity for repeated segments. The elementary length bound above uses only the size of the connection. A sharper bound must distinguish the matrix directions that appear at different orders in $\rho$.

### 3.1 Curvature coefficients and the length exponent

Use flat coordinates $(x,y)$ with origin at $w_0$. Parallel transport an orthonormal basis at the origin along radii. Here $A$ denotes the connection one-form in this frame. The radial condition $xA_x+yA_y=0$ gives a real-analytic skew-Hermitian matrix function $C$ such that
$$
 A=(-y\,dx+x\,dy)C(x,y),\qquad
 C=\sum_{j\ge0} C_j,\quad
 F_{xy}=\sum_{j\ge0}(j+2)C_j .
 \tag{3.1}
$$
Here $C_j$ is a homogeneous polynomial of degree $j$ and $F$ is the curvature. The radial frame is real analytic by the analytic dependence of the projection and of the parallel transport equation along each radius. The radial condition makes $A_y$ divisible by $x$ and $A_x$ by $y$. Since $A\wedge A=0$, taking the exterior derivative gives (3.1).

Let $\mathfrak g_j$ be the real matrix Lie algebra generated by all coefficients of $C_0,\ldots,C_j$, including iterated commutators. Define
$$
 m=\min\{j:\mathfrak g_j=\mathfrak u(8)\}.
$$
Changing the initial orthonormal basis conjugates each algebra, and rotating the coordinate axes preserves the span of the coefficients at each degree. Thus $m$ is independent of both choices.

**Theorem 3.2.** For the [pinned Hamiltonian](#sec-2) with two quasiholes, let $b=-\deg\mathcal Z=4N+(-1)^N$. Then
$$
 1\le m\le 4b-2.
$$
Let $L_\rho(V)$ be the infimum of the lengths of piecewise smooth loops based at the center of the open disk of radius $\rho$, contained in that disk and realizing $V$. There are positive constants $c,C$ depending only on the system and the center such that, for all sufficiently small $\rho$,
$$
 \boxed{c\rho^{-(m+1)}\ \le\
       \sup_{V\in U(8)}L_\rho(V)\ \le\ C\rho^{-(m+1)} .}
 \tag{3.2}
$$
Every fixed target outside a single proper closed subgroup satisfies the lower bound with the same exponent and a possibly target-dependent constant. In particular, the worst-case length diverges at least as fast as $\rho^{-2}$. If the curvature at the center and its two first covariant derivatives already generate $\mathfrak u(8)$, the exponent is exactly two.

Related formulations include the [shortest-path problem of Tanimura et al.](https://arxiv.org/abs/quant-ph/0406038) and [geometric lower bounds on quantum gate lengths](https://arxiv.org/abs/2412.12013). Here the pinning Hamiltonian restricts the accessible subspaces to a specific two-parameter family. A path of subspaces must arise from motion of a single pin in the prescribed disk.

### 3.2 A lower bound from the truncated connection

For every proper Lie subalgebra $\mathfrak k\subsetneq\mathfrak u(r)$ with $r\ge2$, the closure $K$ of the group generated by its exponentials is proper. Otherwise invariance of $\mathfrak k$ under conjugation by its own exponentials would imply invariance under all of $U(r)$. It would then be a proper ideal and hence contained either in the center or in $\mathfrak{su}(r)$. Its exponentials would lie in the scalar group or the special unitary group, respectively, a contradiction.

This fact first shows that $m$ is finite. If all the coefficients together generated a proper algebra, convergence of the analytic expansion would put the connection in this algebra on a sufficiently small disk. Approximating the connection along each path by piecewise constant matrices would then place all transports in a proper closed subgroup, contradicting the [local holonomy theorem](#sec-2). Finite dimensionality ensures that finitely many coefficients suffice. Since $C_0$ is a single matrix it cannot by itself generate a noncommutative algebra, so $m\ge1$.

Now take $\mathfrak k=\mathfrak g_{m-1}$ with $K$ as above. Truncating (3.1) after $C_{m-1}$ confines all loop transports to $K$. The factor $-y\,dx+x\,dy$ makes the omitted connection form at most $C'\rho^{m+1}$ in norm. Integrating the equation for the relative matrix of the two unitary evolutions along any loop realizing $V$ and taking the infimum gives
$$
 \operatorname{dist}(V,K)\le C'\rho^{m+1}L_\rho(V).
 \tag{3.3}
$$
The distance is in operator norm. For $V\notin K$ it is strictly positive and independent of $\rho$. Unitarity prevents exponential amplification of the error, so the comparison applies even to arbitrarily long loops.

### 3.3 An upper bound from repeated circular arcs

Choose a unit direction $e(\theta)=(\cos\theta,\sin\theta)$. Travel radially to $r e(\theta)$, follow a circular arc about the center through angle $t$, and return radially. Write $W_2(r,t)$ for the transport, suppressing $\theta$. Only the arc contributes, so
$$
 \partial_t W_2(r,t)=-r^2 C(r e(\theta+t)) W_2(r,t),
 \qquad W_2(r,0)=I.
$$
Thus $W_2=I+O(r^2)$. To remove successive lower orders, define
$$
 W_{n+1}(r,t)=W_n(2r,t)\,W_n(r,t)^{-2^n},\qquad n\ge2 .
$$
Negative powers correspond to reversed loops and matrix products are implemented from right to left. Inductively $W_n=I+O(r^n)$, since the term of order $r^n$ cancels at the next step. For fixed $n$ the length is $O_n(r)$ and the greatest distance from the center is $2^{n-2}r$. This estimate is uniform on a fixed interval of small angles. Analytic dependence in the differential equation ensures that the expansion and remainder estimates also hold after one derivative with respect to $t$.

Write $W_n=I+r^n K_n(t)+O(r^{n+1})$. At $t=0$ every factor is the identity. First derivatives therefore add under multiplication, and iteration gives
$$
 K_n'(0)=-\left[\prod_{\ell=2}^{n-1}(2^n-2^\ell)\right]
                    C_{n-2}(e(\theta)).
 \tag{3.4}
$$
The matrix $K_n(t)$ is skew-Hermitian. Take $r=\rho/2^{m+1}$. For $2\le n\le m+2$ all the loops lie inside the prescribed open disk. Repeating each loop $\lfloor r^{-n}\rfloor$ times yields
$$
 W_n(r,t)^{\lfloor r^{-n}\rfloor}
          \ \longrightarrow\ \exp K_n(t)
 \quad\text{in }C^1.
$$
This follows by taking the matrix logarithm near the identity. The total length is $O(r^{1-n})$, at most $O(\rho^{-m-1})$.

Values in finitely many directions on the unit circle recover all coefficients of a homogeneous polynomial by linear combinations, for example by interpolation at distinct slopes. By (3.4), finitely many limiting curves $g_i(t)=\exp K_{n_i}(t)$ have velocities $X_i$ at zero that generate the whole Lie algebra. Let $\mathcal G$ be the group generated by the values of these curves. The real span of $\operatorname{Ad}_g X_i$ for $g\in\mathcal G$ is invariant under $\operatorname{Ad}\mathcal G$. Differentiating along each curve shows invariance under every $\operatorname{ad}_{X_i}$. The span therefore contains all iterated brackets and equals $\mathfrak u(8)$.

Choose 64 basis vectors from this set. Multiply the corresponding expressions $g\,g_i(t)\,g^{-1}$ in any fixed order, using an independent parameter for each. Each $g$ is a finite product of fixed curve values and their inverses. The resulting map sends zero to the identity and has invertible differential there. Replace every curve by the repeated loops at finite $\rho$. The maps still send zero to the identity and converge in $C^1$ on a small parameter ball.

This convergence gives exact reachability of a neighborhood of the identity independent of $\rho$. In logarithmic coordinates normalize the limiting differential to the identity. On a sufficiently small fixed ball the approximating map $f$ then satisfies $\|Df-I\|\le1/2$. For every $y$ in the ball of half that radius, the contraction $x\mapsto y+x-f(x)$ gives a preimage. Every unitary matrix has a skew-Hermitian logarithm of operator norm at most $\pi$. Dividing this logarithm into equal parts expresses the target as a product of elements of the neighborhood, with a fixed bound on their number independent of both the target and $\rho$. This proves the uniform upper bound in (3.2).

### 3.4 A bound on the required Taylor order

The length bounds now agree, but identifying the exponent still requires a stopping order for the curvature expansion. We derive one for any holomorphic subbundle $E$ of rank $r\ge2$ in a fixed finite-dimensional inner product space over a compact connected complex curve, provided that the induced holonomy on arbitrarily small disks is $U(r)$. Use the real and imaginary parts of a holomorphic coordinate $z$ centered at zero. Equivalence of metrics changes only the constants in the length comparison. Write $b=-\deg E>0$, let $V=E_0$ denote the initial fiber, and put $k=4b-2$ and $\mathfrak l=\mathfrak g_k$.

#### 3.4.1 Parallel splittings of the tensor square

Let the columns of $J_0$ be an orthonormal basis of $V$ in the ambient space. Near the center there is a unique holomorphic frame $J(z)$ satisfying $J_0^*J(z)=I$. In terms of any local holomorphic frame $T(z)$ it is $T(z)(J_0^*T(z))^{-1}$. Each entry is a ratio of global sections of $\det E^*$ with a common denominator $\Delta$ nonzero at the origin. Indeed, replace one row of $J_0^*T$ by the row of the prescribed ambient component and take the determinant. Consequently, in
$$
 J_2(z)=J(z)\otimes J(z),\qquad G(z,\bar z)=J_2(z)^*J_2(z)
$$
all entries of $J_2$ have common denominator $\Delta^2$, and the numerators are sections of a line bundle of degree $2b$. Treating the power series variables as independent gives $G(z,0)=G(0,\bar z)=I$.

Take any orthogonal projection $Q_0$ commuting with the action of $\mathfrak l$ on $V^{\otimes2}$. Extend it to a constant matrix $Q$ in the radially parallel frame. The induced connection form on the tensor square is $A\otimes I+I\otimes A$, so (3.1) gives
$$
 \nabla Q=O(|z|^{k+2}).
$$

Let $B(z,\bar z)$ represent $Q$ in the holomorphic frame $J_2(z)$. Since $\bar\partial B=O(|z|^{k+2})$, its expansion through total degree $k+2$ contains no $\bar z$. Comparing pure $z$ terms in $B^*G=GB$ and using $G(z,0)=I$ gives $B=Q_0$ through that order. Hence
$$
 [Q_0,G(z,\bar z)]=O(|z|^{k+3}).
$$
Polarize the left-hand side to $[Q_0,J_2(w)^*J_2(z)]$. As $k+2=4b$, every coefficient of $\bar w^i z^j$ with $0\le i,j\le2b$ vanishes. For fixed $i\le2b$, each entry of the coefficient of $\bar w^i$ is a section of degree $2b$ divided by $\Delta(z)^2$. Its vanishing order at zero is at least $2b+1$, so it vanishes identically. Fixing $z$ and applying the same argument to $\bar w$ makes the entire polarized matrix vanish.

Thus the constant idempotent $Q_0$ in the holomorphic frame commutes exactly with $G$ and gives an orthogonal holomorphic splitting. The block diagonal form of $G^{-1}\partial G$ shows that the splitting is parallel. Since arbitrarily small disks realize $U(r)$, the projection $Q_0$ must commute with its tensor-square action.

#### 3.4.2 Recovery of the Lie algebra

Every matrix commuting with the tensor-square action of $\mathfrak l$ is a linear combination of such projections, by decomposing it into its two self-adjoint parts and using the spectral decomposition of each. The commutant of this action therefore agrees with that of the tensor-square action of $U(r)$. If we view the endomorphisms invariant under the latter action as invariant vectors in
$$
 V\otimes V\otimes V^*\otimes V^*
$$
then interchanging the second and third factors identifies these invariants with the commutant of the conjugation representation on $\operatorname{End} V$. The same rearrangement applies to $\mathfrak l$.

The traceless matrices $\mathfrak{sl}_r(\mathbb C)$ form an irreducible space under conjugation by $U(r)$. An invariant subspace is closed under commutators with arbitrary matrices, and $\mathfrak{sl}_r$ is simple. Reducibility under $\mathfrak l$ would enlarge the commutant by an orthogonal projection. Hence $\mathfrak l$ also acts irreducibly on the traceless matrices. It cannot consist solely of scalars, and the complex span of its traceless parts is invariant under this action. This span equals $\mathfrak{sl}_r$. Since the matrices in $\mathfrak l$ are skew-Hermitian, their traceless parts span $\mathfrak{su}(r)$ over the reals. Taking brackets gives $\mathfrak{su}(r)\subset\mathfrak l$.

For the determinant, write the top exterior product of the normalized frame as $v(z)=\bigwedge^r J(z)$. Then
$$
 v(z)=v(0)+\sum_{a\ge1}v_a z^a,\qquad v_a\perp v(0).
$$
Since $b>0$, the subspace cannot be constant, for otherwise $E$ would be trivial. Let $a$ be the first index with $v_a\ne0$. Each coordinate difference from its value at zero is the ratio of a section of degree $b$ to $\Delta$, so $a\le b$. The lowest nonconstant term of $\log\|v(z)\|^2$ is $\|v_a\|^2|z|^{2a}$. The determinant curvature $\bar\partial\partial\log\|v(z)\|^2$, equal to the trace of the original curvature, is therefore nonzero at order $2a-2$. By (3.1), $\mathfrak l$ contains an element of nonzero trace. Thus $\mathfrak l=\mathfrak u(r)$ and $m\le4b-2$. $\square$

### 3.5 Generic exponents for three and four electrons

The [finite-order calculations in the physical orbital basis](../../supplementary/Quasihole-Berry-holonomy/checks/jets/README.md) give $m=2$ for $N=3$ and $m=1$ for $N=4$ on open dense sets of the torus modulus, boundary twists and ordered distinct pin positions. In both cases the moving kernel has dimension eight. The difference can already be seen in the obstruction to generation at first order for three electrons.

For $N=3$ the three-body term and the fixed pin alone leave a space of dimension eleven. Expand the normalized holomorphic frame as $J(z)=J_0+D_1z+D_2z^2+\cdots$. Both $D_1$ and $D_2$ map the eight-dimensional initial fiber into its three-dimensional orthogonal complement in this space. They have a common kernel of dimension at least two. Up to scalar factors and a constant change of basis, the curvature coefficients through first order are spanned over $\mathbb C$ by $D_1^*D_1$, $D_1^*D_2$ and $D_2^*D_1$. These matrices and all their commutators annihilate that common kernel, forcing $m\ge2$.

For each particle number a rigorous interval calculation verifies linear independence of 64 matrices obtained from the curvature coefficients and their commutators at one choice of parameters, through second order for three electrons and first order for four. Their Gram determinant is real analytic on the connected parameter space and nonzero at the verified point, so independence holds on an open dense set. The worst-case lengths are consequently $\Theta(\rho^{-3})$ and $\Theta(\rho^{-2})$, respectively. The constants are for each fixed system and disk center.

<a name="sec-4"></a>

## 4. Conclusions

On a finite torus the two-quasihole zero-mode space admits every unitary transformation by contractible motion of one pin. The global degree constrains which transformations can occur locally because the physical inner product allows parallel splittings to extend across the position torus. The local curvature expansion controls their cost. In particular, systems with different electron numbers can have the same holonomy group $U(8)$ yet require different powers of the inverse disk radius.

The length law counts all repetitions, and the adiabatic estimate applies separately to each prescribed path. The constants can depend on system size and the time estimate also depends on the gap and parametrization along the path. These results leave open the transport attainable with a fixed number of exchanges in the thermodynamic limit and do not establish a topologically protected universal gate set. For more than two quasiholes the conclusion proved here is noncommutativity modulo phase.
