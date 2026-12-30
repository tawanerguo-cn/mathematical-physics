# Microscopic zero modes and adiabatic transport in Moore–Read and Read–Rezayi models

**Abstract.** We give sufficient conditions for the full zero-energy space of a lowest-Landau-level contact Hamiltonian on a closed surface of positive genus to have the degeneracy predicted by quasihole fusion rules. For the fermionic Moore–Read model, pair residues give exact counts on any torus with no pinning, partial pinning or full pinning. At genus $g\ge2$ and excess flux $s>0$, pinning all $2s$ quasiholes gives $2^{3g+s-1}$ states for $N\ge2g+\max(g,s)$, including coincidences with derivative constraints. For Read–Rezayi models with cluster size $k$, minimum pairwise vanishing order $M$ and distinct labeled sites, comparison at $N-kg$, $N$ and $N+kg$ proves completeness at critical flux under explicit size bounds. We compute the rational Chern character of the kernel over smooth families of curves. At fixed finite size, one positive winding of an elementary quasihole around a fundamental cycle without collisions pumps $+e/(kM+2)$ in the adiabatic limit. This value uses an equal mixture on the full kernel and an average over the probe twist. A genus-six family separates the central charge coefficient $c=9/5$ for the fermionic four-body model.

<a name="sec-1"></a>

## 1. Introduction

A single quasihole can move around a handle of a quantum Hall surface while the ground state remains degenerate. To define the transported charge one must specify the initial state in the degenerate subspace. For an equal mixture, the geometric response involves the trace of the Berry curvature divided by the dimension of the ground space. Both the trace and its normalization require the entire microscopic kernel. A collection of zero-energy wave functions leaves open whether further states contribute to this average.

The issue already arises on a torus in the fermionic four-body Read–Rezayi model. With four electrons, eight flux quanta and four distinct elementary quasiholes, the contact and pinning conditions leave 26 states. The fusion count extrapolates to 35 states. The dimension of the ambient Hilbert space, 70, gives no indication that this count is too large. This example makes the particle-number range part of the counting problem. We derive sufficient conditions for the fusion count, keeping the surface, its flat magnetic twist and the locations of the marked points arbitrary within the stated hypotheses.

The fermionic Moore–Read interaction gives a direct way to see what controls completeness. Dividing the wave function by a factor that vanishes quadratically on each pair diagonal turns the three-electron contact condition into a regularity condition on pair residues. On the torus we can reconstruct the states from these residues and count them even when only some quasiholes are pinned. On a surface of genus $g\ge2$, a pairing kernel can be obstructed. The residue theorem then requires unpaired electrons to occupy specific orbitals. Their occupation cancels the auxiliary poles in the reconstruction. The total dimension stays constant even when the dimensions at fixed pair number jump. For $s=L-2N-3(g-1)>0$ and $N\ge2g+\max(g,s)$, this gives $2^{3g+s-1}$ states for $2s$ pinned quasiholes, with derivative constraints when positions coincide. Here $L$ is the number of flux quanta.

For general Read–Rezayi interactions the wave function has pairwise zeros of order at least $M$ and an additional vanishing condition when $k+1$ particles coincide. At distinct sites the labels $m_i$ select the local clustering conditions. With $d=(2N+\sum_i m_i)/k$ integral, the critical flux is $L_*=M(N+g-1)+2g-2+d$. We separate the neutral and center-of-mass factors on a finite cover obtained by taking a $k$th division point of the particle sum in the Jacobian. Restriction to $g$ clusters relates three particle numbers spaced by $kg$ and forces the multiplication map between these factors and the full space on the cover to be an isomorphism in the stated range. Taking invariants gives the fusion sum with its center-of-mass factor. Translation symmetry removes the size restriction at critical flux on the unmarked torus.

To pass from counting to transport, we vary the pinning sites and the flat twist together. With all Moore–Read quasiholes pinned, the mixed first Chern number per state for one positive winding is $1/4$ when $0<s<N$ on the torus and in the positive excess flux range above at higher genus. Under both size bounds of the general Read–Rezayi theorem, with distinct sites, an elementary quasihole gives $1/(kM+2)$. The pure twist term gives the Hall conductance. These periods determine averages over the probe twist at fixed finite size. The trace discards the matrix information needed for local Berry holonomy.

Varying the complex structure as well makes an additional geometric term accessible. We compute the full Chern character for a smooth projective family with disjoint marked sections. The calculation combines the conformal-block formula for symmetric sections with the line bundles contributed by the microscopic wave functions. For the fermionic model at filling $3/5$, three magnetic line bundles on a family of genus-six curves separate the coefficient $c=9/5$ from the square involving magnetic flux and curvature.

<a name="sec-2"></a>

## 2. Pair residues and the full Moore–Read kernel on a torus

On the torus each electron has a global translation coordinate modulo periods. This allows us to extract the coefficient of a simple pole along a pair diagonal without making any further choices beyond a differential. We first count the possible coefficients for disjoint pairs and then determine which can be realized by a single wave function. At half filling with an even number of electrons the second step excludes one of the four candidate components.

[Liang and Yao](https://arxiv.org/pdf/2612.12659v1#page=43) proved the absence of zero modes at negative excess flux and showed that at most one electron remains unpaired at half filling. The unpinned count below agrees with [Eq. (35) of Seidel and Yang](https://arxiv.org/pdf/1103.1903v2#page=10). The residue construction gives the microscopic kernel at every complex modulus, without a thin-torus limit, and incorporates position constraints. The [earlier quasihole counts and wave functions](../../supplementary/Torus-zero-modes/文献核对.md) provide the physical context for the comparison.

### 2.1 Contact and pinning conditions

Let $E=\mathbb C/(\mathbb Z+\tau\mathbb Z)$ be an elliptic curve with $\operatorname{Im}\tau>0$ and a fixed origin. The one-electron lowest Landau level is $H^0(E,\mathcal L)$ for a holomorphic line bundle of degree $L>0$ with arbitrary flat unitary twist. Take $N\ge3$ fully spin-polarized electrons. The kernel of the [fermionic three-electron contact Hamiltonian](../11-Gaps-and-compression/paper.md#sec-2) $H_N$, or of the corresponding sum of projections, consists of alternating sections $\Psi\in H^0(E^N,\mathcal L^{\boxtimes N})$ whose cubic Vandermonde coefficient vanishes whenever three electrons coincide.

An effective divisor $D=\sum_w m_w[w]$ of degree $t=\deg D$ specifies the quasihole positions. We supplement $H_N$ with the following positive terms. For a pair of electrons near $z$, write
$$
 \Psi(z_1,z_2,\mathbf y)=(z_1-z_2)\,a(z,\mathbf y)
                +O((z_1-z_2)^2),\qquad z=(z_1+z_2)/2 .
$$
At each $w$, penalize the Taylor coefficients of $a$ in $z$ of orders $0,\ldots,m_w-1$. Sum over electron pairs, taking the squared norm in the remaining variables with the original inner product. Simultaneous vanishing of these coefficients is independent of the local frame, and any positive definite norm gives the same kernel. For $m_w=1$ this term pins the pair contact of relative degree one at $w$. When positions coalesce, we impose the derivative conditions prescribed by their multiplicity. Repeating the same term at a single point would impose only the original condition. Denote the zero-mode space by $\mathcal Z_N(\mathcal L,D)$.

**Theorem 2.1.** Write $s=L-2N$. In the absence of pinning,
$$
 \dim\mathcal Z_N(\mathcal L,0)=
 \begin{cases}
 0,&s<0,\\
 6,&s=0,\quad N\text{ even},\\
 2,&s=0,\quad N\text{ odd},\\[1mm]
 \displaystyle\frac Ls\sum_{2p+d=N}
       \binom{2s+p-1}{p}\binom{s}{d},&s>0 .
 \end{cases}
 \tag{2.1}
$$
In every sum, $p,d$ are nonnegative integers, and a binomial coefficient vanishes if its lower index is out of range. The last line also equals the [number of cyclic occupation patterns on labeled orbitals](../../supplementary/Torus-zero-modes/复核/循环图样与无钉扎计数.md) with at most two electrons in any four consecutive orbitals. Distinct translates count separately.

**Theorem 2.2.** Suppose $s>0$, $0\le t\le 2s$, and $r=2s-t$. Then
$$
 \dim\mathcal Z_N(\mathcal L,D)=\sum_{2p+d=N}R_{p,d},\qquad
 R_{p,d}=
 \begin{cases}
 \displaystyle\left(1+\frac{8p}r+\frac{2d}s\right)
       \binom{r+p-1}p\binom{s}d,& r>0,\\[1mm]
 \displaystyle 8\binom{s}d,& r=0,\quad p>0,\\[1mm]
 \displaystyle(1+2N/s)\binom{s}N,&r=0,\quad p=0 .
 \end{cases}
 \tag{2.2}
$$
In particular, when all $2s$ positions are fixed and $N>s$,
$$
 \boxed{\dim\mathcal Z_N(\mathcal L,D)=2^{s+2}.}
 \tag{2.3}
$$
The count includes the center-of-mass degeneracy. For example, two pinned quasiholes give 8 states and four give 16. The construction works for each specified $\mathcal L,D$, and the derivative conditions preserve the dimension when pinning sites coalesce.

### 2.2 A residue criterion for the three-electron condition

In the residue calculation $M$ denotes a line bundle. Let $\Theta=\mathcal O_E([0])$, $M=\Theta^2$, and $B=\mathcal L\otimes\Theta^{-2N}$, so that $\deg B=s$. Denote the odd theta section of $\Theta$ by $\theta(z)$ and normalize it by $\theta'(0)=1$. Write $\Sigma=\sum_i z_i$. Divide the wave function by a quadratic factor for each pair of electrons to obtain
$$
 F=\frac{\Psi}{\prod_{i<j}\theta(z_i-z_j)^2}.
 \tag{2.4}
$$
Then $F$ is an alternating meromorphic section of
$$
 \Sigma^* M\otimes B^{\boxtimes N}.
 \tag{2.5}
$$
Indeed, $\sum_{i<j}(z_i-z_j)^2+(\sum_i z_i)^2=N\sum_i z_i^2$. Translating each coordinate separately by $1,\tau$ and applying the [quasiperiodicity laws for the odd theta function](https://dlmf.nist.gov/20.2) verifies the corresponding line bundle identity, since squaring removes the signs. Any additional flat factor in $\mathcal L$ appears only in $B$. Equation (2.4) preserves the sign of every permutation of the labels. Write $\Delta_{ij}$ for the divisor on which two electrons coincide. Since $\Psi$ is alternating, $F$ can have poles only along these divisors, of order at most one.

Fix the global differential $dz$ and define
$$
 R_{12}F(x;\mathbf y)=
       \left.(z_1-z_2)F\right|_{z_1=z_2=x}.
$$
Initially we use this notation when all remaining points are distinct from one another and from $x$. The operation extracts the coefficient of a simple pole. The difference of translation coordinates has an unambiguous first-order meaning along the diagonal, so the coefficient is globally well defined.

**Lemma.** The wave function $\Psi$ is a zero mode of the three-electron interaction if and only if, after taking the residue at any pair, the resulting section is holomorphic in the new pair position, including where it coincides with any remaining electron. Pinning is equivalent to the additional requirement that the section vanish along $D$ in the pair position.

**Proof.** In a small neighborhood where three electrons approach each other and the remaining points stay away, write
$$
 F=\frac{G(z_1,z_2,z_3;\ldots)}
         {(z_1-z_2)(z_1-z_3)(z_2-z_3)} .
$$
Here $G$ is holomorphic and symmetric in these three electrons. By (2.4), the three-electron zero-mode condition is precisely $G(x,x,x;\ldots)=0$. Differentiating this identity in the common coordinate gives three equal terms, so all three first partial derivatives also vanish. Thus $G(x,x,y)$ is divisible by $(x-y)^2$, exactly canceling the two factors in the denominator of the residue. The converse follows immediately from the same expression.

We have now excluded poles involving the pair position at a generic point of each possible polar divisor. Multiplying by one local defining equation for each diagonal among the remaining electrons gives a meromorphic section with no polar divisor. On a smooth space it is holomorphic, so this argument covers higher coincidences as well. Finally, when the remaining points avoid the pinning sites, $R_{12}F$ differs from the original linear coefficient $a$ only by a nowhere-vanishing holomorphic factor. The two therefore satisfy the same vanishing conditions along $D$, and analytic continuation extends these conditions to all values of the remaining variables. $\square$

### 2.3 Filtration by the number of nonzero pair residues

Take residues at $p$ disjoint pairs of electrons. Write $d=N-2p$, with pair variables $\mathbf x=(x_1,\ldots,x_p)$ and remaining variables $\mathbf y=(y_1,\ldots,y_d)$. We take the pairs in the order $(1,2),(3,4),\ldots$. Other label orderings affect only the sign. Set
$$
 \Sigma_{p,d}=2\sum_i x_i+\sum_j y_j,\qquad
 A=B^2\otimes\mathcal O_E(-D),\qquad
 \mathcal Q_{p,d}=\Sigma_{p,d}^*M\otimes
                      A^{\boxtimes p}\boxtimes B^{\boxtimes d}.
 \tag{2.6}
$$

By the lemma in Section 2.2, after the first residue only simple poles among the remaining electrons are possible. To take the next residue, one can first clear all poles among the remaining unpaired electrons and then restrict to the new diagonal. Holomorphy in the existing pair variables and vanishing along $D$ are preserved. The new pair variable has the same properties because residues at two disjoint pairs commute, as can be checked first on the open set where the pair centers are distinct. By induction, after $p$ residues the section is holomorphic in $\mathbf x$ and has at most simple poles at pairwise coincidences in $\mathbf y$. At each pair position the factor $B^2$ reduces to $A$, accounting for $-D$ in (2.6).

Let $\mathcal Z^{\le p}$ consist of the states for which every choice of $p+1$ pair residues gives zero. Set $\mathcal Z^{\le-1}=0$ and take the entire zero-mode space when $p=\lfloor N/2\rfloor$. For states in $\mathcal Z^{\le p}$, the residue at any pair of the last $d$ variables also vanishes, so all remaining poles are removable. Interchanging two pairs is an even permutation, and interchanging two single electrons is odd. We therefore have an injection
$$
 \mathcal Z^{\le p}/\mathcal Z^{\le p-1}
 \ \hookrightarrow\
 \mathcal R_{p,d}:=
 H^0(E^{p+d},\mathcal Q_{p,d})^{\mathrm{sym}_p,\mathrm{alt}_d}.
 \tag{2.7}
$$
The kernel of the residue map before passing to the quotient is precisely the preceding step of the filtration, since a permutation can send the first $2p$ variables to any prescribed set of $p$ pairs. For $p=0$ the right-hand side consists of alternating holomorphic sections. We will determine the image of (2.7).

**Negative excess flux.** We first reprove the necessary condition of Liang and Yao in this notation. If $s<0$ and $D=0$, the degrees of $A$ and $B$ are $2s,s$, respectively. Since $N\ge3$, we have $p+d\ge2$. Choose any two variables with coefficients $a,b\in\{1,2\}$ in $\Sigma_{p,d}$. Starting at any point, translate the two variables by $b z,-a z$, respectively, for $z\in E$. The sum coordinate stays fixed, and the pullbacks of the remaining line bundles have strictly negative total degree. Every point lies on such a curve, so the right-hand side vanishes. This proves the first line of (2.1).

### 2.4 Residue spaces at positive and zero pair degree

#### 2.4.1 Pair and single-electron factors of positive degree

If $r=\deg A>0$ and $s=\deg B>0$, the [lemma on sections of positive degree](../../supplementary/Torus-zero-modes/复核/正次数余项的生成与维数.md) gives the dimension in the first line of (2.2). It also shows that the following products span $\mathcal R_{p,d}$. Let $\alpha$ range over flat line bundles and take
$$
 f\in H^0(M\otimes\alpha),\quad
 g_1,\ldots,g_p\in H^0(A\otimes\alpha^{-2}),\quad
 h_1,\ldots,h_d\in H^0(B\otimes\alpha^{-1}).
 \tag{2.8}
$$
Multiply $f(\Sigma_{p,d})$ by the symmetrized product of the $g_i(x_i)$ and the determinant of the $h_j(y_j)$. The weighted sum map distributes the flat factors according to the weights, so they cancel exactly. When $p=0$, the same conclusion holds for any $r$ under the sole condition $s>0$.

#### 2.4.2 Pair factors of degree zero

Suppose $p\ge1$ and $r=0$. For each $\alpha\in\operatorname{Pic}^0 E$ satisfying $\alpha^2=A$, set $C_\alpha=B\otimes\alpha^{-1}$. There are four such $\alpha$, and $C_\alpha^2\simeq\mathcal O_E(D)$. Fixing these isomorphisms gives
$$
 \mathcal R_{p,d}\simeq
 \bigoplus_{\alpha^2=A}
        H^0(M\otimes\alpha)\otimes
        \bigwedge^d H^0(C_\alpha).
 \tag{2.9}
$$
Each pair variable also contributes an implicit one-dimensional factor $H^0(A\otimes\alpha^{-2})$. We may suppress this factor for a fixed divisor but must retain it when the positions vary.

To prove (2.9), choose one root $\alpha_0$ and absorb $A$ into the factor $M\otimes\alpha_0$ on the sum coordinate, leaving $C_{\alpha_0}$ at each single electron. Set $X=\sum_i x_i$. Together with $X$, the other $p-1$ pair variables give product coordinates. The section is now a holomorphic function of these $p-1$ variables and hence constant in them. Consider the character decomposition of the fourfold covering
$$
 \pi:(X,\mathbf y)\longmapsto
     (u=2X+\textstyle\sum_j y_j,\mathbf y)
$$
This covering is the pullback of $[2]:E\to E$ along $u-\sum y_j$. The direct image $[2]_*\mathcal O_E$ is the direct sum of the four 2-torsion line bundles $\chi$, including the trivial bundle. Indeed, each of the four characters of the kernel group gives a rank-one subbundle with trivial tensor square. A nontrivial character admits no nonzero constant section, so the subbundles are pairwise distinct. By the projection formula, each character supplies a factor of $\chi$ in $u$ and a factor of $\chi^{-1}$ in each $y_j$. These give precisely the roots $\alpha=\alpha_0\chi$. Every section depends on the pair positions only through $X$ and is therefore already symmetric in them. Taking the alternating part in the single-electron variables gives (2.9).

The same decomposition holds after clearing prescribed poles among the single electrons. More precisely, to allow poles in $\mathbf y$ along a given diagonal divisor, one need only pull back its line bundle from the target of $\pi$. We will use this observation for an even number of electrons at half filling.

### 2.5 Reconstructing zero modes from residues

First suppose $s>0$. In a component of (2.8) or (2.9), put $C=B\otimes\alpha^{-1}$. Each pair factor $g_i$ is a holomorphic section of $C^2(-D)$, which we view as a section of $C^2$ vanishing along $D$. Write $\Delta$ for the diagonal in $E^2$. Trivializing its normal bundle with $dz$ gives the short exact sequence
$$
 0\to C\boxtimes C\longrightarrow
 (C\boxtimes C)(\Delta)
 \xrightarrow{\;\operatorname{Res}\;} C^2|_\Delta\to0 .
 \tag{2.10}
$$
The rightmost term denotes a line bundle supported on the diagonal. Since $C$ has positive degree, $H^1(E,C)=0$, and the [Künneth formula](https://stacks.math.columbia.edu/tag/0BEC) gives $H^1(E^2,C\boxtimes C)=0$. Thus for every $g_i$ there is a meromorphic two-electron kernel $K_i(z,z')$ with only a simple pole along the diagonal and residue $g_i$. Exchanging the variables reverses the sign of the residue, so taking $[K_i(z,z')-K_i(z',z)]/2$ preserves the prescribed residue.

Set
$$
 F=f(\Sigma)\,\operatorname{Alt}\!
  \left[
      \prod_{i=1}^p K_i(z_{2i-1},z_{2i})
      \prod_{j=1}^d h_j(z_{2p+j})
  \right].
 \tag{2.11}
$$
Here $\operatorname{Alt}$ denotes the signed sum over permutations. The line bundle in (2.11) is exactly (2.5). Each term has simple poles only at disjoint pairs of electrons. After taking the residue at any pair, its center can no longer give rise to a pole with another electron, and the residue vanishes along $D$. By the lemma of Section 2.2, multiplying back the denominator of (2.4) gives a physical zero mode. Now take the $p$ prescribed pair residues. Precisely the terms in which every pairing matches survive. Reversing a pair gives a sign that cancels the sign of the residue, interchanging whole pairs gives a positive sign, and the remaining $d$ electrons give the determinant. With the symmetrized product defined as the unnormalized sum over permutations, the result is exactly $2^p$ times the symmetric-alternating product in (2.8).

This proves that (2.7) is surjective for $s>0$, including on each root component when $r=0$. In that case each of the four summands in (2.9) has dimension $2\binom{s}{d}$. For $p=0$ no two-electron kernel is needed, and (2.7) is automatically surjective. Summation gives (2.2), and setting $r=2s$ gives the last line of (2.1). For $r=0,N>s$ the term with $p=0$ vanishes, and every $d$ satisfying $0\le d\le s$ and $d\equiv N\pmod2$ gives $p>0$. The corresponding binomial coefficients sum to $2^{s-1}$, proving (2.3). $\square$

### 2.6 A residue obstruction at half filling

Suppose $s=t=0$, so $B$ is flat. For $p=0$, (2.5) is simply $\Sigma^*(M\otimes B)$. The sum map has connected fibers, so all holomorphic sections come from the sum coordinate. They are fully symmetric and have no nonzero alternating part.

For $p\ge1$, the bundles $C_\alpha$ in (2.9) are precisely the four 2-torsion line bundles. Among line bundles of degree zero only the trivial one has nonzero sections, and its section space is one-dimensional. Thus every graded piece with $d\ge2$ vanishes, leaving only the maximum number of pairs to consider.

**Even particle number $N=2p$.** Formally, (2.9) allows four roots with two center-of-mass functions each. The three nontrivial bundles $C_\alpha$ all satisfy $H^0=H^1=0$, so we can still use (2.10) to construct kernels of residue one. Equation (2.11) produces six linearly independent zero modes.

The remaining component with trivial $C_\alpha$ cannot occur in the image of (2.7). Here $p\ge2$. Taking residues only at the first $p-1$ pairs leaves a pair $y_1,y_2$. Apply the decomposition of Section 2.4.2, allowing a simple pole between these two variables. For each root, the center-of-mass functions multiply factors
$$
 k_\alpha\in H^0(E^2,(C_\alpha\boxtimes C_\alpha)(\Delta)).
$$
Taking the last pair residue acts only on the polar part of $k_\alpha$ and stays in the same root component. The covering also makes this clear. At $y_1=y_2=x_p$, the sum coordinate becomes $2(X+x_p)$, and the action of translation by 2-torsion points on the remaining pair positions is unchanged. For trivial $C_\alpha$ and fixed $y_2$, the function $k_\alpha$ is elliptic with at most one simple pole. Its residue must vanish by the residue theorem. Thus there are at most six states.

**Odd particle number $N=2p+1$.** Here $d=1$, so only trivial $C_\alpha$ can contribute, giving at most two states. To construct them, set
$$
 k(z)=\theta'(z)/\theta(z),\qquad
 \mathcal K=
 \begin{pmatrix}
  (k(z_i-z_j))_{i,j\le N}&\mathbf 1\\
  -\mathbf 1^\top&0
 \end{pmatrix},
$$
where the diagonal of the upper left block is set to zero. The function $k$ is odd with residue one. Translating a single coordinate by any period changes $k$ by a constant. The only effect on $\mathcal K$ is to add suitable multiples of the last row and column to the corresponding row and column. This congruence transformation has determinant one and preserves the Pfaffian. Hence $\operatorname{Pf}\mathcal K$ is a well-defined alternating elliptic function.

In the Pfaffian expansion the extra row pairs with one electron, and the remaining electrons form disjoint pairs. Taking the residue at any pair gives a smaller Pfaffian of the same form, up to a permutation sign. Taking $p$ successive pair residues gives a nonzero constant. The Pfaffian satisfies the holomorphy condition in Section 2.2. Multiplying by any $f(\Sigma)$ with $f\in H^0(M\otimes B)$ and restoring the denominator of (2.4) gives exactly two states. This completes the proof of (2.1). $\square$

### 2.7 Spectral consequences at half filling

Let $E_0(n,L)$ be the ground-state energy of $n$ electrons at fixed flux and twist angles. Fix $L=2N$. By (2.1), the $N$- and $N-1$-particle sectors have zero modes and the $N+1$ sector has none. When $N=3$, use $H_2=0$ directly after removing one electron. By the [positive gap theorem for closed surfaces](../11-Gaps-and-compression/paper.md#sec-2), in a uniform field with a sufficiently large shortest period, setting $c_0=0.021973974496$ gives
$$
 \begin{aligned}
 \operatorname{spec}H_N&\subset \{0\}\cup[c_0,\infty),&
 \dim\ker H_N&=
     \begin{cases}6&N\text{ even},\\2&N\text{ odd},\end{cases}\\
 E_0(N+1,L)-2E_0(N,L)+E_0(N-1,L)&\ge c_0.
 \end{aligned}
$$

This also holds for the sum of projections. Removing an electron costs zero energy in the three-body model itself. Here the charge gap is the difference between the chemical potentials for adding and removing an electron. Similarly, at fixed $N$, reducing the flux by one quantum raises the lowest energy to at least $c_0$, and increasing the flux by one quantum leaves zero modes, provided the corresponding sequences of tori also satisfy the geometric hypotheses.

The pinning terms in (2.2) change the Hamiltonian. For any fixed finite system the kernel of the full Hamiltonian has constant dimension along a collision-free closed path. Continuity of the spectrum and compactness of the path then give a positive gap for adiabatic transport. A size-independent lower bound for this gap does not follow from the large-volume estimate for the unpinned model.

<a name="sec-3"></a>

## 3. Boundary twists and quasihole transport on a torus

At positive excess flux and fixed pinning degree, the torus count gives a dimension for each residue quotient that is independent of the twist and the pinning positions. The quotients therefore allow a calculation of the Chern character by additivity. One factor that could be suppressed in the count now matters. For a moving divisor the one-dimensional factor attached to each pair is itself a line bundle on the parameter space.

### 3.1 Joint variation of twists and pinning sites

We use the notation of the [counting theorem](#sec-2). Take $N\ge3$ and $L=2N+s$, initially with $s>0$ and $0\le t\le2s$. The parameter space is
$$
 \mathcal B_t=E_b\times\operatorname{Sym}^{t} E .
$$
The parameter $b$ specifies a flat twist through $P_b=\mathcal O_E([b]-[0])$, with $\mathcal L_b=\Theta^L\otimes P_b$ and $\Theta=\mathcal O_E([0])$. Fix a trivialization at the origin and use the Poincaré line bundle trivialized along both coordinate axes. A fixed background twist merely translates $b$. Set
$$
 u(D)=\sum_w m_w w,\qquad
 \eta=c_1\!\left(\mathcal O(\{D:0\in D\})\right).
$$

For $t=0$ take $u=0,\eta=0$. On $E$ use $z=x+\tau y$ with $x,y$ taken modulo one, $\omega=dx\wedge dy$, and $\int_E\omega=1$. For a parameter map $v$ write $\omega_v=dv_x\wedge dv_y$, interpreting the right-hand side in the same way for rational linear combinations. Write
$$
 \mu(b,u)=db_x\wedge du_y+du_x\wedge db_y.
$$
Here $\mu$ is a mixed two-form, so $\omega_{b-u/2}=\omega_b-\mu(b,u)/2+\omega_u/4$. We use rational cohomology throughout.

**Theorem 3.3.** The full zero-mode spaces form a holomorphic vector bundle $\mathcal Z$. If $t=2s$ and $N>s$, then
$$
 \boxed{\displaystyle
 \operatorname{ch}\mathcal Z=
 8\sum_{\substack{0\le d\le s\\d\equiv N\ (2)}}\binom{s}d
  \exp\!\left[-\frac{N-d}2\eta
        -\frac12\omega_{b-u/2}-\frac{d}{4s}\omega_u\right].}
 \tag{3.1}
$$
The exponential is truncated by cohomological degree. In particular, $R=\operatorname{rank}\mathcal Z=2^{s+2}$. Let $\bar d$ be the mean under the parity constraint in (3.1), with weights $\binom{s}d$. Then
$$
 \frac{c_1(\mathcal Z)}R=
 -\frac12\omega_b+\frac14\mu(b,u)
 -\frac{N-\bar d}2\eta
 -\left(\frac18+\frac{\bar d}{4s}\right)\omega_u .
 \tag{3.2}
$$
For $s\ge2$ we have $\bar d=s/2$. For $s=1$, $\bar d$ is the remainder of $N$ modulo two.

### 3.2 Computing the Chern character along the residue filtration

The conditions on the coefficients in relative coordinates along the diagonals are holomorphic linear conditions on $\Psi$. One can choose a local holomorphic frame of all $L$ one-electron sections as $b$ varies. For example, start with a basis at one point and vary $b$ by using a locally chosen translation and adjusting the line bundle frame. The translation is $-1/L$ times the parameter increment. The pinning conditions are holomorphic as well. On a coordinate disk containing a cluster of pinning sites, divide the pair coefficient by the monic polynomial with these sites as roots and require every coefficient of the remainder to vanish. The remainder depends holomorphically on the polynomial coefficients even when roots collide. Indeed, on a fixed small circle enclosing the cluster, the Cauchy integral with kernel
$$
 \frac{P(\zeta)-P(z)}{(\zeta-z)P(\zeta)}
$$
gives the remainder of the function modulo $P(z)$. The corresponding residue filtration likewise requires only the vanishing of certain holomorphic coefficients.

At each parameter value the domain is finite-dimensional, so finitely many evaluations suffice to detect the common kernel of these linear conditions. Choose a finite subset attaining the full rank of the system. Its rank cannot decrease in a neighborhood. By the [dimension identities for each step of the counting theorem](#sec-2), the full kernel and each step of the filtration have constant dimension. Thus the finite subset already captures all the conditions in that neighborhood, and the filtration consists of holomorphic subbundles. After taking residues we can also divide locally and holomorphically by a defining equation for the pinning divisor. For $s>0$ the fiberwise residue isomorphisms in (2.7) of the torus count therefore identify each quotient bundle with the corresponding residue bundle. For example, choose finitely many configurations of distinct points away from the pinning sites so that evaluation is injective on the residue space. This property persists locally, and inverting a full-rank submatrix gives a local holomorphic inverse. Additivity of the Chern character in exact sequences allows us to work without choosing simultaneous complements for all the steps.

Here $B$ is $\Theta^s\otimes P_b$. Denote the universal divisor on $E\times\operatorname{Sym}^t E$ by $\mathfrak D$. Its line bundle is
$$
 \mathcal O(\mathfrak D)\simeq
 \Theta^t\otimes P_{u}\otimes\mathcal O(\{D:0\in D\}) .
 \tag{3.3}
$$
We suppress pullbacks to the relevant variables. The divisor class for each fixed $D$ determines the first two factors. The final factor gives the required restriction at $z=0$, so (3.3) follows from the [see-saw theorem](https://math.stanford.edu/~conrad/249CS15Page/handouts/abvarnotes.pdf#page=25). Once we fix the trivialization at the origin, the multiplicative isomorphism for flat factors under the sum map also holds in families, with no additional line bundle from the base.

We will repeatedly use a one-electron formula. Let $\mathcal E_m(v)$ have fiber $H^0(E,\Theta^m\otimes P_v)$, with $m>0$. Then
$$
 \operatorname{ch}\mathcal E_m(v)=m\,e^{-\omega_v/m},\qquad
 \operatorname{ch}(\bigwedge^d\mathcal E_m(v))=
               \binom md e^{-d\omega_v/m}.
 \tag{3.4}
$$
Indeed, on the finite cover $v=-ma$ we use the translation $z\mapsto z+a$. After pulling back $\Theta^m$ by translation, we must tensor with $\Theta^{-m}$ from the parameter $a$ to recover the same trivialization at the origin. Taking sections in $z$, translation identifies the section space with a fixed space, so the pullback of the entire vector bundle is a direct sum of $m$ copies of $\Theta^{-m}$. Both formulas follow from $\omega_v=m^2\omega_a$. Pullback in rational cohomology along a finite covering is injective because composing it with pushforward gives multiplication by the degree of the covering.

### 3.3 The four components under full pinning

Suppose $t=2s$ and $p\ge1$. On the fourfold cover $[2]a=u$, once one solution $a$ is chosen, the four choices are $a+\epsilon$ with $\epsilon\in E[2]$. Define
$$
 C_\epsilon=\Theta^s\otimes P_{a+\epsilon},\qquad
 \alpha_\epsilon=P_{b-a-\epsilon},\qquad
 \mathcal S=\mathcal O(-\{D:0\in D\}).
$$
Equation (3.3) gives $C_\epsilon^2(-\mathfrak D)=\mathcal S$. The decomposition in (2.9) of the counting proof holds in families on this cover and reads
$$
 \mathcal R_{p,d}\simeq
 \bigoplus_{\epsilon\in E[2]}
 \mathcal E_2(b-a-\epsilon)\otimes
 \bigwedge^d\mathcal E_s(a+\epsilon)\otimes \mathcal S^{p}.
 \tag{3.5}
$$
More precisely, multiplying a center-of-mass section by the determinant of single-electron sections and then by one factor of $\mathcal S$ at each pair position gives the corresponding bundle map. Expanding $\alpha_\epsilon$ along the sum map gives $\alpha_\epsilon^2\mathcal S=B^2(-\mathfrak D)$ at each pair position and $\alpha_\epsilon C_\epsilon=B$ at each single-electron position. All flat line bundles use the same trivialization at the origin, so these maps are well defined over the entire cover. The four-character decomposition on each fiber shows that their direct sum is an isomorphism. Omitting $\mathcal S^p$ would give incorrect Chern classes in the position variables.

Equation (3.4) gives the same Chern character for each component, since $\omega_{a+\epsilon}=\omega_u/4$. When $N>s$ there is no term with $p=0$. Summing gives (3.1), and taking the degree-two part gives (3.2). If $N\le s$, retain the terms with $d=N-2p\ge0$ and $p\ge1$, and add the term with $p=0$ from Section 3.4. For example, when $N=s=3$, the two graded pieces have ranks $24,3$, for a total rank of $27$. The ratio of the mixed Chern number to the rank is $2/9$, so (3.2) does not apply in this case. $\square$

### 3.4 General formula for partial pinning and no pinning

**Theorem 3.4.** Let $s>0$ and $r=2s-t$. For every graded piece when $r>0$ and for the piece with $p=0$ when $r=0$, define
$$
 \begin{gathered}
 w=(2\mathbf1_p,\mathbf1_d)^\top,\qquad
 Q=\operatorname{diag}(r I_p,s I_d)+2ww^\top,\\
 v=((2b-u)\mathbf1_p,b\mathbf1_d)^\top,\qquad
 \Omega_Q(v)=\sum_{i,j}(Q^{-1})_{ij}\,d v_{i,x}\wedge d v_{j,y}.
 \end{gathered}
$$
Omit empty groups of variables. With $R_{p,d}$ as in the [counting formula (2.2)](#sec-2), we have
$$
 \boxed{\operatorname{ch}\mathcal R_{p,d}
       =R_{p,d}\exp[-p\eta-\Omega_Q(v)].}
 \tag{3.6}
$$
Summing over these graded pieces and adding the contribution of (3.5) when applicable gives the full Chern character.

**Proof.** Write $\mathbf z$ for the pair and single-electron positions. First remove the factor $\mathcal S^p$ from (3.3). At $v=0$, the line bundle defining the residue space is
$$
 \mathcal F_0=(w^\top\mathbf z)^*\Theta^2\otimes
  (\Theta^r)^{\boxtimes p}\boxtimes(\Theta^s)^{\boxtimes d},
$$
where the first factor is the pullback along the weighted sum, tensored with the external product of the remaining factors. Varying $v$ introduces a factor of $P_{v_i}$ in each variable. On a finite cover of the parameter space that clears the denominators, we can choose translations $\mathbf a=-Q^{-1}v$ that are equal within each group. For example, it suffices to make a base change in each of $b,u$ along the multiplication-by-$\det Q$ map.

By the translation formula for each factor, the extra flat parameter of $\mathcal F_0(\mathbf z+\mathbf a)$ relative to $\mathcal F_0(\mathbf z)$ in the $i$th variable is precisely $-(Q\mathbf a)_i$. As in (3.4), the trivialization at the origin also requires tensoring with the parameter line bundle $\mathcal F_0(\mathbf a)^{-1}$. This isomorphism respects permutations within each group because the translations agree within the group and the permutations act trivially on the fibers at the origin. Taking sections symmetric in the pair variables and alternating in the single-electron variables thus gives a fixed space tensored with a single line bundle on the cover. Its first Chern class is
$$
 -2\,\omega_{w^\top\mathbf a}
 -r\sum_{i\le p}\omega_{a_i}
 -s\sum_{i>p}\omega_{a_i}
 =-\sum_{ij}Q_{ij}\,d a_{i,x}\wedge d a_{j,y}
 =-\Omega_Q(v).
$$
Restoring $\mathcal S^p$ gives (3.6). $\square$

**No pinning.** If $t=0,s>0$, then $v=wb$. Setting $D_0=\operatorname{diag}(2s I_p,s I_d)$ gives $w^\top D_0^{-1}w=N/s$. Since $Q=D_0+2ww^\top$, we obtain
$$
 w^\top Q^{-1}w=\frac{N/s}{1+2N/s}=\frac NL .
$$
All graded pieces have the same slope, and $c_1(\mathcal Z)/\operatorname{rank}\mathcal Z=-(N/L)\omega_b$. At half filling, $s=0$, the [proof for half filling](#sec-2) leaves three center-of-mass bundles $\mathcal E_2(b-\epsilon)$ for even particle number and one for odd particle number. The remaining Pfaffian factors can be chosen independently of $b$, again giving $-\omega_b/2$. Thus the first Chern numbers of the full ground-state bundles for even and odd particle numbers are $-3,-1$, respectively.

### 3.5 Hall conductance and charge pumping

Take $0<s<N$ and pin all $2s$ quasiholes at distinct sites. Let $\Pi_\theta$ be the many-particle projection onto the lowest Landau level and $P$ the orthogonal projection onto the zero modes. Prepare $\rho(0)=P(0)/R$. This prescription requires no orthogonality of the wave functions used to construct a basis. For a particle of charge $q=-e$, $e>0$, the flux conjugate to the boundary angle $\theta_j$ is $\Phi_j=-\hbar\theta_j/q$. We extend $H$ by zero off the lowest Landau level and use $\widetilde H=H+\Delta(1-\Pi_\theta)$, $\Delta>0$, with current $\widetilde I_j=-\partial_{\Phi_j}\widetilde H$. This prescription retains the curvature of the Landau level itself when the twist varies.

Since $\widetilde H P=0$, differentiation gives $P\widetilde I_jP=0$. The leading integrated current in a smooth cycle of duration $T$ thus comes from the adiabatic correction. With the probe angle first and the drive parameter second on the parameter torus $S_j$, the twist average is $-q\int_{S_j}c_1(\mathcal Z)/R+O(T^{-1})$. The error estimate uses the finite-system gap on $S_j$ and can depend on the path and system size.

**Varying both twist angles at fixed positions.** Integrating (3.2) over $E_b$ gives the normalized first Chern number $-1/2$. Without pinning the general value is $-N/L$. Thus, starting at half filling, we may add flux quanta and pin the corresponding two quasiholes per quantum. As long as $N>s$, the twist-averaged Hall conductance remains $e^2/(2h_{\rm P})$ in the extended model and orientation of [Section 5 of the transport derivation](../../supplementary/Torus-zero-modes/复核/混合陈数与有限体系的绝热输运.md), where $h_{\rm P}$ is Planck's constant.

**One winding at fixed twists.** In each run the twists remain fixed while one quasihole winds once in the positive $y$ direction without meeting any other site. Across runs we vary $b_x$ over one period. With $b_x$ first and the path parameter second, only $\mu(b,u)/4$ in (3.2) contributes to the integral. Thus
$$
 \frac1R\int_{S^1_{b_x}\times S^1_{\mathrm{move}\ y}}
             c_1(\mathcal Z)=\frac14.
 \tag{3.7}
$$
The physical twists satisfy $\theta_x=-2\pi b_y$ and $\theta_y=2\pi b_x$ modulo $2\pi$. Thus the sign change on exchanging the two Abel coordinates is compensated by the sign in $\theta_x$. With the corresponding physical twist first, a positive winding along either fundamental cycle gives the same mixed period. The loop is closed also for unordered sites. This period is sensitive only to the winding of the sum $u$.

By the [adiabatic transport formula](../../supplementary/Torus-zero-modes/复核/混合陈数与有限体系的绝热输运.md), (3.7) gives $+e/4$ for the mean pumped charge. The observable is the flux response of the full projected Hamiltonian. The average does not specify the charge pumped at one fixed twist, a local static charge deficit, the bare kinetic current of the unprojected system or a non-Abelian exchange matrix.

### 3.6 A Chern class obstruction to projective flatness across collisions

We continue to assume $t=2s$ and $N>s$. For fixed $b$ and sum $u$, the effective divisors form a complete linear system $\mathbb P^{2s-1}$ because $h^0(E,\Theta^{2s}\otimes P_u)=2s$. Here $\eta$ is the hyperplane class, which we denote by $H$. By (3.5), the graded quotients are direct sums of copies of $\mathcal O(-p)$. Equation (3.1) gives
$$
 \frac{\operatorname{ch}_2(\mathcal Z)}R
   -\frac12\left(\frac{c_1(\mathcal Z)}R\right)^2
 =\frac12\operatorname{Var}(p)\,H^2,\qquad
 p=(N-d)/2 .
$$
The variance uses the normalized weights in (3.1). If $s\ge3$, or if $s=2$ and $N$ is even, at least two values of $p$ have positive weight and $H^2\ne0$. If the curvature were a scalar matrix everywhere, the Chern–Weil formula would force the left-hand side to vanish. In these cases the full vector bundle, including configurations with coincident sites, therefore admits no everywhere projectively flat connection.

This obstruction does not carry over directly to the locus of distinct positions. Let $\mathcal D_{\rm coll}$ denote the divisor of configurations with coincident points. Its pullback to the ordered cover $E^{t}$ is $2\sum_{i<j}\Delta_{ij}$, since locally the symmetrization map squares the normal coordinate at a generic double point. Representing each diagonal class by $\omega_{z_i-z_j}$ and summing gives
$$
 [\mathcal D_{\rm coll}]=2(t\eta-\omega_u).
$$
Here we use injectivity of pullback in rational cohomology for the finite surjection between closed oriented manifolds of the same dimension. This follows from the integration pairing and the nonzero degree of the map. On the collision-free space, $t\eta=\omega_u$, so all exponents in (3.1) reduce to the same class, giving
$$
 \frac{\operatorname{ch}\mathcal Z}R=
 \exp\left[-\frac{N}{4s}\omega_u-\frac12\omega_{b-u/2}\right].
$$
The Chern class obstruction disappears on this open set. The exponential identity gives a necessary condition for projective flatness, while the actual Berry connection depends on the physical inner product.

<a name="sec-4"></a>

## 4. Pairing obstructions and degeneracy at higher genus

The local residue criterion survives the passage from a torus to a surface of genus $g\ge2$. The global construction changes because the diagonal has a nontrivial normal bundle. For some choices of curve and divisor, a pair kernel with the prescribed residue cannot exist on its own. The residue theorem forces unpaired electrons to occupy precisely the orbitals that cancel the auxiliary poles required in the construction.

The degeneracies predicted by the fusion rules appear in [Appendix D of Ardonne et al.](https://arxiv.org/pdf/0802.0675#page=14). We obtain them directly from the three-electron contact condition, including the special configurations where this obstruction changes the number of unpaired electrons.

### 4.1 Degeneracy at the curvature-shifted flux

Let $X$ be a connected smooth closed Riemann surface of genus $g\ge2$. Keep the spin polarization and the one-electron space $H^0(X,\mathcal L)$, with $L=\deg\mathcal L$. Including the curvature shift, we define the excess flux by
$$
 s=L-2N-3(g-1).
$$
Use the same [three-electron contact form or sum of projectors](../11-Gaps-and-compression/paper.md#sec-2) $H_N$, with zero cubic Vandermonde coefficient at triple coincidence. For $s>0$ we now pin all $2s$ quasiholes, specified by an arbitrary effective divisor $D$ of degree $2s$. At a site of multiplicity $m$ the first $m$ Taylor coefficients of the linear pair coefficient in the pair-center coordinate must vanish, as in the [torus pinning condition](#sec-2). For $s\le0$ take $D=0$ and no pinning terms. Denote the full kernel by $\mathcal Z_N$.

**Theorem 4.1.** For any curve, magnetic line bundle, and positions as above, assume $N\ge2g+\max(g,s)$ if $s\ge0$ and $N\ge3g+1$ if $s<0$. Then
$$
 \boxed{\displaystyle
 \dim\mathcal Z_N=
 \begin{cases}
 0,&s<0,\\
 2^{2g-1}\big(2^g+(-1)^N\big),&s=0,\\
 2^{3g+s-1},&s>0 .
 \end{cases}}
 \tag{4.1}
$$
These bounds on $N$ are sufficient. The zero-mode count is independent of the metric and allows arbitrary flat twists. No exceptional points need to be removed from the moduli space of curves or the space of positions.

For example, an unmarked genus-two surface has 40 states for even $N$ and 24 for odd $N$. Pinning two quasiholes gives 64 states for either parity. The [torus count](#sec-2) also covers partial pinning and all $N\ge3$.

**Spectral gap corollary.** Set $L=2N+3(g-1)$. Along the uniform-field sequences covered by the [positive gap theorem for closed surfaces](../11-Gaps-and-compression/paper.md#sec-2), on sufficiently large surfaces with $N\ge3g+1$, a positive gap separates all the ground states counted in the second line of (4.1) from the excited states, and
$$
 \begin{split}
 g(H_N)&\ge c_0,\qquad c_0=0.021973974496,\\
 E_0(N+1,L)-2E_0(N,L)+E_0(N-1,L)&\ge c_0 .
 \end{split}
 \tag{4.2}
$$
In the first line, $g(H_N)$ denotes the smallest positive eigenvalue. The second line gives the second difference of the ground-state energy of the unpinned Hamiltonian at fixed flux. Adding one electron gives $s=-2$, so there are no zero modes. Removing one gives $s=2$, so a zero mode exists for any four prescribed positions and remains a zero mode upon removal of the pinning terms. This argument applies to both the three-body contact interaction and the projector Hamiltonian. It makes no direct use of the unpinned gap to bound the excitation spectrum in the presence of pinning.

### 4.2 Pair residues and the canonical bundle

Choose a base point $o$ and let $J=\operatorname{Pic}^0X$ be the Jacobian, with Abel map $a(z)=[z-o]$. Choose a symmetric line bundle $\Theta$ on $J$ representing the canonical principal polarization of the curve. Set $M=\Theta^2$ and $\Sigma=\sum_i a(z_i)$. Define
$$
 B=\mathcal L\otimes\mathcal O_X(-2(N-1)o)\otimes a^*M^{-1},
 \qquad \deg B=g-1+s.
$$
Write $\Delta_{ij}$ for the diagonal on which electrons $i,j$ coincide. Divide the electronic wave function by the square of the canonical section of each $\mathcal O(\Delta_{ij})$. By the [diagonal identity](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md), the result is an alternating meromorphic section
$$
 F\quad\text{with values in}\quad \Sigma^*M\otimes B^{\boxtimes N}.
 \tag{4.3}
$$
Its only allowed poles are simple poles along the diagonals $\Delta_{ij}$. Conversely, restoring the original factors gives an alternating holomorphic wave function.

To extract a residue, multiply $F$ by $z_1-z_2$ in local coordinates and restrict to $z_1=z_2=x$. Since $\mathcal O(\Delta)|_\Delta$ is the normal bundle of the diagonal, the result carries a factor of $K_X^{-1}$, where $K_X$ is the canonical bundle. The [torus residue criterion](#sec-2) is local. The symmetric numerator for three nearby electrons vanishes together with its first derivatives at triple coincidence, canceling the apparent double pole in the pair center. The three-electron condition is therefore equivalent to holomorphy in this center. We remove the required zeros along $D$ as before. Residues for disjoint pairs commute away from higher coincidences, and the identity extends across them because a meromorphic section without a polar divisor is holomorphic.

Write $2p+d=N$ and filter the space by the maximum number $p$ of pairs for which an iterated residue can be nonzero. After taking all $p$ pair residues of a state in this filtration step, no poles remain between the other $d$ variables, since any further residue vanishes. Set
$$
 \begin{gathered}
 \Sigma_{p,d}=2\sum_i a(x_i)+\sum_j a(y_j),\\
 A=B^2 K_X^{-1}(-D),\qquad
 \mathcal R_{p,d}=
 H^0\!\left(X^{p+d},\Sigma_{p,d}^*M\otimes
       A^{\boxtimes p}\boxtimes B^{\boxtimes d}\right)^{\mathrm{sym}_p,\mathrm{alt}_d}.
 \end{gathered}
$$
For $s<0$ take $D=0$. The residue map embeds the quotient of this filtration step by the preceding one into $\mathcal R_{p,d}$. Interchanging two pairs is an even permutation, and the unpaired electrons retain their alternating symmetry. This gives the indicated symmetries.

**Bound on the number of unpaired electrons.** A nonzero quotient requires $d\le\max(g,s)$. Suppose $d>g$ and take the pair positions to be generic. Square a section in $\mathcal R_{p,d}$. Antisymmetry in the unpaired electrons allows us to divide out a second-order diagonal factor for every pair of them. By the [diagonal identity and the negative-degree lemma](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md), the result is a symmetric holomorphic section. Apart from a line bundle pulled back along $v=\sum_j a(y_j)$, the only line bundle in each variable is
$$
 B^2(-2(d-1)o)\otimes a^* M^{-1},\qquad
 \deg=2(s-d).
$$
If $d>s$, the restriction to each Abel fiber is a negative-degree line bundle on a projective space. The fibers have positive dimension since $d\ge g+1$, so the section must vanish.

If $s<0$, then $N\ge3g+1$ implies $p\ge g+1$. Since $A$ has negative degree, the same estimate in the pair variables gives $\mathcal R_{p,d}=0$. This proves the first case. If $s\ge0$, then $N\ge 2g+\max(g,s)$ implies $p\ge g$.

Henceforth $s\ge0$, so $A$ is a flat line bundle. Consider all the square roots
$$
 C^2=K_X(D),\qquad \alpha=B C^{-1},\qquad \alpha^2=A .
$$
There are $2^{2g}$ such roots. Let $P_\alpha$ denote the flat line bundle on $J$ whose pullback along $a$ is $\alpha$. Since $p\ge g$, the [decomposition under the multiplication-by-two cover for the pair positions](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md) separates the roots. If $p\ge g+1$, this decomposition is available even before taking the last pair residue. Explicitly, choose $\sigma\in H^0(C^2 K_X^{-1})$ with $\operatorname{div}\sigma=D$. After restoring the factor of zeros along $D$ for each pair, the $C$-summand of $\mathcal R_{p,d}$ is spanned by the sections
$$
 f(\Sigma_{p,d})\ \prod_{i=1}^p\sigma(x_i)\ \eta(y_1,\ldots,y_d),\qquad
 f\in H^0(J,M\otimes P_\alpha),\quad
 \eta\in\bigwedge^d H^0(X,C).
 \tag{4.4}
$$

### 4.3 The image of the leading residue map

Let $\mathcal P_n(C,D)$ be the space of alternating meromorphic sections of $C^{\boxtimes n}$ with at most simple poles along electron diagonals and no other poles. We require each pair residue to depend on the pair position only through the factor $\sigma$, with coefficient in $\mathcal P_{n-2}(C,D)$. We use the convention $\mathcal P_0=\mathbb C,\mathcal P_1=H^0(C)$. The definition is unchanged by rescaling $\sigma$ by a nonzero constant. The factor $\sigma$ arises because $C^2K_X^{-1}(-D)$ is trivial in the pair position and every holomorphic function on the curve is constant. There is no common center-of-mass factor here.

**Decomposition theorem.** In the nonnegative excess flux range of Theorem 4.1, factoring out the squared diagonal factors gives a natural isomorphism by multiplication,
$$
 \boxed{\displaystyle
 \mathcal Z_N\ \simeq\
 \bigoplus_{C^2\simeq K_X(D)}
 H^0(J,M\otimes P_{B C^{-1}})\otimes\mathcal P_N(C,D).}
 \tag{4.5}
$$
The map acts from right to left. We form $f(\Sigma)F_C$ and then restore the electronic wave function. The line bundles multiply according to $\Sigma^*P_\alpha\simeq\alpha^{\boxtimes N}$. Once frames at the base point have been chosen, the map also works in families.

**Proof.** Fix $C$ and write
$$
 V=H^0(X,C),\qquad U=\sigma H^0(X,K_X C^{-1})\subset V,\qquad
 j=\dim U.
$$
Then $\dim V=s+j$ and $j\le\max(0,g-s)$, where the latter bound follows from $\deg(K_X C^{-1})=g-1-s$.

For $p\ge g+1$, first take $p-1$ pair residues of the microscopic state. Apply the decomposition of Section 4.2, now allowing simple poles between the last $d+2$ electrons. Taking the last residue preserves the root summand and the center-of-mass function. Choose a center-of-mass basis. In each summand, $\eta$ in (4.4) must be the coefficient left after taking one pair residue of a $C$-valued section for $d+2$ electrons. Indeed, after taking the residue, the dependence on the last pair position is holomorphic and becomes constant once we factor out the zeros along $D$. The [character projections for the multiplication-by-two cover](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md) commute with taking residues and reducing the polar divisor. We may therefore compare coefficients separately for each root and each center-of-mass basis element.

The [single-root lemma](../../supplementary/Higher-genus-zero-modes/复核/受阻留数和未配对电子.md) gives the necessary and sufficient condition
$$
 \eta\in(\bigwedge^j U)\wedge\bigwedge^{d-j}V,\qquad
 \dim=\binom{s}{d-j}.
 \tag{4.6}
$$
For necessity, multiply by an arbitrary $\beta\in H^0(K_X C^{-1})$ in one electron variable and apply the residue theorem. The sum of the residues over all possible partners vanishes, which says precisely that $(\sigma\beta)\wedge\eta=0$. For sufficiency, temporarily allow poles at $j$ additional positions so that the residue equation for the two-electron pairing kernel is solvable. Applying the residue theorem again shows that the coefficients of all auxiliary poles lie in $U$. Antisymmetrize $p$ such kernels together with $\eta$. By (4.6), all auxiliary poles cancel, leaving an element of $\mathcal P_N(C,D)$ with the prescribed leading term. This construction allows both $j>1$ and multiplicities in $D$. If $p=g$, the particle-number hypothesis and the upper bound in Section 4.2 force $d=\max(g,s)\ge s+j$. Thus $\eta$ either vanishes or already lies in the top exterior power, so the necessary condition in (4.6) holds automatically. Sufficiency again follows from the single-root lemma.

Consequently, at each filtration step the right-hand side realizes every possible leading residue on the left. Subtracting an image with the same leading residue strictly decreases the maximum number of pairs. Iteration proves surjectivity. Conversely, the leading residue of any nonzero summand on the right must have $d\le s+j\le\max(g,s)$. Hence $p\ge g$, and the direct-sum decomposition in (4.4) prevents cancellation of these leading terms across different roots or center-of-mass basis elements. Taking the largest pair count among all summands proves injectivity. $\square$

### 4.4 Counting states at generic and special configurations

For a fixed root and any $n>s+j$, there are no holomorphic alternating $n$-electron tensors. Summing (4.6) over $d$ therefore gives
$$
 \dim\mathcal P_n(C,D)=
 \sum_{\substack{0\le k\le s\\ k\equiv n-j\ (2)}}\binom{s}{k}
 =
 \begin{cases}
 \mathbf1_{n\equiv j\ (2)},&s=0,\\
 2^{s-1},&s>0.
 \end{cases}
 \tag{4.7}
$$
When $s=0$, the bundle $C$ is a spin structure and $j=h^0(C)$. By the [parity count for spin structures](../../supplementary/Higher-genus-zero-modes/文献核对.md), there are $2^{g-1}(2^g+1)$ even roots and $2^{g-1}(2^g-1)$ odd roots. Multiplying by the dimension $2^g$ of each center-of-mass space gives the second line of (4.1). If $s>0$, all $2^{2g}$ summands have the same dimension, giving the third line of (4.1). $\square$

At special configurations with $s>0$, the dimension $j=h^0(K_X C^{-1})$ may increase. By (4.6) the minimum number of occupied unpaired orbitals increases with it. Contributions move between steps of the filtration while their sum in (4.7) stays fixed. The [joint Chern character](#sec-5) must therefore be computed using the spaces $\mathcal P_N(C,D)$ of constant dimension. The separate residue quotients need not be vector bundles.

<a name="sec-5"></a>

## 5. Transport on each handle and the contribution of collisions

The square-root decomposition separates the two sources of parameter dependence. For each root, the flat twist acts on the center-of-mass factor alone, while the quasihole positions also change the space of meromorphic sections. The first factor determines the twist-dependent terms in the normalized first Chern class and hence the mean charge pumped on each handle. The second records the diagonal classes that distinguish even and odd electron numbers when the pinning sites may coincide.

### 5.1 Parameter conventions

We retain the hypotheses of the [counting theorem](#sec-4). Take $g\ge2$, fix $s\ge0$, and assume $L=2N+3(g-1)+s$ and $N\ge2g+\max(g,s)$. For $s>0$, pin all $2s$ quasiholes. The divisor $D$ records multiplicities, with derivative conditions imposed at coincidences. The parameter space is
$$
 J_b\times X^{(2s)},\qquad
 J=\operatorname{Pic}^0 X,\qquad u=\sum_{i=1}^{2s}a(w_i).
$$
Here $a$ is the Abel map based at $o$, $D=\sum_i[w_i]$, and $X^{(2s)}$ is the symmetric product. The parameter $b$ twists the given magnetic line bundle by tensoring it with the flat line bundle $\mathcal O_X(b)$. We trivialize all families of line bundles at the base point $o$ or at the origin of $J$, fixing the normalization of the Poincaré line bundle. Write $\eta$ for the cohomology class of the divisor of configurations containing $o$. For $s=0$, the position space is a point and $u=0,\eta=0$.

In a standard homology basis, write $v=v_x+\tau v_y$, where $\tau$ is the period matrix. Set
$$
 \vartheta_v=\sum_{i=1}^g dv_{x,i}\wedge dv_{y,i},\qquad
 \mu(b,u)=\sum_{i=1}^g(db_{x,i}\wedge du_{y,i}+du_{x,i}\wedge db_{y,i}).
$$
The first class is the pullback of the canonical principal polarization. We interpret $\vartheta_{b-u/2}$ by taking the indicated linear combinations of differentials, so it equals $\vartheta_b-\mu(b,u)/2+\vartheta_u/4$. We use rational cohomology throughout, with the orientation convention $i\operatorname{Tr}F/(2\pi)$ for $c_1$.

### 5.2 Transport on each handle

**Theorem 5.2.** The full zero-mode spaces form a holomorphic vector bundle $\mathcal Z$ of rank $R$ given by [Theorem 4.1](#sec-4). The terms in its first Chern class involving $b$ are given by
$$
 \boxed{\displaystyle
 \left.\frac{c_1(\mathcal Z)}R\right|_{\text{twist terms}}
    =-\frac12\vartheta_b+\frac14\mu(b,u).}
 \tag{5.1}
$$
Specifically, for $s>0$, move any one quasihole around a loop with winding number one along a fundamental cycle. The mixed first Chern number for the corresponding electronic boundary twist angle and the loop is $R/4=2^{3g+s-3}$, with the twist angle first in the orientation. For zero winding number, this Chern number vanishes.

Use charge $-e$ and the equal mixture on the full kernel. With the [same flux current and adiabatic average on each handle](../../supplementary/Higher-genus-zero-modes/复核/任意把手的扭转与输运.md), the charge pumped along a collision-free quasihole loop is $+e/4$ times its winding number along the probe cycle. For any fundamental cycles $C,C'$, threading one flux quantum along $C'$ gives the mean Hall conductance $e^2(C\cdot C')/(2h_{\rm P})$, where $h_{\rm P}$ is Planck's constant. In each case the average runs over the initial boundary twist for $C$ at fixed system size.

**Proof.** Take the square-root cover $Y_s$ of the position space, whose points are pairs $(D,C)$ with $C^2\simeq K_X(D)$. Explicitly, fix a spin structure $\kappa$ and take
$$
 C=\kappa(so)\otimes\mathcal O_X(a_0),\qquad 2a_0=u .
$$
Thus $Y_s$ is the pullback along $u$ of the multiplication-by-two cover of $J$. It is unramified of degree $2^{2g}$. For $s=0$ it is a discrete set of points. We will also pull this cover back along the map $X^{2s}\to X^{(2s)}$ from ordered positions. Write $p_s$ for the map that forgets the root.

Over $Y_s$, the spaces $\mathcal P_N(C,D)$ of alternating meromorphic sections from [the higher-genus decomposition theorem](#sec-4) form a holomorphic vector bundle, even though the individual filtration quotients indexed by the number of unpaired electrons need not have constant dimension. To see this, start with the line bundle allowing simple poles along each diagonal and twist it by a sufficiently large fixed positive divisor in each electron coordinate. Relative Serre vanishing and the cohomology and base change theorem imply that the resulting spaces of sections form a locally free sheaf over the parameter space. Now impose the absence of extra poles and require every iterated residue to lie, in each paired position, in the line spanned by $\sigma$. The zero divisor of $\sigma$ is $D$, and locally we can choose $\sigma$ to vary holomorphically. Comparing values at two generic positions imposes the proportionality condition, so all the conditions are holomorphic and linear. The [counting formula (4.7)](#sec-4) gives a constant dimension for their common kernel. At any point of the base, a finite subset of the conditions attains the required rank and hence already defines a holomorphic subbundle in a neighborhood. Below, we use $\mathcal P_n$ as a vector bundle only for sufficiently large $n$.

Write $\mathcal E(v)=H^0(J,M\otimes P_v)$, where $M=\Theta^2$, $\Theta$ represents the canonical principal polarization of the curve, and $a^*P_v=\mathcal O_X(v)$. Then
$$
 \operatorname{ch}\mathcal E(v)=2^g e^{-\vartheta_v/2}.
 \tag{5.2}
$$
Indeed, on the finite cover given by $P_v=T_h^*M\otimes M^{-1}$, the parameter $v$ equals $2h$ up to a fixed sign, by [self-duality of the Jacobian](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md). Translation by $h$ on $J$ gives a fixed space of dimension $2^g$. To preserve the trivialization at the origin, we must also tensor with $M_h^{-1}$ from the parameter $h$. Its first Chern class is $-2\vartheta_h$, and $\vartheta_v=4\vartheta_h$, proving (5.2).

The [microscopic multiplication isomorphism (4.5)](#sec-4) gives an isomorphism of families
$$
 \mathcal Z\simeq (p_s)_*\left[
    \mathcal E(b-a_0+v_*)\otimes\mathcal P_N(C,D)\right]
 \tag{5.3}
$$
where we suppress the identity map on the twist parameter and $v_*$ is a fixed background constant. We fix the isomorphism for the diagonal factors once and for all and use the base-point trivializations to decompose flat line bundles under the sum map. Multiplication is therefore a holomorphic bundle map. For each root, the allowed choices of $\sigma$ specify only a line, already incorporated in the definition of $\mathcal P_N$. Locally, we split the cover into sheets and multiply separately for each root. On each fiber this gives the entire microscopic kernel without redundancy.

The spaces $\mathcal P_N(C,D)$ are independent of $b$. For a finite unramified cover, the Chern character of the direct image is the sum over the sheets, as can be seen from a local direct-sum connection. Since $2a_0=u$, the factor carrying the dependence on $b$ in (5.2) is the same on every sheet, namely $e^{-\vartheta_{b-u/2}/2}$. This proves (5.1) and the more general identity
$$
 \operatorname{ch}\mathcal Z=
 2^g e^{-\vartheta_{b-u/2}/2}\,
     (p_s)_*\operatorname{ch}\mathcal P_N
 \tag{5.4}
$$
$\square$

### 5.3 The Chern character across quasihole collisions

The remaining factor in (5.4) depends only on the positions. To exhibit the coefficients of the diagonal classes, pull (5.4) back to $J_b\times X^{2s}$. The map from ordered to unordered positions is a finite surjection between smooth compact spaces of equal dimension. By the integration pairing its pullback in rational cohomology is injective, so the calculation determines the Chern character for unordered positions as well.

On $X^{2s}$ we have $\eta=\sum_i[w_i=o]$. Set
$$
 \begin{gathered}
 x=\eta/2,\qquad
 \mathcal M_s=\sum_{\mathcal A}\prod_{\{i,j\}\in\mathcal A}
                           [w_i=w_j],\qquad \mathcal M_0=1,\\
 f_+(z)=1+e^z,\qquad f_-(z)=(e^z-1)/z,\qquad f_-(0)=1,\\
 \mathcal F_s(f)=f(x)^s
    \exp\left[-\frac{\vartheta_u}{4}\,\frac{f'(x)}{f(x)}\right].
 \end{gathered}
$$
Here $\mathcal A$ ranges over all unordered perfect matchings of the $2s$ prescribed positions. The [closed formula for the perfect-matching class](../../supplementary/Higher-genus-zero-modes/复核/完美配对类的闭式.md) expresses this sum directly as a polynomial in $\eta,\vartheta_u$. We truncate exponentials and quotients by cohomological degree and interpret $f_-$ at zero by its power series.

**Theorem 5.3.** Throughout the parameter range of Theorem 5.2,
$$
 \boxed{\displaystyle
 \operatorname{ch}\mathcal Z=
 2^{g-1} e^{-N x-\vartheta_{b-u/2}/2}
 \left[
   2^{2g}\mathcal F_s(f_+)
    +(-1)^{N+s}2^{g-s}\mathcal M_s\,\mathcal F_s(f_-)
 \right].}
 \tag{5.5}
$$

**Proof.** For $s=0$, formula (5.5) is (5.2) multiplied by the number of spin structures of the appropriate parity. For $s>0$, take two bundles $\mathcal P_n$ on the root cover, one for each parity of the particle number, with both particle numbers sufficiently large. Factor $e^{-nx}$ out of their Chern characters and denote the remaining even and odd classes by $A_+$ and $A_-$, respectively. The [calculation of the neutral sector](../../supplementary/Higher-genus-zero-modes/复核/中性部分的陈特征.md) gives
$$
 A_++A_-=\mathcal F_s(f_+),\qquad
 (p_s)_*(A_+-A_-)=(-1)^s2^{g-s}\mathcal M_s\mathcal F_s(f_-).
$$
The right-hand side of the first identity is pulled back from the position space, so pushing it forward introduces a factor of $2^{2g}$, the degree of the cover. Add or subtract the two identities according to the parity of $N$, divide by two, and substitute into (5.4) to obtain (5.5). $\square$

The second term first appears in complex codimension $s$. For each matching, multiplying the $s$ distinct diagonal factors gives the fundamental class of an $s$-dimensional product of curves. Their sum is nonzero. For instance, each term contributes $2^s s!$ when paired with $\eta^s$. Thus, after removal of $e^{-Nx}$, the parity of the particle number first affects the Chern character in its $s$th component.

### 5.4 Distinct and coincident positions

If $s>0$ and all positions are distinct, every class $[w_i=w_j]$ vanishes. The product of two point classes in different coordinates also vanishes, since it can be represented by the locus where both points equal $o$. Thus $\eta^2=0$. The [second-order diagonal identity](../../supplementary/Higher-genus-zero-modes/复核/曲线的对角线与雅可比和映射.md) also gives
$$
 \vartheta_u=(2s+g-1)\eta .
$$
Hence on the space of distinct positions,
$$
 \frac{\operatorname{ch}\mathcal Z}{R}
 =\exp\left[
 -\tfrac12\vartheta_b+\tfrac14\mu(b,u)
 -\tfrac{2N+s+g-1}{4}\eta
 \right].
 \tag{5.6}
$$
This satisfies the Chern class relations necessary for a projectively flat connection. It does not establish projective flatness of the Berry connection induced by the physical inner product.

On the space allowing coincidences, if $s\ge3$, the second term of (5.5) does not affect the first two positive degrees. Fix $b$ and take the formal logarithm of $\operatorname{ch}\mathcal Z/R$. Its component in complex codimension two is
$$
 \frac{\operatorname{ch}_2\mathcal Z}{R}
  -\frac12\left(\frac{c_1\mathcal Z}{R}\right)^2
   =\frac1{32}(s\eta^2-\vartheta_u\eta).
 \tag{5.7}
$$
Allow two positions to vary freely and fix all the others. If $s\ne g$, the integral of (5.7) is $(s-g)/16$. When $s=g$, instead let the first two positions move together as one variable and the third position move as a second variable, keeping the remaining positions fixed. Then $\int\eta^2=4$ and $\int\vartheta_u\eta=6g$, giving $-g/16$. Thus for $s\ge3$ the bundle extended across coincidences admits no everywhere projectively flat connection. This obstruction does not apply to connections defined only on the space of distinct positions.

**The obstruction for fewer quasiholes.** If $s=1$ or $2$, again fix $b$ and vary the first two positions freely, with the remaining positions fixed and mutually distinct. Write $\Delta=[w_1=w_2]$, so $\int\Delta^2=2-2g$. Since $f_-'(0)/f_-(0)=f_+'(0)/f_+(0)=1/2$, the two expressions $\mathcal F_s$ in (5.5) have the same linear term after division by their respective constant terms. For $s=1$, the only quadratic correction to the logarithm therefore comes from $-\tfrac12(2^{-g-2}\Delta)^2$. For $s=2$, we have $\int\mathcal M_2=2$, with one contribution from each of the two ways of matching the free positions to the fixed ones. The integrals of the left-hand side of (5.7) are consequently
$$
 (1-g)(1/16-2^{-2g-4})\quad(s=1),\qquad
 (2-g)/16+(-1)^N2^{-g-3}\quad(s=2).
$$
Both integrals are nonzero for $g\ge2$. Thus the derivative extension across collisions obstructs projective flatness for every $s>0$ in the higher-genus counting range. On the torus the variance argument gave an obstruction for $s\ge3$ and for $s=2$ with even $N$. Neither argument applies directly to the configuration space of distinct sites.

<a name="sec-6"></a>

## 6. Cluster restrictions and the Read–Rezayi fusion count

The pair construction uses the special structure of a three-electron contact. For the Read–Rezayi interaction a cluster may contain up to $k$ particles once the compulsory pairwise zeros have been removed. We now restrict the resulting symmetric section to configurations with $g$ full clusters. Their positions control the center-of-mass dependence, while the remaining particles retain the same clustering conditions.

For the fermionic four-body interaction at filling $3/5$, with $N$ a multiple of three and the flux adjusted for curvature, the fusion count gives ten states on a torus and 125 at genus two. To test completeness in this and the other models, we compare the multiplication and restriction maps at $N-kg$, $N$ and $N+kg$. This supplies both a sufficient size bound and a proof that no additional microscopic states occur in that range.

### 6.1 Hamiltonian and microscopic conditions

Let $X$ be a connected smooth compact Riemann surface of genus $g\ge1$, with one-particle lowest Landau level $H^0(X,\mathcal L)$ and flux $L=\deg\mathcal L$. From here on, $M$ denotes an integer vanishing order, in place of the line bundle $\Theta^2$ used in the residue calculation. Fix $k\ge2$ and $M\ge0$. The $N$ particles have no internal degrees of freedom and transform by $\operatorname{sgn}^M$, with fermions for odd $M$ and bosons for even $M$. The case $k=2,M=1$ recovers the Moore–Read contact condition and, for distinct elementary sites, its pinning conditions.

Write the Hamiltonian as
$$
 H=\sum_{\lvert I\rvert=2}H_{2,I}
     +\sum_{\lvert I\rvert=k+1}H_{k+1,I}
     +\sum_{\alpha=1}^r\sum_{\lvert I\rvert=k-m_\alpha+1}H_{\alpha,I}.
 \tag{6.1}
$$
Here $I$ is an unordered subset of particles. The marked points $p_1,\ldots,p_r$ are distinct, with $1\le m_\alpha\le k$. We allow the set of marked points to be empty. We define the positive operators term by term.

1. $H_{2,I}$ penalizes every coefficient of order less than $M$ in the relative coordinate of the pair. A zero mode thus vanishes to order at least $M$ along every pairwise diagonal.
2. For $h=k+1$, expand the wave function about a common position of the particles in the group. Subject to the pairwise conditions above, $H_{k+1,I}$ requires the constant term after division by $\prod_{i<j\in I}(z_i-z_j)^M$ within the group to vanish at every common position.
3. For $h=k-m_\alpha+1$, the operator $H_{\alpha,I}$ imposes the same condition only at $p_\alpha$. An elementary quasihole with $m_\alpha=1$ requires a test on $k$ particles. For $m_\alpha=k$, it suffices to evaluate the wave function with a single particle at the marked point.

Concretely, for the last two terms one can take the squared norm of the collection of all normal Taylor coefficients through total order $M\binom h2$. At a fixed point, use all local Taylor coefficients through the same order. For states already satisfying condition 1 within the group, all lower orders vanish, and the highest order considered is precisely the product of differences above times the remaining constant term. This gives a choice of positive operators implementing the kernel conditions on the full Hilbert space. We take the norm in the remaining particle coordinates using the original inner product and integrate the variable common position over the surface. Any positive definite norms on the coefficients and strictly positive weights for the terms give the same kernel. Terms of the same type related by permutations may be assigned equal weights and norms. All subsequent counting arguments use only this common kernel.

### 6.2 Critical flux and particle-number bounds

Let $A$ be the total label weight and $r$ the number of distinct sites. In the cluster calculation $d$ is the degree of an auxiliary determinant line bundle when integral. In particular, it no longer counts unpaired electrons. Define
$$
 \begin{gathered}
 A=\sum_{\alpha=1}^r m_\alpha,\qquad
 W=kr-A,\qquad d=\frac{2N+A}{k},\\
 L_* = M(N+g-1)+2g-2+d,\qquad
 S_{ij}=\sqrt{\frac{2}{k+2}}\,
     \sin\frac{\pi(i+1)(j+1)}{k+2},\quad 0\le i,j\le k .
 \end{gathered}
$$

**Theorem 6.1.** Suppose that $d$ is an integer and $L=L_*$. If
$$
 \boxed{\quad
 d\ge4g+\max(0,2r-1),\qquad
 N-\frac W2>(3g-1)k-g ,
 \quad} \tag{6.2}
$$
then for every curve, magnetic line bundle, and set of distinct marked points as above,
$$
 \boxed{\displaystyle
 \dim\ker H
 =\left(\frac{kM+2}{2}\right)^g
       \sum_{j=0}^k(-1)^{dj} S_{0j}^{\,2-2g}
              \prod_{\alpha=1}^r\frac{S_{m_\alpha j}}{S_{0j}}
 >0 .}
 \tag{6.3}
$$
The two inequalities in (6.2) are jointly sufficient. In (6.3) the particle number enters only through the parity of $d$. For $M=0$ the single bound $d\ge 2g+\max(0,2r-1)$ suffices for the count. On an unmarked torus, (6.3) holds for every $N\ge1$ with integral $d=2N/k$.

**Theorem 6.2.** If $L<L_*$ and
$$
 N-W/2\ge g(2k-1),
 \tag{6.4}
$$
then the kernel is zero. Here $d$ need not be an integer. In particular, in the absence of marked points and for $N\ge g(2k-1)$, the same parent Hamiltonian has no zero-energy states at flux below $L_*$. On the unmarked torus, $N>k$ suffices.

For elementary labels $m_\alpha=1$, the factor from each marked point is $2\cos((j+1)\pi/(k+2))$. In the absence of quasielectrons, (6.3) then agrees with [Eq. (D1) of Ardonne et al.](https://arxiv.org/pdf/0802.0675#page=14). Choosing $m_\alpha>1$ specifies a particular higher fusion label. To retain all channels as elementary sites coalesce one would need additional collision conditions, as in the derivative prescription for Moore–Read pinning.

For example, take $k=3,M=1$ with $N$ a multiple of three. The table gives the full degeneracy from (6.3), including the center-of-mass degrees of freedom.

| Surface | Marked points | $L$ | Dimension | Range of $N$ guaranteed by the theorem |
|---|---|---:|---:|---:|
| Torus | None | $5N/3$ | 10 | $N\ge3$ |
| Genus two | None | $5N/3+3$ | 125 | $N\ge15$ |
| Torus | Three elementary labels | $5N/3+1$ | 20 | $N\ge12$ |
| Torus | One label 2 and one label 1 | $5N/3+1$ | 15 | $N\ge9$ |
| Torus | One label 3 | $5N/3+1$ | 10 | $N\ge6$ |

Small marked systems illustrate why the size bounds matter. Keep $k=3,M=1$ on a torus, now with $N=4$. For [seven elementary sites at $L=9$](../../supplementary/Read-Rezayi-zero-modes/checks/torus/README.md), (6.3) would give 145 states, exceeding the entire Hilbert-space dimension $\binom94=126$. For four elementary sites at $L=8$, the extrapolation gives 35 states in a space of dimension 70. Yet [direct evaluation of the joint kernel](../../supplementary/Read-Rezayi-zero-modes/checks/small/README.md) gives exactly 26 states for arbitrary modulus and flat twist and all choices of distinct sites. Thus even when the ambient space is large enough, an extrapolation of (6.3) can overcount the zero modes.

### 6.3 Pairwise zeros and the low-flux bound

In the following calculation $b$ denotes a degree. Fix $o\in X$ and write $J=\operatorname{Pic}^0 X$, $a(z)=[z-o]$, and $T_N=\sum_i a(z_i)$. Choose a symmetric representative $\Theta$ of the canonical principal polarization of $J$. Let $P_c$ denote the flat line bundle whose pullback along $a$ is $c\in J$. By the [diagonal identity and the exchange sign for odd powers](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md), dividing out the zeros of order $M$ for all pairs identifies the physical zero-mode space with
$$
 \begin{split}
 \mathcal F_{N,M}(B)
   &\subset H^0(X^N,B^{\boxtimes N}\otimes T_N^*\Theta^M)^{S_N},\\
 B&=\mathcal L(-M(N-1)o)\otimes a^*\Theta^{-M},\\
 b&=\deg B=L-M(N+g-1).
 \end{split}
 \tag{6.5}
$$
Here and below the subspace notation imposes **all** remaining vanishing conditions of both types, namely, coincidence of $k+1$ particles anywhere and coincidence of $k-m_\alpha+1$ particles at the marked point $p_\alpha$. First factor out the product of differences with all other positions distinct and away from the position under consideration. Holomorphic continuation then gives the conditions at higher coincidences as well. Multiplication by the product of differences recovers the original physical state.

The [lemma on collision orders and injectivity](../../supplementary/Read-Rezayi-zero-modes/复核/碰撞阶数与成团限制的单射性.md) proves Theorem 6.2 directly. Choose the lexicographically largest partition for which the restricted section can still be nonzero, and move the largest $g+1$ groups of particles simultaneously. Remove the zeros forced by intergroup collisions and marked points, then intersect the residual divisor with the pullback of a point on the Jacobian. The center-of-mass line bundle contributes zero to the intersection number. If $b<2g-2+d$ and (6.4) holds, the remaining intersection number is strictly negative, contradicting the existence of a nonzero section. This argument includes equality in (6.4). If the partition already contains $g+1$ full clusters, [Eq. (10) for restriction to clusters](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md) gives another proof by negative degree along an Abel fiber. The same injectivity lemma gives the improved bound for the torus.

### 6.4 Counting without the additional center-of-mass line bundle

From now on, $b=2g-2+d$. First set $M$ equal to zero. Then $B=K_X\Lambda$ with $\deg\Lambda=d$. Write
$$
 V_{g,k}(d;\mathbf m)=
 \sum_{j=0}^k(-1)^{dj} S_{0j}^{\,2-2g}
              \prod_\alpha\frac{S_{m_\alpha j}}{S_{0j}}
$$
for the sum in (6.3). Two lemmas give
$$
 \dim\mathcal F_{N,0}(B)=V_{g,k}(d;\mathbf m)
 \qquad\left(d\ge 2g+\max(0,2r-1)\right).
 \tag{6.6}
$$
The equality holds for every $\Lambda$.

[Theorem 3′ of Stoyanovsky and Feigin, p. 48 of the original Russian publication](https://m.mathnet.ru/php/getFT.phtml?jrnid=faa&option_lang=eng&paperid=667&what=fullt#page=7) states the correspondence between these two collision conditions and the space of symmetric sections with marked points. [Pages 63–64 of the same paper](https://m.mathnet.ru/php/getFT.phtml?jrnid=faa&option_lang=eng&paperid=667&what=fullt#page=22) attribute the corresponding geometric result on parabolic bundles to Bertram. We give a direct argument with an explicit range, an arbitrary determinant line bundle, and the requisite constant line factor.

First, the [lemma on collision polynomials](../../supplementary/Read-Rezayi-zero-modes/复核/从碰撞多项式到带标记截面.md) identifies $\mathcal F_{N,0}(B)$ with a space of sections on the stack of rank-two bundles with fixed determinant $\Lambda$, tensored with a constant line. Indeed, the wave function defines a homogeneous polynomial $P$ of degree $N$ on $H^1(X,\Lambda^{-1})$. Its degree in the evaluation direction at any point is at most $k$, and at a marked point it is at most $k-m_\alpha$. A nowhere-vanishing section $s$ of a rank-two bundle determines an extension class $e(s)$. When $s$ acquires a simple zero, $e(s)$ develops a simple pole precisely in the evaluation direction. Multiplying by the $k$th power of the corresponding determinant section cancels the pole and leaves a zero of order at least $m_\alpha$ where $s(p_\alpha)=0$. These zeros account for the entire homogeneous degree $kd-2N=A$. The lemma proves both directions, including the extension of the polynomials to special bundles.

Second, the [lemma on parabolic sections](../../supplementary/Read-Rezayi-zero-modes/复核/抛物截面与融合维数.md) computes the dimension of this space of sections using the [Laszlo–Sorger correspondence](https://arxiv.org/pdf/alg-geom/9507002#page=2) and the Verlinde formula. For odd $d$, a rank-one modification gives an additional label $k$, which contributes precisely $(-1)^j$ to the term indexed by $j$. The identity $kd=2N+A$ automatically ensures the required parity condition, so $V_{g,k}(d;\mathbf m)>0$.

### 6.5 Multiplication and restriction on a finite cover

#### 6.5.1 Neutral and center-of-mass factors

Introduce a $k$-division point $v$ of $T_N$ as an additional variable and set
$$
 Y_N=\{(\mathbf z,v)\in X^N\times J:[k]v=T_N(\mathbf z)\},
 \qquad \pi:Y_N\to X^N .
$$
This is an unramified cover of degree $k^{2g}$ with deck group $J[k]$. Write $Z=\sum_\alpha m_\alpha[p_\alpha]$. The equality defining the flux at maximal density ensures that there is a unique $c\in J$ satisfying
$$
 a^*P_c\simeq (B K_X^{-1})^k(-2No-Z).
$$
Define
$$
 \begin{split}
 \mathcal A_N&=\pi^*B^{\boxtimes N}\otimes v^*(\Theta^{-2k}\otimes P_{-c}),\\
 H_M&=\Theta^{k(kM+2)}\otimes P_c,\qquad U_M=H^0(J,H_M).
 \end{split}
 \tag{6.7}
$$
Let $\mathcal W_N(B)$ be the space of symmetric sections of $\mathcal A_N$ satisfying the vanishing conditions of Section 6.3. We call this the neutral space because, as we will see, moving a full cluster of $k$ particles leaves the section unchanged once the forced zeros have been removed. Let $\widetilde{\mathcal F}_{N,M}(B)$ denote the symmetric sections of the bundle in (6.5) pulled back to $Y_N$, with the same vanishing conditions and no requirement of invariance under deck transformations.

Since $[k]^*\Theta=\Theta^{k^2}$, multiplication gives a map
$$
 \mu_{N,M}:\mathcal W_N(B)\otimes U_M
   \longrightarrow\widetilde{\mathcal F}_{N,M}(B),\qquad
 q\otimes f\longmapsto q(\mathbf z,v)f(v).
 \tag{6.8}
$$
It remains to determine its kernel and image.

#### 6.5.2 Simultaneous restriction to $g$ clusters

Set $n=N-kg$ and $B'=B(-2g\,o)$. Then $d'=d-2g$ and $c$ is unchanged. Let $g$ groups of $k$ particles each coincide at $x_1,\ldots,x_g$, respectively, and place the remaining particles at $y_1,\ldots,y_n$. In the coordinates $u=\sum a(x_i)$ and $v'=v-u$, we have $[k]v'=T_n(\mathbf y)$. Factor out the zeros along the divisor
$$
 2k\sum_{i<j}\{x_i=x_j\}
    +2\sum_{i,j}\{x_i=y_j\}
    +\sum_i Z(x_i).
 \tag{6.9}
$$
The orders follow directly. When particle $k+1$ meets a full cluster, the first derivatives are all equal and sum to zero, giving a double zero. Applying this to each of the $k$ particles of another full cluster gives order $2k$. At a pinning site the section must vanish as soon as $k-m_\alpha+1$ particles are there. Each Taylor monomial must therefore involve at least $m_\alpha$ distinct coordinates in the cluster, giving the stated order at the marked point.

By [Eqs. (6) and (9) for restriction to clusters](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md), we obtain the respective maps
$$
 \begin{split}
 r_N:\mathcal W_N(B)&\longrightarrow\mathcal W_n(B'),\\
 R_{N,M}:\widetilde{\mathcal F}_{N,M}(B)
    &\longrightarrow\mathcal W_n(B')\otimes U_M .
 \end{split}
 \tag{6.10}
$$
In the first line the residual section is independent of all $x_i$. In the second line it has a unique expansion $\sum_j q_j(\mathbf y,v') f_j(u+v')$, where the $f_j$ form a basis of $U_M$. Indeed, $X^{(g)}\to J$ is surjective with connected projective spaces as fibers, and the direct image of its structure sheaf is $\mathcal O_J$. Holding $(\mathbf y,v')$ fixed and letting $u$ range over $J$ recovers all vanishing conditions on the remaining particles coefficient by coefficient.

The two restrictions are compatible with multiplication in the sense that
$$
 R_{N,M}\mu_{N,M}=r_N\otimes 1 .
 \tag{6.11}
$$

**Injectivity of restriction with the center-of-mass factor.** The sheaf $[k]_*\mathcal O_J$ splits into $k^{2g}$ lines indexed by all characters of $J[k]$. Each character line becomes trivial under pullback by $[k]$, so it is a flat torsion line bundle of order dividing $k$. On pulling back to $X^N$, we have $T_N^*P_\gamma=(a^*P_\gamma)^{\boxtimes N}$. Hence
$$
 \widetilde{\mathcal F}_{N,M}(B)
 \simeq\bigoplus_{\gamma\in J[k]}
       \mathcal F_{N,M}(B\otimes a^*P_\gamma).
 \tag{6.12}
$$
For instance, one can check the vanishing conditions componentwise by a finite Fourier transform in a local trivialization of the cover. Distinct characters give distinct line bundles, since only the trivial character admits a nonzero constant global eigenfunction and the character lines multiply according to the character law. There are exactly $k^{2g}$ such flat torsion line bundles.

If $N-W/2\ge g(2k-1)$, [injectivity of restriction to clusters](../../supplementary/Read-Rezayi-zero-modes/复核/碰撞阶数与成团限制的单射性.md) implies that restriction to $g$ clusters determines each character component. Thus $R_{N,M}$ is injective.

#### 6.5.3 Neutral restriction requires fewer particles

We will need $r_n$ for the smaller system of $n$ particles. To this end we prove that
$$
 s-W/2>(2g-1)k-g
 \quad\Longrightarrow\quad
 r_s\text{ is injective}.
 \tag{6.13}
$$
Here $s$ temporarily denotes the particle number, and we choose the input line bundle on the curve to have the degree corresponding to maximal density for $s$ particles. We first show that restriction to a single full cluster is injective when $s-W/2>g(k-1)$.

Suppose a nonzero neutral section vanishes identically when $k$ particles coincide. Choose the largest number $i<k$ of coincident particles for which the restriction can still be nonzero. Place these $i$ particles at $x$ and fix the remaining $s-i$ particles at generic distinct positions. Since the section vanishes identically when $i+1$ particles coincide, the section has a double zero whenever $x$ meets a fixed particle. The marked points contribute additional zeros of total order $\phi_i=\sum_\alpha (i-k+m_\alpha)_+$.

On the finite cover of the curve parametrized by $x$, choose a connected component on which the section is not identically zero. Normalize all degrees by dividing by the degree of the covering map from this component to $X$. The normalized degree of $v^*\Theta$ is $i^2g/k^2$, since $[k]v=i a(x)+\mathrm{const}$ and $\deg a^*\Theta=g$. The flat factor has degree zero, so
$$
 \begin{split}
 0&\le i\left(2g-2+\frac{2s+A}{k}\right)
               -\frac{2gi^2}{k}-2(s-i)-\phi_i\\
  &=\frac{k-i}{k}(2gi-2s)+\frac{iA}{k}-\phi_i\\
  &\le\frac{k-i}{k}(2gi-2s+W).
 \end{split}
$$
The last step uses $i m_\alpha-k(i-k+m_\alpha)_+\le(k-i)(k-m_\alpha)$ for each marked point. This contradicts $s-W/2>g(k-1)$.

By [Eq. (6) for restriction to clusters](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md), each restriction to a full cluster gives another neutral section of the same type, with the particle number reduced by $k$ and the markings unchanged. Restrict successively to $g$ clusters. The inequality required at the last step is $s-(g-1)k-W/2>g(k-1)$, exactly the hypothesis in (6.13). Thus (6.11) implies that all $\mu_{s,M}$ are injective in the range (6.13).

### 6.6 Surjectivity from three particle numbers

For the three particle numbers $n=N-kg,N,N+kg$, take the line bundles $B(-2g\,o),B,B(2g\,o)$ on the curve, respectively. The corresponding values of $d$ decrease by $2g$, stay unchanged, and increase by $2g$, so all have the same parity. By (6.2), even the smallest value $d-2g$ lies in the range of (6.6). Write $V=V_{g,k}(d;\mathbf m)$. At each of the three particle numbers, (6.6) and (6.12) give
$$
 \dim\widetilde{\mathcal F}_{s,0}=k^{2g} V .
 \tag{6.14}
$$
For a positive integral power of the principal polarization line bundle on the Jacobian, the dimension of the space of sections is the exponent raised to the power $g$, independently of the flat twist. This follows immediately from the vanishing of higher cohomology for positive line bundles and Riemann–Roch. Thus
$$
 \dim U_M=[k(kM+2)]^g,\qquad \dim U_0=(2k)^g .
$$

Take $s=n$ or $N$. Condition (6.2) ensures that $s$ satisfies (6.13), so $\mu_{s,0}$ is injective. The larger particle number $s+kg$ satisfies $(s+kg)-W/2\ge g(2k-1)$, so $R_{s+kg,0}$ is also injective. The resulting pair of injections places the same unknown space between two known spaces of equal dimension.
$$
 \widetilde{\mathcal F}_{s+kg,0}
   \ \hookrightarrow\
 \mathcal W_s\otimes U_0
   \ \hookrightarrow\
 \widetilde{\mathcal F}_{s,0}.
$$
It follows that
$$
 \dim\mathcal W_n=\dim\mathcal W_N
        =\frac{k^{2g}}{(2k)^g}\,V .
 \tag{6.15}
$$

Finally, restore arbitrary $M$. By (6.2), (6.11), (6.13), and the injectivity of $R_{N,M}$, we have
$$
 \mathcal W_N\otimes U_M
    \ \hookrightarrow\ \widetilde{\mathcal F}_{N,M}
    \ \hookrightarrow\ \mathcal W_n\otimes U_M .
$$
The outer spaces have equal dimension by (6.15), so both arrows are isomorphisms. Multiplication in (6.8) produces every zero mode on the cover, with a unique tensor and hence unique coefficients in any fixed center-of-mass basis. This argument uses injective restriction throughout and requires no extension of arbitrary data from a diagonal.

### 6.7 Descent to the physical particle space

To count physical states, we must take $J[k]$-invariants. The translation $v\mapsto v+\eta$ lifts to each factor of (6.8), and the lifts together give the genuine action of the deck group. See [scalar factors and compatibility of the lifts](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md). The lift on an individual factor may vary by a scalar, but the product is unambiguous.

For every $0\ne\eta\in J[k]$, any lift to $U_M$ has trace zero. Let $\eta$ have order $h$, and rescale the lift so that its $h$th power is the identity. Then $H_M$ descends to a positive line bundle on $J/\langle\eta\rangle$. Each character space consists of sections of this descended bundle tensored with the corresponding flat character line. Riemann–Roch and the vanishing of higher cohomology give equal dimensions for these spaces, and the sum of all $h$th roots of unity is zero. Rescaling the lift again preserves the zero trace.

Thus only the identity contributes to the average over the deck group, and the dimension of the invariant space is given by
$$
 \begin{split}
 \dim\ker H
 &=\dim(\mathcal W_N\otimes U_M)^{J[k]}\\
 &=k^{-2g}\frac{k^{2g} V}{(2k)^g}[k(kM+2)]^g
 =\left(\frac{kM+2}{2}\right)^g V .
 \end{split}
$$
This proves the general part of Theorem 6.1. $\square$

### 6.8 All system sizes on the unmarked torus

Let $X=J$ be an elliptic curve with no marked points. The following comparison holds for every degree $b=\deg B>0$, including fluxes away from maximal density. Pull back the sum map $T_N$ along the multiplication-by-$N$ cover. The new coordinates satisfy
$$
 z_i=y_i+t,\qquad \sum_i y_i=0,\qquad [N]t=\sum_i z_i .
$$
Thus the covering space is $X\times X_0^N$, where $X_0^N=\{(\mathbf y):\sum y_i=0\}$. The addition formula gives
$$
 \bigotimes_i B(y_i+t)\simeq
       B(t)^{N}\otimes\bigotimes_i B(y_i)
$$
up to constant factors at the origin. Indeed, $B$ is the tensor product of $\Theta^b$ with a flat line, and the mixed terms multiply to $\mathcal P(t,\sum y_i)^{-b}$, which is trivial.

All collision conditions depend only on $\mathbf y$. Let $D_0$ be the dimension of the space of symmetric sections on $X_0^N$ satisfying these conditions. The full space on the cover is the tensor product of this relative space with $H^0(X,B^N\otimes[N]^*\Theta^M)$, the latter of dimension $N(b+NM)$. The deck group $X[N]$ acts by opposite translations on the two sets of variables. Since the degree of the center-of-mass line bundle is a multiple of $N$, each translation lifts to this bundle. The action on the product then determines a lift on the other factor. Alternatively, fix $t$ and restrict the deck action to a relative fiber. The two actions separate because invertible holomorphic functions on a compact connected space are constant. The same trace argument as in Section 6.7 gives
$$
 \dim\mathcal F_{N,M}(B)
 =D_0\frac{b+NM}{N}
 =\frac{b+NM}{b}\dim\mathcal F_{N,0}(B).
 \tag{6.16}
$$

Take $b=d=2N/k$. If $d\ge2$, the symmetric part lies in the range of Section 6.4. If $d=1$, then $k$ is even and $N=k/2$. There is only one single-particle orbital and no condition involving the coincidence of $k+1$ particles. The symmetric part has dimension one, which also equals $V_{1,k}(1;\varnothing)$. Substituting into (6.16) gives (6.3) for every admissible $N$, namely,
$$
 \boxed{
 \dim\ker H=
 \begin{cases}
 (k+1)(kM+2)/2,& N\equiv0\pmod k,\\
 (kM+2)/2,& k\ {\rm even},\ N\equiv k/2\pmod k .
 \end{cases}}
$$
These two congruence classes exhaust the possibilities for integral $2N/k$. $\square$

These tensor decompositions identify spaces of holomorphic sections without requiring orthogonality of fusion bases in the physical inner product. The count alone leaves undetermined the positive spectral threshold, the Berry matrices for braiding, and the unpinned orbital count at excess flux on a general surface. To calculate the averaged response we next track how the factors of the multiplication map vary in a family.

<a name="sec-7"></a>

## 7. The zero-mode bundle over smooth families of curves

On a single curve we were free to suppress one-dimensional factors independent of the particle positions. In a family those factors become line bundles on the base, just as the pair factors did on the torus. Keeping them throughout the descent fixes the magnetic, curvature and marked-point contributions to the Chern character of the microscopic kernel.

The calculation uses the multiplication isomorphism in families. We impose both particle-number bounds of the general argument, even in cases where counting alone admitted a weaker condition. The marked sections stay disjoint. These hypotheses allow the complex structure of the surface to vary together with the magnetic line bundle and quasihole positions.

### 7.1 The family formula

Let $\pi:\mathcal X\to S$ be a smooth projective family of curves over a smooth complex algebraic base, with connected fibers of genus $g\ge1$. Let $\mathcal L$ be a magnetic line bundle on the total space and $p_i:S\to\mathcal X$ pairwise disjoint marked sections with weights $1\le m_i\le k$. We allow the set of markings to be empty. Take the $N$-particle Hamiltonian in [the Read–Rezayi contact model (6.1)](#sec-6) with $M\ge0,\ k\ge2$. Write
$$
 Q=kM+2,\qquad A=\sum_i m_i,\qquad d=(2N+A)/k,
 \qquad L=M(N+g-1)+2g-2+d .
$$

Suppose that $d$ is an integer, that $\deg(\mathcal L|_{X_s})=L$, and that [condition (6.2) of the fusion count](#sec-6) holds. For $r$ marked points this condition reads
$$
 d\ge 4g+\max(0,2r-1),\qquad
 N-(kr-A)/2>(3g-1)k-g .
$$
Let $\mathcal Z$ be the bundle of full zero-mode spaces, of rank $R$. Write
$$
 \ell=c_1(\mathcal L),\quad
 K=c_1(\omega_{\mathcal X/S}),\quad
 Z=\sum_i m_i[p_i(S)],\qquad
 \psi_i=p_i^*K .
$$
Here $\pi_*$ means integration along the fibers. All classes lie in rational cohomology. In this family formula $Q$ is a scalar and $c$ denotes the central charge coefficient. Set
$$
 \nu=\frac{k}{Q},\qquad
 \bar s=\frac{M+2}{2},\qquad
 c=\frac{3k}{k+2},\qquad
 h_m=\frac{m(k-m)}{2k(k+2)} .
$$

**Theorem.** For every smooth family as above,
$$
 \boxed{\displaystyle
 \frac{\operatorname{ch}\mathcal Z}{R}
 =\exp\!\left[
   \frac{\nu}{2}\,\pi_*\left(\ell-\bar s K-\frac{Z}{k}\right)^2
   -\frac{c}{24}\,\pi_*K^2
   -\sum_i h_{m_i}\psi_i
 \right].}
 \tag{7.1}
$$
The squares are taken on the total space before integration along the fibers. The exponent is $c_1(\mathcal Z)/R$, so $\operatorname{ch}_a(\mathcal Z)=R(c_1(\mathcal Z)/R)^a/a!$. These identities are necessary for projective flatness. Their limited bearing on the physical connection is illustrated by the [local $U(8)$ holonomy theorem](../../supplementary/Quasihole-Berry-holonomy/README.md). On a finite flat Moore–Read torus with $N\ge3$, $L=2N+1$ and two pinned quasiholes, fix the twists and one quasihole. Loops of the other inside any coordinate disk whose closure avoids the fixed site generate $U(8)$ on the entire kernel. The Chern character cannot recover these matrices.

Replacing $\ell$ by $\ell+\pi^*e$ increases the exponent in (7.1) by $Ne$. Indeed,
$$
 \int_{X_s}(\ell-\bar sK-Z/k)=QN/k .
$$
This is precisely the change expected when tensoring the single-particle bundle by a line bundle from the base, since the $N$-particle state then picks up its $N$th power. This check distinguishes several normalization factors that are invisible on a single curve.

### 7.2 Independence of auxiliary choices

We first add an auxiliary section $o$ disjoint from all $p_i$. This loses no cohomological information. Change the base to
$$
 S'=\mathcal X\setminus\bigcup_i p_i(S),
$$
and take the selected point as $o$. If $r=0$, multiplying a pulled-back class by $\ell$ and pushing forward gives $L$ times the original class. If $r>0$, suppose $a\in H^*(S)$ pulls back to zero on $S'$. The Gysin exact sequence for the disjoint sections gives
$$
 \pi^*a=\sum_i(p_i)_* b_i
 \quad\text{on }\mathcal X.
$$
Pullback along $p_i$ gives $a=-\psi_i b_i$. Multiplying the original identity by $K$ and pushing forward gives $(2g-2)a=\sum_i\psi_i b_i=-ra$. Since $2g-2+r>0$, it follows that $a=0$.

For a family equipped with $o$, write $J=\operatorname{Pic}^0(\mathcal X/S)$ and take $a(x)=[x-o]$ as the relative Abel map. After a further finite étale base change we may choose isomorphism classes of square roots of the canonical bundle and of the required even-degree line bundles. We may also label the torsion points. Pullback on rational cohomology along a finite cover is injective, since the transfer divided by the degree of the cover is a left inverse.

Trivialization along $o$ gives a normalized universal line bundle on the relative Picard scheme. Thus a square-root class of an even-degree line bundle $D$ has a representative $D_1$ satisfying $D_1^2=D\otimes\pi^*(o^*D)^{-1}$. When an exact square root is needed, we first divide $D$ by this factor from the base and then restore the factor using the $N$th-power rule of Section 7.1. In particular, we need no assumption that every line bundle on an arbitrary base admits a square root.

On $J$ choose a symmetric line bundle $\Theta$ defining the canonical principal polarization, trivialized along the zero section. One can translate the theta divisor on the relative Picard scheme of degree $g-1$ by the class of a spin structure, then divide the resulting line bundle by its restriction to the zero section. Write
$$
 \theta=c_1(\Theta),\qquad
 \mathcal P=m^*\Theta^{-1}\otimes q_1^*\Theta\otimes q_2^*\Theta ,
$$
where $m$ is addition and $q_i$ are the two projections. Following the [sign convention for a single curve](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md), $P_x=\mathcal P(\cdot,x)$ represents the degree-zero line bundle $x$ on the curve. If two line bundles are isomorphic on every fiber and both are trivialized along the zero section, they are isomorphic over the entire family. Indeed, their quotient is trivial on every fiber. By cohomology and base change, its relative direct image is a line bundle, and the evaluation map identifies the quotient with its pullback. Restriction to the zero section then determines this line bundle. We often suppress pullback notation for classes and line bundles from the base.

The common kernel of all constraints forms a vector bundle. The condition on $h$ coincident particles can be expressed as restriction to the thickening $\mathcal O/\mathcal I^{M\binom h2+1}$ of the coincidence locus, where $\mathcal I$ is its ideal. For the pairwise condition use $\mathcal O/\mathcal I^M$, omitting this condition when $M=0$. The graded pieces are symmetric powers of the conormal bundle, so these thickenings are flat over the base. By the [base change argument for the relative kernel](../../supplementary/Read-Rezayi-zero-modes/复核/相对质心丛的扭转与取不变量.md), the restriction maps together give a perfect complex whose zeroth cohomology is the common kernel. The [counting theorem](#sec-6) ensures that this kernel has constant rank, so it is locally free and commutes with base change.

### 7.3 The base line bundle from pairwise zeros

Write $D_o=[o(S)]$, $H=o^*\mathcal O(o)$, and $t=c_1(H)$. Then $H$ is the relative tangent line along $o$, and $t=-o^*K$. On $\mathcal X\times_S\mathcal X$ we have
$$
 \mathcal O(\Delta)
 =\mathcal O(o)\boxtimes\mathcal O(o)
     \otimes\mathcal P(a_1,a_2)\otimes H^{-1}.
 \tag{7.2}
$$
Fiberwise this is the [diagonal formula](../../supplementary/Read-Rezayi-zero-modes/复核/成团限制与雅可比覆盖.md). At $(o,o)$ the left-hand side is the normal line $H$, the first two factors on the right give $H^2$, and $\mathcal P$ is trivialized. This accounts for the factor $H^{-1}$. Restricting (7.2) to the entire diagonal and using $\mathcal P(a,a)=a^*\Theta^{-2}$ gives
$$
 a^*\theta = D_o+(K-t)/2.
 \tag{7.3}
$$

Set $B=\mathcal L(-M(N-1)o)\otimes a^*\Theta^{-M}$ and $\Lambda=B\otimes\omega^{-1}$, and write
$$
 \beta=c_1(\Lambda)=\ell-\bar s K-MN D_o+Mt/2 .
 \tag{7.4}
$$
Multiply (7.2) over all pairs of particles and treat the exchange sign for odd $M$ as on a fixed surface. Denote by $\mathcal F_M(B)$ the symmetric kernel bundle cut out in the space of sections of $B^{\boxtimes N}\otimes T_N^*\Theta^M$. We obtain
$$
 \mathcal Z\simeq\mathcal F_M(B)\otimes H^{M\binom N2}.
 \tag{7.5}
$$
Every $\mathcal F_M$ here uses the same $B$. In particular, the magnetic line bundle for the comparison space $\mathcal F_0(B)$ is $B$, which generally differs from the original physical line bundle $\mathcal L$.

### 7.4 Symmetric sections and the center-of-mass contribution

Write $\mathrm{ch}_{\rm av}E=\operatorname{ch}(E)/\operatorname{rk}(E)$. The first contribution comes from the description of symmetric wave functions in terms of rank-two bundles. By the [calculation of determinants and conformal blocks in families of curves](../../supplementary/Read-Rezayi-zero-modes/复核/曲面族中的行列式与共形块.md),
$$
 \mathrm{ch}_{\rm av}\mathcal F_0(B)
 =\exp\!\left[
    \frac{k}{4}\pi_*\beta^2-\frac12\pi_*(\beta Z)
    -\frac c2\lambda-\sum_i\Delta_{m_i}\psi_i
 \right],\qquad
 \Delta_m=\frac{m(m+2)}{4(k+2)}.
 \tag{7.6}
$$
The Grothendieck–Riemann–Roch theorem for a family of curves gives $\lambda=c_1(\pi_*\omega)=\pi_*K^2/12$. More explicitly, the product of the Chern character of $\omega$ with the relative Todd class is $1+K/2+K^2/12+\cdots$, and $R^1\pi_*\omega=\mathcal O$.

The terms in (7.6) have two distinct origins. The first two come from collision polynomials, the determinant line, and evaluation at the marked points. The last two come from the [Chern character of the bundle of conformal blocks on the moduli space of smooth curves](https://arxiv.org/pdf/1311.3028#page=13). To match these contributions precisely, one must divide out the determinant of cohomology of the trivial rank-two bundle itself, as in [Theorem 6.9 of Belkale and Fakhruddin](https://arxiv.org/pdf/1509.06425#page=16). Omitting this step changes the coefficient of $\lambda$.

The second contribution comes from the center of mass. Let $b_c:S\to J$ be the class of the degree-zero line bundle
$$
 \Lambda^k(-2No-Z)
 \quad\text{with first Chern class}\qquad C=k\beta-2N D_o-Z.
$$
We use $Z$ for both the weighted divisor of marked points and its class. By the [calculation for relative center-of-mass bundles and invariants](../../supplementary/Read-Rezayi-zero-modes/复核/相对质心丛的扭转与取不变量.md),
$$
 \mathrm{ch}_{\rm av}\mathcal F_M(B)
   =\mathrm{ch}_{\rm av}\mathcal F_0(B)
          \exp\!\left(\frac{M}{2Q}\,b_c^*\theta\right).
 \tag{7.7}
$$
The idea is that in the two cases we multiply the same neutral space by center-of-mass functions of orders $kQ$ and $2k$, respectively. The coefficient in the exponent is therefore $1/(2k)-1/(kQ)$. Counting fiber by fiber is insufficient to prove (7.7). One must also show that nonidentity deck transformations contribute zero to every component of the Chern character.

#### A normalization identity

For any degree-zero line bundle with class $b_c$ and first Chern class $C$, we have
$$
 b_c^*\theta=-\tfrac12\pi_* C^2 .
 \tag{7.8}
$$
Adding a class from the base to $C$ leaves the right-hand side unchanged because $\pi_*C=0$. Thus it suffices to prove the identity for the universal Poincaré bundle $\mathcal P_X$ on $\mathcal X\times_S J$ normalized along $o$. Write $\gamma=c_1(\mathcal P_X)$. Pullback by the multiplication-by-two map scales both sides of the identity by four, since $\Theta$ is symmetric and normalized and the pullback doubles $\gamma$.

On a fixed curve, choose a symplectic basis and denote the degree-one classes on $J$ by $dx_j,dy_j$. Put $\alpha_j=a^*dx_j,\ \delta_j=a^*dy_j$. The definition of $\mathcal P$ in terms of addition gives
$$
 \gamma=-\sum_j(\alpha_j\wedge dy_j+dx_j\wedge\delta_j).
$$
Using $\int\alpha_j\wedge\delta_l=\delta_{jl}$ and the vanishing of the intersections between basis elements of the same type, we obtain $-\pi_*\gamma^2/2=\sum_j dx_j\wedge dy_j$, precisely the canonical principal polarization.

It remains to exclude additional terms from the base. In the Leray filtration for $J\to S$, a degree-two class that vanishes on every fiber has only two remaining graded pieces, which are subquotients of $H^1(S,R^1)$ and $H^2(S,R^0)$ on the base. The multiplication-by-two map acts on these pieces by multiplication by two and one, respectively. Thus a class that vanishes on the fibers and scales by four under pullback must also vanish in both graded pieces. This proves (7.8) over the whole family.

### 7.5 Eliminating the auxiliary section

Combine the factors in (7.5)–(7.8). After setting aside $-c\lambda/2-\sum_i\Delta_{m_i}\psi_i$, the remaining exponent is
$$
 E=M\binom N2t+\frac{k}{4}\pi_*\beta^2
       -\frac12\pi_*(\beta Z)-\frac M{4Q}\pi_* C^2.
$$
Set $U=k\beta-Z$, so that $C=U-2ND_o$. Completing the square gives
$$
 E=M\binom N2t+
 \frac{1}{2kQ}\pi_*(U+kMN D_o)^2
 -\frac{MN^2}{2}\pi_*D_o^2-\frac1{4k}\pi_*Z^2 .
$$

By (7.4),
$$
 U+kMN D_o=k(\ell-\bar sK)-Z+kMt/2,\qquad \pi_*D_o^2=t .
$$
The part independent of $t$ has fiber degree $QN$. Thus after multiplication by the prefactor and fiber integration, the cross term involving $t$ in the square gives $MNt/2$, which cancels $M\binom N2t-MN^2t/2$ exactly. This cancellation removes the auxiliary base point from the answer.

We are left with
$$
 E=\frac{k}{2Q}\pi_*(\ell-\bar sK-Z/k)^2
                       -\frac{1}{4k}\pi_* Z^2 .
$$
Since the marked sections are pairwise disjoint and their normal lines are the relative tangent lines, $\pi_* Z^2=-\sum_i m_i^2\psi_i$. Thus the weight at each marking changes from $\Delta_m$ to
$$
 \Delta_m-\frac{m^2}{4k}=\frac{m(k-m)}{2k(k+2)}=h_m .
$$
Restoring the geometric term gives (7.1). By Section 7.2, the identities obtained after the auxiliary base changes descend to the original parameter space. $\square$

### 7.6 Twist and position periods on a fixed surface

Fix the surface $X$ and again use $b\in J$ for the flat twist. Tensor $\mathcal L$ with $a^*P_b$, trivialized at a fixed base point. Let the pinning sites vary over the space of ordered distinct points. Their Abel sum $u$ now includes the labels as weights. Write
$$
 u=\sum_i m_i a(p_i),\qquad
 \vartheta_b=\sum_j db_{x,j}\wedge db_{y,j},\qquad
 \mu(b,u)=\sum_j(db_{x,j}\wedge du_{y,j}+du_{x,j}\wedge db_{y,j}).
$$
Let $\eta_i$ denote the point class in the $i$th position coordinate. Expanding the exponent of (7.1) gives

$$
 \boxed{\begin{aligned}
 \frac{c_1(\mathcal Z)}R
  ={}&-\frac{k}{Q}\vartheta_b+\frac1Q\mu(b,u)\\
     &-\sum_i\left[
         \frac{m_i(QN+A)}{kQ}
         +(2g-2)\left(\frac{m_i^2}{2kQ}+h_{m_i}\right)
                          \right]\eta_i .
 \end{aligned}}
 \tag{7.9}
$$
Indeed, $K$ comes entirely from the fixed surface, and $\ell-\bar sK$ is the sum of a class from the surface of fiber degree $(QN+A)/k$ and the class $\gamma$ of Section 7.4. The formula follows from $\pi_*\gamma^2=-2\vartheta_b$, $\pi_*(\gamma Z)=-\mu(b,u)$, and the self-intersections of the marked sections.

For $k=2,M=1$ and $2s$ distinct elementary sites, the twist terms in (7.9) reduce to $-\vartheta_b/2+\mu(b,u)/4$. Each site contributes a coefficient $-(N/2+(s+g-1)/4)$ in the last term. This recovers the [pair-residue formula for the three-electron model](#sec-5) where the hypotheses overlap. In that derivation the derivative constraints also determine the classes supported on the collision diagonals, which lie outside the domain of (7.9).

Choose fundamental cycles $A_j,B_j$ on each handle with intersection number $A_j\cdot B_j=+1$. We use the same [definitions of twists, probes, and currents](../../supplementary/Higher-genus-zero-modes/复核/任意把手的扭转与输运.md). Take the particle charge to be $-e$ with $e>0$, and denote Planck’s constant by $h_{\rm P}$. The initial state is the equal-weight mixture over the full kernel. The positive weights and the metrics defining the norms vary smoothly with the parameters and respect the gluing at the boundaries of the twist domain. Drive the system around a smooth closed path and average over the initial boundary twist for the probe cycle $C$. Hold the other undriven twists fixed at arbitrary values. In the adiabatic limit of the finite system we obtain

$$
 \boxed{\begin{aligned}
 \overline{G}_{CC'}&=\frac{k}{kM+2}\frac{e^2}{h_{\rm P}}(C\!\cdot\! C'),\\
 \overline{\mathcal Q}_C
     &=\frac{e}{kM+2}\sum_i m_i\, n_C(\gamma_i).
 \end{aligned}}
 \tag{7.10}
$$
In the first line, keep all pinning sites fixed and thread one flux quantum along $C'$. In the second, keep all twists fixed in each individual run and move the pinning sites along collision-free loops $\gamma_i$, each returning to its initial position. Here $n_C$ denotes the integer coefficient of $C$ in the homology class of a loop.

In detail, the twists and Jacobian coordinates satisfy $\theta_{A_j}=-2\pi b_{y,j}$ and $\theta_{B_j}=2\pi b_{x,j}$. We orient the parameter tori by the twist first and the path parameter second. Integrating (7.9) then gives the respective mean first Chern numbers $-k(C\cdot C')/Q$ and $\sum_i m_i n_C(\gamma_i)/Q$. By the [adiabatic formula (6)](../../supplementary/Higher-genus-zero-modes/复核/任意把手的扭转与输运.md), the mean pumped charge is this integral times $e$. For flux insertion, further division by the time integral of the electromotive force, $-h_{\rm P}/e$, gives (7.10). The dynamics used here include the curvature of the lowest Landau level itself. On the compact parameter torus, the bottom of the positive spectrum is bounded away from zero because the kernel has constant rank for the given finite system and the pinning sites remain distinct.

For $k=3,M=1$, these periods give $3e^2/(5h_{\rm P})$ for an oriented pair of cycles on each handle and $+e/5$ for one positive winding of an elementary quasihole. These averages do not fix the response of a single pure state at a particular twist or the static charge deficit in a disk.

<a name="sec-8"></a>

## 8. The central charge term on a family of genus-six curves

The two periods just computed are insensitive to the coefficient of $\pi_*K^2$ in the [family formula](#sec-7), because this class vanishes when the surface is fixed. To separate this term from the square involving magnetic flux and curvature, we keep $k=3,M=1$ and vary the complex structure over a compact base. Three choices of magnetic line bundle on the same family give three first Chern numbers. Their dependence on the flux isolates the value $c=9/5$ predicted by conformal field theory.

### 8.1 An Atiyah–Kodaira family

We use the classical [Atiyah–Kodaira surface construction described by Salter and Tshishiku, §2.1, p. 6](https://people.math.harvard.edu/~salter/research/AKmonodromy.pdf#page=6). Take a compact curve of genus two and a connected unramified double cover $Y$ of it. Then $g(Y)=3$, and the nontrivial deck transformation $\sigma$ has no fixed points. Let
$$
 f:S\to Y
$$
be the connected unramified cover determined by $\pi_1(Y)\to H_1(Y,\mathbb Z/2)$. Its degree is $D=2^6=64$, and $g(S)=129$.

On $S\times Y$, use $B$ for the branch divisor, the sum of the graphs of $f$ and $\sigma\circ f$. These graphs are disjoint, and $\mathcal O(B)$ has a square root. Indeed, in the mod-two Künneth decomposition the two components supported in a single factor are the reductions of $2$ and $2D$, respectively. The mixed terms come from the action of $f^*$ on first cohomology modulo two and all vanish by the choice of cover. Thus the divisor class is divisible by two. The Kummer exact sequence gives a square root. Alternatively, half the class is still an integral class of type $(1,1)$, and multiplication by two on $\operatorname{Pic}^0$ is surjective.

Use this square root to form the double cover branched along $B$,
$$
 \rho:\mathcal X\to S\times Y,\qquad \pi=\operatorname{pr}_S\circ\rho .
$$

On each fiber the cover branches at two distinct points and is locally given at each branch point by squaring a curve coordinate. Hence $\pi$ is smooth. By Riemann–Hurwitz, the fiber genus satisfies $2g-2=2(2\cdot3-2)+2=10$, so $g=6$. The two branch points used to construct the surface carry no quasihole pinning conditions.

Use $K_Y$ also for its pullback to the product. The normal bundles of the two graphs are $f^*T_Y$ and $(\sigma f)^*T_Y$, respectively. Thus
$$
 K_Y^2=0,\quad K_Y\cdot B=8D,\quad B^2=-8D .
$$
The ramification formula gives $K=c_1(\omega_{\mathcal X/S})=\rho^*(K_Y+B/2)$. It follows that
$$
 \boxed{\displaystyle \int_\mathcal X K^2
       =2(8D-2D)=768 .}
$$

### 8.2 First Chern numbers at three fluxes

Take $k=3,M=1$ with no quasiholes. For $a=10,11,12$, choose $\mathcal L_a=\omega_{\mathcal X/S}^a$. The flux is $L=10a$, so the electron number required for maximal density is
$$
 N=6a-9 .
$$
All three values of $N$ are multiples of three and satisfy the [finite-size conditions (6.2)](#sec-6). Since $d=2N/3$ is even, the three zero-mode bundles $\mathcal Z_a$ have the same rank. By the [degeneracy formula (6.3)](#sec-6),
$$
 R=\left(\frac52\right)^6
   2\big[(5+\sqrt5)^5+(5-\sqrt5)^5\big]=9\,765\,625 .
$$
In this calculation the two reciprocal squared sine factors $5\pm\sqrt5$ each occur twice.

Use the complex orientation and write $I_a=\int_S c_1(\mathcal Z_a)$. By the [formula for families of curves (7.1)](#sec-7),
$$
 \frac{I_a}{768 R}
 =\frac{3}{10}\left(a-\frac32\right)^2
             -\frac{9/5}{24}
 =\frac{3}{10}(a-1)(a-2).
$$

| $a$ | $N$ | $L$ | $I_a/R$ | $I_a$ |
|---:|---:|---:|---:|---:|
| 10 | 51 | 100 | $82\,944/5$ | $162\,000\,000\,000$ |
| 11 | 57 | 110 | $20\,736$ | $202\,500\,000\,000$ |
| 12 | 63 | 120 | $25\,344$ | $247\,500\,000\,000$ |

### 8.3 Separating the three coefficients

With the same convention for the magnetic line bundle, write $y_a=I_a/(768R)$. Given only that $y_a$ has the form $\nu(a-\bar s)^2/2-c/24$, the three values uniquely determine
$$
 \nu=y_{12}-2y_{11}+y_{10}=\frac35,\qquad
 \bar s=11-\frac{y_{12}-y_{10}}{2\nu}=\frac32,
 \qquad c=24\left[\frac{\nu}{2}(11-\bar s)^2-y_{11}\right]=\frac95 .
$$
The second difference fixes the filling fraction, and the centered first difference then determines $\bar s$. The constant term fixes $c$. This calculation separates the three coefficients in cohomology. The entries of the table all follow from the family formula, so they provide no independent verification of that formula. The coefficient extracted here belongs to the integrated response of the full kernel. The calculation makes no use of edge thermal conductance.

<a name="sec-9"></a>

## 9. Conclusions

Completeness of the microscopic states fixes the normalization of the geometric response. Under the hypotheses of the Read–Rezayi family formula, the mean Hall conductance for cycles of intersection number $+1$ is $k e^2/[(kM+2)h_{\rm P}]$, and the mean charge pumped by a single positive winding of an elementary quasihole is $+e/(kM+2)$. At $k=2,M=1$ the result agrees with the calculation by pair residues. Varying the surface distinguishes the central charge term, which drops out of both fixed-surface periods.

The hypotheses needed for these statements differ. Pair residues allow partial pinning on the Moore–Read torus and an extension through collisions under specified derivative conditions. The general Read–Rezayi family formula uses disjoint marked sections and the full particle-number bounds of the multiplication argument. A higher label at one site selects a particular fusion channel. The transport laws average over the whole kernel and the probe twist and use a gap on a compact parameter torus at fixed size. They leave open the uniformity of a pinning gap in the thermodynamic limit and do not determine the response of a pure state at fixed twist or the local Berry matrices.
