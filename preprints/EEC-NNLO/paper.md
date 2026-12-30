# Power corrections and logarithmic bounds for the small-angle energy–energy correlation in massless QCD

**Abstract.** We study the inclusive energy–energy correlation produced by an electromagnetic vector current in massless QCD. At next-to-next-to-leading order we determine the singular distributions at both angular endpoints and the first two power corrections to the collinear spectrum. With $z=(1-\cos\chi)/2$ and $L=\log z$, the second correction comprises 21 coefficients of $zL^j$ for $j=0,1,2$ in seven color structures. For five flavors it contributes $z(486.8171069151-98.1049768801L+4.2607507440L^2)$ to the Born-normalized coefficient of $(\alpha_s(Q)/(2\pi))^3$. We retain the angular exponents of the regulated cuts separately and use their Mellin poles to bound the logarithmic degree at every fixed power of $z$. At order $k$ the bound $k-1$ holds at full color through fifth order and at arbitrary order for leading color and specified high powers of the flavor number. The highest nonsinglet flavor power saturates it. At sixth order the direct full-color bound is seven. Its reduction to five requires additional factorization, finiteness and continuation assumptions. Our numerical C-parameter moment lies about 200 below the published value, a discrepancy that remains unexplained.

<a name="sec-1"></a>

## 1. Introduction

The energy–energy correlation (EEC) measures how the energy in an event is distributed between directions separated by an angle $\chi$. When the directions approach one another, a single collinear splitting can populate both detectors. The resulting singularity dominates the spectrum. At a small nonzero angle the measurement is also sensitive to the recoil of other particles and to the sharing of energy among several daughters. A leading-power factorization formula fixes the starting power of the angular expansion. The first regular terms and the number of logarithms multiplying them require further information about the cuts.

[Dixon et al.](https://arxiv.org/abs/1801.03219) obtained the angular distribution analytically at next-to-leading order. At the following order, [Del Duca et al.](https://arxiv.org/abs/1603.08927) computed the distribution numerically using the CoLoRFulNNLO subtraction method. Here we extract the coefficients of individual powers and logarithms in the small-angle expansion.

We use the angular variable $z=(1-\cos\chi)/2$ and expand the density per unit $dz$ in $a=\alpha_s(Q)/(2\pi)$. On the open interval the Born final state gives no events, so next-to-next-to-leading order (NNLO) corresponds to $a^3$. Its coefficient $C(z)$ starts at $z^{-1}$, followed by powers $z^0$ and $z^1$. We obtain the full polynomial in $L=\log z$ at each of these three powers for all seven independent color structures, including the electromagnetic singlet. In particular, the calculation of the $z^1$ term needs the finite parts of two double-real regions that drop out of its double logarithm.

The distinction between a pole and a finite part is especially useful at small angles. In $D=4+2b$ dimensions the real cuts at NNLO give factors $z^{n+mb}$ with $m=1,2,3$. Each factor produces an entire series in $bL$. A pole of order $j$ in its coefficient can therefore generate a finite $L^j$. The cancellations among cuts that render the cross section finite also relate these coefficients. They let us isolate the double logarithm from one real-radiation exponent and check the single logarithm in two different ways. The constant term still probes every exponent.

To locate these local coefficients within the full distribution, we first fix the endpoint subtractions and the moments constrained by conservation laws. Two convergent series then connect the calculation to the open angular interval. Their convergence and the accuracy of a numerical integration over many-particle phase space are separate issues. The event-shape weight $6z(1-z)$ vanishes at both endpoints and provides a useful test of the latter.

At higher orders the structure of the regulated exponents becomes a physical question in its own right. At fourth order one cut already contains a branch proportional to $z^{5b}$ beyond the four expected exponents. At fifth order an extra branch can contribute to the highest allowed logarithm even after the putative higher logarithm has canceled. We use the locations and multiplicities of angular Mellin poles to distinguish a cancellation of the whole branch from a reduction in the order of its dimensional pole. This distinction also determines which sixth-order statements need additional assumptions.

<a name="sec-2"></a>

## 2. The NNLO distribution and its angular limits

We consider $e^+e^-\to\mathrm{hadrons}$ via the electromagnetic vector current at center-of-mass energy $Q$. Each ordered pair carries weight $E_iE_j/Q^2$, including the self-correlations at $z=0$. We average over the overall orientation, divide by the Born cross section $\sigma_0$ and use the $\overline{\mathrm{MS}}$ coupling at $\mu=Q$. In conventional dimensional regularization $b=-\epsilon$ and $D=4+2b$. Write $y=1-z$. The distribution $C(z)=[a^3]\sigma_0^{-1}d\Sigma/dz$ on $[0,1]$ is

$$
 C(z)=V_0\delta(z)+V_1\delta(1-z)
 +\sum_{k=0}^2p_k[\ln^k z/z]_+
 +\sum_{k=0}^5q_k[\ln^k y/y]_++R(z).
$$

The two plus prescriptions subtract the test function at $0$ and $1$, respectively, over the full interval. Thus $R$ is an ordinary integrable function. Our color basis, in order, is $C_F^3,C_F^2C_A,C_FC_A^2,C_F^2 f,C_FC_A f,C_F f^2,S$, where $f=T_Fn_f$ and $S=(N_c^2-1)(N_c^2-4)(\sum e_q)^2/(N_c^2\sum e_q^2)$. The five-flavor example uses $N_c=3,n_f=5,T_F=1/2$ and the standard quark charges, giving $S=40/99$.

### 2.1 Contact terms and plus distributions

The forward contact term requires the finite matching constant of the quark jet. Moments of the single-inclusive spectrum and collinear matching eliminate the unknown term linear in $\epsilon$ in the two-loop hard function. The remaining three-loop input $X_c$ is the coefficient of $\epsilon$ in the sum of the three- and four-particle quark-jet cuts in color channel $c$. With $D_c$ denoting the part of the matching coefficient fixed before this step, $V_{0,c}=D_c-X_c/48$. In the convention $b=-\epsilon$ the linear coefficient of the cuts enters $X_c$ with a minus sign.

We evaluate this coefficient from 162,425 four-particle records and 624 one-loop three-particle families. The pole terms through the finite part can be checked against renormalization-group predictions. They do not fix $X_c$. The [independent splitting-amplitude calculation](source/eec_nnlo/derivations/v20k3ind.md) tests the three-particle contribution. The [endpoint matching formulas](source/eec_nnlo/derivations/v20closed.md) specify the factorization and total-rate inputs, and the [analytic table](source/eec_nnlo/results/v20closed.json) contains two contact terms and nine plus-distribution coefficients in each channel, or 77 entries including zeros. In ascending order of the logarithmic power, the five-flavor result is

$$
\begin{aligned}
 V_0&=-143.331683136757,&V_1&=-724.801477833672,\\
 p&=(358.920023,-129.716424,5.643611),\\
 q&=(-464.628959,-856.210584,-289.708481,-93.628120,-20.246914,-1.185185).
\end{aligned}
$$

Let $T$ be the third-order coefficient of the total rate in the same normalization. Energy and momentum conservation give $\int C=T$ and $\int zC=T/2$. Once both sets of singular terms are subtracted, these conditions imply $\int R=765.696148712630$ and $\int zR=203.888982692319$. They constrain the normalization of $R$ without determining its shape.

### 2.2 The first regular term at small angles

With $P(L)=\sum p_kL^k$, the [sum of the cuts](source/eec_nnlo/derivations/v20rjoin.md) gives the following expansion of the full open-interval coefficient.

$$
 \boxed{C(z)=\frac{P(L)}{z}+419.555577021604
     -114.050784828357L+5.025231646946L^2+O(z(1+L^2)).}
$$

The opposite endpoint matters even here. The ordinary function $Q(\ln y)/y$, with $Q(L)=\sum q_k L^k$, tends to $q_0$ at small $z$. Consequently the constant at order $z^0$ in $R$ is $c_{00}-q_0$, where $c_{00}$ is the constant displayed above. The power corrections throughout this paper refer to $C$.

The [individual cut contributions](source/eec_nnlo/results/v20rjoin.json) retain the three powers $z^{n+mb}$ until after integration. In the one-loop four-particle cut all 2,418 forward rays enter. In the five-particle tree cut the cluster of four particles contributes 1,841,364 shifted records at $n=0$. For $n=-1,0$ and seven colors, the [Laurent expansion](source/eec_nnlo/results/v20rjoin_check.json) contains 504 entries. The 42 physical coefficients remain after exact cancellation of the other 462 entries, which are poles or excess logarithms. Eliminating in turn the simple pole at $m=1$ or $m=3$ reproduces the single logarithm.

The [projection onto the middle exponent](source/eec_nnlo/derivations/v20rlog.md) also gives $4.26075074399634$ for the coefficient of $zL^2$. Below we combine it with the single logarithm and constant at this power. For $z^2L^2$ the integration of the first three color structures is only partial, so the calculation gives no complete seven-color result at that power.

### 2.3 The back-to-back limit

The logarithmic structure differs at the other end of the interval. After subtracting the singular term, the first two logarithms of the five-flavor spectrum are

$$
 \boxed{C(z)-\frac{Q(\ln y)}{y}
 =-\frac{1327}{270}\ln^5y-\frac{6173}{81}\ln^4y+O(1+|\ln y|^3).}
$$

In this limit some angular poles have multiplicity greater than one even at generic $b$. For a pole of slope $m$, the residual powers of $\ln y$ can be isolated by applying a polynomial in the logarithmic derivative with repeated roots at the unwanted slopes. The [combined solution](source/eec_nnlo/derivations/v20backsolve.md) uses both the fixed-angle poles in $b$ and explicit angular residues. Varying the auxiliary shifts changes 1,643 intermediate faces in the [double-real calculation](source/eec_nnlo/derivations/v20backrr.md) and 4,410 in the [real–virtual calculation](source/eec_nnlo/derivations/v20backrv.md). After regrouping into the original 281 and 251 denominator families, respectively, the two results agree family by family. The fixed-angle poles and a separate determination of the high-multiplicity roots reproduce the leading logarithm.

For the cubic logarithm the [verified components](source/eec_nnlo/results/v20backsolve.json) are $C_F^2 f,C_F f^2,S$. The other four require a pentagon integral in the family denoted by G11. A five-flavor candidate inferred from the hard region has [two unresolved discrepancies in overlap residues](source/eec_nnlo/derivations/v20backr1s_chi.md). We exclude it from the verified coefficients. The quadratic and linear logarithms and the constant also contain unevaluated integrals.

### 2.4 Convergent representations on the open interval

One construction sums the cuts at fixed angle. After a decomposition into 3,501,291 simplicial cones, before splitting the source derivatives, one factors the lowest monomial out of each positive denominator polynomial. On the unit cube the residual polynomial $\widetilde P$ has a positive constant term. The expansion in $1-\widetilde P(t)/\widetilde P(\mathbf 1)$ therefore has ratio bounded by a number strictly below one. Writing each monomial difference $1-t^r$ as a telescoping sum with factors $1-t_i$ gives nonnegative terms. Their integrals are beta functions. Shifting the first beta arguments to the convergence domain costs at most a polynomial in the expansion order on a small circle around $b=0$. The remaining geometric decay permits termwise extraction of the Laurent coefficients in the [absolutely convergent beta-function series](source/eec_nnlo/derivations/v20analytic.md).

A second construction uses the local coefficients $c_{n l}=[z^n\log^l z]C(z)$, with the color index suppressed. Define

$$
 d=8192,\quad w=\frac{\sqrt{(d-1)z}-\sqrt{1-z}}{\sqrt{(d-1)z}+\sqrt{1-z}},
 \qquad \phi(u)=\frac{(1+u)^2}{d+(4-2d)u+d u^2}.
$$

Here $z=\phi(w)$, and the branch of the logarithm is fixed by $\log\phi(0)=-\log d$. Set $P_{-1}^*=0$ and form the polynomials

$$
 P_K^*(w)=\sum_{j=0}^{K}w^j[u^j]\sum_{m=0}^{K}\phi(u)^m
            \sum_{l=0}^2 c_{m-1,l}\log^l\phi(u).
$$

The two truncations must advance together. For $0<z<1$ the resulting series is

$$
 C(z)=z^{-1}\sum_{K\ge0}\big(P_K^*(w)-P_{K-1}^*(w)\big).
$$

To see why the simultaneous truncation works, write an angular denominator as $K_0(1-z)+K_1z$, with nonnegative endpoint polynomials. Under the map its numerator becomes $(d-1)K_0(1-w)^2+K_1(1+w)^2$, with zeros on the unit circle. The [analytic continuation and residue estimates](source/eec_nnlo/derivations/v20rglobal.md) give holomorphy of $zC(z)$ in the open disk in $w$. A Cauchy estimate on a small circle bounds the error from omitting $m>K$, and one on a circle of radius greater than $|w|$ bounds the Taylor tail in $w$. With inner radius $1/4$ and a local expansion radius of $1/400$ the first error is bounded by a constant times $(K+1)(625/1152)^K$. The second decays geometrically on each compact subset. Adding the errors for successive orders proves absolute and uniform convergence there.

Each term involves finitely many local coefficients. Their constants have uniformly bounded transcendental weight, which alone does not identify a multiple-polylogarithm class for the sum. The [small-angle](source/eec_nnlo/derivations/v20rad_bound.md) and [back-to-back](source/eec_nnlo/derivations/v20backcoef.md) column estimates give conservative bounds at the respective endpoints. At $z=1/2$ the [explicit bound](source/eec_nnlo/results/v20rglobal_bounds.json) gives 67,812 as a sufficient order for absolute error $10^{-32}$ per color-stripped coefficient. Tables of this length are unavailable for all seven channels. Only $C_F f^2$ has a long exact table suitable for efficient evaluation over the whole interval. Switching between its [two order-320 endpoint expansions](source/eec_nnlo/derivations/v20backff.md) at the midpoint yields absolute truncation error below $3.1\times10^{-84}$ throughout the open interval, exclusive of roundoff.

### 2.5 A numerical test with the C-parameter

The [nine angular values](source/eec_nnlo/results/v20nine.csv) come from a separate integration of the matched contributions $H_3+H_4+H_5$. Here each multiplicity includes integrated subtraction terms. Adding these contributions to the unmodified double-virtual, ultraviolet, real–virtual and double-real cuts would double count terms. The values give the scale of the spectrum, with channel-dependent uncertainties detailed in the [numerical analysis](source/eec_nnlo/derivations/v20nine.md).

| z | 0.01 | 0.05 | 0.10 | 0.25 | 0.50 | 0.75 | 0.90 | 0.95 | 0.99 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Five-flavor C | 111859 | 16505 | 8410 | 2995 | 2018 | 2936 | 7416 | 13795 | −21807 |

For the [direct C-parameter moment](source/eec_nnlo/derivations/v20cmjoin.md) the three multiplicities contribute approximately $231.75$, $-9028.33$ and $12121.24$. The cancellation gives $6\int z(1-z)C(z)\,dz\simeq3324.66$, or 3324.73 with the singlet omitted. [Integrating an interpolant through the nine values](source/eec_nnlo/derivations/v20cmnine.md) gives 3389.85. The two procedures share physical kernels. Varying the four-particle grid gives 3306.60–3345.17 in the direct calculation, and the sampling standard error for the first three five-particle color structures is about 21.06. These are partial diagnostics. [Kardos et al., Table 1](https://arxiv.org/pdf/2009.00281#page=9) report 3525(3). The discrepancy of about 200 remains unexplained. No parameters have been adjusted to this external result.

The [subtraction analysis](source/eec_nnlo/report_v19.md) identifies overlapping contributions in the individual cuts. The [coverage and integration records](source/eec_nnlo/STATUS_v20.md) distinguish completed integrals from candidates, and the [regression test](source/eec_nnlo/tests/v20_release.py) reconstructs the endpoint and moment checks from the stored tables. The extraction of the next angular power uses the regulated cuts directly and is independent of the nine-point interpolation.

<a name="sec-3"></a>

## 3. The second power correction in seven color structures

For each color channel $c$, write the small-angle expansion as

$$
 C_c(z)=z^{-1}P_{-1,c}(L)+P_{0,c}(L)+zP_{1,c}(L)+\cdots.
$$

The [singular distribution](source/eec_nnlo/derivations/v20closed.md) fixes $P_{-1,c}$, and the [first power correction](source/eec_nnlo/derivations/v20rjoin.md) fixes $P_{0,c}$. To determine $P_{1,c}=c_{10}+c_{11}L+c_{12}L^2$, we suppress the index $c$ on the three scalar coefficients. The entries below are rounded from the [exact expressions for all 21 coefficients](source/eec_nnlo/results/v22rjoin.json). The last row includes the color factors, which for five flavors are $64/27,16/3,12,40/9,10,25/3,40/99$ in the indicated order.

| Color-stripped component | $c_{10}$ | $c_{11}$ | $c_{12}$ |
|---|---:|---:|---:|
| $C_F^3$ | −8.4349819124 | 2.4544420074 | 1.7636947498 |
| $C_F^2 C_A$ | 28.6876968764 | 1.4762556336 | −4.0113660222 |
| $C_F C_A^2$ | 95.2760833549 | −23.7679357432 | 2.8360252218 |
| $C_F^2 T_F n_f$ | −14.7807116817 | 0.4998201978 | 1.0476189860 |
| $C_F C_A T_F n_f$ | −86.4926916311 | 21.1688608348 | −2.0533743804 |
| $C_F(T_F n_f)^2$ | 16.9348712667 | −4.8613177496 | 0.3977952211 |
| $S$ | −0.0194810842 | 0.0492570688 | 0.0111119317 |
| Five-flavor electromagnetic current | 486.8171069151 | −98.1049768801 | 4.2607507440 |

### 3.1 Angular exponents before the four-dimensional limit

We keep $b$ generic during integration. After extracting $z^1$ we obtain the following coefficient in the regulated spectrum.

$$
 V_c(b,L)+\sum_{m=1}^3 e^{mbL}\bigl[R^{\mathrm{RV}}_{m,c}(b)+R^{\mathrm{RR}}_{m,c}(b)\bigr].
$$

Here $V_c$ contains the three-particle double-virtual term (VV) with coupling renormalization and the four-particle ultraviolet counterterm (UV). RV and RR denote the bare one-loop four-particle and tree-level five-particle cuts. The exponent $m$ labels the slope of the angular Mellin pole as $b$ varies. In RR the three slopes correspond to the hard region, a cluster of three particles and a cluster of four particles.

The count of three exponentials also requires simplicity of the poles. In positive parameters each ray of a common normal fan specifies a simultaneous scaling of the parameters. A Taylor subtraction along the corresponding axis produces a Mellin denominator. Two axes of equal slope in the same sector can give a multiple pole. For RR there are 39 such pairs before subdivision, all with slope two. The smallest face containing each such pair also contains a ray of slope one. Choosing the latter first in a pulling triangulation separates the two equal slopes. The analogous subdivision in RV separates 73 pairs, and parity removes putative half-integer powers. Thus in a given sector each slope occurs at most once. Adding the residues of different sectors at the same position preserves simplicity.

Write $D_L=\partial_L$ at fixed angular power. The three simple branches are annihilated by $(D_L-b)(D_L-2b)(D_L-3b)$. The UV term has only the first two branches. For VV the iterated integrals can be written in the variable $u=\sqrt{z}/(1+\sqrt{1-z})$. Acting on this expansion, $D_L$ removes a trailing zero letter and multiplies by $1/2$, with zero result for words that have no trailing zero. This follows from the integral recursion and $\log(2u)=L/2+\log(1+u^2)$. Applying the same operator to the 3,454 terms with their unexpanded rational prefactors gives 57 zero polynomials through order $b^0$. The negative Laurent coefficients of the complete spectrum vanish, so its finite part is annihilated by $D_L^3$. This bounds the logarithmic degree at every integer power. The coefficients themselves require the cut integrals.

### 3.2 Integration of the two outer branches

The [assembly](source/eec_nnlo/src/v22rjoin.py) uses the Laurent coefficients from $b^{-7}$ through $b^0$ and the [finite parts of the three RV branches and the middle RR branch](source/eec_nnlo/src/v21rjoin.py). The two outer RR branches require different integrations. In the [hard region](source/eec_nnlo/derivations/v22r1.md) the traces are grouped by their denominator sets and the multi-index of derivatives with respect to the sources. We sum 630 groups. Terms with identical logarithmic differential equations, endpoint bases and remaining integration order can be combined by adding their rational coefficient matrices before integration by parts. Endpoint partitions are required to cover each integration range without gaps or overlaps. A separate projection of the angular weight on a circle $|b|=1/32$ agrees for 35 coefficients to within $3.33\times10^{-79}$, using the same radial integrals.

For the [four-particle cluster](source/eec_nnlo/derivations/v22r3.md) we sum 11,694,826 source records. In the two mixed three-mass families, integration by parts reduces the numerator to lower topologies and exceptional master integrals. The residues of the auxiliary $1/\rho$ poles cancel between the two regulated sets of daughter integrals. After summing the four angular contributions, the final integration has only the letters $0,1$. Splitting the path at $1/2$ and reflecting the upper half gives a second evaluation by convergent power series. The 32 difference intervals contain zero and have absolute bounds below $10^{-93}$. This checks the endpoint constants and the gamma-function expansion with the reduced integrands held fixed. The tabulated cluster normalization must be divided by 16 before the cut enters the spectrum.

### 3.3 Pole identities and finite coefficients

Expanding the exponentials, the coefficient of $b^kL^j$ for $k\le0$ is

$$
 [b^kL^j]V_c+
 \frac{1}{j!}\sum_{m=1}^3m^j[b^{k-j}]
 (R^{\mathrm{RV}}_{m,c}+R^{\mathrm{RR}}_{m,c}).
$$

Let $V_{p,j}=[b^pL^j]V_c$ and $B_{m,p}=[b^p](R^{\mathrm{RV}}_{m,c}+R^{\mathrm{RR}}_{m,c})$. The relation $V_{-1,0}+\sum_m B_{m,-1}=0$ allows either outer simple pole to be eliminated. In the first case $c_{11}=V_{0,1}-V_{-1,0}+B_{2,-1}+2B_{3,-1}$. In the second case $c_{11}=V_{0,1}-3V_{-1,0}-2B_{1,-1}-B_{2,-1}$. Both expressions agree exactly with the direct expansion.

The operator $(D_L-b)(D_L-3b)$ removes both outer exponents. Its finite part gives $c_{12}=V_{0,2}-2V_{-1,1}+\tfrac32V_{-2,0}-\tfrac12B_{2,-2}$. The constant is $c_{10}=V_{0,0}+\sum_m B_{m,0}$. Thus the middle branch suffices for the real-radiation part of the double logarithm, whereas every finite part contributes to the constant.

For each color the 28 pole coefficients with $k=-7,\ldots,-1$ and $0\le j\le k+7$ and the five finite coefficients with $3\le j\le7$ vanish symbolically. The double logarithms agree in all channels with the middle-branch calculation, and the entire $C_F f^2$ row agrees with the expansion of the known angular function. The outer branches supply six entries that were not fixed by the partial cut sums. These are the constants for $C_F^3,C_F^2C_A,C_FC_A^2,S$ and the single logarithms for $C_F^2C_A,C_FC_A^2$. The sum of all cuts reproduces the other 15 coefficients. The exact table records the cut contributions and input hashes. These comparisons can reveal omissions and misaligned terms, but leave errors common to the inputs undetected.

For the five-flavor electromagnetic current the exact second power correction is specified by

$$
\begin{aligned}
c_{10}={}&\frac{1237946555895523781191}{4990538044800000}
-\frac{3492343246901}{75442752}\pi^2
-\frac{2413620625939}{748440}\zeta_3\\
&+\frac{5040180415}{64152}\pi^4
+\frac{34454093}{891}\pi^2\zeta_3-\frac{1153152485}{297}\zeta_5,\\
c_{11}={}&-\frac{8653219950940531}{99018612000}
+\frac{7179411737}{22453200}\pi^2
-\frac{5273685539}{4455}\zeta_3+\frac{41356072}{2673}\pi^4,\\
c_{12}={}&\frac{2255221332031}{16329600}
+\frac{1280677}{9720}\pi^2-\frac{34443073}{297}\zeta_3.
\end{aligned}
$$

Individual terms in $c_{12}$ reach order $10^5$, although their sum is about $4.26$. Numerical evaluation therefore requires sufficient precision before summing within each coefficient. The $z^1$ term alone gives no error estimate for a finite-angle truncation. Its derivation does, however, isolate the two properties of the angular exponents that are decisive beyond NNLO, namely their distinct positions and their multiplicities.

<a name="sec-4"></a>

## 4. Logarithms at fixed angular power beyond NNLO

To allow the perturbative order to vary we now write the full normalized density as $F$, with $[a^3]F=C$. Our variables are

$$
 a=\frac{\alpha_s(Q)}{2\pi},\qquad z=\frac{1-\cos\chi}{2},
 \qquad L=\log z,\qquad
 F=\frac1{\sigma_0}\frac{d\Sigma}{dz}.
$$

For $0<z<1$ and each fixed integer $n\ge-1$, let $P_{k,n}(L)=[a^kz^n]F$ and $c_{k,n,j}=[L^j]P_{k,n}$. The indices on $P_{k,n}$ now denote the perturbative order and angular power. At $k=3$ its color components are the polynomials $P_{n,c}$ above. We ask whether $\deg_L P_{k,n}\le k-1$ as $z\downarrow0$, with no assumption of convergence at finite angles. Contact terms, the back-to-back limit, masses and restrictions on jets are excluded.

The starting power follows from the [leading-power factorization of Dixon, Moult and Zhu](https://arxiv.org/pdf/1905.01310#page=3). Higher twists in conformal theories enter the analysis of [Korchemsky, Eqs. (3.29)–(3.31)](https://arxiv.org/pdf/1905.01444#page=19). [Chen, following Eq. (3.2)](https://arxiv.org/pdf/2311.00350#page=8), explicitly sets higher twists aside. The extension to every angular power in massless QCD requires a separate argument. We use the covariant cutting rules, dimensional regularization with scaleless integrals set to zero, the usual renormalization of the conserved-current cross section and infrared finiteness of the inclusive spectrum at open angles.

### 4.1 Range of the degree bound

Separate the charge factors $Q_0=1$ for the nonsinglet and $Q_1=(\sum e_q)^2/\sum e_q^2$ for the vector singlet. At fixed charge index $\sigma=0,1$ and remaining power $r$ of $n_f$, the color powers are $N_c^{k-r-\sigma-2j}$. Leading color means $j=0$ at fixed $\sigma,r$. In this color expansion $j$ labels the suppression in $N_c$, independently of the logarithmic index. The results below apply separately at each $n$.

| Order and scope | Result | Supporting derivations |
|---|---|---|
| $k=4$, N³LO, full color | $\deg_L\le3$ | [Fourth-order statement](source/eec_n3lo_logs/derivations/01_statement.md) · [Cancellation among seven cuts](source/eec_n3lo_logs/derivations/06_cuts.md) |
| $k=5$, N⁴LO, full color | $\deg_L\le4$ | [Fifth-order proof](source/eec_n3lo_logs/derivations/38_fifth_order.md) · [Soft endpoint](source/eec_n3lo_logs/derivations/43_soft_poles.md) · [Hard endpoint](source/eec_n3lo_logs/derivations/45_hard_power.md) |
| $k=6$, N⁵LO, full color, standard weights | $\deg_L\le7$ | [Sixth-order proof, §132.1](source/eec_n3lo_logs/derivations/132_sixth_result.md) · [Ten angular pole positions](source/eec_n3lo_logs/derivations/99_six_simple.md) |
| $k=6$, additionally assuming infrared finiteness of local energy measurements and double-inclusive fragmentation factorization | $\deg_L\le6$ | [§54.1](source/eec_n3lo_logs/derivations/54_window.md) · [§58.1](source/eec_n3lo_logs/derivations/58_projection.md) · [§132.2–3](source/eec_n3lo_logs/derivations/132_sixth_result.md) |
| $k=6$, further requiring the continuation of the cuts on the noncompact frequency half-line to agree with the piecewise calculation | $\deg_L\le5$, **conditional** | [§118.12](source/eec_n3lo_logs/derivations/118_m11_routes.md) · [§132.4](source/eec_n3lo_logs/derivations/132_sixth_result.md) |
| Arbitrary $k$, leading color at fixed charge structure and fixed power of the number of flavors | $\deg_L\le k-1$ | [Proof for planar diagrams](source/eec_n3lo_logs/derivations/95_leading_all.md) |
| Arbitrary $k$, all color powers, nonsinglet $r\ge k-3$ and vector singlet $r\ge k-4$ | $\deg_L\le k-1$ | [Flavor skeletons and restoration of bubble insertions](source/eec_n3lo_logs/derivations/100_third_flavour.md) |
| Arbitrary $k$, nonsinglet term $C_F(T_Fn_f)^{k-1}$ of highest degree in the number of flavors | $\deg_L=k-1$, with all lower logarithms and the constant term computable | [Nonvanishing](source/eec_n3lo_logs/derivations/07_highest_flavour.md) · [Coefficient code](source/eec_n3lo_logs/derivations/71_coefficients.md) |
| Arbitrary $k$, full color | The conjecture remains open | [Operator conditions](source/eec_n3lo_logs/derivations/09_general.md) · [Limitations of the high-spin sum](source/eec_n3lo_logs/derivations/104_inversion.md) |

At fourth and fifth orders the upper bound is attained for every $n$ as a formal polynomial in color and flavor. At specified $N_c,n_f$ the different terms can still cancel. Combining the two all-order bounds confines any excess logarithm to $j\ge1$ and $1+\sigma+r\le k-3$. At sixth order this leaves only subleading or lower powers of color with $r\le2$ in the nonsinglet or $r\le1$ in the singlet. The degree bounds do not supply the full angular distributions at orders four to six.

### 4.2 From Mellin poles to logarithms

Use the local angular Mellin transform with measure $z^{-s}d\log z$. For generic $b$ a simple pole at $s=n+mb$ gives $z^n e^{mbL}$. Higher Taylor orders in a sector shift the integer intercept, leaving the slope test unchanged. If at fixed $n$ all poles are simple and their slopes lie in $1,\ldots,k$, the sum $G(b,L)$ after removing $z^n$ satisfies

$$
 \prod_{m=1}^k(\partial_L-mb)\,G=0 .
$$

Infrared finiteness applies to the sum over cuts. To use it at fixed $n$, perform the Taylor subtractions with a positive gap in angular power between the retained terms and the remainder. This gap persists on a sufficiently small circle around $b=0$. A Cauchy integral there extracts each Laurent coefficient with the same asymptotic control. Every negative Laurent coefficient of the full open-interval spectrum is zero, hence so is every power and logarithm in its expansion. Taking the finite term in the differential equation gives $\partial_L^k G(0,L)=0$.

More generally, for distinct simple slopes let $A_m$ be their combined coefficients. Finiteness imposes $\sum_m m^i[b^{-p}]A_m=0$ for $0\le i<p$. Thus $m^p$ in the formula for $p![L^p]G(0,L)$ can be replaced by any monic polynomial of degree $p$. Choosing roots at the known slopes isolates the residues that could violate the bound. A multiple angular pole would also generate explicit powers of $L$ at generic $b$, invalidating the simple-exponential argument.

### 4.3 Fourth order and the sum over seven cuts

The [fourth-order enumeration](source/eec_n3lo_logs/derivations/01_statement.md) gives 107,740 forward rays from 33,808 denominator supports. A subdivision separates 6,389 equal-slope pairs. The 267 rays of slope five belong to 135 groups of labeled Y-shaped soft diagrams. A fifth simple branch would allow degree four. Its coefficient has to be tested in the sum over cuts.

Fix the vertex on the measured arm to one side of the cut. The central soft vertex and the attachments to the two unmeasured hard arms then have eight side assignments, seven with nonempty cuts. For an inclusive measurement all seven share the same hard weight and tensor numerator. Mellin integration of the soft momenta reduces the seven terms to three types of kernel, with zero, one or two real soft lines. After a common Mellin factor is removed, the three kernels reduce to $V=\sin(\pi b)$, $B_j=\sin(\pi j)$ and $R_j=\sin\pi(j-b)$, where $j$ is the corresponding combination of Mellin indices. With $\omega=e^{-i\pi b}$ the two combinations of cut phases obey $\omega B_j-R_j=V e^{-i\pi j}$ and $R_j-\omega^{-1}B_j=-V e^{i\pi j}$. The uncut contribution and the three paired contributions then sum to a common factor times $1-1-1+1$. Tensor numerators shift the Mellin indices by integers and change the phases by the corresponding signs. The cancellation therefore holds at generic dimension for every Taylor coefficient of the soft integral. It removes the full fifth branch before taking the finite part.

For example, in the normalization of the [supplementary cut calculation](source/eec_n3lo_logs/evidence/EEC-cut-checks.zip), the coefficient of $z^{5b}$ in the single cut $T_0$ starts with $4/(45b^5)-19/(15b^4)$. Taking its finite part alone would produce $L^5$ and $L^4$. The [identification of the seven cuts](source/eec_n3lo_logs/derivations/04_routes.md) and the [independent geometric and Laurent check](source/eec_n3lo_logs/results/side_join.json) give exact cancellation from $b^{-5}$ through $b^0$. Of the seven [regenerated outputs](source/eec_n3lo_logs/results/side_replay.json), six agree byte for byte and one differs only in line endings. This example includes physical spin and color numerators. Coverage of all fourth-order contributions follows from the supports, the grouping of rays and the common soft integral.

### 4.4 Fifth order and the surviving extra branch

Deform each measured energy weight to $x_i^{1+\zeta_i}$, where $x_i=2E_i/Q$. A pole that moves with a $\zeta_i$ can then be distinguished from poles at fixed locations. The [removal of the energy cutoff](source/eec_n3lo_logs/derivations/24b_cutoff.md) constrains the latter after summing the cuts of a labeled forward graph. The [fifth-order classification](source/eec_n3lo_logs/derivations/38_fifth_order.md) leaves one additional simple position $n+8b+\zeta$ for equal deformations $\zeta_i=\zeta$. At physical weights the six slopes are $1,\ldots,5,8$. The moment identities give

$$
 c_{5,n,5}=21[b^{-5}]A_8,\qquad
 c_{5,n,4}=[b^{-4}](A_5+35 A_8).
$$

The two measurement orientations supply the phase factor $1-e^{i\pi(\zeta+2b)}$. With the physical numerator the soft integral at fixed parent time has only the possible simple denominators $\zeta+4b$ and $\zeta+5b$. The phase removes one power of $1/b$ at $\zeta=0$. The parent-time integration, the transverse collinear moment and the recoil fraction can each contribute at most one more pole. Power counting excludes the other hard endpoints, giving $A_8=O(b^{-4})$. Hence the fifth logarithm vanishes. The quartic logarithm can still receive a contribution from $A_8$. This direct argument uses neither an arbitrary-twist light-ray expansion nor the additional fragmentation and local-measurement assumptions needed in the sixth-order projection.

### 4.5 Sixth order and the remaining continuation condition

There are ten simple positions after combining coincident contributions, with slopes $1,\ldots,6,8,9,10,11$. The Vandermonde equations first give degree at most nine. Set $a_{m,p}=[b^{-p}]A_m$. Choosing the roots of the moment polynomial gives $c_{6,n,9}=-a_{8,9}/12$ and $c_{6,n,8}=3a_{8,8}/4+a_{9,8}$. The standard-weight estimates $A_8=O(b^{-6})$ and $A_9=O(b^{-7})$ remove both terms. The resulting direct bound is seven.

To go further we assume infrared finiteness for the collinear-safe local energy measurements and their required logarithmic moments. We also assume double-inclusive fragmentation factorization for separated particles of nonzero energy, including the prescribed endpoint extension. The first input controls poles independent of the angular Mellin variable. The second permits the collinear subtractions on each measured leg. With these inputs one can separate the contributions in which just one measured leg becomes soft. For each choice $i$ of this leg, the four moving positions must be evaluated on the same path $\zeta_i=-2b,\ \zeta_{\bar i}=0$.

Write $Y_{i,m}$ for the tagged residue after projection by $\prod_{j=1}^6(s-n-jb)$ and the required fragmentation subtraction. The subtraction vanishes on this path. At $m=8$ the shifted position is a root of the projection. At $m=9$ the two orientations cancel. The remaining estimates give $T_i=Y_{i,10}=O(b)$. With $V_i=Y_{i,11}$ the numerator over the four common factors $x-mb$ is $(x-8b)(x-9b)[(T_i+V_i)x-b(11T_i+10V_i)]$, where $x=s-n-\zeta_i$. Holomorphy of the cubic coefficient $T_i+V_i$ keeps $V_i$ bounded. At $b=0$ only the cubic term survives. In the sum over both tags, the quadratic and cubic coefficients are $7!c_{6,n,7}$ and $6!c_{6,n,6}$, respectively. This eliminates the seventh logarithm and gives

$$
 [a^6 z^n L^6]F
    =28\sum_{i=1}^{2}[b^{-6}]
       \left.A_{i,11}\right|_{\zeta_i=-2b,\,\zeta_{\bar i}=0}.
$$

Here $A_{i,11}$ is the single-tag coefficient on the specified path. Its projected position is $n+9b$, so the projection contributes $20160b^6$ and division by $6!$ gives 28. The unshifted coefficient $A_{11}$ includes other contributions and cannot be substituted into this formula.

In the piecewise frequency integrals the possible sixth-order poles cancel group by group. Agreement with the original cuts on compactly supported tests does not control the ends of the positive frequency half-line. Let $\Delta_i$ be the original continuation minus the piecewise expression for the same tagged residue. The additional [matching condition](source/eec_n3lo_logs/derivations/132_sixth_result.md) needed here is precisely that $28\sum_i[b^{-6}]\Delta_i$ vanish on the specified paths, including endpoint contacts and residues from displaced contours. Under this condition the bound is five. The direct bound alone establishes neither a nonzero sixth nor a nonzero seventh logarithm.

### 4.6 Color and flavor sectors at arbitrary order

At leading color the ribbon-graph counting forces a planar embedding of the full forward graph. Cutting the sphere gives two disks with the same cyclic order on their boundaries. This ordering constrains the dominant monomials in the spanning-forest representation of the angular denominators. An extremal scaling can only have orders zero or one for the physical lengths and spectator fractions after the angular scale is normalized to one. The count of real legs and loop ranks confines the slope to $1,\ldots,k$. For two equal slopes on one face, the componentwise minimum of their scalings yields a smaller slope in that face. Subdividing in increasing order of slope separates the pair. Angle-independent coupling counterterms at leading color inherit this property from lower orders, giving the degree bound.

For the highest powers of the flavor number, a different reduction works at every color power. Contract the two-point quark bubbles without current insertions and restore each cut bubble as two distinct real legs. Either or both of these legs can be measured. At $1+\sigma+r=k-2$ the nonplanar possibilities reduce to 77 rooted cores, with reduced order at most nine and at most eight real legs. For 1,563 representative cuts and 36,044 measured pairs, a prospective moving pole must have identical responses to the independent edge powers, energy deformations and dimension in two parametrizations. No candidate satisfies both sets of conditions. Reinstating the uncut bubbles shifts independent propagator powers and multiplies the result by angle-independent meromorphic factors. It cannot create a new moving pole. The fixed-position argument applies to the sum over cuts of the original graph. Lower-order counterterms respect the same flavor inequality.

### 4.7 Saturation by a chain of quark bubbles

At the highest nonsinglet flavor power, $C_F f^{k-1}$, counting strong vertices forces every extra quark loop onto a single gluon line. Set $h=k-1$ for the number of bubbles. Summing their cut positions gives the $h$th derivative at $\nu=0$ of a virtuality moment with spectral factor $e^{-5\nu/3}\sin(\pi\nu)/\pi$, multiplied by $(2/3)^h$. In this moment the two daughters of a cut bubble are resolved individually. Besides terms analytic after multiplication by $z$, the angular dependence involves $z^\nu$ and $\nu z^\nu L$. The factor $\nu$ compensates for the explicit logarithm, so $h$ derivatives produce degree at most $h$.

For $h\ge1$ the leading coefficient is $(2/3)^{h-1}(P_n+hS_n)$. Here $P_n$ and $S_n$ denote the single-log coefficients at order $a^2 C_F f$ for a primary–secondary pair and a secondary–secondary pair, respectively. The notation $S_n$ is local to this bubble calculation and is distinct from the singlet weight $S$. The sum $P_n+S_n$ follows from the NLO spectrum of Dixon et al. after conversion to a density per unit $dz$. Resolving the secondary pair in the virtuality moment determines $S_n$ separately. The [nonvanishing argument](source/eec_n3lo_logs/derivations/07_highest_flavour.md) gives $P_{-1}=1/2$ and $S_{-1}=-7/120$. For $0\le n\le4$ an uncanceled rational multiple of $\zeta_2$ remains. For $n\ge5$ a zero would force the reduced denominator of the harmonic number $H_n$ to divide an explicit nonzero polynomial in $n$. Exact divisibility checks up to $n=2047$ leave only $n=5,\ldots,10$, all requiring nonintegral $h$. For $n\ge2048$ let $N=2\lfloor n/2\rfloor$. Each prime $N/2<p\le N$ divides the reduced denominator of $H_n$, and the product of these primes exceeds the polynomial bound. At $h=0$ the tree coefficients are positive. This proves saturation at each angular power.

At fourth order the first three such coefficients are

$$
 [a^4 C_F f^3 L^3]F=
 \frac{13}{90z}
 +\left(\frac{85847}{14175}-\frac{16\pi^2}{27}\right)
 +z\left(-\frac{440999}{4725}+\frac{256\pi^2}{27}\right)+O(z^2).
$$

The $z^0$ and $z^1$ terms give predictions beyond leading power. Substitution of the [third-order coefficients](source/eec_n3lo_logs/evidence/v20ffcol.json) checks the normalization. The [analytic expressions and 50-digit values](source/eec_n3lo_logs/results/coefficients.json) include the lower logarithms and constants. For example, `python -B src/coefficients.py --k 6 --n 0 --digits 50` returns the six coefficients from the constant through $L^5$ for $a^6 C_F f^5 z^0$, with the color factor stripped off.

The [derivations](source/eec_n3lo_logs/INDEX.md) distinguish the analysis of a single fifth-order forward graph in §§13–17 from the coverage of the complete fifth order in §§29–35. The [computational checks](source/eec_n3lo_logs/REPRODUCE.md) test stored tables, local ranks and the enumeration of diagrams. The matching between cuts, extensions of distributions and covariant sums over states rely on the analytic arguments. These computer-assisted derivations have yet to undergo independent peer review.

<a name="sec-5"></a>

## 5. Conclusions

The singular distribution and the first two small-angle power corrections fix the NNLO spectrum through $z^1$ in all seven color structures. The constant at this power uses all three real-radiation exponents. Its double logarithm can be isolated from the middle exponent, and its single logarithm tests the simple-pole sum rule. At finite angles only the highest flavor power currently has sufficiently long tables for efficient, uniformly controlled truncation. The C-parameter discrepancy remains unresolved.

The same distinction between angular and dimensional poles explains the scope of the higher-order bounds. At fourth order the sum over cuts removes an extra angular branch. At fifth order a weaker reduction of its dimensional pole is sufficient. The resulting $k-1$ bound also holds at arbitrary order for leading color and for the stated high powers of $n_f$. The highest nonsinglet flavor power prevents any reduction of this bound for the formal color polynomial. For general color at sixth order, the direct degree bound is seven, and the reduction to five remains conditional. A uniform $k-1$ theorem at arbitrary order and full color remains open.
