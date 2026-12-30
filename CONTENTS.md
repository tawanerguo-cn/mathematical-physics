# Mathematical physics manuscripts

[Home](README.md) · [Overview (PDF)](overview.pdf) · [中文版](CONTENTS.zh-CN.md)

**68 manuscripts in 22 families.** Each entry states the problem and the scope of the results. Family titles link to supporting material. Manuscript titles open the PDF.

| Research area | Families | Manuscripts |
| :--- | :--- | ---: |
| [Spin chains and entanglement](#spin-chains) | 001–005 | 9 |
| [Flat bands, magnetism and superconductivity](#electrons) | 006–009 | 34 |
| [The fractional quantum Hall effect](#quantum-hall) | 010–021 | 22 |
| [Perturbative quantum chromodynamics](#qcd) | 022 | 3 |

<a name="spin-chains"></a>

## Spin chains and entanglement

<a name="family-001"></a>

### [001. Gaps and low-lying excitations of the deformed Fredkin chain](preprints/001-Fredkin-chain/)

For a Fredkin chain of length $`2n`$ with boundary penalties and fixed deformation $`t>1`$, the gap has the same asymptotic form for one color and for several colors. The half-chain entropy is bounded in the first case and extensive in the second. The lowest excitations contain two unmatched steps of the same orientation. The loss of area when a matched pair crosses these steps sets the scale of the gap.

- 001.01  **[The spectral gap of the deformed Fredkin chain in the high-area phase](preprints/001-Fredkin-chain/en/01.pdf)**<br>
  [PDF](preprints/001-Fredkin-chain/en/01.pdf) · [TeX](preprints/001-Fredkin-chain/en/01.tex) · [Markdown](preprints/001-Fredkin-chain/en/01.md) · [中文 PDF](preprints/001-Fredkin-chain/全谱隙证明.pdf)

  We bound the smallest positive eigenvalue $`\Delta_{n,s}(t)`$ of the deformed Fredkin chain of length $`2n`$ on the full Hilbert space, including both boundary penalties. For fixed $`t>1`$, we prove $`-\log_t\Delta_{n,s}(t)=n^2/2+n+O_t(1)`$ uniformly in the number of colors $`s`$. The lower bound follows by controlling the area lost as matched pairs move past defects or change color. A trial state with two unmatched down-steps gives the matching upper bound.

- 001.02  **[The lowest energy levels of the deformed Fredkin chain](preprints/001-Fredkin-chain/en/02.pdf)**<br>
  [PDF](preprints/001-Fredkin-chain/en/02.pdf) · [TeX](preprints/001-Fredkin-chain/en/02.tex) · [Markdown](preprints/001-Fredkin-chain/en/02.md) · [中文 PDF](preprints/001-Fredkin-chain/最低一组能级.pdf)

  We determine the multiplicity and relative energies of the lowest excitations of the deformed Fredkin chain for fixed $`t>1`$. For sufficiently long chains with $`s`$ colors, the first positive eigenvalue has multiplicity exactly $`2s^2`$. A further $`s^2-1`$ states have energies asymptotic to twice the spectral gap. The ratio of the next energy to the gap grows exponentially with chain length, even though that energy still tends to zero. All estimates are uniform in the number of colors.

---

<a name="family-002"></a>

### [002. The spectral gap and zero-magnetization excitations of the deformed Motzkin chain](preprints/002-Motzkin-chain/)

Take ground-state amplitudes proportional to $`t^A`$, where $`A`$ is the path area and $`t>1`$ is fixed. The lowest excitation of the full chain has one unmatched step, and the leading prefactor in the gap has period four in the chain length. With zero magnetization imposed separately for each color, a superposition of endpoint colors controls the lowest excitation of the multicolored chain. Its half-chain entropy obeys a volume law.

- 002.01  **[Sharp spectral gap asymptotics for the deformed Motzkin chain in the high-area phase](preprints/002-Motzkin-chain/en/01.pdf)**<br>
  [PDF](preprints/002-Motzkin-chain/en/01.pdf) · [TeX](preprints/002-Motzkin-chain/en/01.tex) · [Markdown](preprints/002-Motzkin-chain/en/01.md) · [中文 PDF](preprints/002-Motzkin-chain/全谱隙与奇偶系数.pdf)

  We obtain sharp asymptotics for the spectral gap $`\Delta_N`$ of the deformed Motzkin chain of length $`N`$ with $`s`$ colors and fixed $`t>1`$. The leading coefficient in $`\Delta_N=(K_N+o(1))t^{-N^2/4-N-1/2}`$ has least period four in $`N`$, and we give an explicit formula for it. Unit boundary penalties and hard boundary conditions yield the same leading term. For either choice, the first positive eigenvalue has multiplicity exactly $`2s`$ for all sufficiently large even and odd lengths.

- 002.02  **[First excited states and entanglement in the zero-magnetization sector of the Motzkin chain](preprints/002-Motzkin-chain/en/02.pdf)**<br>
  [PDF](preprints/002-Motzkin-chain/en/02.pdf) · [TeX](preprints/002-Motzkin-chain/en/02.tex) · [Markdown](preprints/002-Motzkin-chain/en/02.md) · [中文 PDF](preprints/002-Motzkin-chain/零磁化激发态与纠缠.pdf)

  We determine the first excitation in the sector of the deformed Motzkin chain where the magnetization vanishes separately for every color. For fixed $`s\ge2`$ and $`t>1`$ with unit boundary penalties, this level has multiplicity exactly $`s-1`$ for sufficiently long chains. An exponentially accurate representation in terms of the endpoint colors and the interior ground state yields the constant term in the half-chain entropy. For two colors, the entropy difference from the ground state tends to zero. We also bound the energy variance under local Hermitian deformations.

---

<a name="family-003"></a>

### [003. Low-energy states of critical Fredkin and Motzkin chains](preprints/003-Critical-path-chains/)

Near criticality, local moves rarely change the distribution of long arcs. Trial states built from arc lengths and averaged over several scales yield an upper bound $`C/(N^3\log N)`$ on the gaps of both open chains. The bound holds uniformly for $`|\log t|=O(N^{-3/2})`$ and extends to hard boundary constraints. The exact dynamical exponent remains open.

- 003.01  **[An inverse-cubic upper bound on the spectral gap of critical Fredkin and Motzkin chains](preprints/003-Critical-path-chains/en/01.pdf)**<br>
  [PDF](preprints/003-Critical-path-chains/en/01.pdf) · [TeX](preprints/003-Critical-path-chains/en/01.tex) · [Markdown](preprints/003-Critical-path-chains/en/01.md) · [中文 PDF](preprints/003-Critical-path-chains/三次幂上界.pdf)

  We prove an upper bound of order $`N^{-3}`$ on the first positive energy of open Fredkin and Motzkin chains with any fixed number of colors, uniformly for $`|\log t|\le A_0N^{-3/2}`$ with fixed $`A_0`$. The trial states use ratios of sums of squared arc spans on balanced blocks. For two or more colors, the bound also holds at zero magnetization in each color. Counting sectors of unmatched steps gives at least $`\exp(c\sqrt N)`$ positive eigenvalues at or below $`C N^{-5/2}`$, counted with multiplicity.

- 003.02  **[Low-energy states with two distinguishable unmatched steps on a periodic chain](preprints/003-Critical-path-chains/en/02.pdf)**<br>
  [PDF](preprints/003-Critical-path-chains/en/02.pdf) · [TeX](preprints/003-Critical-path-chains/en/02.tex) · [Markdown](preprints/003-Critical-path-chains/en/02.md) · [中文 PDF](preprints/003-Critical-path-chains/周期链的两个未配对步.pdf)

  We construct low-energy states on critical periodic Fredkin and Motzkin chains in the sector with two more down-steps than up-steps. Site parity distinguishes the two unmatched steps in the Fredkin chain, while distinct colors distinguish them in the multicolor Motzkin chain. An antisymmetric trial function of the two intervening balanced blocks yields a positive-energy eigenstate with energy at most $`C/(N^3\log N)`$ at momentum $`\pi`$ for Fredkin and zero for Motzkin.

---

<a name="family-004"></a>

### [004. Open chains with local creation of maximally entangled pairs](preprints/004-Entangled-pair-chains/)

A nearest-neighbor projector couples two vacant sites to a maximally entangled pair. For several colors the ground space has exponential dimension, yet the gap above the entire space has an inverse-polynomial lower bound. Projecting the vacuum onto the ground space gives a state whose half-chain entropy grows as the square root of the length. A uniformly sampled pure ground state typically has extensive entropy.

- 004.01  **[The spectral gap above the full kernel of a chain that creates entangled pairs with a single projector](preprints/004-Entangled-pair-chains/en/01.pdf)**<br>
  [PDF](preprints/004-Entangled-pair-chains/en/01.pdf) · [TeX](preprints/004-Entangled-pair-chains/en/01.tex) · [Markdown](preprints/004-Entangled-pair-chains/en/01.md) · [中文 PDF](preprints/004-Entangled-pair-chains/全谱隙证明.pdf)

  We bound the first positive energy of an open chain in which a single local projector creates an entangled pair. Choosing a color eigenbasis on each matching arc decomposes the Hamiltonian into graph Laplacians on nonnegative paths with diagonal penalties. A randomized shortening rule preserves the uniform law on Motzkin words and yields a lower bound of order $`N^{-15/2}`$ for fixed penalty strengths, independent of the number of colors. A sector with one unmatched step gives an upper bound of order $`1/(N^3\log N)`$. We also characterize ground-state uniqueness.

- 004.02  **[Which ground states of an entangled-pair chain exhibit square-root entanglement scaling?](preprints/004-Entangled-pair-chains/en/02.pdf)**<br>
  [PDF](preprints/004-Entangled-pair-chains/en/02.pdf) · [TeX](preprints/004-Entangled-pair-chains/en/02.tex) · [Markdown](preprints/004-Entangled-pair-chains/en/02.md) · [中文 PDF](preprints/004-Entangled-pair-chains/零模与纠缠.pdf)

  We classify the zero modes of an open entangled-pair chain by reducing labeled words and derive exact generating functions for the ground-state degeneracy with and without boundary penalties. For multiple colors, the normalized projection of the vacuum has half-chain entropy of order $`\sqrt N`$. The same ground space contains states with bounded entropy across every cut and states with extensive half-chain entropy. We determine the common leading term of the maximal and Haar-typical half-chain entropies and locate the two finite-chain level crossings in a field coupled to the step imbalance.

---

<a name="family-005"></a>

### [005. Isospectral spin chains with different entanglement laws](preprints/005-Isospectral-spin-chains/)

Two nearest-neighbor chains differ in a single allowed color direction in a local projector. At every finite length their spectra, including multiplicities, agree in each sector of the color charges. At fixed $`t>1`$, one chain has bounded ground-state entropy across every cut, whereas the other has extensive half-chain entropy. Each ground state is unique.

- 005.01  **[Do the spectral data of a family of local projectors determine the ground-state entanglement law?](preprints/005-Isospectral-spin-chains/en/01.pdf)**<br>
  [PDF](preprints/005-Isospectral-spin-chains/en/01.pdf) · [TeX](preprints/005-Isospectral-spin-chains/en/01.tex) · [Markdown](preprints/005-Isospectral-spin-chains/en/01.md) · [中文 PDF](preprints/005-Isospectral-spin-chains/等谱与纠缠.pdf)

  We construct nearest-neighbor spin chains with identical spectra and multiplicities under arbitrary common reweightings of the bonds. A unitary that rotates the colors on each matched arc simultaneously conjugates all local projectors. At fixed deformation parameter $`t>1`$, the ground-state entanglement ranges continuously from an area law to a volume law. At fixed global fidelity, the minimum bond dimension of a matrix product approximation stays bounded for one chain and grows exponentially with length for the other. We also determine the asymptotic cost for intermediate color states.

---

<a name="electrons"></a>

## Flat bands, magnetism and superconductivity

<a name="family-006"></a>

### [006. Many-body gaps and flux response in projected flat bands](preprints/006-Flat-band-superconductivity/)

Consider two two-dimensional attractive Hubbard models with the squared spin-density difference projected onto the lower band. On sufficiently large tori, with equal spin populations and a partially filled band, the zero-flux many-body gap equals the one-pair gap. At fixed filling the ground-state energy is comparable to the squared distance of the electronic twist from $`\pi\mathbb Z`$.

- 006.01  **[Locality, overlap graphs, and boundary twists for two lower-band projectors](preprints/006-Flat-band-superconductivity/en/01.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/en/01.pdf) · [TeX](preprints/006-Flat-band-superconductivity/en/01.tex) · [Markdown](preprints/006-Flat-band-superconductivity/en/01.md) · [中文 PDF](preprints/006-Flat-band-superconductivity/投影与重叠图.pdf)

  For two flat-band models on a square torus, we prove exponential decay of the lower-band projectors and construct connected graphs of projected orbitals using three types of short edges. For sufficiently large systems the normalized overlaps on these edges stay uniformly away from zero and one at every electronic twist. We control the phase difference between paths of distinct winding numbers. In the checkerboard model with odd side length, flux induces an exponentially small orbital potential that changes the ground-state energy of the directly projected four-fermion interaction at $`\theta=\pi`$.

- 006.02  **[The many-body gap and ground-state energy at finite twist in projected attractive Hubbard models](preprints/006-Flat-band-superconductivity/en/02.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/en/02.pdf) · [TeX](preprints/006-Flat-band-superconductivity/en/02.tex) · [Markdown](preprints/006-Flat-band-superconductivity/en/02.md) · [中文 PDF](preprints/006-Flat-band-superconductivity/全谱与有限磁通.pdf)

  For two projected attractive Hubbard models on a square torus, we prove uniqueness of the zero-flux ground state and a many-body gap of order $`gL^{-2}`$ at each nontrivial even particle number. Comparing hopping operators along paths with different winding numbers gives two-sided bounds on the ground-state energy of the sum of squared density differences. At every electronic twist $`\theta`$, this energy is comparable to $`g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2`$, uniformly in filling and system size above the model-dependent threshold. We identify the limitation of this result for the directly projected four-fermion interaction at odd side length.

- 006.03  **[Single-pair dispersion, the first star of momenta, and the spectral gap coefficients](preprints/006-Flat-band-superconductivity/en/03.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/en/03.pdf) · [TeX](preprints/006-Flat-band-superconductivity/en/03.tex) · [Markdown](preprints/006-Flat-band-superconductivity/en/03.md) · [中文 PDF](preprints/006-Flat-band-superconductivity/单对色散与常数.pdf)

  We determine the first positive single-pair energy on a square torus in a checkerboard model and a tunable flat-band model at $`\xi=1`$. For every $`L\ge3`$, exactly four states attain this energy, one at each of the four shortest nonzero momenta. We derive the $`L^{-2}`$ and $`L^{-4}`$ terms of the gap from the long-wavelength dispersion, compute the coefficients in both models, and relate the leading term to the minimal quantum metric, the inverse pair mass, and the response to an infinitesimal twist.

- 006.04  **[How the single-pair dispersion determines the first excitation at every filling](preprints/006-Flat-band-superconductivity/en/04.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/en/04.pdf) · [TeX](preprints/006-Flat-band-superconductivity/en/04.tex) · [Markdown](preprints/006-Flat-band-superconductivity/en/04.md) · [中文 PDF](preprints/006-Flat-band-superconductivity/单对等隙与多对低能谱.pdf)

  For two projected attractive Hubbard models in two dimensions, we prove that the many-body gap and its multiplicity agree exactly with their single-pair values at every interior filling on sufficiently large tori. A discrete gradient estimate rules out concentration of electron pairs near collisions, and a compactness argument shows that the constructed multipair states exhaust the low-energy spectrum. After rescaling energies by $`L^2/g`$, the spectrum in each fixed window with a nonresonant upper endpoint converges uniformly over fillings to sums of the quadratic single-pair dispersion, with multiplicities given by Bose statistics.

---

<a name="family-007"></a>

### [007. Charge gaps and spin textures in a quantum Hall ferromagnet](preprints/007-Quantum-Hall-ferromagnets/)

Consider a layer of zero thickness at filling one in the lowest Landau level on a sphere, with Coulomb scale $`g`$ and $`m`$ flux quanta. At zero Zeeman splitting the charge gap tends to $`g\sqrt{\pi/8}`$ and the neutral gap vanishes as $`1/m`$. Two charges of the same sign can bind at sufficiently small positive splitting. In the weak-splitting limit the optimal two-charge texture has an annular charge distribution.

- 007.01  **[A charge gap and a vanishing neutral gap in the spherical quantum Hall ferromagnet at filling one](preprints/007-Quantum-Hall-ferromagnets/en/01.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/01.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/01.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/01.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/电荷隙与中性隙.pdf)

  We study the Coulomb interaction projected onto the lowest Landau level on a sphere at filling one and zero Zeeman energy. At fixed flux and radius, the sum of the energies required to add and remove an electron exceeds half the Coulomb energy at the magnetic length. A local moment estimate controls density fluctuations in every spin sector. Above the entire ferromagnetic ground multiplet, the first neutral excitation energy decays inversely with the number of flux quanta. For sufficiently large flux, this level has orbital angular momentum one and total spin one below the maximum.

- 007.02  **[The limiting Coulomb charge gap from integer orbital occupations](preprints/007-Quantum-Hall-ferromagnets/en/02.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/02.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/02.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/02.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/电荷隙的精确极限.pdf)

  We determine the limiting charge gap of the spherical quantum Hall ferromagnet at filling one and zero Zeeman splitting. As spatial orbitals are added successively along any direction, two adjacent cumulative charge deviations cannot have opposite signs. A positive resolvent decomposition of the Coulomb kernel turns this integer constraint into a lower bound valid for every many-body state. Together with a variational upper bound, it gives a limiting gap of $`\sqrt{\pi/8}`$ in units of the Coulomb energy at the magnetic length.

- 007.03  **[Finite-size energy of a pair of charged spin textures on the sphere](preprints/007-Quantum-Hall-ferromagnets/en/03.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/03.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/03.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/03.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/带电试探态.pdf)

  We construct a pair of charged spin textures on a sphere at fixed flux and radius, with one electron added to or removed from the filling-one ferromagnet. Direct evaluation of the Coulomb energies of the two Slater determinants yields a finite-size upper bound on the charge gap. We isolate the electrostatic contribution of the uniform net charge and derive an exact relation between the remaining trial energy and the energy of the single spin wave of orbital angular momentum one.

- 007.04  **[Energy per unit charge along arbitrary dilute sequences](preprints/007-Quantum-Hall-ferromagnets/en/04.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/04.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/04.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/04.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/稀释电荷的能量.pdf)

  For the spherical quantum Hall ferromagnet at filling one, let $`m`$ be the number of flux quanta and $`d`$ the absolute deviation from the filling-one electron number. After subtraction of the uniform electrostatic energy and the linear chemical potential term, the minimum energy per unit charge tends to $`\sqrt{\pi/32}`$ in units of the Coulomb energy at the magnetic length for every sequence $`1\le d=o(m)`$. The result includes sequences growing faster than $`\sqrt m`$. We combine a resolvent lower bound with a variational construction using orthogonalized clusters of orbitals.

- 007.05  **[Single spin waves in the spherical Coulomb ferromagnet](preprints/007-Quantum-Hall-ferromagnets/en/05.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/05.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/05.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/05.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/单自旋波.pdf)

  We represent a single spin flip in the spherical Coulomb ferromagnet at filling one as an orbital matrix. A positive-weight formula gives the exact energy of every single spin wave at finite flux and proves strict monotonicity in orbital angular momentum. After removing the global spin rotation, the lowest single spin wave has orbital angular momentum one. We derive the low-energy expansion at fixed angular momentum and recover the infinite-plane dispersion in the planar scaling limit.

- 007.06  **[The complete low-energy spectrum of neutral excitations in the Coulomb ferromagnet on the sphere](preprints/007-Quantum-Hall-ferromagnets/en/06.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/06.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/06.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/06.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/中性低能谱.pdf)

  We determine the complete low-energy neutral spectrum of the Coulomb quantum Hall ferromagnet at filling one on the sphere. After multiplication by the number $`m`$ of flux quanta, the excitation energies in units of the Coulomb scale converge with multiplicities in every fixed bounded window to sums of spherical harmonic mode energies. A compactness argument controls configurations in which several spin flips approach one another. It excludes lower multispin excitations and gives an exact multiplicity of $`3m`$ for the first excited neutral level on every sufficiently large sphere.

- 007.07  **[Radial spin textures of near-ground states with a single charge on the sphere](preprints/007-Quantum-Hall-ferromagnets/en/07.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/07.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/07.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/07.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的球面自旋纹理.pdf)

  We characterize all macroscopic spin moments for one electron added to or removed from a filling-one Coulomb ferromagnet on the sphere at zero Zeeman splitting. For states within $`o(g/\sqrt m)`$ of the ground-state energy, every limiting spin field is a probability mixture of orthogonal images of the radial texture. The charge sign fixes the orientation, and every such mixture is attainable. The total spin density vanishes in this regime. At an excess energy of order $`g/\sqrt m`$, explicit Slater determinants can have nonzero limiting spin density.

- 007.08  **[Shape, electrostatic energy, and magnetization curve of a single skyrmion](preprints/007-Quantum-Hall-ferromagnets/en/08.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/08.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/08.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/08.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/静电尺度的变分极限与磁化曲线.pdf)

  We derive the variational limit at the electrostatic energy scale for a single charge in a filling-one Coulomb quantum Hall ferromagnet on the sphere. Limiting spin fields are conformal or anticonformal bijections, and their area Jacobians determine the conditional charge density. For each texture the least excess energy equals the electrostatic energy of this density relative to a uniform background. Strict convexity of the minimum energy as a function of magnetization determines the weak-field magnetization curve. Near minimizers have equal rescaled spin and orbital angular momenta in the limit.

- 007.09  **[Binding of two like charges and the variational limit for an arbitrary fixed number of charges](preprints/007-Quantum-Hall-ferromagnets/en/09.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/09.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/09.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/09.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/多电荷的变分极限与双电荷束缚.pdf)

  For a quantum Hall ferromagnet on the sphere at fixed net charge, we derive the variational limit of the many-body energy at the electrostatic scale. The limiting spin textures are rational or antirational maps whose degree accounts for every charge. When the Zeeman splitting scales as $`m^{-3/2}`$ with the magnetic flux $`m`$, two like charges favor separate spheres for sufficiently small prefactors and bind on one sphere for sufficiently large prefactors. We also obtain the large-field asymptotics of the limiting binding energy.

- 007.10  **[Strict binding of two like charges at fixed weak Zeeman splitting](preprints/007-Quantum-Hall-ferromagnets/en/10.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/10.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/10.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/10.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/固定物理劈裂下的同号电荷束缚.pdf)

  We prove strict binding of two like charges in a quantum Hall ferromagnet on the sphere at any sufficiently small fixed positive Zeeman splitting. The energy saved by placing both charges on one sphere stays bounded away from zero as the sphere grows. The proof uses a lower bound for a single charge at prescribed spin-flip number over the full many-electron space. In a joint limit of weak splitting and large radius, the binding energy exceeds the cube-root scale by a diverging factor for which we obtain a logarithmic upper bound.

- 007.11  **[Bound states of doubly and triply charged complexes on the infinite plane](preprints/007-Quantum-Hall-ferromagnets/en/11.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/11.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/11.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/11.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/平面双电荷和三电荷的束缚本征态.pdf)

  We study a two-component quantum Hall ferromagnet with Coulomb interactions at filling factor one on the infinite plane. After factoring out simultaneous magnetic translations, we prove that for net charges of magnitude one, two, or three and sufficiently small positive Zeeman splitting, the internal ground energy is an isolated eigenvalue of finite multiplicity. All ground states are exponentially localized in the relative distances. The internal essential spectrum fills the half-line beginning one Zeeman splitting above the ground energy. We also derive dissociation criteria for arbitrary positive splitting and prove convergence of the spherical energies after subtraction of a common affine reference energy.

- 007.12  **[Leading asymptotics for multiply charged textures at weak Zeeman splitting](preprints/007-Quantum-Hall-ferromagnets/en/12.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/12.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/12.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/12.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/多电荷的弱劈裂精确首项.pdf)

  For a Coulomb quantum Hall ferromagnet at filling factor one with fixed net charge of magnitude $`k\ge2`$, we determine the leading energy correction and the optimal number of spin flips as the dimensionless Zeeman splitting $`\tau`$ tends to zero and the sphere becomes large compared with the texture. The correction is of order $`\tau^{1/3}`$ and the optimal spin-flip number is of order $`\tau^{-2/3}`$. A single variational problem over planar rational functions determines both coefficients and the minimum Coulomb cost at fixed spin-flip number. The same constants apply on the infinite plane.

- 007.13  **[Optimal shape, energy, and spin-flip number of a doubly charged texture](preprints/007-Quantum-Hall-ferromagnets/en/13.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/13.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/13.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/13.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷的最优形状与精确系数.pdf)

  We prove that the leading weak-Zeeman-splitting energy of a doubly charged texture in the lowest-Landau-level Coulomb model at filling factor one is minimized uniquely, up to symmetries, by a double pole. A quantitative inequality holds for every rescaled pole separation and gives a strict energy increase whenever the poles are distinct. The optimal texture has an annular charge density that vanishes at its center. We compute the exact leading coefficients of the energy and spin-flip number and determine the characteristic radii of the texture.

- 007.14  **[Observable profiles of charge-two ground states](preprints/007-Quantum-Hall-ferromagnets/en/14.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/14.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/14.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/14.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷基态的可观测轮廓.pdf)

  We determine the observable profiles of near-ground states of charge two in a quantum Hall ferromagnet at weak spin splitting. Two-point transition intensities and the projected charge structure factor reveal the internal texture even when the expected charge density is uniform. In a single position measurement, the rescaled empirical measures of spin-down electrons and spin-up holes converge in probability to a common radial profile up to a shared translation. We compute the additional contribution to the net charge second moment from position measurements and extend the results to the infinite plane.

- 007.15  **[Gaussian fluctuations of the net charge in a charge-two texture](preprints/007-Quantum-Hall-ferromagnets/en/15.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/15.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/15.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/15.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷净电荷的高斯涨落.pdf)

  We prove a Gaussian limit for smooth net charge measurements in charge-two near-ground states of a quantum Hall ferromagnet at weak spin splitting. We estimate the texture center from the spin-down electron positions in the same measurement. Measuring all physical electrons against a filled-band background and measuring electrons and holes separately give the same annular mean profile but different covariance functionals. The result holds on the sphere and on the infinite plane. Expanding smooth windows recover the total charge in an iterated limit.

- 007.16  **[Logarithmic corrections for a single charge and the binding energy of two like charges](preprints/007-Quantum-Hall-ferromagnets/en/16.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/16.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/16.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/16.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的对数修正与双电荷束缚能.pdf)

  In a quantum Hall ferromagnet at filling factor one, the size of the sphere and the spin-flip energy jointly limit the long tail of a single-charge texture. Starting from the microscopic Coulomb Hamiltonian, we determine the logarithmic and double-logarithmic terms in the cube of the energy correction, uniformly in the relative sizes of the two cutoffs. We obtain quantitative estimates for the spin-flip count, a corresponding expansion at fixed longitudinal spin, and the first two terms of the binding energy of two like charges. We also derive the infinite-plane formulas.

- 007.17  **[Far-field exchange energy and the constant term in the weak-field expansion for a single charge](preprints/007-Quantum-Hall-ferromagnets/en/17.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/17.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/17.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/17.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的远场交换能与常数项.pdf)

  We derive the weak-Zeeman-field expansion of the lowest energy of a single charge in the full many-body space of the lowest-Landau-level Coulomb problem. Truncation of the spin texture raises the exchange energy. On the infinite plane this contribution increases the constant term in the normalized cube of the energy correction by exactly $`3`$, to approximately $`-3.44152`$. On the sphere we obtain a crossover formula when both the system size and the Zeeman field limit the tail, with inverse-logarithmic error estimates for the energy and the optimal number of spin flips.

- 007.18  **[The constant term in the energy of a single charge at a fixed number of spin flips](preprints/007-Quantum-Hall-ferromagnets/en/18.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/en/18.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/en/18.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/en/18.md) · [中文 PDF](preprints/007-Quantum-Hall-ferromagnets/规定翻转数时单电荷能量的常数项.pdf)

  We remove one electron from a quantum Hall ferromagnet at filling factor one and prescribe a number of spin flips that diverges while remaining a vanishing fraction of the orbital count. We determine the constant term in the normalized square of the minimum Coulomb energy correction as the spin texture spreads over the sphere. An auxiliary Zeeman splitting gives the lower bound. For the upper bound, we control fluctuations in a Slater determinant and use total-spin lowering to reach the prescribed sector. The crossover correction approaches the planar value continuously from below.

---

<a name="family-008"></a>

### [008. Stability and spin waves in nearly flat-band Hubbard ferromagnets](preprints/008-Nearly-flat-band-ferromagnetism/)

The repulsive Hubbard model on a decorated square lattice is studied at one electron per cell, with all bands retained. Saturated ferromagnetism and a positive charge gap survive sufficiently weak spin-independent short-range perturbations, including disorder and band mixing. For sufficiently large finite systems the lowest excitation energy at fixed particle number equals the one-spin-flip gap in the same disorder realization.

- 008.01  **[Global ferromagnetism, a particle-number plateau, and the spectral gap under general weak short-range perturbations](preprints/008-Nearly-flat-band-ferromagnetism/en/01.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/01.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/en/01.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/en/01.md) · [中文 PDF](preprints/008-Nearly-flat-band-ferromagnetism/全局稳定性与能隙.pdf)

  We study a repulsive Hubbard model with an isolated lowest flat band whose projection has positive diagonal entries and a connected overlap graph. For general weak spin-independent short-range perturbations, we bound the kinetic energy gain from intraband dispersion by the squared deviations from single occupancy of projected site orbitals. At one electron per lower-band orbital, the ground space consists exactly of the saturated ferromagnetic multiplet. The charge gap is bounded below uniformly in system size, and the spectral gap at fixed particle number is of order $`L^{-2}`$.

- 008.02  **[The first excitation and multiple spin waves in a disordered Hubbard ferromagnet](preprints/008-Nearly-flat-band-ferromagnetism/en/02.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/02.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/en/02.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/en/02.md) · [中文 PDF](preprints/008-Nearly-flat-band-ferromagnetism/单翻转等隙与低能计数.pdf)

  We study the full Hubbard Hamiltonian on a decorated square lattice with small, finite-range, spin-independent hopping disorder. For all sufficiently large systems, the first excitation has total spin one below saturation, and its energy and full multiplicity are determined by the one-spin-flip spectrum. At fixed spin deficit, we match the ordered low-energy levels, including multiplicities, to sums of positive one-spin-flip energies of the same disorder realization, allowing repeated modes. The error is $`o(L^{-2})`$ uniformly in the disorder, without assuming that the rescaled one-spin-flip energies converge.

- 008.03  **[Finite-size error in the additive formula for spin-wave energies](preprints/008-Nearly-flat-band-ferromagnetism/en/03.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/03.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/en/03.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/en/03.md) · [中文 PDF](preprints/008-Nearly-flat-band-ferromagnetism/多波能量的定量误差.pdf)

  For a disordered Hubbard ferromagnet, we bound the difference between each fixed low-energy level at fixed spin deficit and the corresponding ordered sum of exact one-spin-flip energies of the same finite system. The error is $`O(L^{-4}\log(2L))`$ uniformly over admissible disorder realizations. Local estimates on nearby spin flips control both the projected residual and the coupling to higher energies. The bound allows arbitrarily close candidate sums and leaves open whether the logarithm is necessary.

---

<a name="family-009"></a>

### [009. Superfluid response and low-energy states on the dimerized Lieb lattice](preprints/009-Lieb-lattice-superconductivity/)

The three-band Hubbard model on a dimerized Lieb lattice has a dispersionless band. For fixed, sufficiently weak attraction and filling in the interior of this band, the zero-temperature superfluid stiffness is positive definite and the static transverse response is positive. Single-electron excitations are gapped, while the lowest neutral excitation energy scales as the inverse square of the linear size.

- 009.01  **[Zero-temperature superfluid stiffness and static transverse response of the attractive Hubbard model on the dimerized Lieb lattice](preprints/009-Lieb-lattice-superconductivity/en/01.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/01.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/01.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/01.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/超流刚度与静态横向响应.pdf)

  We study the attractive Hubbard model on the dimerized Lieb lattice at zero temperature, retaining all three bands. For fixed hopping ratio $`0<r<1`$, sufficiently weak attraction, and fixed flat-band filling $`0<\nu<1`$, the superfluid stiffness in the electron-twist convention equals $`4\nu(1-\nu)`$ times the Hessian of the exact one-magnon dispersion at zero momentum. We prove that the leading weak-coupling coefficient is positive definite and bound the remainder in the thermodynamic limit. A finite-volume gauge identity yields a strictly positive static transverse response along every direction as the nonzero wave vector tends to zero, even when the volume tends to infinity simultaneously.

- 009.02  **[A two-body effective operator that retains the higher bands](preprints/009-Lieb-lattice-superconductivity/en/02.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/02.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/02.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/02.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/两体有效算符的严格构造.pdf)

  For the dimerized Lieb lattice with arbitrary intercell bond phases, we construct a single spectral flow that isolates both the reference ground state and the low-energy subspace with one spin flip at sufficiently weak coupling. The resulting two-body operator reproduces the entire set of excitation energies in this subspace, including the effects of interband transitions. Its weak-coupling remainder and all field derivatives of fixed order satisfy volume-independent norm bounds and rapid spatial decay estimates.

- 009.03  **[The single-electron gap at weak attraction and the charge gap at weak repulsion](preprints/009-Lieb-lattice-superconductivity/en/03.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/03.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/03.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/03.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/单电子隙与电荷隙.pdf)

  We prove volume-uniform weak-coupling bounds for the full three-band Hubbard model on the dimerized two-dimensional Lieb lattice. At balanced fillings in the interior of the flat band, the centered attractive interaction gives a minimum cost of $`U/4+O_r(U^2/t)`$ to add or remove one electron and $`U/2+O_r(U^2/t)`$ to break a pair at fixed particle number. A particle–hole transformation yields the corresponding charge gap at half filling in the repulsive model. The proof compares operators on the full Fock space and allows arbitrarily many low-energy neutral fluctuations.

- 009.04  **[Energy barriers at finite flux and asymptotic half-periodicity in the full three-band model](preprints/009-Lieb-lattice-superconductivity/en/04.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/04.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/04.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/04.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/有限磁通与半周期.pdf)

  We study the ground-state energy of the attractive Hubbard model on the dimerized two-dimensional Lieb lattice at weak coupling, retaining all three bands. For every electronic twist, the energy above the nearest half-flux minimum is bounded above and below by constants times the squared twist distance, with an explicit filling factor. At fixed interior filling, the barrier between adjacent minima remains positive in the thermodynamic limit. The energy becomes asymptotically periodic with flux period $`hc/(2e)`$, although exact half-periodicity generally fails at finite size.

- 009.05  **[The first neutral excitation, superfluid stiffness, and the full low-energy spectrum](preprints/009-Lieb-lattice-superconductivity/en/05.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/05.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/05.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/05.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/中性隙与多波能级.pdf)

  We study the three-band attractive Hubbard model on a dimerized Lieb lattice at sufficiently weak coupling. On every sufficiently large finite torus, the first neutral excitation has exactly the same energy at all interior fillings and is fourfold degenerate at each filling. The superfluid stiffness determines the coefficient of its $`L^{-2}`$ energy. In any fixed rescaled energy window with an admissible upper endpoint, multisets of nonzero integer momenta give all limiting levels and their multiplicities, with an $`O(L^{-2})`$ error in the rescaled energies uniform in the filling.

- 009.06  **[A subgap optical absorption line in the three-band attractive Hubbard model](preprints/009-Lieb-lattice-superconductivity/en/06.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/06.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/06.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/06.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/光学隙内的集体模.pdf)

  We determine the zero-temperature optical conductivity in a positive-frequency window below the pair-breaking threshold of the dimerized Lieb lattice at weak attraction. With the edge orbitals at the geometric midpoints, the thermodynamic spectrum in this window contains exactly one absorption line for polarization along $`(1,-1)`$ and no absorption for polarization along $`(1,1)`$. As the edge orbitals move toward the cell center, the line vanishes at exactly one intermediate position. A spin selection rule excludes lower-lying multimagnon states from the optical response.

- 009.07  **[Single-electron spectral lines, second-order dispersion, and the ground-state spin with one hole](preprints/009-Lieb-lattice-superconductivity/en/07.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/07.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/07.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/07.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/单电子谱与单空穴基态.pdf)

  For the three-band attractive Hubbard model on a dimerized Lieb lattice at weak coupling, the low-energy electron-addition and electron-removal spectra each contain one pole at every momentum. Their energies coincide, and virtual interband transitions produce a nonzero bandwidth of order $`U^2/t`$. For sufficiently strong dimerization, the dispersion has exactly two nondegenerate global minima. Its minimum gives the excitation threshold in the full odd-electron sector. In the corresponding repulsive model with one hole, every ground-state multiplet has total spin $`(M-1)/2`$, where $`M`$ is the number of unit cells.

- 009.08  **[From the one-hole dispersion to the ground-state energy in the full Hilbert space](preprints/009-Lieb-lattice-superconductivity/en/08.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/08.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/08.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/08.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/单空穴的多体变分下界.pdf)

  For the strongly dimerized Lieb lattice with weak repulsion, we determine the ground-state energy cost of removing one electron from half filling. On sufficiently large finite lattices this cost equals the minimum of the exact one-hole dispersion over the allowed momenta. We realize the nonnegative part of the dispersion as a sum of local squares and bound the remaining interactions relative to the energy of spin and charge excitations. Additional spin waves cannot lower the threshold, and every ground state has total spin $`(M-1)/2`$, where $`M`$ is the number of unit cells.

- 009.09  **[The one-magnon stiffness determines the low-temperature free energy](preprints/009-Lieb-lattice-superconductivity/en/09.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/en/09.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/en/09.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/en/09.md) · [中文 PDF](preprints/009-Lieb-lattice-superconductivity/低温自由能与稀释极限.pdf)

  We derive the low-temperature canonical free energy of the weakly attractive three-band Hubbard model on a dimerized Lieb lattice, taking the thermodynamic limit first. At fixed interior filling, the free energy per cell falls below its ground-state value by $`\pi T^2/(12\sqrt{\det D})+o(T^2)`$, where $`D`$ is the Hessian of the exact one-magnon energy in the equivalent repulsive model. A single crossover function gives the leading correction uniformly in the filling, including the dilute regimes near either edge of the flat band.

---

<a name="quantum-hall"></a>

## The fractional quantum Hall effect

<a name="family-010"></a>

### [010. The three-body gap on closed surfaces](preprints/010-Three-body-gaps/)

For the fermionic Moore–Read interaction in a uniform magnetic field, the bottom of the positive spectrum is at least $`0.021973974496`$ on sufficiently large closed surfaces that become locally flat in magnetic-length units. The estimate is uniform in particle number and boundary twists. It uses the planar certificate of Alexander Seidel and Xiang Tang, who also treated the sphere.

- 010.01  **[A positive spectral gap for a fermionic three-body Hamiltonian on closed surfaces](preprints/010-Three-body-gaps/en/01.pdf)**<br>
  [PDF](preprints/010-Three-body-gaps/en/01.pdf) · [TeX](preprints/010-Three-body-gaps/en/01.tex) · [Markdown](preprints/010-Three-body-gaps/en/01.md) · [中文 PDF](preprints/010-Three-body-gaps/闭曲面上的费米三体正隙.pdf)

  We transfer finite-matrix inequalities for the planar fermionic Moore–Read parent Hamiltonian to sequences of closed surfaces that become locally flat. Comparing local holomorphic projection kernels gives an asymptotic lower bound of 0.021973974496 on the bottom of the positive spectrum for both the contact form and the sum of three-body orthogonal projections, uniformly in particle number and twist. For slowly varying fields with uniform positive lower and finite upper bounds, the projection bound persists and the contact bound acquires a factor equal to the fifth power of the minimum relative field strength.

---

<a name="family-011"></a>

### [011. Three-body zero modes and quasihole transport on the torus](preprints/011-Torus-zero-modes/)

The fermionic Moore–Read three-body contact condition determines all zero modes on any flat torus with arbitrary boundary twists. At half filling and for at least three electrons, the degeneracy is six for even particle number and two for odd particle number. With additional flux, the manuscripts count states with pinned quasiholes and compute the mean pumped charge from the Chern character of the zero-mode bundle.

- 011.01  **[Completeness of Moore–Read zero modes on arbitrary tori](preprints/011-Torus-zero-modes/en/01.pdf)**<br>
  [PDF](preprints/011-Torus-zero-modes/en/01.pdf) · [TeX](preprints/011-Torus-zero-modes/en/01.tex) · [Markdown](preprints/011-Torus-zero-modes/en/01.md) · [中文 PDF](preprints/011-Torus-zero-modes/任意环面上零模的完备性.pdf)

  We determine the kernel of the fermionic Moore–Read three-body Hamiltonian on any torus with arbitrary flat unitary twist. Successive residues at disjoint electron pairs give a filtration, and reconstruction from the residue data yields all zero modes. We count the states with no pinning, partial pinning, and full pinning, imposing derivative conditions at coincident quasiholes according to multiplicity. At half filling the degeneracy is six for even particle number and two for odd particle number. With all $`2s`$ quasiholes pinned and excess flux $`0<s<N`$, the dimension is $`2^{s+2}`$.

- 011.02  **[The zero-mode bundle under variations of quasihole positions and boundary twists](preprints/011-Torus-zero-modes/en/02.pdf)**<br>
  [PDF](preprints/011-Torus-zero-modes/en/02.pdf) · [TeX](preprints/011-Torus-zero-modes/en/02.tex) · [Markdown](preprints/011-Torus-zero-modes/en/02.md) · [中文 PDF](preprints/011-Torus-zero-modes/准空穴与扭转的陈特征.pdf)

  We compute the Chern character of the Moore–Read zero-mode bundle on a torus as quasihole positions and boundary twists vary jointly. When the excess flux satisfies $`0<s<N`$ and all $`2s`$ quasiholes are pinned, the mixed first Chern number per ground state is $`1/4`$ for the specified orientation. In a finite system, one positive adiabatic winding of a pinned quasihole along a collision-free path pumps charge $`+e/4`$ after equal weighting of the zero modes and averaging over the corresponding boundary twist. For certain fluxes and particle numbers, allowing collisions obstructs projective flatness.

---

<a name="family-012"></a>

### [012. Three-body zero modes and topological degeneracy at higher genus](preprints/012-Higher-genus-zero-modes/)

On smooth closed surfaces of genus $`g\geq 2`$, the degeneracy of the fermionic Moore–Read ground space depends on the genus and the parity of the electron number. For excess flux $`s\geq 0`$ and $`N\geq 2g+\max(g,s)`$ electrons, the papers give the degeneracy with all $`2s`$ quasiholes fixed and determine the mean Hall conductance for each handle.

- 012.01  **[Moore–Read degeneracy at arbitrary genus from the kernel of the three-body contact interaction](preprints/012-Higher-genus-zero-modes/en/01.pdf)**<br>
  [PDF](preprints/012-Higher-genus-zero-modes/en/01.pdf) · [TeX](preprints/012-Higher-genus-zero-modes/en/01.tex) · [Markdown](preprints/012-Higher-genus-zero-modes/en/01.md) · [中文 PDF](preprints/012-Higher-genus-zero-modes/从三体核证明拓扑简并.pdf)

  We derive the fermionic Moore–Read ground-state degeneracy directly from the three-electron contact condition on smooth closed Riemann surfaces of genus $`g\ge2`$. If a pairing kernel cannot exist on its own, the residue theorem forces unpaired electrons to fill precisely the orbitals needed to cancel the auxiliary poles. With no quasiholes and $`N\ge3g`$, the degeneracy is $`2^{2g-1}(2^g+(-1)^N)`$ for arbitrary flat twists. For positive excess flux $`s`$ and $`N\ge2g+\max(g,s)`$, fixing all $`2s`$ quasihole positions gives $`2^{3g+s-1}`$ states, including at coincident positions.

- 012.02  **[The joint Chern character for quasihole positions and boundary twists](preprints/012-Higher-genus-zero-modes/en/02.pdf)**<br>
  [PDF](preprints/012-Higher-genus-zero-modes/en/02.pdf) · [TeX](preprints/012-Higher-genus-zero-modes/en/02.tex) · [Markdown](preprints/012-Higher-genus-zero-modes/en/02.md) · [中文 PDF](preprints/012-Higher-genus-zero-modes/准空穴位置与扭转的联合陈特征.pdf)

  We compute the full Chern character of the fermionic Moore–Read zero-mode bundle as quasihole positions and boundary twists vary on a fixed curve of genus $`g\ge2`$. The formula includes collisions and identifies the first term sensitive to electron-number parity. For the equal-weight mixture on the full zero-mode space, averaging over the corresponding boundary twist gives an adiabatically pumped charge of $`+e/4`$ when one quasihole winds once positively around a fundamental cycle of any handle without collisions. At every positive excess flux, the extension across collisions obstructs projective flatness.

---

<a name="family-013"></a>

### [013. Local Berry holonomy of a moving quasihole](preprints/013-Quasihole-Berry-holonomy/)

On a finite flat torus, take $`N\geq 3`$ electrons and $`2N+1`$ flux quanta in the fermionic Moore–Read model. Fix the boundary twists and one of the two quasiholes. Loops of the other quasihole in any disk avoiding the fixed quasihole generate the full unitary group of the eight-dimensional zero-mode space. The worst-case path length grows as a power of the inverse disk radius.

- 013.01  **[Moving a single quasihole generates the full local Berry holonomy group U(8)](preprints/013-Quasihole-Berry-holonomy/en/01.pdf)**<br>
  [PDF](preprints/013-Quasihole-Berry-holonomy/en/01.pdf) · [TeX](preprints/013-Quasihole-Berry-holonomy/en/01.tex) · [Markdown](preprints/013-Quasihole-Berry-holonomy/en/01.md) · [中文 PDF](preprints/013-Quasihole-Berry-holonomy/移动一枚准空穴的局部酉群.pdf)

  On a finite flat torus with two pinned quasiholes, we prove that moving one quasihole around loops in any coordinate disk whose closure avoids the other realizes exactly $`U(8)`$ on the ground-state space. The argument uses the degree and holomorphic indecomposability of the zero-mode bundle and the fixed physical inner product. Loops may be arbitrarily long and repeated, and the adiabatic limit is taken separately for each path at fixed system size. With more pinned quasiholes, we establish local noncommutativity even modulo overall phase.

- 013.02  **[Path lengths for arbitrary unitary transformations in a shrinking disk](preprints/013-Quasihole-Berry-holonomy/en/02.pdf)**<br>
  [PDF](preprints/013-Quasihole-Berry-holonomy/en/02.pdf) · [TeX](preprints/013-Quasihole-Berry-holonomy/en/02.tex) · [Markdown](preprints/013-Quasihole-Berry-holonomy/en/02.md) · [中文 PDF](preprints/013-Quasihole-Berry-holonomy/小圆盘内的路径长度律.pdf)

  For a fixed finite system with two pinned quasiholes, we determine the worst-case length required to realize a unitary transformation by moving one quasihole around a loop in a shrinking disk. Let $`m`$ be the least order through which the curvature coefficients in a radially parallel frame generate $`\mathfrak u(8)`$. As the radius $`\rho`$ tends to zero, the supremum over targets of the infimal loop length grows as $`\Theta(\rho^{-(m+1)})`$. We bound $`m`$ explicitly in terms of the degree of the zero-mode bundle.

---

<a name="family-014"></a>

### [014. Read–Rezayi zero modes and geometric response](preprints/014-Read-Rezayi-zero-modes/)

For the stated flux and particle-number ranges on tori and higher-genus surfaces, the many-body contact conditions give the ground-state degeneracies predicted by the fusion rules, including distinct marked quasiholes. The Chern character of the zero-mode bundle determines the mean transport as the complex structure, boundary twists and marked points vary.

- 014.01  **[Derivation of the full Read–Rezayi degeneracy from the contact Hamiltonian](preprints/014-Read-Rezayi-zero-modes/en/01.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/en/01.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/en/01.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/en/01.md) · [中文 PDF](preprints/014-Read-Rezayi-zero-modes/从多体接触核证明融合简并.pdf)

  We derive the fusion-rule degeneracy of the full kernel of the Read–Rezayi contact Hamiltonian on compact Riemann surfaces of positive genus with prescribed quasihole labels. By comparing the zero-mode spaces at particle numbers $`N-kg`$, $`N`$, and $`N+kg`$, we prove that multiplication by center-of-mass wave functions generates all zero modes on a finite cover. We give explicit sufficient particle-number bounds for the degeneracy formula at critical flux and for the absence of zero modes below it. On the unmarked torus, the critical-flux formula holds at every admissible system size.

- 014.02  **[The Chern character of microscopic Read–Rezayi ground states over smooth families of curves](preprints/014-Read-Rezayi-zero-modes/en/02.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/en/02.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/en/02.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/en/02.md) · [中文 PDF](preprints/014-Read-Rezayi-zero-modes/曲面族上的陈特征与电荷泵.pdf)

  We compute the full rational Chern character of the bundle of microscopic Read–Rezayi zero modes over smooth families of curves with varying magnetic line bundles and distinct marked points. The normalized Chern character is the exponential of a degree-two class that separates the magnetic, curvature, and quasihole contributions. On a fixed surface the mixed twist and position term gives an adiabatic pumped charge of $`+e/(kM+2)`$ for one positive, collision-free circuit of an elementary quasihole along a fundamental cycle, averaged uniformly over the full kernel and over the probe twist.

- 014.03  **[Isolating the central charge $`c=9/5`$ on a compact parameter surface](preprints/014-Read-Rezayi-zero-modes/en/03.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/en/03.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/en/03.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/en/03.md) · [中文 PDF](preprints/014-Read-Rezayi-zero-modes/分离中心荷的紧致曲面例子.pdf)

  We construct a smooth family of genus-six curves over a compact parameter surface using the Atiyah–Kodaira construction. For the fermionic four-body Read–Rezayi model without quasiholes, we compute the first Chern numbers of the full zero-mode bundles at fluxes 100, 110, and 120. Their dependence on flux separates the central charge coefficient $`c=9/5`$ from the square involving the magnetic field and curvature. The three numbers follow from the same Chern character formula and test the distinguishability of its terms in cohomology.

---

<a name="family-015"></a>

### [015. Compression energy of the fermionic three-body model](preprints/015-Three-body-compression/)

On sufficiently large, locally flat closed surfaces in a uniform field, the minimum energy of the fermionic Moore–Read model is bounded above and below by positive constants times the number of electrons above the last zero mode. The bounds cover every excess from one electron to full occupancy. They imply a chemical-potential interval on which the ground-state particle number is constant.

- 015.01  **[Linear energy growth above the maximal zero-mode filling in a fermionic three-body model](preprints/015-Three-body-compression/en/01.pdf)**<br>
  [PDF](preprints/015-Three-body-compression/en/01.pdf) · [TeX](preprints/015-Three-body-compression/en/01.tex) · [Markdown](preprints/015-Three-body-compression/en/01.md) · [中文 PDF](preprints/015-Three-body-compression/费米三体模型过填后的能量.pdf)

  For a fermionic three-body model on closed surfaces becoming locally flat on the magnetic length scale, we bound the energy cost of adding electrons above the maximal zero-energy particle number. As the magnetic field tends to one, the contact and projector models both satisfy $`8\times10^{-12}k\le E_0\le(6+o(1))k`$ uniformly in the excess particle number $`k`$ and the flat unitary twist. We retain the distant contact energy in the spectral gap estimate to construct an energy-lowering operation that removes only a bounded number of electrons at a time.

---

<a name="family-016"></a>

### [016. Critical filling and bulk compression energy for contact interactions](preprints/016-Contact-interaction-compression/)

For the Laughlin and Read–Rezayi interactions, a filling fraction greater than $`k/(kM+2)`$ by a fixed positive amount implies a strictly positive lower bound on the energy per flux quantum. The setting includes large tori and closed surfaces that become locally flat on the magnetic length scale. The argument applies to bosons and fermions and allows uniformly positive, bounded one-particle weights.

- 016.01  **[Many-body compression energy on large tori and closed surfaces](preprints/016-Contact-interaction-compression/en/01.pdf)**<br>
  [PDF](preprints/016-Contact-interaction-compression/en/01.pdf) · [TeX](preprints/016-Contact-interaction-compression/en/01.tex) · [Markdown](preprints/016-Contact-interaction-compression/en/01.md) · [中文 PDF](preprints/016-Contact-interaction-compression/大环面与闭曲面上的多体压缩能.pdf)

  We prove a strictly positive lower bound on the minimum energy per flux quantum for local contact models in the Laughlin and Read–Rezayi families when the filling stays a fixed amount above $`k/(kM+2)`$. The result holds on large tori and locally asymptotically flat closed surfaces, for bosons and fermions with bounded, uniformly positive weights. Orders of vanishing at particle coincidences constrain local orbital occupations. Averaging over disk centers yields global and local inequalities and bounds the mean filling of zero-energy states in balls of diverging radius.

---

<a name="family-017"></a>

### [017. Low-lying levels and long-wavelength excitations of the Haffnian model](preprints/017-Haffnian-low-energy-spectrum/)

At filling $`1/R`$ on flat tori with the shortest period bounded away from zero, the $`2(t+1)`$-body deformations have positive levels approaching zero in the ground-state momentum sector. Each fixed positive level, counted with multiplicity, is $`O(N^{-t})`$. At small nonzero momentum, the parent and deformed models both admit a quadratic upper bound on the excitation energy.

- 017.01  **[Positive energy levels approaching zero in the zero-momentum sector of many-body deformations of the Haffnian model](preprints/017-Haffnian-low-energy-spectrum/en/01.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/en/01.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/en/01.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/en/01.md) · [中文 PDF](preprints/017-Haffnian-low-energy-spectrum/原点扇区的低能级.pdf)

  For many-body deformations of the Haffnian model on a flat torus, we construct trial spaces in the Laughlin momentum sector that are orthogonal to all zero modes. Bounds on the residue-lowering map give an upper bound of order $`N^{-t}`$ for every positive eigenvalue of fixed index under a $`2(t+1)`$-body deformation. Below any fixed positive low-energy threshold, the number of positive-energy states in this sector is at least $`cN^{t/(t+1)}`$, counting multiplicity. The shortest period need only be bounded away from zero.

- 017.02  **[Sharpness of the energy exponent on the first levels of the residue filtration](preprints/017-Haffnian-low-energy-spectrum/en/02.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/en/02.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/en/02.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/en/02.md) · [中文 PDF](preprints/017-Haffnian-low-energy-spectrum/留数子空间的双边比较.pdf)

  We compare the energy of a many-body deformation of the Haffnian model on a residue trial space with the gap of the two-body Laughlin parent Hamiltonian. If the shortest torus period tends to infinity and the reference gap stays uniformly positive, the energy of every normalized trial state orthogonal to the zero modes is of order $`N^{-t}`$ for any fixed finite cutoff in the residue filtration. The lower bound applies only to this trial space.

- 017.03  **[A quadratic upper bound at small momentum without a Laughlin gap assumption](preprints/017-Haffnian-low-energy-spectrum/en/03.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/en/03.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/en/03.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/en/03.md) · [中文 PDF](preprints/017-Haffnian-low-energy-spectrum/小动量二次上界.pdf)

  For Laughlin states on finite tori, we prove the lower bound $`S(k)\ge c|k|^4`$ on the guiding-center structure factor at small nonzero reciprocal lattice momenta. The estimate is uniform in particle number and torus shape when the shortest period is bounded away from zero. Applied to the single-mode trial state, it gives a quadratic upper bound on the excitation energy of the Haffnian model and its many-body deformations without a positive gap assumption for the two-body Laughlin Hamiltonian.

---

<a name="family-018"></a>

### [018. Counting low-energy states of the Haffnian model](preprints/018-Haffnian-thermodynamics/)

At filling $`1/R`$ on flat tori with the shortest period bounded away from zero, consider the Haffnian parent Hamiltonian and its many-body deformations. For every fixed positive energy cutoff per particle, the number of states below the cutoff grows exponentially in particle number even after all zero modes have been removed. This gives an upper bound on the low-temperature free energy and a lower bound on the entropy.

- 018.01  **[Low-energy state counts and low-temperature free energy in the Haffnian model](preprints/018-Haffnian-thermodynamics/en/01.pdf)**<br>
  [PDF](preprints/018-Haffnian-thermodynamics/en/01.pdf) · [TeX](preprints/018-Haffnian-thermodynamics/en/01.tex) · [Markdown](preprints/018-Haffnian-thermodynamics/en/01.md) · [中文 PDF](preprints/018-Haffnian-thermodynamics/低能态数与低温自由能.pdf)

  We use local weak shears of a Laughlin state to construct distinguishable states of the Haffnian model and its many-body deformations on a torus. Pair measurements detect the shear in each region with a fixed advantage. For $`C/N\le E\le c_0N`$, the logarithm of the number of states in $`(0,E]`$ is at least $`c\sqrt{NE}`$. In the corresponding low-temperature range, the canonical free energy and entropy satisfy $`F_N/N\le-c'T^2`$ and $`S_N/N\ge c'T`$. These one-sided bounds require no two-body Laughlin gap assumption.

---

<a name="family-019"></a>

### [019. Real-space entanglement area laws in the fractional quantum Hall effect](preprints/019-Quantum-Hall-area-laws/)

For densest zero modes of the Laughlin, Moore–Read, Read–Rezayi and Haffnian models, the real-space entanglement entropy of spherical caps and torus disks is bounded above and below by positive multiples of the boundary length. The bounds extend to a class of scaled piecewise smooth regions with corners, holes and noncontractible boundary components. The proofs require no spectral gap.

- 019.01  **[A real-space entanglement area law for fractional quantum Hall ground states](preprints/019-Quantum-Hall-area-laws/en/01.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/en/01.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/en/01.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/en/01.md) · [中文 PDF](preprints/019-Quantum-Hall-area-laws/球冠纠缠的微观双边界.pdf)

  We prove upper and lower bounds proportional to the boundary length for the real-space von Neumann entropy of spherical caps in the Laughlin, Moore–Read, general Read–Rezayi, and Haffnian states. The constants are uniform in particle number and latitude for sufficiently long boundaries. Zeros at particle coincidences control the dimension at fixed particle number and degree, and rotational symmetry determines the mean excess degree. Local entanglement across the cut gives the lower bound. The upper bound also holds for consecutive angular momentum orbitals starting at a pole.

- 019.02  **[Entanglement of a disk in an arbitrary pure ground state on the torus](preprints/019-Quantum-Hall-area-laws/en/02.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/en/02.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/en/02.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/en/02.md) · [中文 PDF](preprints/019-Quantum-Hall-area-laws/环面圆盘的面积律.pdf)

  We prove a real-space entanglement area law for disks in arbitrary pure states of the full zero-energy subspace of the Laughlin, Moore–Read, Read–Rezayi, and Haffnian models on a flat torus. The disk radius must be sufficiently large and its diameter at most the shortest nonzero period. Common magnetic translation periods control the particle density uniformly over superpositions of zero modes with different momenta. A local degree expansion gives the entropy upper bound, while entanglement of modes near the boundary gives the lower bound.

- 019.03  **[A real-space area law for regions with corners, holes, and noncontractible boundaries](preprints/019-Quantum-Hall-area-laws/en/03.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/en/03.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/en/03.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/en/03.md) · [中文 PDF](preprints/019-Quantum-Hall-area-laws/一般切口的面积律.pdf)

  We extend the real-space entropy bounds for disks in fractional quantum Hall ground states to dilations of fixed Lipschitz domains with piecewise $`C^{1,\alpha}`$ boundaries on the sphere and flat torus. Disk averaging and local translations yield a perimeter upper bound, while a single regular boundary arc supplies the lower bound. The result allows corners, holes, and noncontractible boundary components. For planar convex bodies satisfying a torus embedding condition, the upper bound is uniform in the shape.

---

<a name="family-020"></a>

### [020. Residual entropy at finite repulsion](preprints/020-Quantum-Hall-residual-entropy/)

For mixed states of vanishing energy density on closed surfaces that become locally planar, the entropy per flux quantum tends to zero at the densest filling of the Read–Rezayi series and the Haffnian model, including gapless cases. Below the densest Laughlin filling, counting all positive-energy states in a subextensive window gives the same zero-temperature entropy density as counting exact zero modes.

- 020.01  **[Zero-temperature entropy density in contact models of finite strength](preprints/020-Quantum-Hall-residual-entropy/en/01.pdf)**<br>
  [PDF](preprints/020-Quantum-Hall-residual-entropy/en/01.pdf) · [TeX](preprints/020-Quantum-Hall-residual-entropy/en/01.tex) · [Markdown](preprints/020-Quantum-Hall-residual-entropy/en/01.md) · [中文 PDF](preprints/020-Quantum-Hall-residual-entropy/次广延能窗与零温熵密度.pdf)

  We bound the entropy of mixed states of subextensive mean energy in Read–Rezayi and Haffnian contact models on closed surfaces. Overlapping windows of local Taylor orbitals relate the global entropy to the graded dimensions of polynomial spaces satisfying the collision constraints. At the densest filling, the entropy per flux quantum vanishes and the number of states below any subextensive energy cutoff grows at most subexponentially, even when some system sizes admit no exact zero modes. If the ground-state energy is subextensive, the Gibbs entropy density vanishes at every cooling rate.

- 020.02  **[The complete zero-temperature entropy curve for the Laughlin model at finite coupling](preprints/020-Quantum-Hall-residual-entropy/en/02.pdf)**<br>
  [PDF](preprints/020-Quantum-Hall-residual-entropy/en/02.pdf) · [TeX](preprints/020-Quantum-Hall-residual-entropy/en/02.tex) · [Markdown](preprints/020-Quantum-Hall-residual-entropy/en/02.md) · [中文 PDF](preprints/020-Quantum-Hall-residual-entropy/有限硬核的完整零温熵曲线.pdf)

  For the Laughlin contact model with pair exponent $`m\ge2`$ on closed surfaces, we bound the entropy density of every mixed state with subextensive mean energy by the exclusion-statistics entropy curve. At each fixed filling $`0<\nu<1/m`$, the zero-mode count, the count in any subextensive energy window starting at zero, and the canonical ensemble at any cooling rate yield the same limiting entropy density. A strict concavity estimate rules out large-scale density separation in states that attain the bound.

---

<a name="family-021"></a>

### [021. Low-temperature activation in the Laughlin and Moore–Read models](preprints/021-Quantum-Hall-activation/)

The manuscripts compare the count of positive-energy states with that of zero modes for fermionic Laughlin $`V_1`$ on the sphere and fermionic Moore–Read on the sphere and large tori. In fixed-number sectors with zero modes and filling bounded away from zero, the internal energy and excess entropy per flux quantum satisfy two-sided exponential bounds at low temperature. A unique activation energy has yet to be determined.

- 021.01  **[Positive-energy state counts and low-temperature activation in fermionic Laughlin and Moore–Read models](preprints/021-Quantum-Hall-activation/en/01.pdf)**<br>
  [PDF](preprints/021-Quantum-Hall-activation/en/01.pdf) · [TeX](preprints/021-Quantum-Hall-activation/en/01.tex) · [Markdown](preprints/021-Quantum-Hall-activation/en/01.md) · [中文 PDF](preprints/021-Quantum-Hall-activation/严格正能态数与低温激活.pdf)

  We count strictly positive-energy states for the fermionic Laughlin model on the sphere and the Moore–Read model on the sphere and torus. In sectors with zero modes and filling bounded away from zero, the logarithm of the ratio of the state count in $`(0,E]`$ to the zero-mode degeneracy is of order $`E\log(L/E)`$ for $`E_*\le E\le e_*L`$, where $`L`$ is the flux. Local energy-lowering estimates and sparse excitations yield two-sided exponential bounds in inverse temperature for the excess entropy and internal energy per flux quantum, uniform in system size.

---

<a name="qcd"></a>

## Perturbative quantum chromodynamics

<a name="family-022"></a>

### [022. The energy–energy correlation in electron–positron annihilation](preprints/EEC-NNLO/)

For massless vector-current QCD let $`z=(1-\cos\chi)/2`$, where $`\chi`$ is the opening angle. The small-angle NNLO distribution is known through $`z^1`$ in all seven color structures in the conventions of the reports. Beyond NNLO, the order-by-order bound on logarithmic degree holds to all orders at leading color. The general full-color bound remains open.

- 022.01  **[Endpoint distributions and all-angle series for the NNLO energy–energy correlation in massless QCD (version 20)](preprints/EEC-NNLO/en/01.pdf)**<br>
  [PDF](preprints/EEC-NNLO/en/01.pdf) · [TeX](preprints/EEC-NNLO/en/01.tex) · [Markdown](preprints/EEC-NNLO/en/01.md) · [中文 PDF](preprints/EEC-NNLO/report_v20.pdf)

  We derive the singular distributions at both endpoints and the first small-angle power correction for all seven color structures of the NNLO energy–energy correlation in massless QCD. Two convergent series represent the spectrum throughout the open angular interval. In version 20, only the term of highest degree in the number of quark flavors has a sufficiently long table of exact coefficients for efficient all-angle evaluation. Numerical checks at nine angles and a direct calculation of the C-parameter moment leave an unexplained discrepancy of about 200 in the moment relative to the published value.

- 022.02  **[The complete $`z^1`$ term in the small-angle expansion of the NNLO energy–energy correlation](preprints/EEC-NNLO/en/02.pdf)**<br>
  [PDF](preprints/EEC-NNLO/en/02.pdf) · [TeX](preprints/EEC-NNLO/en/02.tex) · [Markdown](preprints/EEC-NNLO/en/02.md) · [中文 PDF](preprints/EEC-NNLO/v22rjoin.pdf)

  We determine the second power correction to the small-angle expansion of the NNLO energy–energy correlation for each of seven color structures. Combining real and virtual contributions with Born normalization at $`\mu=Q`$ gives all 21 coefficients of $`z\ln^j z`$ for $`j=0,1,2`$. The calculation checks the exact cancellation of all poles and higher logarithms and recovers the single logarithm by two further applications of the simple-pole sum rule. This term alone gives no remainder bound at finite angles.

- 022.03  **[Logarithmic degree of the small-angle energy–energy correlation beyond NNLO](preprints/EEC-NNLO/en/03.pdf)**<br>
  [PDF](preprints/EEC-NNLO/en/03.pdf) · [TeX](preprints/EEC-NNLO/en/03.tex) · [Markdown](preprints/EEC-NNLO/en/03.md) · [中文 PDF](preprints/EEC-NNLO/post_nnlo.pdf)

  We study the logarithmic degree of the inclusive small-angle energy–energy correlation in massless QCD at each fixed angular power. At perturbative order $`k`$, the degree is at most $`k-1`$ at leading color, and the nonsinglet term of highest degree in the number of flavors saturates this bound. The full-color result holds at fourth and fifth orders. At sixth order the direct bound is seven. Reducing it to five requires additional assumptions on local energy measurements, fragmentation factorization, and the continuation of the cuts on a noncompact frequency half-line.

---

## Work in progress

The [draft on the zero-temperature entropy of paired states](drafts/Paired-state-entropy/README.en.md) lacks a sampling estimate needed for the upper bound. It is excluded from the count above.
