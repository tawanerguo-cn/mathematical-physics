# Many-body gaps and flux response in projected flat bands

[Mathematical Physics](../../README.md) · [Family 006](../../CONTENTS.md#family-006) · [中文](README.zh-CN.md)

Consider two two-dimensional attractive Hubbard models with the squared spin-density difference projected onto the lower band. On sufficiently large tori, with equal spin populations and a partially filled band, the zero-flux many-body gap equals the one-pair gap. At fixed filling the ground-state energy is comparable to the squared distance of the electronic twist from $`\pi\mathbb Z`$.

## Manuscripts

- 006.01  **[Locality, overlap graphs, and boundary twists for two lower-band projectors](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](投影与重叠图.pdf)

  For two flat-band models on a square torus, we prove exponential decay of the lower-band projectors and construct connected graphs of projected orbitals using three types of short edges. For sufficiently large systems the normalized overlaps on these edges stay uniformly away from zero and one at every electronic twist. We control the phase difference between paths of distinct winding numbers. In the checkerboard model with odd side length, flux induces an exponentially small orbital potential that changes the ground-state energy of the directly projected four-fermion interaction at $`\theta=\pi`$.

- 006.02  **[The many-body gap and ground-state energy at finite twist in projected attractive Hubbard models](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](全谱与有限磁通.pdf)

  For two projected attractive Hubbard models on a square torus, we prove uniqueness of the zero-flux ground state and a many-body gap of order $`gL^{-2}`$ at each nontrivial even particle number. Comparing hopping operators along paths with different winding numbers gives two-sided bounds on the ground-state energy of the sum of squared density differences. At every electronic twist $`\theta`$, this energy is comparable to $`g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2`$, uniformly in filling and system size above the model-dependent threshold. We identify the limitation of this result for the directly projected four-fermion interaction at odd side length.

- 006.03  **[Single-pair dispersion, the first star of momenta, and the spectral gap coefficients](en/03.pdf)**<br>
  [PDF](en/03.pdf) · [TeX](en/03.tex) · [Markdown](en/03.md) · [中文 PDF](单对色散与常数.pdf)

  We determine the first positive single-pair energy on a square torus in a checkerboard model and a tunable flat-band model at $`\xi=1`$. For every $`L\ge3`$, exactly four states attain this energy, one at each of the four shortest nonzero momenta. We derive the $`L^{-2}`$ and $`L^{-4}`$ terms of the gap from the long-wavelength dispersion, compute the coefficients in both models, and relate the leading term to the minimal quantum metric, the inverse pair mass, and the response to an infinitesimal twist.

- 006.04  **[How the single-pair dispersion determines the first excitation at every filling](en/04.pdf)**<br>
  [PDF](en/04.pdf) · [TeX](en/04.tex) · [Markdown](en/04.md) · [中文 PDF](单对等隙与多对低能谱.pdf)

  For two projected attractive Hubbard models in two dimensions, we prove that the many-body gap and its multiplicity agree exactly with their single-pair values at every interior filling on sufficiently large tori. A discrete gradient estimate rules out concentration of electron pairs near collisions, and a compactness argument shows that the constructed multipair states exhaust the low-energy spectrum. After rescaling energies by $`L^2/g`$, the spectrum in each fixed window with a nonresonant upper endpoint converges uniformly over fillings to sums of the quadratic single-pair dispersion, with multiplicities given by Bose statistics.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026006,
  title = {Many-body gaps and flux response in projected flat bands},
  year = {2026},
  howpublished = {Mathematical Physics, 006},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/006-Flat-band-superconductivity}
}
```
