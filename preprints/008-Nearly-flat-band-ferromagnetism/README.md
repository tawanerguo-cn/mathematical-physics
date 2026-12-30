# Stability and spin waves in nearly flat-band Hubbard ferromagnets

[Mathematical Physics](../../README.md) · [Family 008](../../CONTENTS.md#family-008) · [中文](README.zh-CN.md)

The repulsive Hubbard model on a decorated square lattice is studied at one electron per cell, with all bands retained. Saturated ferromagnetism and a positive charge gap survive sufficiently weak spin-independent short-range perturbations, including disorder and band mixing. For sufficiently large finite systems the lowest excitation energy at fixed particle number equals the one-spin-flip gap in the same disorder realization.

## Manuscripts

- 008.01  **[Global ferromagnetism, a particle-number plateau, and the spectral gap under general weak short-range perturbations](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](全局稳定性与能隙.pdf)

  We study a repulsive Hubbard model with an isolated lowest flat band whose projection has positive diagonal entries and a connected overlap graph. For general weak spin-independent short-range perturbations, we bound the kinetic energy gain from intraband dispersion by the squared deviations from single occupancy of projected site orbitals. At one electron per lower-band orbital, the ground space consists exactly of the saturated ferromagnetic multiplet. The charge gap is bounded below uniformly in system size, and the spectral gap at fixed particle number is of order $`L^{-2}`$.

- 008.02  **[The first excitation and multiple spin waves in a disordered Hubbard ferromagnet](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](单翻转等隙与低能计数.pdf)

  We study the full Hubbard Hamiltonian on a decorated square lattice with small, finite-range, spin-independent hopping disorder. For all sufficiently large systems, the first excitation has total spin one below saturation, and its energy and full multiplicity are determined by the one-spin-flip spectrum. At fixed spin deficit, we match the ordered low-energy levels, including multiplicities, to sums of positive one-spin-flip energies of the same disorder realization, allowing repeated modes. The error is $`o(L^{-2})`$ uniformly in the disorder, without assuming that the rescaled one-spin-flip energies converge.

- 008.03  **[Finite-size error in the additive formula for spin-wave energies](en/03.pdf)**<br>
  [PDF](en/03.pdf) · [TeX](en/03.tex) · [Markdown](en/03.md) · [中文 PDF](多波能量的定量误差.pdf)

  For a disordered Hubbard ferromagnet, we bound the difference between each fixed low-energy level at fixed spin deficit and the corresponding ordered sum of exact one-spin-flip energies of the same finite system. The error is $`O(L^{-4}\log(2L))`$ uniformly over admissible disorder realizations. Local estimates on nearby spin flips control both the projected residual and the coupling to higher energies. The bound allows arbitrarily close candidate sums and leaves open whether the logarithm is necessary.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026008,
  title = {Stability and spin waves in nearly flat-band Hubbard ferromagnets},
  year = {2026},
  howpublished = {Mathematical Physics, 008},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/008-Nearly-flat-band-ferromagnetism}
}
```
