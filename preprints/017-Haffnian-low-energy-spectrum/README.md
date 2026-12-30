# Low-lying levels and long-wavelength excitations of the Haffnian model

[Mathematical Physics](../../README.md) · [Family 017](../../CONTENTS.md#family-017) · [中文](README.zh-CN.md)

At filling $`1/R`$ on flat tori with the shortest period bounded away from zero, the $`2(t+1)`$-body deformations have positive levels approaching zero in the ground-state momentum sector. Each fixed positive level, counted with multiplicity, is $`O(N^{-t})`$. At small nonzero momentum, the parent and deformed models both admit a quadratic upper bound on the excitation energy.

## Manuscripts

- 017.01  **[Positive energy levels approaching zero in the zero-momentum sector of many-body deformations of the Haffnian model](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](原点扇区的低能级.pdf)

  For many-body deformations of the Haffnian model on a flat torus, we construct trial spaces in the Laughlin momentum sector that are orthogonal to all zero modes. Bounds on the residue-lowering map give an upper bound of order $`N^{-t}`$ for every positive eigenvalue of fixed index under a $`2(t+1)`$-body deformation. Below any fixed positive low-energy threshold, the number of positive-energy states in this sector is at least $`cN^{t/(t+1)}`$, counting multiplicity. The shortest period need only be bounded away from zero.

- 017.02  **[Sharpness of the energy exponent on the first levels of the residue filtration](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](留数子空间的双边比较.pdf)

  We compare the energy of a many-body deformation of the Haffnian model on a residue trial space with the gap of the two-body Laughlin parent Hamiltonian. If the shortest torus period tends to infinity and the reference gap stays uniformly positive, the energy of every normalized trial state orthogonal to the zero modes is of order $`N^{-t}`$ for any fixed finite cutoff in the residue filtration. The lower bound applies only to this trial space.

- 017.03  **[A quadratic upper bound at small momentum without a Laughlin gap assumption](en/03.pdf)**<br>
  [PDF](en/03.pdf) · [TeX](en/03.tex) · [Markdown](en/03.md) · [中文 PDF](小动量二次上界.pdf)

  For Laughlin states on finite tori, we prove the lower bound $`S(k)\ge c|k|^4`$ on the guiding-center structure factor at small nonzero reciprocal lattice momenta. The estimate is uniform in particle number and torus shape when the shortest period is bounded away from zero. Applied to the single-mode trial state, it gives a quadratic upper bound on the excitation energy of the Haffnian model and its many-body deformations without a positive gap assumption for the two-body Laughlin Hamiltonian.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026017,
  title = {Low-lying levels and long-wavelength excitations of the Haffnian model},
  year = {2026},
  howpublished = {Mathematical Physics, 017},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/017-Haffnian-low-energy-spectrum}
}
```
