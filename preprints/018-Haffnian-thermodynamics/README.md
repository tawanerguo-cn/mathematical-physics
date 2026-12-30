# Counting low-energy states of the Haffnian model

[Mathematical Physics](../../README.md) · [Family 018](../../CONTENTS.md#family-018) · [中文](README.zh-CN.md)

At filling $`1/R`$ on flat tori with the shortest period bounded away from zero, consider the Haffnian parent Hamiltonian and its many-body deformations. For every fixed positive energy cutoff per particle, the number of states below the cutoff grows exponentially in particle number even after all zero modes have been removed. This gives an upper bound on the low-temperature free energy and a lower bound on the entropy.

## Manuscripts

- 018.01  **[Low-energy state counts and low-temperature free energy in the Haffnian model](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](低能态数与低温自由能.pdf)

  We use local weak shears of a Laughlin state to construct distinguishable states of the Haffnian model and its many-body deformations on a torus. Pair measurements detect the shear in each region with a fixed advantage. For $`C/N\le E\le c_0N`$, the logarithm of the number of states in $`(0,E]`$ is at least $`c\sqrt{NE}`$. In the corresponding low-temperature range, the canonical free energy and entropy satisfy $`F_N/N\le-c'T^2`$ and $`S_N/N\ge c'T`$. These one-sided bounds require no two-body Laughlin gap assumption.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026018,
  title = {Counting low-energy states of the Haffnian model},
  year = {2026},
  howpublished = {Mathematical Physics, 018},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/018-Haffnian-thermodynamics}
}
```
