# The spectral gap and zero-magnetization excitations of the deformed Motzkin chain

[Mathematical Physics](../../README.md) · [Family 002](../../CONTENTS.md#family-002) · [中文](README.zh-CN.md)

Take ground-state amplitudes proportional to $`t^A`$, where $`A`$ is the path area and $`t>1`$ is fixed. The lowest excitation of the full chain has one unmatched step, and the leading prefactor in the gap has period four in the chain length. With zero magnetization imposed separately for each color, a superposition of endpoint colors controls the lowest excitation of the multicolored chain. Its half-chain entropy obeys a volume law.

## Manuscripts

- 002.01  **[Sharp spectral gap asymptotics for the deformed Motzkin chain in the high-area phase](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](全谱隙与奇偶系数.pdf)

  We obtain sharp asymptotics for the spectral gap $`\Delta_N`$ of the deformed Motzkin chain of length $`N`$ with $`s`$ colors and fixed $`t>1`$. The leading coefficient in $`\Delta_N=(K_N+o(1))t^{-N^2/4-N-1/2}`$ has least period four in $`N`$, and we give an explicit formula for it. Unit boundary penalties and hard boundary conditions yield the same leading term. For either choice, the first positive eigenvalue has multiplicity exactly $`2s`$ for all sufficiently large even and odd lengths.

- 002.02  **[First excited states and entanglement in the zero-magnetization sector of the Motzkin chain](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](零磁化激发态与纠缠.pdf)

  We determine the first excitation in the sector of the deformed Motzkin chain where the magnetization vanishes separately for every color. For fixed $`s\ge2`$ and $`t>1`$ with unit boundary penalties, this level has multiplicity exactly $`s-1`$ for sufficiently long chains. An exponentially accurate representation in terms of the endpoint colors and the interior ground state yields the constant term in the half-chain entropy. For two colors, the entropy difference from the ground state tends to zero. We also bound the energy variance under local Hermitian deformations.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026002,
  title = {The spectral gap and zero-magnetization excitations of the deformed Motzkin chain},
  year = {2026},
  howpublished = {Mathematical Physics, 002},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/002-Motzkin-chain}
}
```
