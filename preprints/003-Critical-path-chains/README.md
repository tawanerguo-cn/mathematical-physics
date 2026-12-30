# Low-energy states of critical Fredkin and Motzkin chains

[Mathematical Physics](../../README.md) · [Family 003](../../CONTENTS.md#family-003) · [中文](README.zh-CN.md)

Near criticality, local moves rarely change the distribution of long arcs. Trial states built from arc lengths and averaged over several scales yield an upper bound $`C/(N^3\log N)`$ on the gaps of both open chains. The bound holds uniformly for $`|\log t|=O(N^{-3/2})`$ and extends to hard boundary constraints. The exact dynamical exponent remains open.

## Manuscripts

- 003.01  **[An inverse-cubic upper bound on the spectral gap of critical Fredkin and Motzkin chains](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](三次幂上界.pdf)

  We prove an upper bound of order $`N^{-3}`$ on the first positive energy of open Fredkin and Motzkin chains with any fixed number of colors, uniformly for $`|\log t|\le A_0N^{-3/2}`$ with fixed $`A_0`$. The trial states use ratios of sums of squared arc spans on balanced blocks. For two or more colors, the bound also holds at zero magnetization in each color. Counting sectors of unmatched steps gives at least $`\exp(c\sqrt N)`$ positive eigenvalues at or below $`C N^{-5/2}`$, counted with multiplicity.

- 003.02  **[Low-energy states with two distinguishable unmatched steps on a periodic chain](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](周期链的两个未配对步.pdf)

  We construct low-energy states on critical periodic Fredkin and Motzkin chains in the sector with two more down-steps than up-steps. Site parity distinguishes the two unmatched steps in the Fredkin chain, while distinct colors distinguish them in the multicolor Motzkin chain. An antisymmetric trial function of the two intervening balanced blocks yields a positive-energy eigenstate with energy at most $`C/(N^3\log N)`$ at momentum $`\pi`$ for Fredkin and zero for Motzkin.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026003,
  title = {Low-energy states of critical Fredkin and Motzkin chains},
  year = {2026},
  howpublished = {Mathematical Physics, 003},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/003-Critical-path-chains}
}
```
