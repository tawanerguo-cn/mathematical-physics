# Open chains with local creation of maximally entangled pairs

[Mathematical Physics](../../README.md) · [Family 004](../../CONTENTS.md#family-004) · [中文](README.zh-CN.md)

A nearest-neighbor projector couples two vacant sites to a maximally entangled pair. For several colors the ground space has exponential dimension, yet the gap above the entire space has an inverse-polynomial lower bound. Projecting the vacuum onto the ground space gives a state whose half-chain entropy grows as the square root of the length. A uniformly sampled pure ground state typically has extensive entropy.

## Manuscripts

- 004.01  **[The spectral gap above the full kernel of a chain that creates entangled pairs with a single projector](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](全谱隙证明.pdf)

  We bound the first positive energy of an open chain in which a single local projector creates an entangled pair. Choosing a color eigenbasis on each matching arc decomposes the Hamiltonian into graph Laplacians on nonnegative paths with diagonal penalties. A randomized shortening rule preserves the uniform law on Motzkin words and yields a lower bound of order $`N^{-15/2}`$ for fixed penalty strengths, independent of the number of colors. A sector with one unmatched step gives an upper bound of order $`1/(N^3\log N)`$. We also characterize ground-state uniqueness.

- 004.02  **[Which ground states of an entangled-pair chain exhibit square-root entanglement scaling?](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](零模与纠缠.pdf)

  We classify the zero modes of an open entangled-pair chain by reducing labeled words and derive exact generating functions for the ground-state degeneracy with and without boundary penalties. For multiple colors, the normalized projection of the vacuum has half-chain entropy of order $`\sqrt N`$. The same ground space contains states with bounded entropy across every cut and states with extensive half-chain entropy. We determine the common leading term of the maximal and Haar-typical half-chain entropies and locate the two finite-chain level crossings in a field coupled to the step imbalance.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026004,
  title = {Open chains with local creation of maximally entangled pairs},
  year = {2026},
  howpublished = {Mathematical Physics, 004},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/004-Entangled-pair-chains}
}
```
