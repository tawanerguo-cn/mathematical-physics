# Local Berry holonomy of a moving quasihole

[Mathematical Physics](../../README.md) · [Family 013](../../CONTENTS.md#family-013) · [中文](README.zh-CN.md)

On a finite flat torus, take $`N\geq 3`$ electrons and $`2N+1`$ flux quanta in the fermionic Moore–Read model. Fix the boundary twists and one of the two quasiholes. Loops of the other quasihole in any disk avoiding the fixed quasihole generate the full unitary group of the eight-dimensional zero-mode space. The worst-case path length grows as a power of the inverse disk radius.

## Manuscripts

- 013.01  **[Moving a single quasihole generates the full local Berry holonomy group U(8)](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](移动一枚准空穴的局部酉群.pdf)

  On a finite flat torus with two pinned quasiholes, we prove that moving one quasihole around loops in any coordinate disk whose closure avoids the other realizes exactly $`U(8)`$ on the ground-state space. The argument uses the degree and holomorphic indecomposability of the zero-mode bundle and the fixed physical inner product. Loops may be arbitrarily long and repeated, and the adiabatic limit is taken separately for each path at fixed system size. With more pinned quasiholes, we establish local noncommutativity even modulo overall phase.

- 013.02  **[Path lengths for arbitrary unitary transformations in a shrinking disk](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](小圆盘内的路径长度律.pdf)

  For a fixed finite system with two pinned quasiholes, we determine the worst-case length required to realize a unitary transformation by moving one quasihole around a loop in a shrinking disk. Let $`m`$ be the least order through which the curvature coefficients in a radially parallel frame generate $`\mathfrak u(8)`$. As the radius $`\rho`$ tends to zero, the supremum over targets of the infimal loop length grows as $`\Theta(\rho^{-(m+1)})`$. We bound $`m`$ explicitly in terms of the degree of the zero-mode bundle.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026013,
  title = {Local Berry holonomy of a moving quasihole},
  year = {2026},
  howpublished = {Mathematical Physics, 013},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/013-Quasihole-Berry-holonomy}
}
```
