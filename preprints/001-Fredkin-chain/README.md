# Gaps and low-lying excitations of the deformed Fredkin chain

[Mathematical Physics](../../README.md) · [Family 001](../../CONTENTS.md#family-001) · [中文](README.zh-CN.md)

For a Fredkin chain of length $`2n`$ with boundary penalties and fixed deformation $`t>1`$, the gap has the same asymptotic form for one color and for several colors. The half-chain entropy is bounded in the first case and extensive in the second. The lowest excitations contain two unmatched steps of the same orientation. The loss of area when a matched pair crosses these steps sets the scale of the gap.

## Manuscripts

- 001.01  **[The spectral gap of the deformed Fredkin chain in the high-area phase](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](全谱隙证明.pdf)

  We bound the smallest positive eigenvalue $`\Delta_{n,s}(t)`$ of the deformed Fredkin chain of length $`2n`$ on the full Hilbert space, including both boundary penalties. For fixed $`t>1`$, we prove $`-\log_t\Delta_{n,s}(t)=n^2/2+n+O_t(1)`$ uniformly in the number of colors $`s`$. The lower bound follows by controlling the area lost as matched pairs move past defects or change color. A trial state with two unmatched down-steps gives the matching upper bound.

- 001.02  **[The lowest energy levels of the deformed Fredkin chain](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](最低一组能级.pdf)

  We determine the multiplicity and relative energies of the lowest excitations of the deformed Fredkin chain for fixed $`t>1`$. For sufficiently long chains with $`s`$ colors, the first positive eigenvalue has multiplicity exactly $`2s^2`$. A further $`s^2-1`$ states have energies asymptotic to twice the spectral gap. The ratio of the next energy to the gap grows exponentially with chain length, even though that energy still tends to zero. All estimates are uniform in the number of colors.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026001,
  title = {Gaps and low-lying excitations of the deformed Fredkin chain},
  year = {2026},
  howpublished = {Mathematical Physics, 001},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/001-Fredkin-chain}
}
```
