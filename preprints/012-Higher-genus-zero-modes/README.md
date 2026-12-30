# Three-body zero modes and topological degeneracy at higher genus

[Mathematical Physics](../../README.md) · [Family 012](../../CONTENTS.md#family-012) · [中文](README.zh-CN.md)

On smooth closed surfaces of genus $`g\geq 2`$, the degeneracy of the fermionic Moore–Read ground space depends on the genus and the parity of the electron number. For excess flux $`s\geq 0`$ and $`N\geq 2g+\max(g,s)`$ electrons, the papers give the degeneracy with all $`2s`$ quasiholes fixed and determine the mean Hall conductance for each handle.

## Manuscripts

- 012.01  **[Moore–Read degeneracy at arbitrary genus from the kernel of the three-body contact interaction](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](从三体核证明拓扑简并.pdf)

  We derive the fermionic Moore–Read ground-state degeneracy directly from the three-electron contact condition on smooth closed Riemann surfaces of genus $`g\ge2`$. If a pairing kernel cannot exist on its own, the residue theorem forces unpaired electrons to fill precisely the orbitals needed to cancel the auxiliary poles. With no quasiholes and $`N\ge3g`$, the degeneracy is $`2^{2g-1}(2^g+(-1)^N)`$ for arbitrary flat twists. For positive excess flux $`s`$ and $`N\ge2g+\max(g,s)`$, fixing all $`2s`$ quasihole positions gives $`2^{3g+s-1}`$ states, including at coincident positions.

- 012.02  **[The joint Chern character for quasihole positions and boundary twists](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](准空穴位置与扭转的联合陈特征.pdf)

  We compute the full Chern character of the fermionic Moore–Read zero-mode bundle as quasihole positions and boundary twists vary on a fixed curve of genus $`g\ge2`$. The formula includes collisions and identifies the first term sensitive to electron-number parity. For the equal-weight mixture on the full zero-mode space, averaging over the corresponding boundary twist gives an adiabatically pumped charge of $`+e/4`$ when one quasihole winds once positively around a fundamental cycle of any handle without collisions. At every positive excess flux, the extension across collisions obstructs projective flatness.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026012,
  title = {Three-body zero modes and topological degeneracy at higher genus},
  year = {2026},
  howpublished = {Mathematical Physics, 012},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/012-Higher-genus-zero-modes}
}
```
