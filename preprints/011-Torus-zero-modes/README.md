# Three-body zero modes and quasihole transport on the torus

[Mathematical Physics](../../README.md) · [Family 011](../../CONTENTS.md#family-011) · [中文](README.zh-CN.md)

The fermionic Moore–Read three-body contact condition determines all zero modes on any flat torus with arbitrary boundary twists. At half filling and for at least three electrons, the degeneracy is six for even particle number and two for odd particle number. With additional flux, the manuscripts count states with pinned quasiholes and compute the mean pumped charge from the Chern character of the zero-mode bundle.

## Manuscripts

- 011.01  **[Completeness of Moore–Read zero modes on arbitrary tori](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](任意环面上零模的完备性.pdf)

  We determine the kernel of the fermionic Moore–Read three-body Hamiltonian on any torus with arbitrary flat unitary twist. Successive residues at disjoint electron pairs give a filtration, and reconstruction from the residue data yields all zero modes. We count the states with no pinning, partial pinning, and full pinning, imposing derivative conditions at coincident quasiholes according to multiplicity. At half filling the degeneracy is six for even particle number and two for odd particle number. With all $`2s`$ quasiholes pinned and excess flux $`0<s<N`$, the dimension is $`2^{s+2}`$.

- 011.02  **[The zero-mode bundle under variations of quasihole positions and boundary twists](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](准空穴与扭转的陈特征.pdf)

  We compute the Chern character of the Moore–Read zero-mode bundle on a torus as quasihole positions and boundary twists vary jointly. When the excess flux satisfies $`0<s<N`$ and all $`2s`$ quasiholes are pinned, the mixed first Chern number per ground state is $`1/4`$ for the specified orientation. In a finite system, one positive adiabatic winding of a pinned quasihole along a collision-free path pumps charge $`+e/4`$ after equal weighting of the zero modes and averaging over the corresponding boundary twist. For certain fluxes and particle numbers, allowing collisions obstructs projective flatness.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Supplementary derivations](复核/) · [Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026011,
  title = {Three-body zero modes and quasihole transport on the torus},
  year = {2026},
  howpublished = {Mathematical Physics, 011},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/011-Torus-zero-modes}
}
```
