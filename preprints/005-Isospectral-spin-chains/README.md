# Isospectral spin chains with different entanglement laws

[Mathematical Physics](../../README.md) · [Family 005](../../CONTENTS.md#family-005) · [中文](README.zh-CN.md)

Two nearest-neighbor chains differ in a single allowed color direction in a local projector. At every finite length their spectra, including multiplicities, agree in each sector of the color charges. At fixed $`t>1`$, one chain has bounded ground-state entropy across every cut, whereas the other has extensive half-chain entropy. Each ground state is unique.

## Manuscripts

- 005.01  **[Do the spectral data of a family of local projectors determine the ground-state entanglement law?](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](等谱与纠缠.pdf)

  We construct nearest-neighbor spin chains with identical spectra and multiplicities under arbitrary common reweightings of the bonds. A unitary that rotates the colors on each matched arc simultaneously conjugates all local projectors. At fixed deformation parameter $`t>1`$, the ground-state entanglement ranges continuously from an area law to a volume law. At fixed global fidelity, the minimum bond dimension of a matrix product approximation stays bounded for one chain and grows exponentially with length for the other. We also determine the asymptotic cost for intermediate color states.

## Supporting material

The [original research notes](README.zh-CN.md) explain how the proofs and supporting arguments fit together. They include links to the literature and specify which steps have been checked.

[Computational checks and data](checks/)

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026005,
  title = {Isospectral spin chains with different entanglement laws},
  year = {2026},
  howpublished = {Mathematical Physics, 005},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/005-Isospectral-spin-chains}
}
```
