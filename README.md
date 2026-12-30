# Mathematical Physics

[中文](README.zh-CN.md) · [Overview (PDF)](overview.pdf) · [Manuscript catalogue](CONTENTS.md) · [Version history](history.md)

This collection contains **68 manuscripts in 22 families**. The first 65 manuscripts study quantum many-body Hamiltonians. The final three concern the energy–energy correlation in electron–positron annihilation, through next-to-next-to-leading order (NNLO) and beyond.

Each manuscript is available in English and Chinese as a PDF, a self-contained REVTeX source file and a Markdown document. The two editions share the same manuscript numbers. The [catalogue](CONTENTS.md) gives a statement of each problem, the scope of the results, and an abstract for each manuscript.

## Research areas

| Families | Subject | Manuscripts |
| :--- | :--- | ---: |
| [001–005](CONTENTS.md#spin-chains) | Spin chains and entanglement | 9 |
| [006–009](CONTENTS.md#electrons) | Flat bands, magnetism and superconductivity | 34 |
| [010–021](CONTENTS.md#quantum-hall) | The fractional quantum Hall effect | 22 |
| [022](CONTENTS.md#qcd) | Perturbative quantum chromodynamics | 3 |

For examples of how the papers fit together, see [isospectral chains with different entanglement laws](preprints/005-Isospectral-spin-chains/), [the three-band Lieb lattice](preprints/009-Lieb-lattice-superconductivity/), [three-body gaps on closed surfaces](preprints/010-Three-body-gaps/) and [the small-angle expansion of the energy–energy correlation](preprints/EEC-NNLO/).

## Status and verification

AI systems contributed to the derivations, writing, translation and checks. These are research manuscripts at different stages of verification. The collection has not undergone uniform peer review or formal verification. Each paper states its hypotheses. Calculations and independent derivations in the accompanying directories apply to the steps they explicitly address.

The Chinese manuscripts are the source texts for the English edition. Supporting notes, literature comparisons and historical records are preserved in their original languages. The [incomplete argument on the zero-temperature entropy of paired states](drafts/Paired-state-entropy/README.en.md) is outside the numbered collection.

The closed-surface gap argument uses the planar certificate of Alexander Seidel and Xiang Tang. Their [spherical gap result](references/Moore-Read/外部球面正隙证明.md) and the [archive and verification logs](preprints/010-Three-body-gaps/公开证书/) are identified separately.

## Sources and reproduction

- [Build and verification instructions](BUILD.md) cover the two editions, equation numbers, local links and selected numerical checks.
- [Family 022](preprints/EEC-NNLO/) contains the full Git history and source snapshot of [EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO). The v22 coefficient check runs without the [30 v20 data archives](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20).
- Machine-readable catalogues are available in [English](preprints/catalogue.en.json) and [Chinese](preprints/catalogue.json). The [bibliography](references/bibliography.json) records the sources of the reference metadata.

To report an error, please cite the manuscript number, the equation or passage in question, and the [revision](history.md) you read in a [GitHub issue](https://github.com/tawanerguo-cn/mathematical-physics/issues).

## License

Original contributions are distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). The imported EEC snapshot retains its [original notice](preprints/EEC-NNLO/source/LICENSE).

Third-party materials retain their own terms. The [Seidel–Tang archive](preprints/010-Three-body-gaps/公开证书/) contains text and data under CC BY 4.0 and software under MIT. EERAD3, MCFM and code combining their routines remain under GPL-3.0-or-later, as described in the [EEC notices](preprints/EEC-NNLO/source/eec_nnlo/refs/NOTICE.md).
