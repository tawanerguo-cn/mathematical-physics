# The energy–energy correlation in electron–positron annihilation

[Mathematical Physics](../../README.md) · [Family 022](../../CONTENTS.md#family-022) · [中文](README.zh-CN.md)

For massless vector-current QCD let $`z=(1-\cos\chi)/2`$, where $`\chi`$ is the opening angle. The small-angle NNLO distribution is known through $`z^1`$ in all seven color structures in the conventions of the reports. Beyond NNLO, the order-by-order bound on logarithmic degree holds to all orders at leading color. The general full-color bound remains open.

## Manuscripts

- 022.01  **[Endpoint distributions and all-angle series for the NNLO energy–energy correlation in massless QCD (version 20)](en/01.pdf)**<br>
  [PDF](en/01.pdf) · [TeX](en/01.tex) · [Markdown](en/01.md) · [中文 PDF](report_v20.pdf)

  We derive the singular distributions at both endpoints and the first small-angle power correction for all seven color structures of the NNLO energy–energy correlation in massless QCD. Two convergent series represent the spectrum throughout the open angular interval. In version 20, only the term of highest degree in the number of quark flavors has a sufficiently long table of exact coefficients for efficient all-angle evaluation. Numerical checks at nine angles and a direct calculation of the C-parameter moment leave an unexplained discrepancy of about 200 in the moment relative to the published value.

- 022.02  **[The complete $`z^1`$ term in the small-angle expansion of the NNLO energy–energy correlation](en/02.pdf)**<br>
  [PDF](en/02.pdf) · [TeX](en/02.tex) · [Markdown](en/02.md) · [中文 PDF](v22rjoin.pdf)

  We determine the second power correction to the small-angle expansion of the NNLO energy–energy correlation for each of seven color structures. Combining real and virtual contributions with Born normalization at $`\mu=Q`$ gives all 21 coefficients of $`z\ln^j z`$ for $`j=0,1,2`$. The calculation checks the exact cancellation of all poles and higher logarithms and recovers the single logarithm by two further applications of the simple-pole sum rule. This term alone gives no remainder bound at finite angles.

- 022.03  **[Logarithmic degree of the small-angle energy–energy correlation beyond NNLO](en/03.pdf)**<br>
  [PDF](en/03.pdf) · [TeX](en/03.tex) · [Markdown](en/03.md) · [中文 PDF](post_nnlo.pdf)

  We study the logarithmic degree of the inclusive small-angle energy–energy correlation in massless QCD at each fixed angular power. At perturbative order $`k`$, the degree is at most $`k-1`$ at leading color, and the nonsinglet term of highest degree in the number of flavors saturates this bound. The full-color result holds at fourth and fifth orders. At sixth order the direct bound is seven. Reducing it to five requires additional assumptions on local energy measurements, fragmentation factorization, and the continuation of the cuts on a noncompact frequency half-line.

## Results and reproducibility

The [original EEC tree](source/) is preserved at [revision c78d590](https://github.com/tawanerguo-cn/EEC-NNLO/tree/c78d590bbea529acb19878022f325fb7df381eff). In documents inside that tree, “repository root” means `preprints/EEC-NNLO/source/`. Start each command block below at the root of **Mathematical Physics**.

### Post-NNLO bounds

The all-order result concerns leading color at fixed charge and flavor structure. The full-color result covers fourth and fifth order. At sixth order the bound on logarithmic degree is seven, with a reduction to five under additional conditions. The full-color statement at arbitrary order remains open.

This standard-library check verifies the manifest of 531 files and internal documentation links. The [derivation index](source/eec_n3lo_logs/INDEX.md) and [calculation notes](source/eec_n3lo_logs/REPRODUCE.md) describe the individual checks.

```sh
cd preprints/EEC-NNLO/source
python -B eec_n3lo_logs/src/package.py check
```

### NNLO small-angle coefficients at order z

Use Python 3.12 in a virtual environment. The v22 regression reconstructs the 21 coefficients across seven color structures from the real-emission branch sums and virtual corrections. It checks 196 pole cancellations and 35 cancellations of higher logarithms. The original integrations are outside this regression. See the [analytic coefficient table](source/eec_nnlo/results/v22rjoin.json).

```sh
python -m pip install -r preprints/EEC-NNLO/source/eec_nnlo/requirements.txt
python -B preprints/EEC-NNLO/source/eec_nnlo/tests/v22_small_angle.py
```

### The v20 data release

The full-angle series representation leaves practical evaluation issues and a discrepancy in the C-parameter moment. See the [v20 status report](source/eec_nnlo/STATUS_v20.md).

The [v20 release](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20) contains 30 independent ZIP archives totaling 1,801,992,136 bytes. The [loader](fetch_results.py) checks the [archive hashes](source/ASSETS.sha256) and the [18,570-file manifest](source/eec_nnlo/SHA256SUMS). It stops if an existing file conflicts with the manifest. The Git tag points to the original v20 source tree. The following commands use the collection's main branch.

```sh
python preprints/EEC-NNLO/fetch_results.py
python -m pip install -r preprints/EEC-NNLO/source/eec_nnlo/requirements.txt
cd preprints/EEC-NNLO/source/eec_nnlo
python -B tests/v20_release.py
```

To use previously downloaded archives, append `--archives DIR` to the first command. To use the [original release](https://github.com/tawanerguo-cn/EEC-NNLO/releases/tag/v20), append `--original`. The two download locations share the same checksums.

Original content retains its [MITNC-1.0 license](source/LICENSE). The [third-party notice](source/eec_nnlo/refs/NOTICE.md) applies to EERAD3, MCFM and code combining their routines.

## Compilation and citation

Each TeX file compiles independently. Run pdfLaTeX twice for English or XeLaTeX twice for Chinese. See the [build notes](../../BUILD.md) for the required packages. When citing a specific result, include its manuscript number, title and Git revision.

```bibtex
@misc{mathphys2026022,
  title = {The energy–energy correlation in electron–positron annihilation},
  year = {2026},
  howpublished = {Mathematical Physics, 022},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/EEC-NNLO}
}
```
