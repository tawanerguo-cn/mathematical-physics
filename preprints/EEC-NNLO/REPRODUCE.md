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

One earlier step can also be replayed. The [four-parton cluster check](rr3/check.py) reads the [v22 branch record](source/eec_nnlo/results/v22r3join.json). Eight of its 18 direct inputs are part of the original tree. The [other ten tables](rr3/inputs/) come from the same calculation and match the SHA-256 values published in that record. They are supplied separately to preserve the imported tree.

```sh
python -B preprints/EEC-NNLO/rr3/check.py
```

The test checks all 18 digests. It compares the counts in each of the ten tables, by color, with the partition of 8,148 support keys covering 11,694,826 records. It reassembles the seven Laurent rows of the double-real contribution proportional to `z^(1+3b)`, with `b = -epsilon`, and recomputes the single logarithm using pole cancellation. With five flavors its coefficient is −98.104976880089. The test starts from support sums. It does not reconstruct the individual integrals or address the C-parameter discrepancy.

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
