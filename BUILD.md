# Building and checking the manuscripts

The numbered collection consists of 68 manuscripts in two languages. A paper can be typeset from its own TeX file. The full build also uses the two manuscript catalogues, the Markdown sources and the [reference metadata](references/bibliography.json).

## Compile one paper

Use a TeX distribution with REVTeX 4.2 and the APS styles. The English edition uses pdfLaTeX and Latin Modern. The Chinese edition uses XeLaTeX, xeCJK and Fandol. Both use AMS mathematics, mathrsfs, esint, graphicx, array, enumitem, needspace and hyperref.

For example, copy [001.01 in English](preprints/001-Fredkin-chain/en/01.tex) to a new directory as `paper.tex`, then run the following commands there.

```sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
```

For the [Chinese source](preprints/001-Fredkin-chain/全谱隙证明.tex), substitute `xelatex` for `pdflatex`. The second pass resolves internal references. Bibliographies are embedded. No separate BibTeX run, external graphics or numerical data are needed.

The first 21 families use the APS `prb` option. Family 022 uses `prd`. All use single-column REVTeX preprint mode. These choices describe the typesetting only. The repository records no journal acceptance or arXiv submission.

## Rebuild from Markdown

From the repository root, use Python 3.10 or newer, Pandoc 3, and the TeX dependencies above. A build in a separate directory keeps the checked-in files unchanged.

```sh
python tools/build_papers.py --language all --jobs 4 --work build/logs --output build/edition
```

Use `--language en` or `--language zh` to restrict the language. Use `--topic 007` for one family, `--paper 007-16` for one manuscript or `--tex-only` to emit only TeX. Omitting `--output` updates the PDFs and TeX files next to the source material. The script uses the catalogues to preserve the imported EEC tree.

After editing [the English catalogue](preprints/catalogue.en.json) or [the Chinese catalogue](preprints/catalogue.json), run `python tools/update_catalogue.py` to regenerate the two manuscript maps and the English family pages. The Chinese family notes remain independently editable.

The two collection overviews have independent sources. Run each engine twice.

```sh
pdflatex -no-shell-escape -halt-on-error overview.tex
pdflatex -no-shell-escape -halt-on-error overview.tex
xelatex -no-shell-escape -halt-on-error overview.zh-CN.tex
xelatex -no-shell-escape -halt-on-error overview.zh-CN.tex
```

## Publication checks

From a Git checkout, run the catalogue and link checks with the Python standard library. The PDF checks also require PyMuPDF. They render every page and inspect headings, printed equation numbers, page numbers, text color and links. The comparison of extracted prose is an approximate coverage check. Neither check evaluates the proofs.

```sh
python tools/check_collection.py
python -m pip install PyMuPDF
python tools/check_papers.py --language all --report build/checked-in.json
```

To inspect a separate build and its TeX logs, run

```sh
python tools/check_papers.py --language all --work build/logs --output build/edition --report build/rebuilt.json
```

## Selected scientific checks

The following tests check particular identities or finite cases. The first three use the standard library. The last uses python-flint 0.9.0.

```sh
python -B preprints/010-Three-body-gaps/复核/verify_tail.py
python -B preprints/011-Torus-zero-modes/复核/count_cycles.py
python -B preprints/012-Higher-genus-zero-modes/复核/check_matching.py
python -m pip install python-flint==0.9.0
python -B preprints/013-Quasihole-Berry-holonomy/checks/jets/verify.py
```

The first script checks the scalar tail in the closed-surface gap estimate. The [external positivity certificates](preprints/010-Three-body-gaps/公开证书/) require additional data. The next two tests check torus state counts and higher-genus pairing identities. The last certifies two finite-size determinants.

For EEC, the [reproduction guide](preprints/EEC-NNLO/REPRODUCE.md) separates the higher-order manifest check, the v22 coefficient calculation and the regression on the restored v20 files.
