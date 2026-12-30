# Building and checking the manuscripts

Each of the 17 manuscripts has an English and a Chinese edition. Both can be compiled from a single TeX file. The optional full build starts from the Markdown sources, the [catalogue](preprints/catalogue.json) and the [bibliography](references/bibliography.json).

## Compile one paper

Use a TeX distribution with REVTeX 4.2 and the APS styles. The English edition uses pdfLaTeX and Latin Modern. The Chinese edition uses XeLaTeX, xeCJK and Fandol. Both use AMS mathematics, mathrsfs, esint, graphicx, array, enumitem, needspace and hyperref.

For example, copy [paper 01 in English](preprints/01-Path-chain-spectra/paper.tex) to a new directory as `paper.tex`, then run the following commands there.

```sh
pdflatex -no-shell-escape -halt-on-error paper.tex
pdflatex -no-shell-escape -halt-on-error paper.tex
```

For the [Chinese source](preprints/01-Path-chain-spectra/paper.zh-CN.tex), substitute `xelatex` for `pdflatex`. The second pass resolves internal references. Bibliographies are embedded. No separate BibTeX run, external graphics or numerical data are needed.

Papers 01–16 use the APS `prb` option. Paper 17 uses `prd`. All use single-column REVTeX preprint mode. These choices describe the typesetting only. The repository records no journal acceptance or arXiv submission.

## Rebuild from Markdown

From the repository root, use Python 3.10 or newer, Pandoc 3, and the TeX dependencies above. A build in a separate directory keeps the checked-in files unchanged.

```sh
python tools/build_papers.py --language all --jobs 4 --work build/logs --output build/edition
```

Use `--language en` or `--language zh` to restrict the language. Select a paper with `--paper 06` or several with `--paper 06 --paper 17`. The `--tex-only` option emits TeX without compiling. Omitting `--output` updates the files next to the Markdown sources.

## Editing the collection

The editable texts are `paper.md` and `paper.zh-CN.md` in each directory. The numbered headings and the section anchors identify the correspondence between editions. Equation numbers include their parent section. Supply each reference as a link in the text and record its metadata in [the bibliography](references/bibliography.json).

After editing, run `python tools/update_catalogue.py` to read titles, abstracts and section names from the papers. It updates both catalogues, all paper guides, the concordance and the overview sources. The short synopses and the mapping from the first edition are edited in [the bilingual index](preprints/catalogue.json). Rebuild the papers if any sources or references change. Run `python tools/update_catalogue.py --check` to compare the generated text without writing files.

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
python -B supplementary/Three-body-gaps/复核/verify_tail.py
python -B supplementary/Torus-zero-modes/复核/count_cycles.py
python -B supplementary/Higher-genus-zero-modes/复核/check_matching.py
python -m pip install python-flint==0.9.0
python -B supplementary/Quasihole-Berry-holonomy/checks/jets/verify.py
```

The first script checks the scalar tail in the closed-surface gap estimate. The [external positivity certificates](supplementary/Three-body-gaps/公开证书/) require additional data. The next two tests check torus state counts and higher-genus pairing identities. The last certifies two finite-size determinants.

For EEC, the [reproduction guide](preprints/EEC-NNLO/REPRODUCE.md) separates the higher-order manifest check, the v22 coefficient calculation and the regression on the restored v20 files.
