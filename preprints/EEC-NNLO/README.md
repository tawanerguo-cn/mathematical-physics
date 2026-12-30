# Power corrections and logarithmic bounds for the small-angle energy–energy correlation in massless QCD

[PDF](paper.pdf) · [REVTeX](paper.tex) · [Full text](paper.md) · [中文版](README.zh-CN.md) · [Catalogue](../../CONTENTS.md#paper-17)

## Abstract

We study the inclusive energy–energy correlation produced by an electromagnetic vector current in massless QCD. At next-to-next-to-leading order we determine the singular distributions at both angular endpoints and the first two power corrections to the collinear spectrum. With $z=(1-\cos\chi)/2$ and $L=\log z$, the second correction comprises 21 coefficients of $zL^j$ for $j=0,1,2$ in seven color structures. For five flavors it contributes $z(486.8171069151-98.1049768801L+4.2607507440L^2)$ to the Born-normalized coefficient of $(\alpha_s(Q)/(2\pi))^3$. We retain the angular exponents of the regulated cuts separately and use their Mellin poles to bound the logarithmic degree at every fixed power of $z$. At order $k$ the bound $k-1$ holds at full color through fifth order and at arbitrary order for leading color and specified high powers of the flavor number. The highest nonsinglet flavor power saturates it. At sixth order the direct full-color bound is seven. Its reduction to five requires additional factorization, finiteness and continuation assumptions. Our numerical C-parameter moment lies about 200 below the published value, a discrepancy that remains unexplained.

## Contents

1. [Introduction](paper.md#sec-1)
2. [The NNLO distribution and its angular limits](paper.md#sec-2)
3. [The second power correction in seven color structures](paper.md#sec-3)
4. [Logarithms at fixed angular power beyond NNLO](paper.md#sec-4)
5. [Conclusions](paper.md#sec-5)

## Calculation and data

The [reproduction guide](REPRODUCE.md) lists the inputs for each test. The [original EEC-NNLO tree](source/) retains the files from revision c78d590.

- The [NNLO calculation notes](source/eec_nnlo/STATUS_v20.md) describe the limitations of the numerical evaluation and the discrepancy in the C-parameter moment. The [loader](fetch_results.py) restores the [30 v20 archives](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20).
- The [coefficient table](source/eec_nnlo/results/v22rjoin.json) contains the 21 coefficients of the second power correction. The [four-parton cluster check](rr3/check.py) reassembles one double-real branch from [ten restored tables](rr3/inputs/). Both tests run without the v20 archives.
- The [higher-order derivations](source/eec_n3lo_logs/INDEX.md) specify the hypotheses on logarithmic degree. The full-color bound $k-1$ at arbitrary order $k$ remains open.

## Citation

*Power corrections and logarithmic bounds for the small-angle energy–energy correlation in massless QCD*. Mathematical Physics, manuscript 17 (2026). [Third edition](https://github.com/tawanerguo-cn/mathematical-physics/tree/papers-v3/preprints/EEC-NNLO).

[Compilation](../../BUILD.md) · [Edition concordance](../../history.md)
