# 电子正电子湮没的能量关联

[English](README.md) · [数学物理](../../README.zh-CN.md) › [专题 022](../../CONTENTS.zh-CN.md#family-022) · 微扰量子色动力学 · 3 份主文

能量关联（EEC）按两粒子的能量乘积加权，测量末态粒子对的夹角分布。令 $z=(1-\cos\chi)/2$。当两粒子趋于平行时，$z$ 趋于零。接近背对背时，$z$ 趋于一。

| 要回答的问题 | 主文 | 可核对的材料 |
| :--- | :--- | :--- |
| NNLO 两个端点的奇异项和开角级数有哪些？ | [v20 研究报告](report_v20.pdf) · [TeX](report_v20.tex) · [源稿](source/eec_nnlo/report_v20.md) · [English](en/01.pdf) | [已完成部分和数值差额](source/eec_nnlo/STATUS_v20.md) |
| 小角展开第二个幂修正的系数是多少？ | [v22 七色合表](v22rjoin.pdf) · [TeX](v22rjoin.tex) · [源稿](source/eec_nnlo/derivations/v22rjoin.md) · [English](en/02.pdf) | [21 项解析系数](source/eec_nnlo/results/v22rjoin.json) · [文献对照](source/eec_nnlo/derivations/v22literature.md) |
| 到更高微扰阶时，对数次数怎样增长？ | [NNLO 之后的小角对数](post_nnlo.pdf) · [TeX](post_nnlo.tex) · [源稿](source/eec_n3lo_logs/README.md) · [English](en/03.pdf) | [逐项推导](source/eec_n3lo_logs/INDEX.md) · [独立复算](source/eec_n3lo_logs/REPRODUCE.md) |

全角级数的快速可靠求值、C 参数矩的数值差额和完整颜色下的任意阶上界仍有待解决。[原项目说明](source/README.md)给出了归一化约定和各阶结论的范围。

## 不下载大文件的检查

以下命令均从**本仓库根目录**开始。建议使用 Python 3.12 和独立虚拟环境。[原项目](source/)内文中的“仓库根目录”对应此处的 `preprints/EEC-NNLO/source/`。

只用标准库即可检查 NNLO 之后的文件清单及内部链接。

```sh
cd preprints/EEC-NNLO/source
python -B eec_n3lo_logs/src/package.py check
```

v22 的复算从六组实辐射分支和虚修正表重新合成小角系数。下面的命令核对 21 个系数、196 项极点消去及 35 项高次对数消去。上游积分和分块缓存没有全部收录。

```sh
python -m pip install -r preprints/EEC-NNLO/source/eec_nnlo/requirements.txt
python -B preprints/EEC-NNLO/source/eec_nnlo/tests/v22_small_angle.py
```

## 恢复 v20 结果

[数据发布页](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20)包含 30 个独立 ZIP 分卷，共 1,801,992,136 字节。[下载程序](fetch_results.py)按[分卷清单](source/ASSETS.sha256)校验下载内容，再由原项目的程序按[逐文件清单](source/eec_nnlo/SHA256SUMS)验证恢复结果。已有文件内容不符时程序会停止。

```sh
python preprints/EEC-NNLO/fetch_results.py
python -m pip install -r preprints/EEC-NNLO/source/eec_nnlo/requirements.txt
cd preprints/EEC-NNLO/source/eec_nnlo
python -B tests/v20_release.py
```

已有全部分卷时可以给第一条命令加上 `--archives DIR`，其中 `DIR` 为存放 ZIP 的目录。使用 `--original` 可改从[原发布页](https://github.com/tawanerguo-cn/EEC-NNLO/releases/tag/v20)下载。两处的分卷使用同一份校验清单。

## 版本与引用

[`source/`](source/) 对应 [EEC-NNLO 的 c78d590](https://github.com/tawanerguo-cn/EEC-NNLO/tree/c78d590bbea529acb19878022f325fb7df381eff)，保留原有文件树和四次 Git 提交。`eec-v20` 标签指向原始 v20 快照。要读取 v22 和后续高阶推导，请使用本仓库的 `main` 分支。引用时请注明报告版本和具体文件。

```bibtex
@misc{mathphys2026022,
  title = {电子正电子湮没的能量关联},
  year = {2026},
  howpublished = {Mathematical Physics, 022},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/EEC-NNLO}
}
```

原创材料沿用 [MITNC-1.0](source/LICENSE)。第三方程序和结合其例程的代码见 [GPL 声明](source/eec_nnlo/refs/NOTICE.md)。
