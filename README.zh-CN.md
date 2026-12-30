# 数学物理 · Mathematical Physics

[English](README.md)　·　[总览 PDF](overview.zh-CN.pdf)　·　[手稿目录](CONTENTS.zh-CN.md)　·　[专题与源稿](preprints/)　·　[数据下载](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20)　·　[版本记录](history.zh-CN.md)　·　[许可](LICENSE)

这里收录 **22 个专题、68 份主文**。其中 65 篇研究量子多体哈密顿量，另有 3 份报告和推导研究电子正电子湮没中的能量关联（EEC）。每篇均提供中英文 PDF、可独立编译的 REVTeX 源文件及 Markdown 正文。两个版本按相同的专题号和篇号对应。

## 从问题开始

| 方向 | 专题 | 可以从这里读起 |
| :--- | :--- | :--- |
| 自旋链与纠缠 | [001–005](CONTENTS.zh-CN.md#spin-chains) | [知道各个对称扇区的全部能级，能否推断基态纠缠？](preprints/005-Isospectral-spin-chains/README.zh-CN.md) |
| 平带、磁性与超导 | [006–009](CONTENTS.zh-CN.md#electrons) | [在保留三条能带的 Lieb 格子里，弱吸引怎样产生超流刚度？](preprints/009-Lieb-lattice-superconductivity/README.zh-CN.md) |
| 分数量子霍尔效应 | [010–021](CONTENTS.zh-CN.md#quantum-hall) | [把平面上的谱隙估计搬到闭曲面，需要哪些几何条件？](preprints/010-Three-body-gaps/README.zh-CN.md) |
| 微扰量子色动力学 | [022](CONTENTS.zh-CN.md#qcd) | [小角展开的每个幂次中，能出现多高次的对数？](preprints/EEC-NNLO/README.zh-CN.md) |

[手稿目录](CONTENTS.zh-CN.md)按问题分组，每个专题先列结论与适用条件，再列各篇摘要。点击专题名可查阅推导之间的关系、文献和引用格式。[机器可读目录](preprints/catalogue.json)记录同一套编号与路径。

## 如何核对

[编译与核验步骤](BUILD.md)列出两种语言的排版命令和复算方法。中文稿用 XeLaTeX，英文稿用 pdfLaTeX，均采用 REVTeX 4.2 单栏预印本格式。

这些手稿借助 AI 完成推导、写作和检查，尚未经过统一的同行评审或形式化验证。目录概括各稿的主张，判断结论时请看原文的假设与证明。文献对照、有限尺寸计算和解析证明各有适用范围。发现问题时，请在 [Issues](https://github.com/tawanerguo-cn/mathematical-physics/issues) 中注明专题号、文件名和具体公式。

- **量子多体。** 各专题的 `复核/` 收录引理、补充推导和证明检查，部分专题另有 `checks/` 及小规模数据。例如，[闭曲面三体能隙](preprints/010-Three-body-gaps/README.zh-CN.md)使用 Seidel 与 Tang 的平面证书。[原作者的球面结果](references/Moore-Read/外部球面正隙证明.md)与[证书重放记录](preprints/010-Three-body-gaps/公开证书/)分开列出。
- **能量关联。** [EEC 复现说明](preprints/EEC-NNLO/README.zh-CN.md)区分了无需大文件的 v22 系数复算、NNLO 之后的推导检查和 v20 数据恢复。阅读手稿无需下载 30 个分卷。
- **未完成稿。** [配对态的零温熵](drafts/Paired-state-entropy/)保留了已推导的下界和仍待证明的取样估计，未计入上述 68 份主文。

## 许可与来源

本仓库的原创内容按 [MIT + NO CLAUDE（MITNC-1.0）](LICENSE) 发布。[EEC-NNLO](https://github.com/tawanerguo-cn/EEC-NNLO) 的提交历史、[许可](preprints/EEC-NNLO/source/LICENSE)和校验清单均已保留。

第三方材料沿用各自许可。[Seidel 与 Tang 的归档](preprints/010-Three-body-gaps/公开证书/)中，文稿和数据按 CC BY 4.0 发布，软件按 MIT 发布。EERAD3、MCFM 及结合其例程的代码遵循 GPL-3.0-or-later，详见[随附声明](preprints/EEC-NNLO/source/eec_nnlo/refs/NOTICE.md)。
