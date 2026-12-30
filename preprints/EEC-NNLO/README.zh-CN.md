# 无质量 QCD 中小角能量关联的幂修正与对数次数上界

[PDF](paper.zh-CN.pdf) · [REVTeX](paper.zh-CN.tex) · [正文](paper.zh-CN.md) · [English](README.md) · [论文目录](../../CONTENTS.zh-CN.md#paper-17)

## 摘要

我们研究无质量 QCD 中电磁矢量流产生的包容能量关联，在次次领头阶求得两个角端点的奇异分布和共线谱的前两项幂修正。令 $z=(1-\cos\chi)/2$、$L=\log z$，第二项幂修正包含七种颜色结构中 $zL^j$ 的全部 21 个系数，其中 $j=0,1,2$。取五种夸克味道，以 Born 截面归一化后，这一项对 $(\alpha_s(Q)/(2\pi))^3$ 系数的贡献为 $z(486.8171069151-98.1049768801L+4.2607507440L^2)$。我们在维数正规化下分别保留各切口的角指数，利用角 Mellin 极点限制每个固定角幂上的对数次数。在微扰第 $k$ 阶，$k-1$ 次上界在五阶及以下对所有颜色成立，在任意阶对领先颜色及若干高味数幂成立。非单态中的最高味数项达到此界。六阶全颜色的直接上界为七次，降到五次还需要有关因子化、有限性和解析延拓的附加假设。C 参数矩的数值积分比文献值低约 200，原因尚未查明。

## 目录

1. [引言](paper.zh-CN.md#sec-1)
2. [NNLO 分布及其角极限](paper.zh-CN.md#sec-2)
3. [七种颜色结构的第二项幂修正](paper.zh-CN.md#sec-3)
4. [NNLO 以上各固定角幂的对数次数](paper.zh-CN.md#sec-4)
5. [结论](paper.zh-CN.md#sec-5)

## 计算材料

[复算说明](REPRODUCE.md)列出各项检验所需的输入。原 [EEC-NNLO 源码](source/)保留在提交 c78d590 的状态。

- [NNLO 计算记录](source/eec_nnlo/STATUS_v20.md)列出全角分布的求值限制及 C 参数矩的数值差异。[恢复程序](fetch_results.py)可从 [v20 的 30 个分卷](https://github.com/tawanerguo-cn/mathematical-physics/releases/tag/eec-v20)恢复原始数值文件。
- [小角系数表](source/eec_nnlo/results/v22rjoin.json)给出第二个幂修正的 21 个系数。[四粒子簇检验](rr3/check.py)用[补齐的十张分项表](rr3/inputs/)复算其中一个双实发射分支。这两项复算均无需下载 v20 分卷。
- [高阶推导](source/eec_n3lo_logs/INDEX.md)逐项说明哪些对数次数界已经得到，哪些依赖附加假设。任意阶全色上界仍未解决。

## 引用

《无质量 QCD 中小角能量关联的幂修正与对数次数上界》，数学物理手稿集，第 17 篇（2026）。[第三版](https://github.com/tawanerguo-cn/mathematical-physics/tree/papers-v3/preprints/EEC-NNLO)。

[编译说明](../../BUILD.md) · [版本对照](../../history.zh-CN.md)
