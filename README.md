# 电子正电子湮没的 NNLO 能量关联

## NNLO 之后的小角对数

在无质量矢量流 QCD 中，令 $a=\alpha_s(Q)/(2\pi)$，$z=(1-\cos\chi)/2$。对开角谱每个固定的 $a^k z^n$ 项，$n\ge -1$，我们研究 $\ln z$ 的次数能否超过 $k-1$。

* [领先颜色](eec_n3lo_logs/derivations/95_leading_all.md)在固定电荷结构和味数次数后，对任意 $k,n$ 给出 $k-1$ 次上界。
* [非单态最高味数](eec_n3lo_logs/derivations/07_highest_flavour.md)在每个角幂上都达到上界。[系数程序](eec_n3lo_logs/derivations/71_coefficients.md)可求低次对数和常数。
* 完整颜色的逐幂证明覆盖[四阶](eec_n3lo_logs/derivations/01_statement.md)和[五阶](eec_n3lo_logs/derivations/38_fifth_order.md)。[六阶](eec_n3lo_logs/derivations/132_sixth_result.md)得到七次上界，降到五次仍有条件。完整颜色的任意阶问题尚未解决。

[研究总览](eec_n3lo_logs/README.md) · [推导索引](eec_n3lo_logs/INDEX.md) · [独立复算](eec_n3lo_logs/REPRODUCE.md)

本目录包含证明稿、计算源码和冻结结果。从仓库根目录执行 `python -B eec_n3lo_logs/src/package.py check` 即可用标准库核对文件及链接，无需下载 v20 数据。

## 小角展开已算到 $z^1$（v22）

无质量电磁流，Born 归一，按 $dz$ 计，$z=(1-\cos\chi)/2$。取 $\mu=Q$，记 $L=\ln z$。开区间谱中 $(\alpha_s/(2\pi))^3$ 的系数在小角处从 $z^{-1}$ 起，每个整数幂至多含 $L^2$。五味标准电荷下，第二个幂修正为

$$
z\left(486.8171069151-98.1049768801 L+4.2607507440 L^2\right).
$$

[逐幂对数上界](eec_nnlo/derivations/v20rlog.md)和七色的 $zL^2$ 已收入 v20。v21 确定了 21 项中的 15 项。v22 补齐 $C_F^3,C_F^2 C_A,C_F C_A^2$ 的常数项，以及后两者的单对数项。见[七色公式与检验](eec_nnlo/derivations/v22rjoin.md)、[完整解析表](eec_nnlo/results/v22rjoin.json)和[与已发表结果的比较](eec_nnlo/derivations/v22literature.md)。

在仓库根目录用 Python 3.12 运行以下命令即可复核这一行，无需下载 v20 压缩包。

```sh
python -m pip install -r eec_nnlo/requirements.txt
python -B eec_nnlo/tests/v22_small_angle.py
```

检查从六组实辐射分支和虚修正表重新合成 21 个解析系数，逐项比对输入散列、196 项极点消去和 35 项高次对数消去。这里提供合表所需输入和分支核验记录。推导中提及的上游工作脚本和分块缓存未全部收录，快检不会重新做原始积分。

## v20 全项目快照

见[第 20 轮报告](eec_nnlo/report_v20.md)和[状态与断点](eec_nnlo/STATUS_v20.md)。

本轮得到两端全部奇异分布、小角区首个幂修正的七色闭式，以及背对背区首个幂修正的两个最高对数。开角函数已有收敛级数表示。尚缺能在任意角度快速、可靠地计算全部颜色的求值实现，C 参数矩的数值差额也没有解决。

| 内容 | 推导 | 结果 |
|---|---|---|
| 端点分布 | [接触项与加分布](eec_nnlo/derivations/v20closed.md) | [七色解析表](eec_nnlo/results/v20closed.json) |
| 小角 | [首个幂修正](eec_nnlo/derivations/v20rjoin.md) | [两行全部系数](eec_nnlo/results/v20rjoin.json) |
| 背对背 | [高次对数及证据范围](eec_nnlo/derivations/v20backsolve.md) | [已核与候选分列](eec_nnlo/results/v20backsolve.json) |
| 全角 | [级数与误差界](eec_nnlo/derivations/v20rglobal.md) | [九点数值估计](eec_nnlo/results/v20nine.csv) |
| C 参数矩 | [直接测量](eec_nnlo/derivations/v20cmjoin.md) | [九点积分对照](eec_nnlo/derivations/v20cmnine.md) |

## 复现 v20

较大的历史结果文件在 [v20 Release](https://github.com/tawanerguo-cn/EEC-NNLO/releases/tag/v20) 中。各 ZIP 独立可解压。在仓库根目录运行下列命令可下载、核验并补齐 v20 数据。

```sh
python fetch_results.py
cd eec_nnlo
python -m pip install -r requirements.txt
python tests/v20_release.py
```

快检使用已经计算的中间表，不能替代从头生成全部积分。环境版本及未解决的数值差异见 [STATUS_v20.md](eec_nnlo/STATUS_v20.md)。历史报告按原版本保留。

## License

Original contributions are distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). Third-party materials retain their own terms. EERAD3, MCFM and code combining their routines remain under GPL-3.0-or-later as detailed in [the original notice](eec_nnlo/refs/NOTICE.md). MITNC restrictions do not apply to those materials.
