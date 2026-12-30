# 全角度二阶系数及可复核的数据来源

## 复用的范围

Dixon、Luo、Shtabovenko、Yang、Zhu 的 [arXiv:1801.03219v2](https://arxiv.org/abs/1801.03219v2)，2018-01-11 版，是本节解析式的来源。核对了第 1 页式 (1)、(3)，第 3 页式 (7)–(10)，第 4–5 页式 (11)、(12)，第 8 页式 (13a)、(14a)、(15a)，以及第 9–10 页式 (20a)–(22a)、(28)。从 [TeX 源码包](https://arxiv.org/src/1801.03219v2) 读取 `EEC_NLO_supplemental.m`，该成员的 SHA-256 为 `2995c05e1e8fe500fd63ecd66e0b6e63a7def2ca48aeef77c476ab719856c4e8`。`data/nlo_import.py` 仅接受指定散列，再把有理函数和端点系数化成整数表。`src/nlo.py` 依附件的 gRules 实现对应超越函数。全量 B 的来源是文献。独立振幅推导只涉及本项目另算的部分，例如 SS 切割，详见 [次级对的闭式](nlo_ss.md)。

在 $a=\alpha_s/(2\pi)$、$\sigma_0$、$\mu=Q$ 约定下，若以 $b_\ell,b_n,b_f$ 表示原文以 $d\cos\chi$ 计的 Blc、Bnlc、BNf，则
$$
(B_{FF},B_{FA},B_{Ff})=2(b_\ell-2b_n,b_n,b_f),\qquad
B=C_F^2 B_{FF}+C_F C_A B_{FA}+C_F T_F n_f B_{Ff}.
$$
`components(z)` 按此顺序返回。特别地，`identical(z)` 只给出 $2B_{qq_{\rm int}}$，其在总和中的颜色因子是 $C_F(C_A-2C_F)$。该项已计入 $b_n$，不额外添加。

## 数据表即精确系数

令 $r=\sqrt z,w=\sqrt{1-z}$，并按 $g_{ij}=g_j^{(i)}$、$g_{00}=1$ 编号。
`data/nlo_coeffs.json` 中 `coeffs.NAME.exact.gij` 存放 $[P,d,i',j']$。对每个 NAME，原文系数为
$$
b_{\rm NAME}=\sum_{ij}g_{ij}\frac{P(z)}{d r^{i'}w^{j'}}.
$$
$P$ 的整数系数按降幂排列。导入程序逐项以符号恒等式校验。物理区间取实正平方根，所有负实参数的多对数取实主值。同味项中共轭变量成对合并。例如 $x=\sqrt{z/(1-z)}$ 时，$g_{25}=2[\Im\operatorname{Li}_2(ix)-\arctan(x)\log x]$。

`coeffs.NAME.0` 与 `.1` 每行 $[i,j,k,m,n,p,q]$ 表示
$$
\frac pq x^i \log^j(x) \zeta_2^k \zeta_3^m \log^n2,
\quad x=z\ (0)\text{ 或 }1-z\ (1).
$$
两端均从 $i=-1$ 开始，分别保留至 $i=4,3$。调用 `endpoint(x,side,order)` 时直接给正的距离 $x$，以免接近 1 时丢位。小角核的 $B_{Ff}$ 例如为
$$
B_{Ff}=\frac{53\log z/120-4913/1800}{z}
+2\left(\frac{86501}{12600}-4\zeta_2\right)\log z+
2\left(\frac{2987627}{330750}-\frac{46}{3}\zeta_2+12\zeta_3\right)
+O(z|\log z|).
$$

## 验证层级

* `python tests/test_nlo.py --report` 生成 `results/nlo.json`。在题给 9 点，30 位与 60 位运算三色最大相对差 $6.84\times10^{-32}$ 以下。内部额外设置 $16+\lceil\max(-5\log_{10} z,-\log_{10}(1-z))\rceil$ 位保护精度，覆盖 $z^{-5}$ 的抵消和 $1-\sqrt z$ 的相减。临近端点需输入十进制串或足够精确的 mpf。端点用附件的独立展开与完整公式对比，报告中列出截断余项。这些检查共用同一物理公式。
* 逐事例 $C_{\rm param}=\frac32\sum_{ij}E_i E_j\sin^2\chi_{ij}/Q^2$。故 $a^2$ 系数为 $6\int_0^1 z(1-z)B(z)\,dz$。该权重自动消去接触项。本项目使用 $z=(1+e^{-\pi\sinh u})^{-1}$ 的 tanh-sinh 方法，取 $-4\le u\le4$，步长 $1/16$ 与 $1/32$，未用端点式替换全角度。比较 Kardos、Somogyi、Verbytskyi [arXiv:2009.00281v3](https://arxiv.org/abs/2009.00281v3) 附录 B（印刷页 21，PDF 第 22 页）给出的三色结果。共享解析输入，三项数值积分相对该解析参考的最大绝对差 $4.50\times10^{-32}$ 以下。误差为实测差，不是严格上界。
* 同一文献表 1（印刷页 8）的独立 CoLoRFulNNLO 数值在 $N_c=3,n_f=5$ 给 $172.834(5)$，相对解析结果 $172.8590057519528\dots$ 偏低约 $0.02501$，约为所列误差的五倍。这里不能宣称在该误差内相符。表中三阶的 $3525(3)$、$3212(88)$、$4200(100)$ 来自不同数值计算，显著分歧已超出若干组各自给出的误差。它们只能约束相应颜色和电荷范围内的积分，不能当成全分量精确点值。

## 复算

```bash
python data/nlo_import.py
python tests/test_nlo.py --report
```

第一条仅在重建整数表时需要网络，也可用 `python data/nlo_import.py /path/to/EEC_NLO_supplemental.m` 从原附件重建。第二条完全离线。
