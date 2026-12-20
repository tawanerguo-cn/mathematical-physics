# 从三阶单粒子包容谱确定矢量 singlet 接触项

取 $\kappa=(\sum e_f)^2 d^{abc}d^{abc}/(N_c\sum e_f^2)$，$a=\alpha_s/(2\pi)$，分母为 $\sigma_0$。对**所有切割之和**得到
$$
\boxed{\displaystyle
 \frac{V_{0,3}^{\rm singlet}}{\kappa}
 =-\frac{15257}{23328}-\frac{673\pi^2}{15552}
 +\frac{115\zeta_3}{108}+\frac{\pi^4}{1440}
 +\frac{19\pi^2\zeta_3}{72}-\frac{43\zeta_5}{12}
 =-0.3184326268444871164830909302167067920\ldots .}
$$
这里的 $V_{0,3}$ 是 $a^3\delta(z)$ 的系数。这个投影不决定有限角度形状。它已经包含 [moments_ggg.md](moments_ggg.md) 的 $ggg$ 态，不能再加一次。此推导直接采用文献的三阶 SIA 解析系数，并在本项目中重新做 Mellin 投影、交错多重 zeta 值约化和数值检查。

## 1. 为什么可以用单粒子包容谱

小角累积量的因子化见 [endpoints.md](endpoints.md)。在 $h=\alpha_s/(4\pi)$ 展开下，$J_0=(1,1)$。jet、timelike 演化核及其质量因子化矩阵都与外部电流电荷无关。独立矢量 singlet 因子在三阶才出现，故 $h^3$ 这一电荷结构仅有 $J_0 H_3$。在这一结构上没有前向加号塔。累积常数正好是自关联
$$
 \frac14\int_0^1 dx\,x^2\frac{1}{\sigma_0}\frac{d\sigma_{\text{sum over partons}}}{dx}.
$$
量子数不同的单个切割不必单独有限，此论证只针对总和。非 singlet 必须另计低阶 $J_m H_{3-m}$ 和 $J_{q,3}(0)/2$，参见 [moments_hard.md](moments_hard.md)。

## 2. 输入和归一化

采用 [He, Xing, Yang, Zhu，arXiv:2503.20441v2](https://arxiv.org/abs/2503.20441v2)，见第 1–2 页式 (2)–(4)，第 4 页关于 $\delta(1-x)$ 的说明，以及源包的 anc/readme.txt、anc/SIA_TN3LO.m 和 anc/SIA_LN3LO.m。两份 Mathematica 表的 SHA-256 记录在 data/moments_sia.log。合并 $T+L$，$\mu_R=\mu_F=Q$，将 flagxto1 置 1，使拆出来的端点 Taylor 项在整个区间逐项加回。绝不在 $1-10^{-3}$ 截断。附件分别给出 $G=2C_{gq}$，$V=C_{qq}^{V}+C_{q\bar q}^{V}$，$P=C_{q'q}+C_{q'\bar q}$。求和所有被识别末态后
$$
 M(p)=\int_0^1 dx\,x^p\left[\frac14G+\frac12 V+\frac{n_f}2 P\right].
$$
第一项含两个辐射源，已经有因子 2。另两项含被识别夸克及反夸克。按 readme 对 fl11 和 flg11 分别给各被识别粒子求和，均产生 $(\sum e_f)^2/\sum e_f^2$。重要的是附件的 hold[d33c/nc] 为 $(N_c^2-1)(N_c^2-4)/(16N_c^2)$，故与相应电荷一起替换为 $\kappa/16$。$n_f=2F_f$，$F_f=T_Fn_f$。在 $h^n$ 的约定下，$M_n(2)=H_{q,n}+H_{g,n}$，$M_n(1)=2^{n-1}r_n$，$r_n$ 采用项目的 $a^n$。因此 $V_{0,3}^{\rm singlet}=M_3(2)^{\rm singlet}/8$。

作者由总截面确定 SIA 的 $\delta(1-x)$，所以 $N=2$ 即 $p=1$ 的率检验用于验证约定和转录，不能充当该输入的独立实验判定。前两阶全部颜色的 $N=3$ 矩也与 DMZ 附件一致。特别地，$[M_3(2)]_{C_F F_f^2}$ 和本项目独立的 $d$ 维切口完全一致。它修正了后一路线早期一次 beta 展开深度不足造成的有限有理项错误，旧值与修正见 [moments_hard.md](moments_hard.md) 第 6 节。

## 3. 解析 Mellin 积分

src/moments_sia_import.py 从源包只读上述两个成员，不执行 Mathematica 代码。将已知函数转为记号后，按受限算术语法分析为有理数稀疏多项式。保留 $(x-1)^{-j},(x+1)^{-k}$ 和 $x^i$。HPL 的 1 字母核为 $dx/(1-x)$，故每个 1 贡献相对于 $G$ 的负号。$G$ 统一用 $dx/(x-b)$。对 $\delta(1-x)$ 直接取 1，对 plusD 给
$$
 \int_0^1 dx\,(x^p-1)\frac{\ln^m(1-x)}{1-x}
 =\sum_{l=1}^p(-1)^{l+m}\binom pl\frac{m!}{l^{m+1}} .
$$
其余项整体可积，逐项使用同一双端有限部。src/moments_sia.py 对 $x^{p+i}(x-1)^{-j}(x+1)^{-k}$ 部分分式。用 [moments_ggg.md](moments_ggg.md) 第 3 节的 $I_{b,n}$ 递推，仅需 $b=0,1,-1$。得到全区间 GPL，记号 M 表示 $-1$。权重最多为 6，singlet 只到 5。先由折线路径在 $1/2$ 求值，另用精确代数消去常数。未把数值结果作为约化输入。

## 4. 交错 Euler 和的精确消元

记 $w=0^{m_1-1}b_1\cdots 0^{m_d-1}b_d$，$b_i=\pm1$，收敛字满足首字母非 1、末字母非 0。对应
$$
 G_w(1)=(-1)^d\sum_{k_1>\cdots>k_d\ge1}\prod_{i=1}^d\frac{(b_{i-1} b_i)^{k_i}}{k_i^{m_i}},\qquad b_0=1 .
$$
用下列精确的有理关系构造线性方程。

- 收敛字乘积既按 shuffle 也按级数 stuffle 展开。合并相同序号时符号相乘、幂次相加，因 $(-1)^d$ 多出一个负号。单个发散字 $G_1$ 乘收敛字，取两种展开之差。两种正规化在线性发散对数项及常数项一致，故该差也为零。
- 对 $x=(1-t)/(1+t)$，字母 $0,1,-1$ 分别变为 $1-(-1),0-(-1),-(-1)$，此处的减号表示微分形式的线性组合。积分路径反转后需要逆序及 $(-1)^{|w|}$。
- 全正符号字对每个非零字母独立求 $\pm1$ 之和，投影到所有 $k_i$ 为偶数，给 $2^{d-|w|}$ 倍原式。另有 $G_{0^{n-1},1}(1)=-\zeta_n$。取 $x=t/(1+t)$ 展开 $\operatorname{Li}_n(1/2)$，前 $n-1$ 个字母分别为 $0-(-1)$，最后为 $-1$。

src/moments_euler.py 对重量 2 到 5 依次得到 9、27、98、322 条关系，在各自的 4、12、36、108 个收敛字上均达到满秩。右端含较低权常数及 $\operatorname{Li}_{4,5}(1/2)$。所有冗余行的右端精确相消。在 singlet 最终组合中 $\ln2$ 和这两个半点常数均消去，给本节开头的纯 zeta 结果。results/moments_singlet.json 保留了 GPL 形式和两套精度数值，results/moments_singlet_reduced.json 保存约化表达式。

## 5. 复现与验证

~~~sh
python src/moments_sia_import.py
python src/moments_sia.py
python src/moments_euler.py
python tests/test_moments.py
~~~

若 refs/moments_2503.20441.src 不在本地，第一步从 arXiv 下载公开源包。已有 data/moments_sia.json 时后续步骤离线可算。由 $2503.20441$ 的所有原始项独立求和后的硬函数矩见 results/moments_sia.json，标签 S 表示剥去 $\kappa$，ff 表示剥去 $C_F F_f^2$。每项的 1、2 字段表示 $p=1,2$。单个颜色的 $N=2$ 与总截面检查见 residual，属于数值比较。$N=3$ 的三阶所有颜色纯硬矩已实现，其余前向 jet 匹配常数一般仍未知。

## 6. 三阶全颜色接触项的显式表

对所有颜色执行 python src/moments_sia_reduce.py，权 6 的交错 Euler 和约化给出 1110 条关系，涉及 324 个收敛字，矩阵秩 323。保留一个未定基常数。它在所有物理组合中自动消去。结果见 results/moments_sia_reduced.json 和 data/moments_sia_matrix.log。此时三阶七个颜色加上一、二阶四个颜色的 $N=2$ 率检验均达到**符号零残差**。第一、二阶 $N=3$ 矩也作符号检验。非 singlet 标签 FFF、FFA、FAA、FFf、FAf、ff 依次代表
$$
 C_F^3,\quad C_F^2C_A,\quad C_FC_A^2,\quad C_F^2 F_f,\quad C_F C_A F_f,\quad C_F F_f^2 .
$$
S 代表 $\kappa$。表中每行均去掉该颜色。设 $H_{n}^{[k]}$ 是 $x^2\ln^k x$ 的 SIA 矩列向量。把对数写为 $k!G_{0^k}$ 并与各 HPL 做 shuffle，按第 3 节得到各个 $H_{1,2}^{[k]}$。对 $k>0$ 端点测试值为零，$\delta(1-x)$ 项消失，plusD 只需积分普通函数乘该对数。用 [endpoints.md](endpoints.md) 的 timelike 核生成低阶 $J$，按 $h=\alpha_s/(4\pi)$ 记展开系数。再换回 $a=2h$，
$$
 V_{0,3}=\frac{M_3(2)}8+\frac18
 \sum_{m=1}^2\sum_{k=0}^m\frac{2^k}{k!} J_m^{(k)}(0) H_{3-m}^{[k]}
 +\frac{J_{q,3}(0)}{16}.
$$
分母 16 的另一个 2 来自 $H_0=(1/2,0)^T$。双求和项由本项目直接计算，与 [EMV 2012.07859v2](https://arxiv.org/abs/2012.07859v2) 附件 EEC_zTo0.m 的已知混合项逐颜色相等。计算执行 python src/moments_contacts.py。下表前五行的 $J$ 分别是未定的 $h^3$ quark jet 常数在该颜色上的投影，取值范围尚无判定。最后两行已完成，ff 代入 [moments_hard.md](moments_hard.md) 的结果，S 没有这一来源的贡献。机器表为 results/moments_contacts.json，V0 字段含五个保留的符号，未将它们设为零。

| 颜色 | $V_{0,3}$ 已知部分 | 待加项 |
|---|---|---|
| FFF | $- \frac{4021 \zeta\left(5\right)}{9} - \frac{3879895 \pi^{2}}{124416} - \frac{45361 \pi^{4}}{19440} - \frac{178561 \zeta\left(3\right)}{1296} - 11 \zeta^{2}\left(3\right) + \frac{13319 \pi^{6}}{68040} + \frac{1789 \pi^{2} \zeta\left(3\right)}{108} + \frac{7340642231}{8957952}$ | $J_{FFF}/16$ |
| FFA | $- \frac{1530871614547}{1119744000} - \frac{641 \pi^{6}}{3024} - \frac{377 \pi^{2} \zeta\left(3\right)}{27} - \frac{19 \zeta^{2}\left(3\right)}{6} + \frac{5359687 \zeta\left(3\right)}{21600} + \frac{89257 \pi^{4}}{25920} + \frac{2195593801 \pi^{2}}{46656000} + \frac{19523 \zeta\left(5\right)}{36}$ | $J_{FFA}/16$ |
| FAA | $- \frac{227809 \zeta\left(3\right)}{1600} - \frac{133324519 \pi^{2}}{7776000} - \frac{8533 \zeta\left(5\right)}{72} - \frac{139663 \pi^{4}}{155520} + \frac{13 \zeta^{2}\left(3\right)}{3} + \frac{367 \pi^{2} \zeta\left(3\right)}{144} + \frac{1109 \pi^{6}}{19440} + \frac{3862059337177}{6998400000}$ | $J_{FAA}/16$ |
| FFf | $- \frac{520813 \zeta\left(3\right)}{4050} - \frac{333186991 \pi^{2}}{23328000} - \frac{32 \pi^{2} \zeta\left(3\right)}{27} - \frac{104 \zeta\left(5\right)}{9} - \frac{10141 \pi^{4}}{97200} + \frac{58914455537}{155520000}$ | $J_{FFf}/16$ |
| FAf | $- \frac{2369878344539}{6998400000} - \frac{9463 \pi^{4}}{194400} - \frac{8 \zeta\left(5\right)}{9} + \frac{16 \pi^{2} \zeta\left(3\right)}{27} + \frac{87527363 \pi^{2}}{7776000} + \frac{1478737 \zeta\left(3\right)}{12960}$ | $J_{FAf}/16$ |
| ff | $- \frac{742 \zeta\left(3\right)}{45} + \frac{2257 \pi^{2}}{16200} + \frac{7738451}{1215000}$ | 已代入 |
| S | $- \frac{43 \zeta\left(5\right)}{12} - \frac{15257}{23328} - \frac{673 \pi^{2}}{15552} + \frac{\pi^{4}}{1440} + \frac{115 \zeta\left(3\right)}{108} + \frac{19 \pi^{2} \zeta\left(3\right)}{72}$ | 已代入 |
