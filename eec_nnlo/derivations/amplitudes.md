# 三阶振幅、切割和归一化

先用 [约定表](conventions.md)。设 \(N=N_c, N_\gamma=(\sum e_f)^2/\sum e_f^2\)，
\(d^{abc}=2\operatorname{tr}(\{t^a,t^b\}t^c)\)，\(\kappa=N_\gamma d^{abc}d^{abc}/N=N_\gamma (N-1/N)(N-4/N)\)。
这里使用 \(T_F=1/2\)，一般电荷均为实数。五味物理电荷有 \(N_\gamma=1/11,\ \kappa=40/99\)。

## 切割规则

去掉电磁耦合，令 \(J_n= g_s^{n-2}\sum_{l\ge0}a^l J_n^{[l]}\)，包括 \(J_{ggg}^{[0]}=0\)。
对无极化、取向积分的电子束，轻子张量只留下横向投影
\(P_{\mu\nu}=-g_{\mu\nu}+q_\mu q_\nu/Q^2\)，其整体系数在比值中消掉。
每项的绝对归一化为

\[
\frac{(8\pi^2)^{n-2}}{S_X\,4N(1-\epsilon)Q^2\Phi_2\sum_f e_f^2}
\int d\Phi_n W_z\sum_{\text{spin,color,flavor}}
 P_{\mu\nu}\sum_{l+k=5-n}J_n^{[l]\mu}J_n^{[k]\nu*},
\qquad W_z=\sum_{i<j}x_ix_j\delta(z-z_{ij})/2 .
\]

这是 \(a^3\) 的系数。采用 CDR，\(\Phi_n\) 用有标号粒子、
\((2\pi)^d\delta^d(q-\sum p_i)\prod_i [d^dp_i\,\delta^+(p_i^2)/(2\pi)^{d-1}]\)。
维数正则化的每个裸 \(g_s\) 另带 \(\mu^\epsilon S_\epsilon^{-1/2}\)，
\(S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}\)，圈测度取 \(d^d\ell/(2\pi)^d\)，
也可按 [JMS](https://arxiv.org/abs/2211.08446v2) 的 convention 将相应因子吸收进 \(J_n^{[l]}\)。
分母来自 \(P_{\mu\nu}\operatorname{tr}[(\gamma\cdot p_1)\gamma^\mu(\gamma\cdot p_2)\gamma^\nu]=4(1-\epsilon)Q^2\)。
若采用四维 Born 分母，整套结果同乘 \((1-\epsilon)\Phi_2(d)/\Phi_2(4)\) 后在极点抵消后取极限。三体时 \(d\Phi_3/\Phi_2=Q^2dx_1dx_2/(16\pi^2)\)。
普通树级 \(q\bar qg\) 的四维平方 \(4(N^2-1)[(1-y)^2+(1-w)^2]/(yw)\) 代入
正好给出系数 \(C_F[(1-y)^2+(1-w)^2]/(yw)\)，参见 [Garland 等](https://arxiv.org/abs/hep-ph/0112081) pp. 2–3 (2.5–2.12)。

下表中 Q 代表所有末态 quark 和 antiquark 的集合。探测对数列依次是 QQ、Qg、gg，总和固定为 \(n(n-1)/2\)。Q 的合并只计数，不表示各对有相同的矩阵元。每个无序不同味集合 \(f<h\) 只求和一次，并在振幅中保留电流耦合两条线的全部可能。

|项|末态|\(S_X\)|对数|结构|角分布状态|
|---|---|---:|---|---|---|
|VV 2×0 + c.c.|\(q\bar qg\)|1|1,2,0|NS + S|NS 三体有限天线与 S 均已投影，详见 [说明](amplitude_qqg.md)|
|VV 1×1|\(q\bar qg\)|1|1,2,0|NS|三体有限天线已求解|
|VV 1×1|\(ggg\)|6|0,0,3|仅 S|全角 GPL 已求解|
|RV 1×0 + c.c.|\(q\bar qgg\)|2|1,4,1|NS + S|S 有闭圈电流，有限，未积分|
|RV 1×0 + c.c.|\(q\bar q Q\bar Q\)，异味|1|6,0,0|NS + S|需联合 RR|
|RV 1×0 + c.c.|\(q\bar q q\bar q\)，同味|4|6,0,0|直项、交换项|需联合 RR|
|RR 0×0|\(q\bar qggg\)|6|1,6,3|NS|尚未全角合并|
|RR 0×0|\(q\bar q Q\bar Qg\)，异味|1|6,4,0|NS + S|需联合 RV|
|RR 0×0|\(q\bar q q\bar qg\)，同味|4|6,4,0|直项、交换项|需联合 RV|
|闭区间 3×0 + c.c.、2×1 + c.c.|\(q\bar q\)|1|1,0,0|NS，S 只在 3×0|仅 \(z=0,1\)|

三阶的 \(g_s\) 次数为两侧各自 \(n-2+2l,n-2+2k\)，合计 6。纯虚两体在开区间贡献为零。
三体、四体、五体逐味和电荷结构见 JMS pp. 10–24，(3.35–3.46)、(3.60–3.61)、(3.68)、(3.75)、(3.80)、(3.87)、(3.91)、(3.95)、§4.2。
另核对 [Gehrmann–De Ridder 等](https://arxiv.org/abs/0710.0346v3) §4，尤其 (4.29–4.33)。兼容色基的共同因子为 \(N-1/N=2C_F\)，乘
\(N^2,1,1/N^2,n_fN,n_f/N,n_f^2\)；用 \(N=C_A,1/N=C_A-2C_F, n_f=2T_Fn_f\) 展开成项目六种 NS 检验基。S 单独提取 \(\kappa\)，它在 \(N=2\) 或 \(\sum e_f=0\) 消失。

## 电荷与同味交换

将两侧振幅沿 cut 缝合后，同一个有向费米子环上有两个电流就给 \(\sum e_f^2\)，其它自由环给 \(n_f\)。两电流落在不同环才给 \((\sum e_f)^2\)。每个只含一个电流的环若有一个 gluon，则色迹为零；两个 gluon 时逆向给负号、色迹对称，相消；三个 gluon 时逆向给正号，
\(\mathrm{tr}(t^at^bt^c)+\mathrm{tr}(t^ct^bt^a)=d^{abc}/2\)。因此在三阶，缝合后的 S 拓扑由恰好三条交换的 gluon 连接两个有电流的环。对每个环上的所有缝合方向和 cut 排列求和，留下对称张量，色收缩用
\(\sum_a t^a_{ij}t^a_{kl}=(\delta_{il}\delta_{jk}-\delta_{ij}\delta_{kl}/N)/2\)
得 \(d^{abc}d^{abc}=(N^2-1)(N^2-4)/N\)。按是否切开两个费米子环及切开几条 gluon 分类，得到表中 S 的全部可能。S 不带额外自由 \(n_f\)。

对异味 \(f<h\)，写 \(J=e_f J_f+e_h J_h\)，其直平方的味数和相当于 \(n_f-1\)，交叉项计入
\(2\sum_{f<h}e_fe_h/\sum e_f^2=N_\gamma-1\)。同味时，对每个有序外部状态都要在振幅层面反对称化。若 \(J_D\) 为固定两条费米线配对且电流可接任一线的和，\(J_E\) 取交换两个 antiquark 的配对，则为 \(J_D-J_E\)。积分中 \(1/(2!2!)\) 乘两份相等的直平方正好给异味延拓中的同味补项。它们把 \(n_f-1,N_\gamma-1\) 的两项各补一个 1。交换干涉缝合为单环，归入 NS，不能径直扔掉。无味标记的 EEC 对交换对称；在角度和能量不对称的其它观测量中，上述消去要求重新核实。

## UV、IR 和展开阶

用 \(b_0=\beta_0/2, b_1=\beta_1/4\)，
\(Z_a=1-b_0 a/\epsilon + a^2 (b_0^2/\epsilon^2-b_1/(2\epsilon))\)。
从裸量 \(U_n^{[l]}\) 恢复时固定 \(\mu=Q\)，令 \(h=(n-2)/2\)。
每个圈阶带 \(Z_a^{h+l}\)，故
\[
J_n^{[1]}=U_n^{[1]}-h b_0 U_n^{[0]}/\epsilon,\quad
J_n^{[2]}=U_n^{[2]}-(h+1)b_0 U_n^{[1]}/\epsilon+
\left(\frac{h(h+1)b_0^2}{2\epsilon^2}-\frac{h b_1}{2\epsilon}\right)U_n^{[0]} .
\]
两体三圈为 \(J_2^{[3]}=U_2^{[3]}-2b_0 U_2^{[2]}/\epsilon+(b_0^2/\epsilon^2-b_1/(2\epsilon))U_2^{[1]}\)。
参照 JMS pp. 5, 25，(3.1–3.4)、(A.1–6)。对已 UV 重整化的振幅不再重复施加。若输入为 Catani 有限余项，需按同一 scheme 重建 \(J^{[1]}=I^{[1]}J^{[0]}+F^{[1]}\)，\(J^{[2]}=I^{[2]}J^{[0]}+I^{[1]}J^{[1]}+F^{[2]}\)。所有集成反项需使用匹配的 d 维自旋平均。

- 开区间三体固定角度的两个末端只有单个软腿，测量能量权重使其可积。一般 NS 的 VV 需要二圈到 \(\epsilon^0\)、一圈到 \(\epsilon^2\)，Born、相空间和投影因子保留至 \(\epsilon^4\) 或直接保留 d 维。S 的三体没有更低阶源，取四维有限项即可。
- RV 固定角度仍有一个未分辨积分，至多新增二重极点。一般一圈振幅的未分辨展开需至 \(\epsilon^2\)，或保留整套因子化未展开对象。RR 最多四重极点，保留精确 d 维树级张量和相空间。闭区间整体包容时最坏极点升至六重。
- 单独列出四夸克 S 的一重极点。JMS 的包容五体余数为 \(7/3-\pi^2/9-\pi^4/135-\zeta_3/2\)，四体为相反数（剥离 \(\kappa\)）。该包容验证不能代替逐角度局域的减除。

直接解析 JMS 的 4 个 FORM 附件，逐项相加得到包容 11 项，\(\epsilon^{-6}\) 至 \(\epsilon^{-1}\) 在形式变量 \(N,n_f,N_\gamma,\pi,\zeta_3,\zeta_5\) 下严格为零，有限项与 (4.1) 完全一致。特别是 \(r_{3,S}=\kappa(11/24-\zeta_3)\)。详见 `src/amplitude_poles.py` 与 `results/amplitude_inclusive_poles.json`，输入文件有 SHA-256 校验。此处验证包容截面的代数和，尚未由振幅独立重算所有积分，也不能据此声称全角 NS 极点抵消。
