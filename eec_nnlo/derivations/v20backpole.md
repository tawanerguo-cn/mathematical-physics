# 背对背端的 RR 与裸 RV 全部负幂

用 \(b=-\epsilon,\ y=1-z,\ \ell=\ln y\)，取 CDR、\(Q=\mu\)、\(a=\alpha_s/(2\pi)\)，输出 Born 归一、对 \(dz\) 的开角谱。RR 为五体树，RV 为**裸四体一圈干涉**，UV 为四体耦合反项，VV 含三体自身的耦合反项。不含端点分布。颜色依次为 FFF、FFA、FAA、FFf、FAf、Fff、S，其中 \(F=C_F,\ N=C_A,\ f=T_Fn_f\)，S 按[全角约定](v20hardpole.md)外乘 \(\kappa\)。

[短表](../results/v20backpole.json)按切口、色名、b 的幂次、y 的幂次、对数次数、常数编号给出有理数。各层缺项为零。完整的[四个负幂表](../results/v20backpole.json.gz)和[前三个负幂的独立表](../results/v20backpole_low.json.gz)均用下式。
\[
 [b^p]A_c=\sum_{n=-1}^\infty y^n
 \sum_{k=0}^{p+5}\ell^k\sum_j a^A_{pcnkj}\,Z_j,\qquad -4\le p\le-1 .
\]
前六个常数是 \(1,\zeta_2,\zeta_3,\zeta_2^2,\zeta_5,\zeta_2\zeta_3\)，其余按 [UV 模块](../src/v20backuv.py)的 BASIS。两表的压缩行存为 \([A,p,c,k,j,P]\)，有理多项式 P 的第 \(n+1\) 项是 \(a^A_{pcnkj}\)。Windows 下色名区分大小写，PowerShell 读取短表需使用 ConvertFrom-Json -AsHashtable。

下表列出 \(y^0\) 的最高对数，最后一栏为单极的次高对数，均为有理数。提取时每个切口保留原来的 \(b\) 符号。

|切口|色|\(b^{-4}\ell\)|\(b^{-3}\ell^2\)|\(b^{-2}\ell^3\)|\(b^{-1}\ell^4\)|\(b^{-1}\ell^3\)|
|---|---|---:|---:|---:|---:|---:|
|RR|FFF|−10|−4|11|16|161/6|
|RR|FFA|−25/2|−24|−71/4|−5/4|493/9|
|RR|FAA|−15/4|−63/4|−195/8|−179/8|223/72|
|RR|FFf|0|0|0|0|−5/6|
|RR|FAf|0|0|0|0|−203/12|
|RV|FFF|20|8|−18|−82/3|−103/3|
|RV|FFA|45/2|47|175/4|64/3|−1013/72|
|RV|FAA|25/4|105/4|333/8|319/8|7693/144|
|RV|FFf|0|0|0|0|5|
|RV|FAf|0|0|0|0|73/6|

Fff、S 在这五栏均为零。单态在 \(y^0 b^{-1}\ell^2\) 的 RR 系数为 \((\zeta_2-1)/4\)，裸 RV 取相反号。

四个负幂均已计算 \(n=-1,\ldots,6\)，前三个负幂另算到 \(n=32\)。短表保留 \(n=-1,0,1\)。RR、RV 在四极仅出现有理数，三极增加 \(\zeta_2\)，二极增加 \(\zeta_3,\zeta_2\ln2\)，单极还出现 \(\zeta_2^2,\ln^4 2,\zeta_2\ln^2 2,\operatorname{Li}_4(1/2)\)。此常数集合由已算各阶统计。三体词表的奇偶性和[四体带权角积分的 Mellin 分析](v20backuv_w.md)分别排除了半整数幂。

## 一　三体算符与独立的前三极投影

输入为[全角负幂](v20hardpole.md)的两条三体算符及原始四体角方程。没有使用待求的背对背五体树或裸实虚的分区数据。记
\[
 R_3=b^{-4}{\cal L}[\mathcal R],\qquad V_3=b^{-4}{\cal L}[\mathcal V].
\]
[三体转换器](../src/v20backpole_three.py)把[全角三体算符表](../results/v20hardpole_gpl.json.gz)的 119 个纯函数逐一定位到 [VV 词表](v20backvv.md)的 296 维算符基中。逐项核对定位后的微分边，随后对 \(v=\sqrt y\) 重做切向取值和实字母变换。\(R_3,V_3\) 各有 258、317 个非零词和有理权的组合。转入 v 字母后所有分子的奇偶性与相应词相同。故两条三体算符的 y 展开都只含整数次幂。[转换结果](../results/v20backpole_words.json.gz)可直接复用 VV 的定阶递推。

为了独立核验带权四体积分，另从[裸一圈未分辨核](../src/v20hardpole_rv.py)的 \(K\) 出发。令 \(S_3=2F+N,\ L=(2F-N)H+N(A+B)\)，其中 \(H,A,B\) 依次为三体的夸克对及两个夸胶边的对数。\(L_2\) 表示将三个对数各自替换成平方后的 L。定义
\[
 \begin{aligned}
 P_G&=S_3+b(L-3F-11N/6)\\
 &\quad+b^2\left[L_2/2+F(13-9\zeta_2)+N(67/9-9\zeta_2/2)\right],\\
 P_D&=f(2b/3-23b^2/9).
 \end{aligned}
\]
把程序 kernel 里为 NLO 有限谱所加的 \(b^2\{(2F+2N)(FJ_F+NJ_N)+4FfJ_f\}\) 撤去，取代为 \((2F+2N)P_G+4FP_D\)。[原四体树](v20backuv.md)记为 \(G=F^2G_F+FN G_A,\ Q=FfD_q+F(F-N/2)E_0\)。这给出
\[
 \mathrm{RV}\doteq_{-2}
 b^{-4}{\cal L}\!\left[K+(2F+2N)P_G+4FP_D\right]
 -b^{-2}\!\left[(2F+2N)G+4FQ\right].
\]
\(\doteq_{-2}\) 只比较 \(b^{-4},b^{-3},b^{-2}\)。这是因为四体的未分辨投影之差在两种末态上分别有限，余下二极只乘外腿 Casimir 数之和。该三体项也变为实字母表，共 111 个非零组合。由此直接求出 \(\mathrm{RV}\) 和 \(I'=V_3-\mathrm{RV}-\mathrm{UV}\)，再由 \(\mathrm{RR}=R_3+I'\) 得 RR 的前三极。该路径不调用带权积分 W，不由四切口总和反解。

## 二　带权四体的两变量连接与切向初值

令 \(W=\sum_{i<j}\int d\Phi_4\,{\cal E}_z s_{ij}^b\mathcal C_{ij}\)。不能在 \(b^0\) 直接把 \(s_{ij}^b\) 替换为 1。边权在软共线区改变发散的量纲，展开后较高次的对数会乘低阶极点。以下计算 \(W\) 到 \(b^1\)。

沿用[四体六边插入](v20fourw.md)的式 (6) 至 (13)，三个标记 \(j=0,5,1\) 各有 \(10\times26=260\) 个周期 \(P_\alpha=b\int_0^1\chi\,dt/(t-\alpha)\)。原归档仅含 k 微分。对 z 微分，先由角方程直接得到 \(\partial_z\chi=bA_z\chi\)，包括外层 \(\partial_z\ln\phi_j\) 的单位阵项。再取
\[
 A_z+\sum_\alpha M_\alpha\frac{\partial_z\alpha}{t-\alpha}
 -\sum_{p\ \mathrm{依赖}\ k}N_p\partial_z\ln p .
\]
[补全程序](../src/v20backpole_anchor.py)逐项检查此差乘 \(z(z-1)\) 后是只含 z 的一次或零次多项式。部分分式只增 \(d\ln z,d\ln(1-z)\)。对移动根的差 \(\alpha-\lambda\) 同样补上纯 z 因子。所得
\[
 dP_\alpha=b\Omega P_\alpha
 +b\sum_{\lambda\ne\alpha}M_\lambda(P_\alpha-P_\lambda)\,d\ln(\alpha-\lambda)
\]
现在同时适用于 \(d_k,d_z\)。标记 \(0,5,1\) 分别有 \(9624,10488,11652\) 条边。[新增矩阵](../results/v20backpole_matrix.json.gz)与[原始矩阵](../results/v20fourw_gauss.json.gz)合并读取。

采用 [UV 展开](v20backuv.md)的 B、L、H 三图，逐图对两个取向 \(k,(1-k)/(1-zk)\) 单独取切向常数。顺序是先令图的小量 e 趋于零，再令图坐标 r 或 u 趋于零，均取对数常数。对 t 的 10 个根记 \(\delta_i=\alpha_i-1\)，下标按原表从零开始。8 和 9 分别是端点根 0、1。其余根在切向顺序下的分组如下。距离组从大到小排列，组内各 \(\delta\) 的首单项相同，系数为 1。

|图|取向|趋于零的距离组|趋于 1 的距离|趋于无穷的距离|
|---|---|---|---|---|
|B、L|原|0125，347|6|无|
|B、L|交换|3457，012|6|无|
|H|原|7，4，3|无|01256|
|H|交换|0，2，1|无|34567|

在反向坐标 \(S=1-t\) 下，把 GPL 反序词按连续块分配给硬区和各距离组。若字母对应更大的距离，它在该小尺度中为零。更小的距离对应 \(dS/S\)。同一尺度用 \(S/\delta=x/(1-x)\) 化为 \(e_0-e_1\) 与 \(-e_1\)，其中 \(e_i=dx/(x-i)\)。硬区中距离趋于 1 的根是原 t 的固定字母 2，不能丢掉。它引入 \(\log2\) 等中间常数。

在 t 的上端，按[四体边界公式](v20fourw.md)式 (7)、(8) 先求 \(\beta_1\)。原始相位和尺度比首单项系数全为 1。\(U(a)\) 在 \(a\to\infty\) 给零，在 \(a\to1^+\) 取正规化端值，在 \(a\to0^-\) 用上面的半轴变换。Gamma 商直接按斜率和指数的有序对 \((s_i,c_i)\) 展开
\[
 [b^m]\log\prod_i\Gamma(1+s_i b)^{c_i}
 =\frac{(-1)^m}{m}\zeta_m\sum_i c_i s_i^m,\quad m=2,3.
\]
本问题各组合的线性 Euler 常数相消。早期实现误换了斜率和指数，独立三体投影在 \(b^{-2}\) 的 \(\zeta_2\) 项检出差异。现有表均按上式修正并重算。随后按四体式 (10) 逐权反演 t 方向的传输，\(\beta_0=T^{-1}\beta_1\)。保留 0、1 的端点逆矩阵项及完整的正则化路径贡献。[18 组初值](../results/v20backpole_seed.json.gz)覆盖三图、两取向与三标记。每个分量均核对 \(\Pi_1\beta_1=0\) 和 \(\sum M_\alpha P_\alpha=0\)。

## 三　四体积分与最终拼装

[四体积分程序](../src/v20backuv_w.py)按上述矩阵传播，用 [260 维源项](../src/v20backuv_wsource.py)和各取向自己的 Jacobian 收缩，再以公共 \(x^\lambda,\ x=(1-k)/k\) 取有限部。两个取向在最后才相加。程序逐标记检查三图相加的调节极点和折叠区的奇次幂。输出变量
\[
 \widehat W=b^2 W/\mathcal P,\qquad
 \mathcal P=e^{-2\gamma_E b}/[(1+b)\Gamma(2+2b)]
\]
从 \(b^0\) 起。所需外因子为
\[
 g_1\mathcal P=1-3b+(7-3\zeta_2/2)b^2
 +(-15+9\zeta_2/2+7\zeta_3/3)b^3+O(b^4).
\]
[拼装程序](../src/v20backpole.py)以[全角插入系数](../results/v20hardpole_exact.json)的 rate_new 计算
\[
 C=\frac{(F l_F+N l_N+f l_f)G+2F l_F Q}{b},\qquad
 I'=b^{-4}g_1\mathcal P\widehat W+C,
 \qquad
 \mathrm{RR}=R_3+I',\quad \mathrm{RV}=V_3-I'-\mathrm{UV}.
\]
所有四个负幂均由此路径给出，独立前三极路径只作比较。由第一节的 \(I'\) 减去 C，再剥掉 \(g_1\mathcal P\) 后，得到[独立的原始插入预测](../results/v20backpole_wcheck.json)。在 \(n=-1,0\) 时 102 个非零系数和全部零项均与[带权四体直接积分](../results/v20backuv_w.json)严格相同。[扩至六阶的表](../results/v20backuv_w6.json)共核对 428 个非零系数，仍然完全相等。四切口之和逐幂、逐色、逐常数为零，此项检查本身对插入没有约束力。

## 四　独立核验与复算

[沿射线的检查](../tests/v20backpole_seed.py)在三图取 \(r=s\) 或 \(u=s\)，取 \(e=s^3,s^2,s^2\)，从双切向常数沿单变量 s 级数传播到 \(s=1/4\)。另一侧在该有限角由原始超几何边界出发，直接解 t 的方程。为避免最靠近 1 的字母限制收敛，在原积分中作
\[
 t=\frac{x}{\lambda+(1-\lambda)x},\qquad
 \lambda=\sqrt{\frac{\rho}{1+\rho}},\quad \rho=\min_{\alpha\ne1}|1-\alpha|.
\]
每个核变为一个移动极点减去共同的 \(-\lambda/(1-\lambda)\) 极点。上端初值变为 \(\lambda^{bM_1}\beta_1\)。从两端及中点分段作局部级数，到有限角比较所有标记与取向。[结果](../results/v20backpole_seed_check.json)中 \(18\times260\times4=18720\) 项的最大绝对差小于 \(1.43\cdot10^{-16}\)。该数值用于检查有限截断，不是严格尾界。

[总测试](../tests/v20backpole_test.py)另用全角初等式在 \(n=-1,\dots,32\) 对所有四个切口比较 \(b^{-4},b^{-3}\) 的 11424 个有理系数，全部相等。各项差和相对于 \(1+|\text{原角结果}|\) 的缩放差见[记录](../results/v20backpole_check.json)。下表是 RR、RV 两者取最大后向上取整的结果，含展开截断和全角原表的数值误差。

|原角 z|前三极截到 \(n=32\) 的绝对差|单极截到 \(n=6\) 的绝对差|单极缩放差|
|---|---:|---:|---:|
|0.95|\(3.95\cdot10^{-12}\)|\(1.34\cdot10^{-3}\)|\(4.21\cdot10^{-6}\)|
|0.99|\(8.55\cdot10^{-11}\)|\(1.79\cdot10^{-8}\)|\(7.99\cdot10^{-11}\)|

~~~python
import v20backpole as h
rr = h.table(0)['RR']
assert rr[-1, 'FFF', 4, 0][1] == 16
p = h.coefficient(0, 'RV', -1, 'FFA', 3)  # index 0 gives -1013/72
q = h.table(32, top=-2)['RV']
~~~

若使用现有归档，前三极可以直接调用上面的接口。单极在新增 n 时须先由四体程序将 \(\widehat W\) 算到该阶。完整生成命令如下。输出文件均在 results，脚本会重建对应的派生表。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20backpole_three.py
python src/v20backpole_anchor.py
python src/v20backpole.py low 32
python src/v20backuv_w.py 0
python src/v20backuv_w.py 6
python src/v20backpole.py 6
python tests/v20backpole_seed.py
python tests/v20backpole_test.py 6
~~~

