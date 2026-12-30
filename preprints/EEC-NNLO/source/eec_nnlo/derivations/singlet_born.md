# 四夸克树级不同电流的干涉核

## 约定与结果

有标号末态取 \(1_q,2_{\bar q},3_Q,4_{\bar Q}\)，
\(q_{\rm tot}=p_1+p_2+p_3+p_4\)，\(q_{\rm tot}^2=Q^2\)。
本节的 \(a,b,c,d,e,f\) 依序表示
\(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34}\)，均保留质量平方量纲。
\(D\) 表示时空维数，Dirac 迹取 \(\mathrm{tr}(1)=4\)。
剥离强耦合、色和电荷后定义

\[
 G_s=-\frac{g_{\mu\nu}}{8}\sum_{\rm spins}J_{12}^{\mu}J_{34}^{\nu *}.
\]

这里未加共轭干涉的第二份，分母 8 保持固定。
令 \(P_{ij}\) 仅交换动量，结果为

\[
 \boxed{G_s=(1-P_{12})(1-P_{34})
 \frac{N_D}{a f(b+c+f)(a+b+d)}},\qquad
 N_D=\frac{D-2}2N+\frac{D-4}4M ,
\]
\[
 \begin{aligned}
 N&=(a+b+e+f)(af-be-cd)-2b(a+d)(f+c)+2ecd,\\
 M&=af(e-3b-c-d)+be(3b-c-d-e)+cd(5b+c+d+e).
 \end{aligned}
\]

分母中 \(b+c+f=(q_{\rm tot}-p_2)^2\)，
\(a+b+d=(q_{\rm tot}-p_4)^2\)。在 \(D=4\) 只取 \(N\)。
\(D=4-2\epsilon\) 时若用维数正则化的 Born 分母，另除 \(1-\epsilon\)，
即将 \(N_D\) 换成 \(N-\epsilon M/[2(1-\epsilon)]\)。
此替换在平方核的归一化时只作一次。

## 干涉迹的计算

令 \(X_i=q_{\rm tot}-p_i\)，\(\Gamma(v)=\gamma^\mu v_\mu\)。初级辐射流是

\[
 V_{ij}^{\alpha\mu}=
 \frac{\gamma^\alpha\Gamma(X_j)\gamma^\mu}{X_j^2}
 -\frac{\gamma^\mu\Gamma(X_i)\gamma^\alpha}{X_i^2},
\quad
 J_{12}^\mu=
 \frac{(\bar u_1 V_{12}^{\alpha\mu}v_2)
       (\bar u_3\gamma_\alpha v_4)}{s_{34}} .
\]

将两对互换给 \(J_{34}\)。两个费米子双线性因子互换为偶排列。
在各腿满足无质量 Dirac 方程时，两辐射图保证
\((p_3+p_4)_\alpha\bar u_1 V_{12}^{\alpha\mu}v_2=0\)
及 \(q_{{\rm tot},\mu}\bar u_1 V_{12}^{\alpha\mu}v_2=0\)。
另一对同理。故极化投影中纵向项不贡献。

第一张辐射图乘另一流第一张辐射图的分子为

\[
 -\tfrac18\operatorname{tr}\left[\Gamma(p_1)\gamma^\alpha\Gamma(X_2)
 \gamma^\mu\Gamma(p_2)\gamma^\beta\right]
 \operatorname{tr}\left[\Gamma(p_3)\gamma_\alpha\Gamma(p_4)
 \gamma_\mu\Gamma(X_4)\gamma_\beta\right].
\]

两迹均有六个 Dirac 矩阵。第二张图的迹可由第一张图反转矩阵次序再作循环置换得到，
分子符号变化全由 \(V\) 的显式相对负号给出。这就生成上式的两个反对称化算符。
计算第一项时把每条迹递推为 15 个配对。第一个矩阵与第 \(j\) 个配对给
\((-1)^j\) 乘两指标度规，再递推未配对部分。取两条迹的 225 项笛卡尔积，将
\(\alpha,\beta,\mu\) 依次收缩，闭合度规链给 \(D\)。仅有三个跨迹指标，
每项至多一个闭合链。其余三组动量的点积各给一个 \(1/2\)。
于是两条迹因子 4、投影 \(-1/8\) 与点积的总常数为 \(-1/4\)。
把 \(X_2=p_1+p_3+p_4\)、\(X_4=p_1+p_2+p_3\) 代回并利用 \(p_i^2=0\)
即得 \(N_D\)。程序独立构造配对并断言与给出的多项式符号相等。

## 电荷、色与对称因子

设 \(T_F=1/2\)，两流拥有相同色张量
\({\cal C}=t^A_{i_1 i_2}t^A_{i_3 i_4}\)，其内积为
\(T_F^2(N_c^2-1)=N_c C_F T_F\)。
耦合和电荷恢复为
\(g_s^2 {\cal C}(e_r J_{12}+e_t J_{34})\)。
异味无序集合 \(r<t\) 的干涉电荷和为
\(2\sum_{r<t}e_re_t/\sum_r e_r^2=N_\gamma-1\)，这里
\(N_\gamma=(\sum e_r)^2/\sum e_r^2\)。
同味时必须加上反对称化的交换图。直项中两种配对各有一次干涉及其共轭，
乘 \(1/(2!2!)\) 恰补上 1。配对之间的交换干涉缝合成一个带两电流的环，另归 NS。
据此将有标号直项延拓为全味，可在树级不同电流平方贡献中使用 \(N_\gamma\)。

在 \(D=4\) 保留强耦合展开变量 \(\alpha_s/(2\pi)\) 的二阶系数，其归一化为

\[
 B_{\text{直项干涉}}[W]=
 \frac{128\pi^4 C_F T_F N_\gamma}{Q^2}
 \int\frac{d\Phi_4}{\Phi_2}\,G_s W .
\]

由 \(g_s^4=[8\pi^2\alpha_s/(2\pi)]^2\)、Born 自旋和 \(4Q^2\) 及核定义中的 8 获得该系数。
保留维数时应按 [amplitudes.md](amplitudes.md) 加上裸耦合维数因子与上述 Born 分母修正。
EEC 中 \(W=\sum_{i<j} x_i x_j\delta(z-z_{ij})/2\)。
\(G_s\) 单独交换任意一对内的两个动量时变号，整对交换时不变。
对 EEC 的对称测量，未加其它关联权重的直项干涉积分因此为零。
三阶的颜色关联软核可以破坏上述单对交换对称性，不能在乘软核前把 \(G_s\) 删去。

## 可复算验证

运行 `python src/singlet_born.py`，产生
[singlet_born.json](../results/singlet_born.json)。函数
`Gs(s12,s13,s14,s23,s24,s34,D=4)` 接受有量纲不变量，也可统一设 \(Q^2=1\)。
程序检查了符号 Wick 迹、两个反对称性和整对交换对称性。
另对三个偶数维度各取 10 个固定种子的无质量相空间点，以 Pauli 矩阵张量积
构造 Clifford 表示。高维矩阵迹分别归一到 4，独立求两条辐射流的复共轭干涉。
Ward 残差为两外腿动量矩阵夹住顶点后，纵向收缩的 Frobenius 范数除以未收缩范数，
此处 \(Q=1\)。

| \(D\) | 最大相对差 | 两个流所有 Ward 残差上限 |
|---:|---:|---:|
| 4 | \(4.31\times10^{-15}\) | \(1.24\times10^{-16}\) |
| 6 | \(1.07\times10^{-14}\) | \(1.00\times10^{-16}\) |
| 8 | \(4.83\times10^{-15}\) | \(9.48\times10^{-17}\) |

这些数值只检验树级核。包含软核的三阶极点或有限项需各自积分验证。
