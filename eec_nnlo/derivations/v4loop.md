# 四体实虚干涉的张量积分和角投影

沿用 [约定](conventions.md) 和 [一般维相空间](cdr_phase.md)。这一页保留未重整化圈图。已重整化的 [三体 VV](ibp_vv.md) 不能再加三体反项。四体还须单独加 [耦合反项](v4b.md)。表的约定在 [数据接口](../data/v4contract.txt)，另一个 \(q\bar qgg\) 矢量单态输入为 v4test_box_kernel.json.gz。三张表的覆盖面见 [清单](../results/v4inventory.json)。

## 1. 从回路到单纯形

\(s_{ij}=2p_i\cdot p_j,\ q^2=1,\ H=D/2=h+1=2-\epsilon\)。去掉逆外传播子和行权后，设单项分子为 \(P(\ell)\)，分母为 \(\prod_{a=1}^N[(\ell+Q_a)^2+i0]\)，\(Q_a\) 是依嵌套掩码累加的外动量。先做实部前的解析延拓。引入 \(\alpha_a\ge0,\ \sum\alpha_a=1\)，令
\[
 T=\sum_a\alpha_aQ_a,\quad
 {\cal F}=\sum_{a<b}\alpha_a\alpha_b(Q_a-Q_b)^2,\quad
 \sum_a\alpha_a(\ell+Q_a)^2=(\ell+T)^2+{\cal F}.
\]
所有质量平方非负，\({\cal F}\le1/2\)。恒零者为无标度圈。以 \(d^D\ell/(i\pi^{D/2})\) 积分，Schwinger Gaussian 的 \(2m\) 阶矩给
\[
 \operatorname{Re} I[P]=\cos(\pi\epsilon)\sum_{m\ge0}\frac{\Gamma(N-H-m)}{m!}
 \int_{\Delta_{N-1}}d\alpha\,{\cal F}^{H+m-N}
 \left[(\square_\ell/4)^mP\right]_{\ell=-T}.
\]
单纯形的体积是 \(1/(N-1)!\)。相位来自 \((-1)^{N-m}\operatorname{Re}(-{\cal F}-i0)^{H+m-N}\)，对实维数等于 \(\cos(\pi H){\cal F}^{H+m-N}\)。对复维数取上下边值的半和。Schwinger 推导可先对传播子用独立复幂并作欧氏延拓，也可先对固定非零 \({\cal F}\) 作维数正规化的张量积分。此后才进入大 \(h\) 的参数收敛域。大 \(h\) 并非原始 Minkowski 圈动量的 UV 收敛域。

设 \(u=\ell^2,v_i=2\ell\cdot p_i\)。链式法则和 \(p_i^2=0\) 给
\[
 \square_\ell/4=u\partial_u^2+H\partial_u+\sum_i v_i\partial_{uv_i}
           +\sum_{i<j}s_{ij}\partial_{v_i v_j}.
\]
最后代入 \(u=\sum \alpha_a Q_a^2-{\cal F},\ v_i=-2T\cdot p_i\)。在行权中已经乘过干涉的 2、固定 Born 自旋分母 \(1/4\)、耦合换算 \(1/8\) 和相同粒子因子。还须乘
\[
 {\cal N}_{RV}=\frac{e^{3\gamma_E\epsilon}}{h}
 \frac{\Gamma(h)^2}{\Gamma(2h)^2}.
\]
其中两个角相空间因子来自 \(d\Pi_4\)，一个耦合因子来自圈。独立的 [单纯形 IBP](v4q.md) 先约去 \(\ell^2\) 再移维，允许与上式整图比较。

## 2. 逐级精确的外相空间投影

[程序](../src/v4loop.py) 按 \(J\) 对每个外部逆质量和逆能量用 \(G_J\)，并按 \(L\) 截断
\[
 {\cal F}^{-a}=\sum_{r\ge0}\frac{(a)_r}{r!}(1-{\cal F})^r,\qquad
 a=N-2-m+\epsilon.
\]
提出 \(\Gamma(\epsilon)\cos(\pi\epsilon){\cal N}_{RV}\) 后，余系数为 \((\epsilon)_{N-2-m}\)，负下标按 Gamma 比延拓。每项执行 \(\alpha^\nu\mapsto\prod_i\nu_i!/(N-1+|\nu|)!\)。利用全角探测器求和的 \(S_4\) 置换不变性，只保留六变量多项式每个轨道的首项并加总系数。单独的指定探测器对不能这样做。再以 [四体投影](cdr_phase.md) 化为 Gauss 函数。若 \(\Re h>6\)，所有圈的 \(\Re a<0\)，二项式系数绝对可和，外部至多六个分母由单个两体质量的负六次幂控制。于是可在此域逐级去调节。处理真实 Laurent 系数时另有 [无截断级数](v4toric.md)。

在 \(D=10\)，\(a\le0\) 整数，圈参数幂完全是多项式。[全图比较](../results/v4comparison.json) 在三个有理事件同时去掉两个调节，同全维 IBP 在特殊维数逐色作严格等式比较。先除去共同的 Gamma 因子，拿到的是该点的归一化值，不能理解为十维裸振幅有限。另在外部 \(J=1,2\) 计算角表 v4loop_{q,g,s}10 与相应 j2 版本，记录 24 个包容积分和 216 个内角值。第二个包容检验用 Lorentz 锥 Laplace 法。对边指数 \(m_e\)，总次数 k、点上度数 \(d_i\)，
\[
 \frac{\int d\Pi_4\prod s_e^{m_e}}{\int d\Pi_4}
 =\frac{\prod_i(2h)_{d_i}}{2^k(4h)_k(3h)_k}
   \left\langle\prod_{i<j}(1-\mathbf n_i\cdot\mathbf n_j)^{m_{ij}}\right\rangle.
\]
平均为独立单位方向。证明为在四个自由壳上积分乘 \(e^{-\sum E_i}\)，逐腿球面积分给分子，先积总动量的质量和整体快度给分母。见 [独立求值](../src/v4phasecheck.py)。角值用 Gauss 函数和整数参数 Euler 积分有限求和对比。两者共用上游迹。

## 3. 保留一般维数的重构

固定 \(J=1,L=2\)。每个 D 幂 p 的回路项，乘 \(h\) 后的分子次数不超过 \(p+N-2+L\)。理由为第 m 次 Laplacian 至多带 m 个 D，Gamma 比的次数是 \(N-2-m\)，唯一可能的负下标是泡的 \(-1\)，分母正是 \(-h\)。二项式最多再带 \(L-1\) 个 D。角投影前的最大质量次数 M 用 \(\sum e_{ij}+e_u+\sum e_{v_i}+L-1\) 上界。球面每次配对只除一个 \(2h+1+2j\)。两个 Beta 商的 \(3h+1\) Pochhammer 相消，故公分母可取
\[
 h\prod_{j<\lfloor M/2\rfloor}(2h+1+2j)\,(5h+2)_{2M},\quad j\ge0.
\]
记次数为 d，最终各分子次数不超过上面的回路界加 \(d-1\)。[重构代码](../src/v4interp.py) 对四夸克、双胶子非单态和单态依次取 \((M,\deg_{\max})=(5,21),(6,24),(6,21)\)，每个多项式在次数上界加一的点数上重构。三个额外 \(h=7/9,13/8,25/2\) 作逐项验证。归档 v4interp_q2、g2、s2 中的下标为 L，共用分母以升幂有理对存储。固定阶表不能直接取四维物理极限。例子是四夸克 Fff 在这一阶的截断多项式会丢失裸泡的真实极点。
