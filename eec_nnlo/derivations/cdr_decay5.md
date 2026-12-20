# 五体 PP 探测下次级辐射与三胶子顶点的完整自干涉

这里实际去掉了几何调节，保留 CDR。沿用 [四夸克加胶子色分解](abrr.md) 的记号，初级流在 12，探测器恰测 12，$L=p_3+p_4+p_5$，$m=L^2$，$h=(D-2)/2=1-\epsilon$。对每个初级发射位置，取 $S_L,S_R$ 和把三胶子顶点 T 分成的三个 Lorentz 项，计 10 项和 55 个含自乘的无序图对。次级线上发射部分单独给 $C_F^2 f$ 的 $|S_L+S_R|^2$，非 Abelian 列取
$$
 \left|\tfrac12(-S_L+S_R)+T\right|^2-\tfrac14 |S_L+S_R|^2.
$$
使用协变 $-g$，后一列需加入 P 项和交叉项后才有独立物理意义。此处不含不同流位置干涉、交换、虚项、UV 反项。与 [mi3](mi3.md) 的局部图对及 [V](abvp.md) 中的实图有重叠。

## 衰变张量

对 L 的三条子腿全包容时，积分后的两指标仅由 $g^{\mu\nu},L^\mu L^\nu$ 组成。两初级发射图之和满足 $L_\mu J^\mu=0$。因此只需一个横向系数。含全部传播子的自旋和在衰变平均后是 $H R(h)/m^2$，其中 $H$ 为初级流的自旋和，$R$ 的顺序为 FFf、FAf。独立结果为
$$
 R_F=\frac{16h(2h-1)(h^2+1)}{(h-1)^2(2h+1)},\qquad
 R_A=-\frac{4h(2h^4+3h^3-31h^2+28h-6)}
 {(h-2)(h-1)^2(2h+1)} .
$$
[程序](../src/cdr_decay5.py) 按 [原始迹](cdrq5.md) 的分母掩码选择两次含 28 的行，提取两列并恢复未除 Born、未乘耦合的自旋和。取 $m=1$，$a,b,c=s_{34},s_{35},s_{45}$ 服从 Dirichlet$(h,h,h)$，三腿能量分数为 $a+b,a+c,b+c$。在 L 静系放入 $k(1,\mathbf n),k(1,\pm\mathbf n)$ 两个探针。由旋转对称，投影的二 r 阶矩是 Gram 配对除以 $\prod_{j=1}^r(D-3+2j)$，Gram 元为 $x'_i x'_j-2s_{ij}$。余下每个有正负整数幂的单项用
$$
 \langle a^i b^j c^k\rangle=(h)_i(h)_j(h)_k/(3h)_{i+j+k}
$$
作亚纯延拓。先取 $h>2$。四种非等价探针的齐次有理式**完全相等**，记录见 [cdr_decay5.json](../results/cdr_decay5.json)。首轮对零阶整数空积使用 Python 浮点除法，在反平行探针留下 $10^{-17}$ 污染。改用符号整数后通过严格比较。

## Mellin 解

令 $Q^2=1,x=x_1,y=x_2,U=1-y,V=1-x,m=1-x-y+zxy$。按 [初级迹](ibp_pp.md) 有
$$
 H=xy\left[2(D-2)^2(1-z)(U^{-2}+V^{-2})
 +\frac{8(D-2)z(1+m)+4(D-4)(D-2)(1-z)}{UV}\right].
$$
定义 $l=2h+2,c=2h-3,k=1-z$，及
$$
 M(s)=\frac{\Gamma(s)\Gamma(c+1)}{\Gamma(1+c+s)}
 \left[\frac{\Gamma(l-s)\Gamma(c+s)}{\Gamma(l+c)}\right]^2,quad
 u=\frac{(c+s)(l+c-1)}{(c+s-1)(l+c)},\qquad
 v=\frac{(c+1)(c+s)^2}{(c+s+1)(l+c)^2}.
$$
取 $\mathscr I_g=\int_{5/2-i\infty}^{5/2+i\infty}ds\, k^{-s}M(s)g(s)/(2\pi i)$。两列完整答案为
$$
 \boxed{\frac{\mathcal N_5(h)\,b_h(z)\,\mathrm B(2h,h)}{64} R_{F,A}
 \mathscr I_{\,4(D-2)^2(1-z)u+4(D-4)(D-2)(1-z)+8(D-2)z(1+v)}} .
$$
$\mathcal N_5,b_h$ 见 [全维测量](cdr_phase.md)。外层测量给 $1/2$，Born 和强耦合给 $1/32$，三体剩余质量给 $m^{2h-1}$。用 $p=x/(1-x),q=y/(1-y)$ 后，$m=(1-kpq)/[(1+p)(1+q)]$，对 $k>0$ 取 Mellin 变换，积分区为 $kpq<1$，三个 Euler 积分分别给出 M 的三个 Gamma 比。置换 $U^{-1}V^{-1}$ 为 $U^{-2}$ 给 u，m 增幂一次给 v。固定反演直线在从 $h>2$ 到 1 附近始终分离左右极点，$h=2$ 的有理极点需绕过。该解没有未定边界。

三阶极点来自 $R$ 的双极点和 $m^{-1-2\epsilon}$ 的端面。因 $m^{-1-2\epsilon}\sim-\delta(m)/(2\epsilon)$，系数为 $(-2/3,1/3) A_{PP}$，$A_{PP}$ 已剥掉 $C_F$。与旧 [pp 求值器](../src/ibp_pp.py) 的九点最大绝对差 $4.97\times10^{-22}$ 以下。

[Laurent 表](../results/cdr_decay_pp.json) 使用半径 $1/64$ 的复 $\epsilon$ 圆上 Cauchy 取系数。两组梯形离散、竖线截断和工作精度的改变只用作数值比较。$z=1/2$ 时，从 $\epsilon^{-3}$ 至 $\epsilon^0$ 依次为

|列|三重极点|二重极点|一重极点|有限部|
|---|---:|---:|---:|---:|
|FFf|−0.157921481950|−2.04466426110|−13.2059409070|−57.0623929400|
|FAf|0.078960740975|0.844670463355|4.18428204832|11.9140026234|

[独立复算](../results/cdr_decay_check.json) 在 $D=10$ 用 96 阶 Jacobi 积分直接算 x 和 $v=y(1-zx)/(1-x)$，三个角的最大相对差 $1.78\times10^{-15}$。初始检查漏了 $dy/dv$ 的一次 $1-x$，曾得到 $O(1)$ 偏差，保留失败日志。另一路用原始 55 图对分子，不经过 R 和 H。八维 Sobol 序列采样 x、v、三体 Dalitz 平面及两条正交方向在测量平面内的投影，16 个 scramble 各 $2^{13}$ 点。六个比较的最大差为 1.66 个统计标准误。两路仍共享输入迹，不能检验上游振幅的所有错误。

复算用 python src/cdr_decay5.py，python src/cdr_decay_mb.py 和 python src/cdr_decay_check.py。
