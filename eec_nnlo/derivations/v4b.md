# 四体树的全色 CDR 系数与三阶耦合反项

沿用 [约定](conventions.md) 和 [一般维数测度](cdr_phase.md)，固定 $Q=\mu=1$、$D=4-2\epsilon$、$h=1-\epsilon$、$f=T_F n_f$。本页只取 $0<z<1$，有序探测器，无端点分布。用 $B_4$ 表示二阶四体树的角系数，$B_3$ 表示二阶已 UV 重整的三体一圈干涉。

- [树核](../src/v4b_tree.py) 和 [解析项表](../data/v4b_tree.json) 保留一般 $D$ 和所有物理内线分母。
- [直接双胶子投影](../results/v4b_gg.json) 给出 $B_{4,gg}$ 从双极点到 $\epsilon^1$ 的独立四维积分。下文明确给出角度任意时的有限积分和边界。积分的数值表有截断误差。
- [全色组合](../results/v4b_uv.json) 还用到 [四夸克投影](../results/v4f_bare.csv) 及 [NLO 匹配](../results/v4b_match.json)。给出 $B_4$ 和三阶中乘在 $B_4$ 上的 UV 反项到有限项。已经做过 UV 重整的 RV 不得再加本项。完整 RV 还需其余一圈振幅，完整三阶还需所有其余切割。

## 一、归一化与迹

取 $d\Pi_4=(2\pi/\Phi_2)^2d\Phi_4/\Phi_2$，$\Phi_2=(4\pi)^\epsilon\Gamma(h)/(8\pi\Gamma(2h))$。下文核已除固定 Born 自旋 4 和耦合换算 $2^2$，颜色除 $N_c$，并取出 $a^2$ 和相同的 Born 电荷和。角投影时乘
\[
 {\cal N}_4=h^{-1}\left[e^{\gamma_E\epsilon}\Gamma(h)/\Gamma(2h)\right]^2.
\]
这将 Born 自旋改为 $2(D-2)$，且每个 $g_s^2/a=8\pi^2 e^{\gamma_E\epsilon}(4\pi)^{-\epsilon}$ 与测度的比值恰为上式方括号除以 2。探测器为六个无序对之和，每对 $x_i x_j\delta(z-z_{ij})/2$。

先令 $p_1,p_2$ 是初级夸克、反夸克，$k=p_3,l=p_4$，$L=k+l$，$j=s_{34}$。以 $\Gamma(v)=\gamma\cdot v$，$P(v)=\Gamma(v)/v^2$，$H$ 为电流的 Dirac 顶点。两端夹 $\bar u_1,v_2$ 的矩阵记为
\[
\begin{aligned}
 J(A)&=A P(p_1+L)H+H P(-p_2-L)A,\\
 D_{34}&=\gamma^\mu P(p_1+k)\gamma^\nu P(p_1+L)H
 +\gamma^\mu P(p_1+k)H P(-p_2-l)\gamma^\nu
 +H P(-p_2-L)\gamma^\mu P(-p_2-l)\gamma^\nu,\\
 V_\rho^{\mu\nu}&=g^{\mu\nu}(k-l)_\rho+
 \delta^\nu_\rho(k+2l)^\mu-\delta^\mu_\rho(2k+l)^\nu,\\
 M&=D_{34}-J(\gamma^\rho)V_\rho^{\mu\nu}/j,\qquad
 N=D_{43}+J(\gamma^\rho)V_\rho^{\mu\nu}/j.
\end{aligned}
\]
$D_{43}$ 同时交换动量和指标。两种色序 $t^a t^b,t^b t^a$ 的对角内积为 $C_F^2$，交叉内积为 $C_F(C_F-C_A/2)$，所以双胶子项
\[
 G_F=|M+N|^2/32,\qquad G_A=-\operatorname{Re}(M,N)_{\rm phys}/32 .
\]
分母 32 含 $1/2!$。实现用 $-g$ 协变和。由外线 Dirac 方程，$J(\Gamma(L))=0$，$k_\mu M^{\mu\nu}=J(\Gamma(k))l^\nu/j$，$l_\nu M^{\mu\nu}=-J(\Gamma(l))k^\mu/j$，$N$ 的两个收缩符号反转。以另一胶子动量作轴矢量代入物理偏振和，两个非横向交叉项给出
\[
 32 G_A=-\operatorname{Re}(M,N)_{\rm cov}
     +2\operatorname{Re}(J(\Gamma(k)),J(\Gamma(l)))/j^2 .
\]
第二项等价于两个有向鬼切割。这里 $J$ 的内积仍对光子取 $-g$。$G_F$ 两个 Ward 余项都抵消。

四夸克记 $T=J(\gamma^\rho)(\bar u_3\gamma_\rho v_4)/j$，$T_{ij}$ 表示交换初级线标号后的同一流，$T=T_{12}$。$C_F f$ 对应 $D_q=|T|^2/16$。对带对称测量的全部味求和，同味直配的四个平方和 $1/(2!2!)$ 相消。不同电流双迹的干涉依 [电荷共轭恒等式](singlet_born.md) 积分为零。取 $C_F(C_F-C_A/2)$ 伴随
\[
 E=-\operatorname{Re}(T_{12}+T_{34},T_{14}+T_{32})/32 .
\]
负号来自费米交换，分母来自 $2/(2!2!\cdot16)$。以 $E_0=-\operatorname{Re}(T_{12},T_{14})/8$ 为代表项，$E$ 是其在恒等、$(12)(34)$、$(13)(24)$、$(14)(23)$ 下的平均。后两条费米线缝合成同一条迹。另一种 [交换约定](exch.md) 用 $C_F(C_A-2C_F)$，对应核为 $-E/2$。最后三列为
\[
 (FF,FA,Ff)=(G_F+E,\ G_A-E/2,\ D_q).
\]

项表的每行给出类别、$D$ 幂、四个内线的位掩码、以 $(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$ 排列的幂次与整数系数。掩码第 $i-1$ 位表示 $p_i$。每项再除 128，分子都是三次齐次式，保留 196 行。表中交换用 $E_0$。函数 at 返回 $G_F,G_{A,\rm cov},G_{A,\rm ghost},D_q,E_0$，raw 返回 $G_F,G_A,D_q,E$，numeric 合为三列，poly(D,J) 用同一规则把每个 $1/s_I$ 替换为 $\sum_{k=0}^{J-1}(1-s_I)^k$ 后输出有理多项式。有限 $J$ 时仍按协变加鬼切割取和，此时 Ward 恒等式不能用来改动分子。

[独立核验](../src/v4b_check.py) 直接构造 $D=4,6,8,10$ 的 Clifford 矩阵和正能量旋量，用物理偏振和验证未替换的树，另以协变和与鬼项验证 $J=1,2$。每条闭合自旋迹乘 $4/2^{D/2}$，交换干涉只有一条迹。最大 $|\Delta|/(1+|\mathrm{ref}|)<1.54\times10^{-14}$。还在六个独立不变量的有理函数域中逐项与 EERAD3 本地归档 src/core/ants.f 第 790–946 行及 [C40](../src/exch_kernel.py) 比较，四维恒等式为
\[
 G_F=\widetilde A_4^0/2,\quad
 G_A=(A^0_{34}+A^0_{43}-\widetilde A_4^0)/4,\quad
 D_q=B_4^0,\quad E_0=2 C_4^0 .
\]
这里 $A,B$ 采用该源文件的未除 $s_{1234}$ 形式，$s_{1234}=1$。独立参考约定见 [天线原文](https://arxiv.org/abs/hep-ph/0505111) 式 (5.27)、(5.28)、(5.37)、(5.42) 及第 9 节。数值和符号核验详见 [记录](../results/v4b_check.json)。

## 二、双胶子的全角度扇区

固定一个测量对，把它放在第 1、2 位。此节的标号是运动学槽位，和前节的粒子种类分开。将 $G_F,G_A$ 各自对夸克、反夸克占据的六种无序槽位求和，得到对全排列不变的核 $K$。两种次序和两个胶子的次序已由自身对称性计入。这样同时实现了六个测量对之和。

令 $x\ge y$ 是两个探测器能量分数，$r=y/x$，$m$ 是余下两体的总质量平方。解出
\[
 d=\sqrt{(1-r)^2+4r(1-z+zm)},\quad
 x=\frac{2(1-m)}{1+r+d},\quad y=rx,\qquad dx\,dy=\frac{x}{d}\,dm\,dr .
\]
写 $g=zxy,A=x-g,B=y-g$。余下两体静系中两个探测方向夹角的一半余弦变量为 $Z=gm/(AB)=zm/(1-z+zm)$，即 $Z=(1-\cos\theta)/2$。以角平分线为北极，在球面上作球极投影，探测器落在横坐标 $\pm t$，$Z=4t^2/(1+t^2)^2$，第三条腿的坐标为半径 $R$ 和方位角 $\phi$。于是
\[
 t_0=\frac{\sqrt z}{1+\sqrt{1-z}},\quad
 m=\frac{4(1-z)t^2}{z(1-t^2)^2},\quad
 s=\tan(\phi/2),\quad C=\frac{4Rt s^2}{1+s^2},\quad L=(1+t^2)(1+R^2),
\]
\[
 u=\frac{(R-t)^2+C}{L},\quad v=\frac{(R+t)^2-C}{L},\quad
 S(u,v)=(g,Au,A(1-u),Bv,B(1-v),m).
\]
交换余下两腿可折叠到 $R\le1$，$x\ge y$ 再给一倍，总因子 4。方位积分折叠到 $s\in[0,1]$ 后必须保留 $K_\Sigma=K(S(u,v))+K(S(v,u))$ 两项，因为 $x,y$ 已排序。角平均采用 $w=R^2/(1+R^2)$ 的 $\mathrm{Beta}(h,h)$ 密度和 $\sin^{-2\epsilon}\phi\,d\phi/\mathrm B(1/2,1/2-\epsilon)$。这也说明维数延拓仍保留方位关联。

取 $\eta=(1+t_0)/2$，所有新变量 $X,Y,\beta,r$ 独立取 $(0,1)$。前四张图由 $\lambda=-t_0,\eta-t_0$ 和 $(\delta,s)=(Y,Y\beta),(Y\beta,Y)$ 分别选取，其余两张见表。$J$ 表示 $(t,R,s)$ 对 $(X,Y,\beta)$ 的绝对 Jacobian。

| 区域 | $t$ | $R$ | $s$ | $J$ |
|---|---|---|---|---|
| 内侧四张 | $t_0 X$ | $t+\lambda X\delta$ | 如上 | $t_0 X\lvert\lambda\rvert Y$ |
| 中间 | $t_0 X Y$ | $\eta X$ | $\beta$ | $t_0\eta X$ |
| 外侧 | $t_0Y$ | $\eta+(1-\eta)X$ | $\beta$ | $t_0(1-\eta)$ |

前四张图覆盖 $0<R<\eta t/t_0$，中间图覆盖 $\eta t/t_0<R<\eta$，外侧图覆盖其余区间。软极限在前五张图的 $X=0$，共线在各图 $Y=0$。总归一化中有
\[
 {\cal N}_4\frac{\pi}{\mathrm B(h,h)^2\mathrm B(1/2,1/2-\epsilon)}
 =\frac{e^{2\gamma_E\epsilon}4^{-\epsilon}}{(1-\epsilon)\Gamma(1-2\epsilon)}.
\]
定义
\[
 W=\frac{4(xy)^2 x}{2d}\,\frac{2m(1+t^2)}{t(1-t^2)}
 J\,\frac{2R}{(1+R^2)^2}\frac{2}{\pi(1+s^2)}XY,\qquad
 \Lambda=\frac{4z(1-z)m(xy)^2w(1-w)\sin^2\phi}{X^4Y^2},
\]
\[
 F(X,Y)=W K_\Sigma
 \frac{e^{2\gamma_E\epsilon}\Lambda^{-\epsilon}}{(1-\epsilon)\Gamma(1-2\epsilon)}.
\]
这里隐去 $\beta,r,z,\epsilon$，各图分别定义 $F$。因而 $B_{4,gg}$ 就是各图 $\int_0^1 dr\,d\beta$ 下的下式之和
\[
\begin{aligned}
 &\frac{F(0,0)}{8\epsilon^2}
 -\frac1{2\epsilon}\int_0^1\frac{dX}{X}X^{-4\epsilon}[F(X,0)-F(0,0)]\\
 &-\frac1{4\epsilon}\int_0^1\frac{dY}{Y}Y^{-2\epsilon}[F(0,Y)-F(0,0)]\\
 &+\int_0^1\frac{dX\,dY}{XY}X^{-4\epsilon}Y^{-2\epsilon}
 [F(X,Y)-F(X,0)-F(0,Y)+F(0,0)] .
\end{aligned}
\]
这从 $\operatorname{Re}\epsilon<0$ 的普通积分逐项减去两条边界得到。取含 $\epsilon^1$ 的系数只需角点的三阶、边的二阶及内部的一阶。乘在 $W K_\Sigma$ 上的因子的对数前三项依次为 $1-\ln\Lambda,\ 1/2-\pi^2/3,\ 1/3-8\zeta_3/3$。外侧图 $F(0,Y)=0$，其中 $X^{-1-4\epsilon}$ 与 $\Lambda$ 的相应因子约去。边界一律取同图内部极限。

## 三、幂计数与可积性

使用 [精确多项式消元](../src/v4b_codegen.py) 消去树分子中的赝双极点。回到粒子种类顺序，取 $(a,b,c,d,e,j)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$，$U=b+c+j,V=d+e+j$。一般 $D$ 的约化形式是
\[
 G_F=\frac{P_F}{bcde\,U^2V^2},\quad
 G_A=\frac{P_A}{bcdej\,U^2V^2}
 +\frac{h^2(be-cd)^2\sum s_{ij}}{j^2 U^2V^2}.
\]
$P_F,P_A$ 的 $\epsilon$ 次数最多三。程序按每个 $\epsilon$ 次数通分，所有多项式整除均核查余数为零，并把改写成 $b+c,d+e,bc,de,be+cd$ 的结果回代核对。分离的双极点是自旋关联项。放入运动学槽位时，六种 $(be-cd)^2$ 化成下列三项各两次
\[
 (AB)^2 (u-v)^2,\quad (AB)^2 [Z-(1-u)v]^2,\quad
 (AB)^2 [Z-u(1-v)]^2.
\]
代码以 $u-v=-4Rt\cos\phi/L$，$v-Z=[(R-t)(R+3t-4t^2(R+t)/(1+t^2))-C]/L$ 先提取退化因子，再作浮点运算。

以下上下界常数可依赖固定的 $0<z<1$。记 $H_0=1-m$，$U_0=X^2,V_0=Y^2$，外侧图在计幂时令 $U_0=1$ 并保留一个额外的 $X$。内侧 $\theta=0$，其余 $\theta=1$。取 $(i,j)=(1-\theta,0)$ 或 $(0,1-\theta)$ 对应两种方位折叠结果。则
\[
 \begin{aligned}
 S &\asymp (H_0^2 r,\ H_0 U_0 V_0^i,\ H_0,\ H_0 r U_0 V_0^j,\ H_0 r,\ U_0 V_0^\theta),\\
 (1-x_1,1-x_2,1-x_3,1-x_4)
 &\asymp (r+U_0 V_0^\theta,\ 1,\ H_0,\ H_0(r+U_0 V_0^i)),\\
 W &\lesssim H_0^5 r^2 U_0^2 V_0 .
 \end{aligned}
\]
例如 $1-x_4=g+Au+Bv$，$1-x_1=m+B$，均为正数之和。三种关联平方上界是 $O(H_0^4r^2 U_0^2 V_0^\nu)$，依次 $\nu=\theta,i,j$。对每个多项式的单项式分别验证
\[
 H_0^l r^a U_0^b V_0^c(r+U_0)^p(r+U_0 V_0)^q,\quad
 \min(l,a,b,c,a+b+p+q,a+c+q)\ge0.
\]
因为 $p,q\le0$，把 $r$ 按 $U_0 V_0,U_0$ 两个断点分三段即得有界性。[程序](../src/v4b_bound.py) 对每组 $\theta$ 和折叠方向各检查 6336 次，共 25344 次；$l\ge1$。结果见 [证书](../results/v4b_bound.json)。

对固定内点 $(r,\beta)$，先按上述指数剥掉 $X,Y$ 的公共幂。各图中剩下的是光滑函数与端点对数的乘积。外侧图的额外 $X$ 和 $\ln X$ 幂在 $X=0$ 按连续极限处理。说明减除后仍可逐系数积分的一种方法如下。先在前五图 $X,Y<1/2$ 取 $F$ 的某个 Taylor 系数。上界只含 $|\ln r|,|\ln\beta|$ 的有限次多项式。其一阶偏导和混合偏导最坏另乘固定的 $r^{-M}$，因为仅剩的危险正分母为 $r+U_0$ 或 $r+U_0V_0$ 型，方向余弦分母在各图的共线因子提取后有正下界。于是双差分另有 $\min(1,XY/r^M)$ 型上界。取任意 $0<\delta<1/(M+1)$，用 $(XY/r^M)^\delta$ 控制，合并 $1/(XY)$ 后仍绝对可积。单差分同理。仅靠近一条零边时，另一个坐标在 $[1/2,1]$，同样的估计允许附带 $|\ln(1-X)|,|\ln(1-Y)|$ 的有限次幂，来自 $m=1$ 或 $R=0$。角点之外这类对数本身可积。外侧图 $X$ 的额外因子已使对应的单端点可积。也可以在足够小的 $|\epsilon|$ 圆盘把对数估计放宽为任意小的负幂，并相应减小圆盘。这样固定内角的减除式给出原积分的唯一局部亚纯延拓。计幂未给 $z=0,1$ 处的一致估计。

## 四、NLO 匹配及三阶 UV 反项

用 [三体一圈干涉](ibp_vv.md) 的 $F_\epsilon,M$ 及有限核 $H_F,H_A$，令 $Y,Z,W$ 为 $s_{qg},s_{\bar qg},s_{q\bar q}$。三体相空间单积分的三列输入分别为
\[
 M\left[
 \left(-\frac{2}{\epsilon^2}+\frac{2\ln W-3}{\epsilon}\right)F_\epsilon+H_F,\quad
 \left(-\frac{1}{\epsilon^2}+\frac{\ln(YZ/W)-11/6}{\epsilon}\right)F_\epsilon+H_A,\quad
 \frac{2}{3\epsilon}F_\epsilon\right].
\]
写 $[B]_k=[\epsilon^k]B$。以 [已复现 NLO](nlo.md) 作为独立输入，在开角有
\[
 [B_4]_k=\delta_{k0}B_{\mathrm{NLO}}-[B_3]_k,\qquad k=-2,-1,0 .
\]
这一步单独不能确定 $[B_4]_1$。上文的直接积分在低阶提供独立交叉检验，下一阶提供新增数据。[匹配代码](../src/v4b_match.py) 还用含有限 $\epsilon$ 的 [三体 Born](../src/ibp_three.py) 检查 $-2$ 极点和 $Ff$ 列至 $\epsilon^1$。表中单积分采用双指数网格，记录加密变化。

在 $a=\alpha_s/(2\pi)$ 下，约去 $\overline{\rm MS}$ 公因子后的耦合为 $a_0=a(1-a\beta_0/(2\epsilon)+O(a^2))$，$\beta_0=(11C_A-4f)/3$。四体树的幂是 $a_0^2$，所以必须用
\[
 C_{4,\mathrm{UV}}=-\frac{\beta_0}{\epsilon}B_4 .
\]
若 $B_4=(P,Q,T)$，则依次按 $FFF,FFA,FAA,FFf,FAf,Fff$，六色为
\[
 \frac1{3\epsilon}(0,-11P,-11Q,4P,4Q-11T,4T).
\]
单独的 UV 项在 $FFF$ 恒为零，不预言该色的其它图。有限项用的是 $[B_4]_1$。组合表优先采用匹配给出的 $-2,-1,0$，$+1$ 采用双胶子与四夸克直接积分，记录两路低阶之差。

九个角点上，直接全树和匹配在 $-2,-1,0$ 的最大 $|\Delta|/(1+|\mathrm{ref}|)<2.63\times10^{-7}$。例如 $z=1/2$，
\[
 [B_4]_1\simeq(319.7273,\ 1032.1540,\ -165.9424),\qquad
 [C_{4,\mathrm{UV}}]_0\simeq(0,-1172.33,-3784.56,426.30,1984.66,-221.26).
\]
双胶子直接积分采用每维 $n=14,20,28$ 的 Gauss–Legendre 网格。$X,Y$ 用 $x^3(10-15x+6x^2)$，$\beta,r$ 分别用三次、四次幂映射。边界极限在代码中以 $10^{-15}$ 代入已提取奇异因子的表达式，另以 $10^{-13}$ 检查敏感性。这只用于求积，解析表达式中的边界取精确极限。$z=1/2$ 处 $n=28$ 减 $n=20$ 的双胶子 $[B_4]_1$ 两列变化约 $0.0004,-0.0128$；$z=0.99$ 约为 $0.56,0.23$。网格差没有严格误差界含义。任意更靠近端点的角度应自行加密并核查低阶匹配。可用 [代码](../src/v4b_grid.py) 的 build(extended=True) 启用长双精度核。数值积分并未化成已知函数的闭式。

## 复算

在项目目录，从已准备好依赖及 EERAD3 归档的环境执行。最后一项组合还需四夸克投影产生的 v4f_bare.csv。

~~~bash
export PYTHONPATH=build/lib:src
export OPENBLAS_NUM_THREADS=1
python src/v4b_tree.py
python src/v4b_check.py
python src/v4b_bound.py
python src/v4b_match.py
python src/v4b_grid.py
python src/v4b_uv.py
python tests/v4b_test.py
~~~
