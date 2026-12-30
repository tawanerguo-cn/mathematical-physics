# 四体树全色共用的三图坐标与解析留数

本节处理开区间的四体树 $B_4(z,\epsilon)$ 和由它产生的完整三阶耦合反项 $C_{4,\mathrm{UV}}$。归一化取 [项目约定](conventions.md) 和 [原始 CDR 迹](v4b.md) 第一节。$Q=\mu=1$，$D=4-2\epsilon$，$h=1-\epsilon$，$a=\alpha_s/(2\pi)$，$\sigma_0$ 为 Born 截面。有序对在开区间给每个无序对 $x_i x_j/2$。本方法直接求出各色 $\epsilon^{-2},\ldots,\epsilon^1$ 的有限积分，边界在坐标轴上代数求值，全程不拟合 NLO 结果。下文数值仅用于验证，未化为已知函数的闭式。已做 UV 重整的 RV 或已匹配的天线余项不能再加本反项。

## 1. 全排列与树核

按粒子种类排序，以 $(a_{12},b,c,d,e,j)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$ 简记不变量，令 $U=b+c+j,V=d+e+j,T'=a_{12}+b+d$。记 $G_F,G_A$ 为双胶子，$D_q,E_0$ 为四夸克直接项和交换代表项。由 [196 行原始迹](../data/v4b_tree.json) 分次通分，先提取自旋关联
\[
 \Sigma=\frac{(be-cd)^2\sum_{i<k}s_{ik}}{j^2U^2V^2}.
\]
在归一化相空间 $\sum s_{ik}=1$。四核成为
\[
 G_F=\frac{P_F}{bcde\,U^2V^2},\qquad
 G_A=\frac{P_A}{bcdej\,U^2V^2}+h^2\Sigma,\qquad
 D_q=\frac{P_D}{j\,U^2V^2}-2h\Sigma,\qquad
 E_0=\frac{P_E}{dj\,UT'V^2}.
\]
$P$ 的 $\epsilon$ 次数至多三。[生成程序](../src/v5uvgen.py) 及 [双胶子消元](../src/v4b_codegen.py) 通过有理多项式整除和回代得到这些分子。

以下改为运动学槽位，探测腿固定在 1、2。每个核取
\[
 K_i(S)=\tfrac14\sum_{\sigma\in S_4} i(\sigma S),\qquad i\in\{G_F,G_A,D_q,E_0\}.
\]
这对每个无序测量对平均两条测量腿和两条剩余腿各自的次序，计入全部六个测量对。$E_0$ 原来所需的四种配线平均已包含于该和。前三核可用六种排列求和，$E_0$ 在 $2\leftrightarrow4$ 下不变，故可用十二种排列之和除以二。

## 2. 坐标覆盖与 Jacobian

令 $m=s_{34}$，取 $x\ge y$，$r=y/x$，则 $m=1-x-y+zxy$ 给出
\[
 \Delta=\sqrt{(1-r)^2+4r(1-z+zm)},\quad
 x=\frac{2(1-m)}{1+r+\Delta},\quad y=rx,\qquad
 |dx\,dy|=\frac{x}{\Delta}\,dm\,dr.
\]
在 34 静系内，令 $g=zxy,A=x-g,C=y-g$。探测方向的半角变量 $Z=gm/(AC)$。以角平分线为北极，做球极投影使探测方向坐标为 $(\pm t,0)$。则
\[
 T=\frac{\sqrt z}{1+\sqrt{1-z}},\qquad
 0<t<T,\qquad Z=\frac{4t^2}{(1+t^2)^2},\qquad
 m=\frac{4(1-z)t^2}{z(1-t^2)^2}.
\]
先利用 $3\leftrightarrow4$ 将第三腿的投影折到单位圆盘。按靠近哪一探测方向再折到第一象限，保留能量 $(x,y)$、$(y,x)$ 两支。角平均已用 $0\le\phi\le\pi$，因而此时折叠径向与探测能量排序给公共因子 4。两支仍分别求核，Jacobian 都用 $\max(x,y)$。

取平面椭圆坐标
\[
 \xi=(M\cos\theta,p\sin\theta),\qquad M=\sqrt{p^2+t^2},
 \quad R^2=|\xi|^2=p^2+t^2\cos^2\theta,\qquad
 d^2\xi=\frac{p^2+t^2\sin^2\theta}{M}\,dp\,d\theta.
\]
记 $B=\sqrt{1-t^2\cos^2\theta}$，$P=p/B$，$D_0=(1+t^2)(1+R^2)$。因 $|\xi\mp(t,0)|=M\mp t\cos\theta$，两方向余弦变量和全部不变量是
\[
 u=\frac{(M-t\cos\theta)^2}{D_0},\qquad
 v=\frac{(M+t\cos\theta)^2}{D_0},\qquad
 S=(g,Au,A(1-u),Cv,C(1-v),m).
\]
三个单位区间 $t/T,P,2\theta/\pi$ 分为三图，所有 $X,Y,\beta,r$ 均在 $(0,1)$。当 $P\le t/T$，以 $P/(t/T)$ 和 $2\theta/\pi$ 较大者定义 $Y$。当 $P>t/T$，取 $X=P$。这三图只在零测集相交。

|图|$t/T$|$P$|$2\theta/\pi$|$o$|$\nu=4-2o$|
|---|---|---|---|---|---|
|0|$X$|$XY$|$Y\beta$|0|4|
|1|$X$|$XY\beta$|$Y$|0|4|
|2|$XY$|$X$|$\beta$|1|2|

因此 $|dt\,dp\,d\theta|=J\,dX\,dY\,d\beta$，其中 $J=T B(\pi/2)X Y^{1-o}$。$B$ 依赖于 $t,\theta$，其导数在楔积中消失。内图共线 $u$ 随 $Y^4$ 消失，外图共线 $m$ 随 $Y^2$ 消失。

## 3. 维数因子及两轴留数

沿用 [一般维数相空间](cdr_phase.md)，令 $w=R^2/(1+R^2)$。剩余角在 $w,\phi$ 上的权分别是 $\mathrm{Beta}(h,h)$ 及 $\sin^{-2\epsilon}\phi/\mathrm{B}(1/2,1/2-\epsilon)$。由于 $R\sin\phi=p\sin\theta$，有 $w(1-w)\sin^2\phi=[p\sin\theta/(1+R^2)]^2$。相空间和 Born 自旋归一化的公共因子化为
\[
 \frac{\pi[e^{\gamma_E\epsilon}\Gamma(h)/\Gamma(2h)]^2}
 {h\,\mathrm B(h,h)^2\,\mathrm B(1/2,1/2-\epsilon)}
 =\frac{e^{2\gamma_E\epsilon}4^{-\epsilon}}{h\,\Gamma(1-2\epsilon)} .
\]
每支取
\[
 W=\frac{2(xy)^2\max(x,y)}{\Delta}\frac{dm}{dt}\,J\,
    \frac{2(p^2+t^2\sin^2\theta)}{\pi M(1+R^2)^2}\,XY,\qquad
 L=\frac{4z(1-z)m(xy)^2}{X^4Y^\nu}
      \left(\frac{p\sin\theta}{1+R^2}\right)^2 .
\]
$(xy)^2$ 来自探测器能量与带测量的相空间各一个 $xy$。$W$ 含向 $d\log X\,d\log Y$ 改写的 $XY$。定义 $W_0=W/(X^4 Y^\nu)$ 和
\[
 {\cal F}(X,Y)=\frac{e^{2\gamma_E\epsilon}L^{-\epsilon}}{h\Gamma(1-2\epsilon)}
   W_0\sum_{\rm branches} X^4 Y^\nu K_i(S).
\]
每图每核的贡献经 $\int_0^1d\beta\,dr$ 后为
\[
\begin{aligned}
 &\frac{{\cal F}(0,0)}{4\nu\epsilon^2}\\
 &-\frac1{\nu\epsilon}\int_0^1\frac{dX}{X}X^{-4\epsilon}
       [{\cal F}(X,0)-{\cal F}(0,0)]
 -\frac1{4\epsilon}\int_0^1\frac{dY}{Y}Y^{-\nu\epsilon}
       [{\cal F}(0,Y)-{\cal F}(0,0)]\\
 &+\int_0^1\frac{dX\,dY}{XY}\,X^{-4\epsilon}Y^{-\nu\epsilon}
    [{\cal F}(X,Y)-{\cal F}(X,0)-{\cal F}(0,Y)+{\cal F}(0,0)].
\end{aligned}
\]
这是在 $\operatorname{Re}\epsilon<0$ 直接加减两条边，再以其解析表达式延拓到原点。角点需 $\epsilon^3$，单边需 $\epsilon^2$，内部需 $\epsilon^1$。公共因子对数的前三项系数为 $1-\ln L,1/2-\pi^2/3,1/3-8\zeta_3/3$。代码单列四项以便逐一审查。

## 4. 在零处直接取极限

[数值核](../src/v5uv.cpp) 先除去全部已知的坐标幂。定义
\[
 \alpha=t/X,\quad M_0=M/X,\quad p_0=p/(XY^{1-o}),\quad
 s_0=\sin\theta/Y^{1-o},\quad c_0=\cos\theta,\quad
 d_0=p_0^2+\alpha^2s_0^2,\quad P_+=M_0+\alpha c_0.
\]
这些量的零点取连续延拓，例如内图上的 $s_0$ 趋向 $\theta/Y$。有
\[
 u=X^2Y^{4(1-o)}\frac{(d_0/P_+)^2}{D_0},\qquad
 v=X^2\frac{P_+^2}{D_0},\qquad
 m=X^2Y^{2o}\,\frac{4(1-z)T^2}{z(1-t^2)^2}.
\]
$W_0,L$ 代入后无 $X,Y$ 的负次幂。$(be-cd)^2$ 按排列只有三类平方，分别为 $(AC)^2$ 乘
\[
 (u-v)^2,\quad [Z-v+uv]^2,\quad [Z-u+uv]^2 .
\]
第一类用 $u-v=-4X^2M_0\alpha c_0/D_0$。第二类在内图须额外除 $Y^2$，用
\[
 \frac{v-Z}{X^2Y^2}=
 \frac1{D_0}\left[
 \left(\frac{p_0^2}{M_0+\alpha}-\frac{\alpha s_0^2}{1+c_0}\right)
 (P_++2\alpha)-\frac{4\alpha^2X^2(p_0^2-\alpha^2s_0^2)}{1+t^2}\right].
\]
该式由 $P_+-2\alpha=(M_0-\alpha)-\alpha(1-c_0)$ 得到。自旋平方在统一的 $X^4Y^\nu K$ 内始终带整体 $X^4$，被分离 $Y^{\nu/2}$ 的那一类须同时检查互补两对。遗漏前者使单边与内部出现异常大数，见 [早期失效记录](../data/v5uv_spin_fail.log)。

正则多项式在图内按每个单项式除以明确的 $X,Y$ 幂。若 $G_A$ 的软腿在胶子槽内，分母相对 $X^4$ 多出 $X^2$，而 $P_A$ 的每项都含至少一个与软腿相连的不变量。于是 $X=0$ 直接取恰含一次者的系数。其余项在该边为零。生成器的 col2、col3 执行这一步。双端点、两条轴和内点共用同一表达式。

## 5. 联合软域与可积性

只固定 $z$ 在 $(0,1)$ 内，以下常数可以依赖它。记 $H=1-m,\ U_0=X^2,V_0=Y^\nu$。两支都把较硬探测腿重标为 1，设 $(i,j')$ 为 $(1-o,0)$ 或 $(0,1-o)$。此时
\[
\begin{aligned}
 S &\asymp (H^2r,\ H U_0 V_0^i,\ H,\ HrU_0V_0^{j'},\ Hr,\ U_0V_0^o),\\
 (1-x_1,1-x_2,1-x_3,1-x_4)
 &\asymp(r+U_0V_0^o,\ 1,\ H,\ H(r+U_0V_0^i)),\\
 W&\lesssim H^5r^2U_0^2V_0.
\end{aligned}
\]
第一行用 $x\asymp H$、$A\asymp H$、$C\asymp Hr$，且 $1-v\ge(1-T)^2/4$。第二行利用三体质量是正的二体质量和。例如 $1-x_4=g+Au+Cv$ 在第一支下可比于 $H(Hr+U_0 V_0^i+rU_0V_0^{j'})$。当 $H$ 很小，$U_0$ 有正下界，且 $i,j'$ 至少一个为零，所以也可比于 $H(r+U_0V_0^i)$。三类自旋平方的上界为 $O(H^4r^2U_0^2V_0^\lambda)$，按顺序 $\lambda=o,i,j'$。

对四个多项式的每个单项及自旋项，连同全部分母和 $W$，只需求以下幂次的上界
\[
 H^\ell r^a U_0^b V_0^c(r+U_0)^p(r+U_0 V_0)^q .
\]
$p,q\le0$。把 $r$ 按 $U_0V_0,U_0$ 分三段，在各段用较大的单项式估计两处和，再将 $r$ 的幂推到该段端点。充分条件是
\[
 \ell,\ a,\ b,\ c,\ a+b+p+q,\ a+c+q\ \ge 0.
\]
[计幂程序](../src/v5uvbound.py) 检查所有 24 种排列，合并同一分子在不同 $\epsilon$ 次数下重复的幂次。每个 $(o,\mathrm{swap})$ 检查 $11352+13968+1752+3024+24=30120$ 项，四组共 120480 项，六个最小值均为 $(1,0,0,0,0,0)$。

在 $X,Y\le1/2$，$H$ 有正下界，$\ln L$ 只有 $\ln r,\ln\beta$ 型奇性。所有显式分解后的单项在 $X,Y$ 的一阶及混合偏导至多另增 $r^{-M'}$，因为唯一可能趋零的剩余正分母是 $r+U_0$ 和 $r+U_0V_0$ 型。故 $\epsilon$ 的固定阶系数在双差分后有界于对数多项式乘 $\min(1,XY/r^{M'})$。取 $0<\delta<1/(M'+1)$，以 $(XY/r^{M'})^\delta$ 控制，乘 $1/(XY)$ 后绝对可积。单差分同理。在仅靠近一条轴时，解出 $H$ 的显式幂后，$m\to1$ 至多引入 $\ln(1-X)$ 或 $\ln(1-Y)$ 的可积幂。因为内图 $H$ 与 $Y$ 无关，外图任一轴附近 $H$ 有正下界，此时沿该轴的差分估计仍成立。小复邻域内可将这些对数估计放宽为任意小负幂，并缩小 $|\epsilon|$ 保持绝对可积，从而得到所用的局部亚纯延拓。端点 $z=0,1$ 的一致控制须另作处理。

## 6. 反项与复算结果

四核积分后设 $(P,Q,R_q)=(G_F+E,\ G_A-E/2,\ D_q)$，此处 $E$ 为已对称化的交换积分。以 $f=T_F n_f$，$B_4=C_F^2P+C_F C_AQ+C_F f R_q$，故
\[
 C_{4,\mathrm{UV}}=-\frac{11C_A-4f}{3\epsilon} B_4.
\]
按 $FFF,FFA,FAA,FFf,FAf,Fff$ 排列，其剥色系数依次为
\[
 \frac{1}{3\epsilon}(0,-11P,-11Q,4P,4Q-11R_q,4R_q).
\]

[九角记录](../results/v5uv_grid.json) 用每维 $n$ 个 Gauss–Legendre 点，$X,Y$ 取 $x^3(10-15x+6x^2)$，$\beta,r$ 分别取三次、四次幂。与 [旧的匹配及积分值](../results/v4b_uv.json) 比，跨全部九角、六色的最大 $|\Delta|/(1+|\mathrm{ref}|)$ 为

|$n$|$\epsilon^{-3}$|$\epsilon^{-2}$|$\epsilon^{-1}$|有限项|
|---|---|---|---|---|
|16|$3.23\,10^{-5}$|$6.97\,10^{-5}$|$1.19\,10^{-4}$|$1.13\,10^{-3}$|
|26|$4.75\,10^{-8}$|$2.65\,10^{-7}$|$1.45\,10^{-6}$|$7.46\,10^{-6}$|

直接将 $B_4$ 与旧表 direct_check_tree4 三列比较，$n=26$ 时四阶的对应最大偏差分别为 $4.03\,10^{-8},2.52\,10^{-7},1.44\,10^{-6},7.46\,10^{-6}$。旧表前三阶另有 NLO 匹配，最后一阶同样需要直接积分。两路共享 CDR 迹，图册、角积分和边界处理不同，故能检查相空间投影及留数，不能独立验证共同的振幅。

在 $z=1/2$，$FAA$ 按 $\epsilon^{-3},\ldots,\epsilon^0$ 排列的 $n=26$ 结果为 $(-13.34146163,-142.672855,-842.518038,-3784.563476)$，参照值为 $(-13.34146163,-142.672858,-842.518270,-3784.564784)$。[中心角加密](../results/v5uv_base.json) 改用 $\beta=x^4$，$n=22,28,34$ 的有限项依次为 $-3784.579626,-3784.564959,-3784.570911$。误差非单调，数值差不能充当严格的截断上界。相同 $n=16,\beta=x^4$ 下，标准与扩展精度六色四阶最大混合差为 $4.59\,10^{-13}$，精度变化远小于换网格的改变。

在项目根目录执行以下命令。第一项检查可积性，第二项会自动编译快速核。在每图内点、两条轴和角点，测试以原始 196 行迹在 24 排列上作有理求和，并用 115 位未分解坐标独立算几何。轴的外部对照值用 $10^{-12}$ 趋近，生产代码直接取零。单测只重算 $n=10$ 的中心角并检查已存网格。下面后三组积分命令可完整重建表格。

~~~bash
export PYTHONPATH=build/lib:src
export OPENBLAS_NUM_THREADS=1
python src/v5uvbound.py
python tests/v5uv_test.py -v
python src/v5uv.py build
python src/v5uv.py base 3
python src/v5uv.py tune 2
python src/v5uv.py grid 2
~~~

这里跨过了 [第四轮](../report_v4.md) 中四体反项求积失准的检验。三图只覆盖四体树。五体双实和四体一圈仍有额外的未分辨重叠与圈奇性，本节不据此推断它们的消极点。
