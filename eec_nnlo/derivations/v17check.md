# 裸五体树的前三个极点及 C 参数检验

沿用 [统一约定](conventions.md)，Born、CDR、\(Q=\mu=1\)，\(a=\alpha_s/(2\pi)\)，下文幂次均对 \(\epsilon\) 而言。颜色顺序为 FFF、FFA、FAA、FFf、FAf、Fff、单态，A 表示 \(C_A\)，\(f=T_Fn_f\)。最后两列这三个极点均为零。Fff 没有五体树，单态的最低未分辨态见[单态单极](singlet_pole.md)。下列量是开角裸 RR 的预言，适于独立核验直接图积分。双极使用 [v15 积分反项](v15forest.md) 与 [v11 单面差](v11recoil.md)，继承其因子化与输入假设。

## 1. 最高两极的独立两腿计算

用 \(F=C_F,N=C_A,S=2F+N\)。三条边 \(h,a_1,a_2\) 的对数记为 \(H,A,B\)，依次对应夸克对和两夸胶边。令
\[
 \ell=(2F-N)H+N(A+B),\qquad g_q=3F,\quad g_g=(11N-4f)/3 .
\]
全维三体树连同其测量、相空间和最外 F 暂提走。单次积分的两个极点为 \(S,g_q+g_g/2-\ell\)。双实的独立乘积有因子 \(1/2\)，与四体单面再次取单面时的有序乘积不同。

只看四、三极时，一次未分辨乘四体正规差最多有双极。独立乘积以外，双软关联只依赖一条硬边，三共线及其与软的交面在减去双软后至多有三极，尺度对数从双极才开始。前者的四极按边色 \(c_d=-2\mathbf T_i\cdot\mathbf T_j\) 分配，因每条边的总软动量盒带 \(s_d^{-2\epsilon}\)，首个尺度修正等于 \(-2L_d\) 乘四极。三极常数在各母腿相加，一条边的单位尺度常数用 \(\sum_{j\ne i}c_{ij}=2C_i\) 平分。以上使用与 [v12](v12pair.md) 相同的双未分辨因子化。本节直接对两腿裸率减独立乘积，未输入 v15 的三共线数值。

从 [两腿文献录入及版本说明](ibp_vv.md) 的两套包容双实率取最高两极。分别扣掉 \((2C_i)^2/2, 2C_i g_i\)，得
\[
 \Delta_q=(FN/2,\ 29FN/12-Ff/3),\qquad
 \Delta_g=(N^2/2,\ 11N^2/4+Nf/3-4Ff/3).
\]
因此裸三硬腿最高两极为
\[
 (S^2/2,\ S(g_q+g_g/2-\ell))
 +\Delta_q+\Delta_g/2+(0,-N\ell/2).
\]
结果乘全维硬树，色标中已含最外 F。四极是 \((2,5/2,3/4,0,0)\)，三极是
\[
 (6-4H,\ 109/12-H-2A-2B,\ 77/24+3(H-A-B)/2,\ -7/3,\ -1/2).
\]
[脚本](../src/v17check.py) 构造上式后才读入 v15。以三条自由对数验证分别等于其双面项及 \(K+I_4R_4\) 的最高两极。仅取 K 会在四极漏掉 \((4,4,1,0,0)\)。

## 2. 有限角闭式

定义 \(P=2h/(a_1a_2)+a_1/a_2+a_2/a_1,\ Q=-2-a_1/a_2-a_2/a_1\)。三体树含相空间的首两项为 \(P,Q-(H+A+B)P\)。对 \(P,Q,HP,(A+B)P\) 分别做角投影，记为 \(T,U,V,W\)，于是四极乘 \(T\)，三极中线性对数用 \(V,W\) 替代并另加四极系数乘 \(U-V-W\)。

用 \(r=1-z,u=1-zt\)。三边为
\[
 \frac{(1-u)(u-r)}{zu},\quad\frac{r(1-u)}{zu},\quad\frac{u-r}{z},
 \qquad \frac{(1-u)^2(u-r)^2}{2 z^5 u^3}\,du,\quad r<u<1 .
\]
对三个循环置换相加。乘上测量权后只剩 Laurent 多项式与线性对数。记 \(I_p=\int_r^1u^{p-1}du\)，\(\ln u\) 由 \(\partial_p I_p\) 给出。另两种对数在 \(p\ne0\) 时分别给出
\[
 \int_r^1 u^{p-1}\ln\frac{1-u}{z}\,du
 =\frac1p\int_r^1\frac{u^p-1}{1-u}\,du,\qquad
 \int_r^1 u^{p-1}\ln\frac{u-r}{z}\,du
 =-\frac1p\int_r^1\frac{u^p-r^p}{u-r}\,du .
\]
右端都是有限和。\(p=0\) 时为 \(-\mathrm{Li}_2(z),-\mathrm{Li}_2(z)-\ln^2r/2\)。[闭式表](../results/v17check.json) 中 L、M、D 为 \(\ln z,\ln r,\mathrm{Li}_2(z)\)。九角对 v15 直接三体求积、v12 重组、三体超几何结果的最大缩放差小于 \(5.1\,10^{-16}\)。这些比较有共享物理输入。

用权 \(6z(1-z)\)，对四个函数的 Mellin 积分得
\[
 (4\pi^2-33,\ 2\pi^2-21,\ 54-48\zeta_3,\ 225/2-120\zeta_3).
\]
具体地取 \(s=p+\delta\) 共用延拓，对数矩由 \(\mathrm B(s,1+\lambda)\) 的导数得到，二对数矩是 \(\zeta_2/s-[\psi(1+s)+\gamma_E]/s^2\)。求 \(\delta^0\) 后相加。闭式直接双指数求积最大绝对差 \(1.1\,10^{-23}\)。

## 3. 裸双极的全角级数

把 v15 的 RR_double 与全维树乘到双极，记所得密度为 \(D_2\)。令 \(h_F,h_A\) 为 [一圈有限干涉](../src/ibp_vv.py) 的 antenna_h0。NLO 三体虚加单面插入在固定三体点的负幂先相消，有限密度为
\[
 J_F=h_F+P(H^2+7-5\zeta_2),\quad
 J_A=h_A+P[(A^2+B^2-H^2)/2+67/18-5\zeta_2/2],\quad
 J_f=-10P/9 .
\]
这里用 \(k=1-\epsilon^2\zeta_2/2+\cdots\) 及 \(b=-\epsilon\) 下 q,g,p 的一次项 \(7/2-2\zeta_2,67/18-2\zeta_2,-10/9\)。四体正规差乘外层双极按外线 Casimir 总和给权。夸胶胶态是 \(2F+2N\)，四夸克态是 \(4F\)。令 \(X\) 为 NLO 的同味交换系数，已含在 \(B\) 中，色因子 \(F(N-2F)\)。用 [四体匹配](../src/v4b_match.py) 先分出这项再乘各自的 Casimir，得到
\[
\begin{aligned}
 RR_{-2}={}&{\cal L}\big[D_2-(2J_F,2J_F+2J_A,2J_A,4J_f,0)\big]\\
 &+(2B_{FF}-4X,\ 2B_{FF}+2B_{FA}+6X,\ 2B_{FA}-2X,\ 4B_{Ff},\ 0).
\end{aligned}
\]
\({\cal L}\) 是上节的三体角投影。忽略交换的重新分配会同时改动三列。此处从 NLO 已知解析结果取得四体正规差，不能再把该差叠加到本式。

[级数实现](../src/v17check_double.py) 在 \(t=1/(1+\sqrt{1-z})\) 折叠探测腿交换，余下六置换。被积式写为
\(t^m(1-t)^j(1-zt)^k(1-2zt+zt^2)^l\) 乘至多二次对数或一项对称二对数。\(m\ge0\) 在程序逐项检查。对称二对数
\(R(x,y)=\ln x\ln y+\mathrm{Li}_2(1-x)+\mathrm{Li}_2(1-y)-\zeta_2\)
满足 \(dR=\ln x\, d\ln[y/(1-x)]+\ln y\, d\ln[x/(1-y)]\)。因此从零端正则化常数逐幂递推 \(t^n\ln^j t\) 后逐项积分。除零点的显式对数外，最近奇点模至少为一，折叠后任一固定开角的上界小于一。此论证不提供背对背一致截断阶。对[九角](../results/v17check_double.json) 两组截断阶的最大缩放变动低于 \(4.1\,10^{-19}\)，相对 v12 的独立角求积路线最大缩放差低于 \(5.1\,10^{-16}\)。缩放分母为 \(1+|参考值|\)，均为诊断。

双极还有两列直接化简为
\[
 FFf=(13V+7W-7U)/3-31T/9+4B_{Ff},\qquad
 FAf=(-V+3W-U)/2-25T/9.
\]
结合 NLO [解析矩](moments.md)，相应 C 参数矩为
\[
 \frac{250979}{210}-\frac{418\pi^2}9-\frac{27992}{35}\zeta_3,\qquad
 \frac{2927}{12}-\frac{109\pi^2}9-156\zeta_3.
\]
[矩程序](../src/v17check_moment.py) 直接在 Dalitz 单纯形用 \(6a_1a_2h/[(1-a_1)(1-a_2)(1-h)]\) 积分。另用三边比为 \(1:r:rs\) 的六排序变换，交换项独立积角。两图册及分辨率合计变动低于 \(8\,10^{-10}\)。[数表](../results/v17check_moment.json) 的三个纯胶辐射颜色是数值。所有结果都是极点，不能充作物理有限矩。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v17check.py && python src/v17check_double.py && python src/v17check_moment.py
python tests/v17check_poles.py
~~~
