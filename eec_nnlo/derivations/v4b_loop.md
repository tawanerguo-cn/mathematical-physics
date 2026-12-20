# 单尺度 $s_{34}$ 支路的全探测器 Laurent 解

在 [双胶子 RV](v4g.md) 第 5 节选定的支路中，求两个圈张量 $T_W,T_Y$ 的**全部六对**投影。外线极化、色序和图的指定方式保持不变。使用 [四体测度和扇区](v4b.md) 中的角图，固定 $a=\alpha_s/(2\pi),\ \mu=Q$、Born 分母、$dz$、$0<z<1$。本页给出从 $\epsilon^{-4}$ 到有限项的确定积分公式和 [九点数值](../results/v4b_loop.json)，首极点为闭式。$C_F C_A^2$ 这一部分取决于支路及外线极化的选取，尚缺混合圈。$C_F C_A f$ 是 [已有闭夸克圈顶角结果](ca3.md) 的独立验证，严禁重复加和。均未加四体树的 UV 反项。

## 1. 两个投影和裸系数

记 $j=s_{34}$，$h=1-\epsilon$。定义 $\mathcal T_{W,Y}$ 为相应有理迹 $T_{W,Y}$ 按四体 $d\Pi_4$、测量、$\mathcal N_4$ 投影，并在积分内额外乘
\[
 j^{-\epsilon}
 \frac{e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\Gamma(h)^2}{\Gamma(2h)}
 \cos(\pi\epsilon).
\]
已将实部所对应的单时间样支路固定。标量泡的显式 $1/\epsilon$ 与圈系数的有理函数另乘。完整贡献为
\[
 C_{FAA}^{(34)}=\frac1{\epsilon^2}
 \left[-\frac{9-18\epsilon+4\epsilon^2}{4(3-2\epsilon)}\mathcal T_W
       -\frac{4-6\epsilon}{8}\mathcal T_Y\right],
\qquad
 C_{FAf}^{(34)}=-\frac{2}{(1-\epsilon)(3-2\epsilon)}\mathcal T_W .
\]

从 [单序多项式](../src/v4g_reduced.py) 的 $P,Q,S$ 出发，分母为 $be j^2 U^2 V^2$，记 $a,b,c,d,e,j=s_{12},s_{13},s_{14},s_{23},s_{24},s_{34}$，$U=b+c+j,V=d+e+j$。对 $W,Y$ 分别取 $Z_*=P,(Q+S)/2$。对完整角测量及 PP、SS、PS 各自的和，胶子交换下可取平均。通分后
\[
 T_{\rm sym}=
 \frac{cd Z_*+be Z_*^{(34)}}{bcde j^2 U^2 V^2}.
\]
[分子生成器](../src/v4b_branch.py) 验证对 $1,2$ 交换的对称性。记分子为 $N$，在一般 $\epsilon$ 下以 $j=0$ 的恒等式做整除
\[
 H_*=\frac{N|_{j=0}}{(be-cd)^2(a+b+c+d+e)},\qquad
 R_*=\frac{N-H_*(be-cd)^2\sum s_{ij}}{j}.
\]
两个余数都为零。正则项 $R_*$ 和带 $H_*$ 的自旋关联项沿用树的幂计数。四类角图及方位折叠共检查 $4\times4416$ 项，树页的有界条件全部成立。必须保留一般 $D$ 的 $T_Y$，它的方位积分本身有共线极点。

## 2. 扇区中的有限积分

沿用 [树页](v4b.md) 的 $X,Y,r,\beta,\Lambda,W$。这里 $W$ 指测度因子。按图和槽位取
\[
 j=X^{2\alpha}Y^{2\nu}\widehat j,\qquad
 p=4+2\alpha,\qquad q=2+2\nu .
\]
其中 $\alpha,\nu$ 读自运动学槽位的 $U_0,V_0$ 指数，最外图 $\alpha=0$。例如 PP 的两条未测腿均为胶子，$j=m$，前四图 $(\alpha,\nu)=(1,0)$，中间图 $(1,1)$，外侧图 $(0,1)$。SS 的 $j=g$ 始终 $(0,0)$。PS 有四种，按 $Au,A(1-u),Bv,B(1-v)$ 各自幂次处理。两个方位折叠项分别计算。此时 $\mathcal T$ 的每个被积式写成
\[
 X^{-1-p\epsilon}Y^{-1-q\epsilon}\,F(X,Y),\qquad
 F=W T_{\rm sym}
 \frac{e^{2\gamma_E\epsilon}(\Lambda\widehat j)^{-\epsilon}}
 {(1-\epsilon)\Gamma(1-2\epsilon)}
 \frac{e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\Gamma(h)^2\cos(\pi\epsilon)}{\Gamma(2h)} .
\]
其余自变量略去。在 $dr\,d\beta$ 下，每个图的角积分精确等于
\[
\begin{aligned}
 &\frac{F_{00}}{p q\epsilon^2}
 -\frac1{q\epsilon}\int_0^1\frac{dX}{X}X^{-p\epsilon}(F_{X0}-F_{00})
 -\frac1{p\epsilon}\int_0^1\frac{dY}{Y}Y^{-q\epsilon}(F_{0Y}-F_{00})\\
 &+\int_0^1\frac{dX\,dY}{XY}X^{-p\epsilon}Y^{-q\epsilon}
 (F_{XY}-F_{X0}-F_{0Y}+F_{00}).
\end{aligned}
\]
角点需要 $F$ 至 $\epsilon^4$。乘在 $WT_{\rm sym}$ 上的因子的对数前四个系数为
\[
 3-\ln(\Lambda\widehat j),\quad
 \frac52-\frac{11\pi^2}{12},\quad
 3-5\zeta_3,\quad
 \frac{17}{4}-\frac{59\pi^4}{360}.
\]
[数值实现](../src/v4b_loop.cpp) 每个槽位分别选择 $p,q$ 后才累加边界项。积分收敛性沿用树页对差分的估计，多出的对数只含能量端点与光滑余因子。

## 3. 双角点的精确收缩

令 $A_0$ 为剥离 $C_F$ 的三体树角系数。下面给出本支路的首极点恒等式
\[
 [\mathcal T_W]_{-2}=0,\qquad
 [\mathcal T_Y]_{-2}=A_0/4,\qquad
 \boxed{[C_{FAA}^{(34)}]_{-4}=-A_0/8}.
\]
计算只需要 $X=Y=0$ 时的分子。此时 $g+A+B=1$，$K=4(1-z)t_0^2/z$，$gK=4ABt_0^2$。内侧四张图令 $(\delta,s)=Y(\rho,\sigma)$，$\Delta=\lambda^2\rho^2+4t_0^2\sigma^2$。则
\[
 m\sim K X^2,\quad u\sim X^2Y^2\Delta,\quad v\sim \frac{g}{AB}m .
\]
在中间图 $u\sim v\sim\eta^2X^2$，$m\sim K X^2Y^2$，外侧图因额外 $X$ 不贡献。设内侧 $\ell=m,\ \tau=u/m$，中间 $\ell=u,\ \tau=m/u$，折叠的另一项把 $u,v$ 对调。记
\[
 {\cal B}(a,b;c)=\frac{a^2+b^2+2c(a+b+c)}{ab}.
\]
将 $\ell^2\tau T_{\rm sym}$ 在 $\epsilon=0$ 的角点常数取出，再除 $p q$。W 的六种结果全为零，Y 的结果如下，独立于内侧、中间和两种方位折叠。

| 夸克和反夸克槽位 | $\left.\ell^2\tau T_{Y,\rm sym}\right|_{00}/(p q)$ |
|---|---|
| 12 | $\mathcal B(A,B;g)/96$ |
| 24 | $\mathcal B(A,g;B)/96$ |
| 14 | $\mathcal B(B,g;A)/96$ |
| 13、23、34 | 0 |

[代数程序](../src/v4b_leading.py) 逐项取 $\ell,\tau$ 次数，两者均为零才保留，并在三个独立符号 $g,A,B$ 下化简相等。[输出](../results/v4b_leading.json) 给出非零分子的 $p,q$ 所需指数和角点值。关联项的常数系数单独为零。

除去 $(xy)^2 x/d$ 后测度 $W/(\ell^2\tau)$，内侧为 $16|\lambda|t_0/(\pi\Delta)$，中间为 $16/(\pi(1+\beta^2))$。内侧每个 $\lambda$ 的两种 $\rho,\sigma$ 给
\[
 \int_0^1d\beta\left(\frac1{\lambda^2+4t_0^2\beta^2}+
 \frac1{\lambda^2\beta^2+4t_0^2}\right)=\frac{\pi}{4|\lambda|t_0}.
\]
所以内侧总权 8，中间权 4，两种方位折叠给 $2(8+4)/96=1/4$。三项 $\mathcal B$ 与 $\int_0^1 (xy)^2 x\,dr/d$ 恰是三体树测量在 $x\ge y$ 上折叠的表达式，故得上述首极点。

## 4. 验证和范围

[九点表](../results/v4b_loop.json) 列出 PP、SS、PS 及总和，$W,Y$ 列阶次为 $-2,\ldots,2$，颜色列为 $-4,\ldots,0$。与 [PP 独立角平均](../results/v4g_pp_integral.json) 的高密度结果比较，$n=28$ 的所有 PP 列最大 $|\Delta|/(1+|\mathrm{ref}|)<9.54\times10^{-7}$。与 [闭夸克圈](../results/ca3_laurent.json) 比对全测量 $FAf$，单极点和有限项的同一指标分别小于 $2.83\times10^{-7},1.14\times10^{-6}$。这两条比较没有独立检验所有混合对的纵向有限项。

在 $z=1/2$，$FAA$ 从四极点到有限项的 $n=28$ 近似为
\[
 (-0.4548225555,\ -6.99787313,\ -61.55078,\ -435.692,\ -2848.70).
\]
有限项 $n=20$ 到 28 变化 $-0.182$，再到 [36 点加密](../results/v4b_dense.json) 变化约 $+0.013$。网格差仅用于判断数值稳定性，并非认证误差。这里报告的是一个图组，仍需其余单尺度和多尺度的圈图、耦合反项和其他切割。不能从这个负的有限项推断物理截面的符号。

在项目目录的复算命令如下。

~~~bash
export PYTHONPATH=build/lib:src
python src/v4b_leading.py
python src/v4b_loop.py
python tests/v4b_loop_test.py
~~~
