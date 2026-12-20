# 同时含两个三体质量的 \(D_{03}^{-1}\) 主积分

沿用 [四粒子切口](v20jetray.md) 式 (1) 的归一化。设 \(b=-\epsilon,\ h=1+b\)，分数为 \(x,y,r,s\)。定义
\[
\begin{gathered}
 (E,U,R_{12},F,Z)=(u^2,v_3^2,(u-e)^2,(v_3-e)^2,(u-v_3)^2),\quad e^2=1,\\
 A=xy+xrE+yrR_{12},\quad T=xrE+xsU+rsZ,\quad
 W=A+s(xU+yF+rZ).
\end{gathered}
\]
主积分 \(I_*\) 在式 (1) 的权中取 \(X=(1,1,0,-2)\)，分母为 \(UATW\)。此 X 的和比一般物理记录少 1，射影化时幂相应为 \(\Sigma^{-4-8b}\)。另一个原始记录 \(I_7\) 取 \(X=(0,1,0,1)\)，分母多一个 \(p=x+y+r\)。在下述全部射影公式中，乘 \(s^3/(xp\Sigma)\) 即从 \(I_*\) 变到 \(I_7\)。

## 两个高斯消元

对 \(A,T,W\) 加 Schwinger 参数，取与 W 的参数之比分别为 \(a,t\)。设
\[
\begin{gathered}
 A'=1+a,\quad G=x+r,\quad \Sigma=p+s,\quad P=A'p+s,\quad X=A'x+s,\quad K=A'G+s,\\
 B=x+s,\quad L=G+s,\quad D_0=A'(x+y)+s,\quad D=D_0+tB,\\
 H=PX+tBK,\quad F_0=P+tL,\quad F_1=P+tK,\quad m=P+t(B+rA'),\\
 N=D[(1+t)G+y]-rs(1+t)^2 .
\end{gathered}
\]
此处 X 已改作标量。\(W+aA+tT\) 中 u 的精度是 \(rD\)。消去 u 后余下
\[
 (sN v_3^2-2s y m\,v_3\!\cdot e+yH)/D .
\]
直接展开可证
\[
 H=KD-yr(A')^2,\qquad NH-ys m^2=xDF_0F_1 .
\]
设 U 的 Schwinger 参数除以 W 的参数为 \(\omega\)，以 \(z=(sN/D)/(sN/D+\omega)\) 替换。消去 \(v_3\)，再积分 W 的总尺度，其幂为 \(4-2h-1\)。取 \(x=1\) 的规范，以下积分符号 \(\int_\Omega\) 代表 \(\int_0^\infty dy\,dr\,ds\,da\)，每个变量各走一条正射线。
\[
\begin{aligned}
 I_*&=\mathcal P(b)\int_\Omega\!\int_0^\infty
 x^{3+2b}y^{1+4b}r^b s^{b-1}\Sigma^{-4-8b}
 \frac{D^{1-2b}N^{-b}}{H^{2-2b}}\Phi_b(\lambda)\,dt,\\
 \mathcal P(b)&=\frac{8e^{-3\gamma_E b}\Gamma(2-2b)}{(1+b)\Gamma(1+b)},\qquad
 \Phi_b(\lambda)=\int_0^1 z^{b-1}(1-\lambda z)^{-2+2b}\,dz,\\
 \lambda&=\frac{ys m^2}{NH},\qquad R=\frac{\lambda}{1-\lambda}=\frac{ys m^2}{xDF_0F_1}.
\end{aligned} \tag{1}
\]

## 内层端点与展开

用 Pfaff 变换，
\[
\begin{aligned}
 (1-\lambda)^b\Phi_b(\lambda)&=\frac1b\,{}_2F_1(-1+3b,b;1+b;-R)\\
 &=\frac1b+\int_0^1 w^{b-1}\big[(1+Rw)^{1-3b}-1\big]dw\\
 &=\frac1b+R+b\,h_1(R)+O(b^2),\\
 h_1(R)&=2R-3(1+R)\log(1+R)+3\operatorname{Li}_2(-R).
\end{aligned}
\]
在 \(b=0\) 将式 (1) 除去 \(\Phi\) 的有理密度投到五维正扇。18 条射线中，\(I_*\) 只有 \(s=0,t=\infty\) 是对数面，\(I_7\) 只有后者。乘 R 后两种密度在全部射线上都至少有一次幂余量。因此与 R 相乘的有限次对数可以直接积分。上式被减过的积分在小复圆 \(|b|=\rho\) 上按 w 用一次中值估计，可由常数乘 \(R(1+R)^{3\rho}\) 控制。正扇有限，取 \(\rho\) 充分小可保持逐锥可积。这里的展开不假设 \(R<1\)。

以 \(v=(1+tBK/(PX))^{-1}\) 替换 t。令
\[
\begin{gathered}
 c=\frac{yr(A')^2}{PX},\quad q=\frac{ysK}{xPX},\quad
 a_0=\frac{XL}{BK},\quad a_1=\frac{X}{B},\quad
 a_m=\frac{X(B+rA')}{BK}=\frac{x a_0+r a_1}{G},\\
 d_i=a_i+(1-a_i)v,\qquad e_i=1-\frac1{a_i},\qquad
 R=\frac{q v d_m^2}{(1+c v)d_0d_1},\\
 L_v=3\log(1+c v)+\log(1-e_0 v)+\log(1-e_1 v),\\
 W_b=x^{3+b}y^{1+4b}r^b s^{b-1}\Sigma^{-4-8b}
 K^{3b-2}B^{-1} P^{-2b}(a_0a_1)^{-b}.
\end{gathered}
\]
于是
\[
 \frac{I_*}{\mathcal P(b)}
 =\int_\Omega W_b\int_0^1 v^{2b-1}(1+c v)e^{-b L_v}
 \left(\frac1b+R+b h_1(R)+O(b^2)\right)dv. \tag{2}
\]
这里 \(-c,e_0,e_1\) 的实值均小于 1，\(e_0\) 可以为负。式中外层 s 的对数面尚未减掉。对 \(1/b\) 乘出的项先取
\[
 \int_0^1 v^{2b-1}(1+c v)\frac{dv}{b}=\frac1{2b^2}+\frac{c}{b(1+2b)} .
\]
令 \(\mu_{-c}=3,\ \mu_{e_0}=\mu_{e_1}=1\)，把三个标号按重数求和。记 \(\phi(a)=(a-1-\log a)/(a-1)^2\)，可去奇点处按连续性取值。由 \(\int_0^1 (1-v)/d_i\,dv=\phi(a_i)\) 得
\[
\begin{aligned}
 f_0 &= -\int_0^1(1+c v)L_v\,\frac{dv}{v}
 =\sum_e\mu_e\left[\operatorname{Li}_2(e)+c\left(1+\frac{1-e}{e}\log(1-e)\right)\right],\\
 g_0 &= \int_0^1(1+c v)R\,\frac{dv}{v}
 =q\left[1+\frac{x^2}{G^2}(a_0-a_1)\phi(a_1)+\frac{r^2}{G^2}(a_1-a_0)\phi(a_0)\right].
\end{aligned}
\]
为说明高一阶的来源，定义
\[
 f_j=\int_0^1\frac{1+c v}{v}\,
 \frac{(2\log v-L_v)^{j+1}-(2\log v)^{j+1}}{(j+1)!}\,dv,\qquad
 g_1=\int_0^1\frac{1+c v}{v}\left[(2\log v-L_v)R+h_1(R)\right]dv.
\]
\(f_1,f_2\) 在 v 原点都绝对可积。展开之前对 \(v=0\) 的常数已经作了减除。对于 \(e_0<0\) 等无界参数，把 \(v\) 积分区间在 \(1/(1+|e_i|)\) 处分开，所得固定阶系数至多增长为参数的有限次对数乘 \(1+c\)。直接代入式 (2) 得到
\[
 \frac{I_*}{\mathcal P(b)}
 =\int_\Omega W_b\left(\frac1{2b^2}+
 \frac{c}{b(1+2b)}+f_0+g_0\right)+\mathcal B+O(b).
 \tag{3}
\]
在 \(x=1,\ s=0\) 面取 \(g=y/(1+y+r), w=1-1/A'\)，有
\[
 \left.s W_0\,dy\,dr\,da\right|_{s=0}
 =\frac{g(1-g)}{(1+r)^4}\,dg\,dr\,dw,\quad
 c=rg,\quad e_0=0,\quad e_1=w .
\]
所以 \(b f_1\) 项给出的常数恰为
\[
 \mathcal B=\langle f_1\rangle_{s=0}
 =\frac{3\zeta(3)}8-\frac{\pi^2}{192}-\frac{3593}{10368}.
\]
详细求积见 [端点矩](v20edgeB.md)。对 \(I_7\) 无此贡献。

## 外层积分和结果

[计算程序](../src/v20edgemaster.py) 把式 (3) 分为不含特殊函数的 base 和每个 e 各一组的 C、left、right。\(g_0\) 的常数 1 归入 left，其余两项分到对应的对数中。使用三分量基
\((1,b\log(1-e),b^2\operatorname{Li}_2(e))\)，非对角微分分别为 \(b\,d\log(1-e)\) 与 \(-b\,d\log |e|\)，对角再加 \(W_b/W_0\) 的对数微分。四条正射线按 [有理递推](v20jetray.md) 完成。普通项和两种 \(a_i\) 先积 \(y,r,x,a\)，取 \(s=1\)。C 项可在 \(x=1\) 按 \(y,a,s,r\) 的次序计算。若改用 \(r=1\) 按 \(a,s,x,y\) 的次序，\(c\to\infty\) 的切向值必须加入
\(\operatorname{Li}_2(-c)\sim-\tfrac12\log^2c-\pi^2/6\) 的常数。程序对 \(I_7\) 用后者。
 
两个结果是
\[
\begin{aligned}
 I_*={}&\frac{2}{9b^3}-\frac{20+\pi^2}{9b^2}
 +\frac{2165/162+13\pi^2/27+6\zeta(3)}b\\
 &-\frac{25858}{243}-\frac{1111\pi^2}{324}
 +\frac{23\pi^4}{540}+\frac{37\zeta(3)}9+O(b),\\
 I_7={}&\frac{352/27-5\pi^2/6-4\zeta(3)}{b^2}
 +\frac{-2498/9+31\pi^2/6+11\pi^4/15+129\zeta(3)}b\\
 &+\frac{14865361}{3888}-\frac{1153\pi^2}{18}
 -\frac{2779\zeta(3)}3-\frac{5561\pi^4}{360}
 -7\pi^2\zeta(3)-472\zeta(5)+O(b).
\end{aligned}
\]
[主积分表](../results/v20edgemaster.json) 与 [另一记录](../results/v20edgeU.json) 的内部四组按 \(b^{-6},\ldots,b^0\) 排列，未乘公共因子。顶层 b 包含 \(\mathcal P\)。[Z 方向](v20edgeZ.md) 用了另一个角积分。

## 再高一阶的分解

在式 (3) 右侧保留已有积分中 \(W_b\) 的全部幂。则补到 \(b^1\) 所需附加项是
\[
 b\left\{\operatorname{FP}_{b=0}\int_\Omega W_b f_1
 +\langle f_2\rangle_{s=0}+\int_\Omega W_0\,g_1\right\}.
\]
第一项可改为 \(s=1\) 作截断点的减除积分，再加
\[
 \left\langle
 [\log r+4\log g-3\log(1+r)+6\log(1-g)]f_1
 \right\rangle_{s=0}.
\]
若改到 \(s=p\) 减除，另补 \(\langle\log p\cdot f_1\rangle_{s=0}\)。三个端点常数已 [分别求值](v20edgeB2.md)。上述 \(b^1\) 分解以 \(\mathcal P(b)\) 提在外面为准。

## \(b^1\) 的实算与独立检验

为只提取 \(f_1\) 的有限部分，在 \(x=1\) 下定义
\[
 \mathcal X(\delta)=\int_\Omega W_0\,s^\delta f_1 .
\]
它的留数就是 \(\mathcal B\)。\(\int W_b f_1\) 的有限部等于 \([\delta^0]\mathcal X\) 加上上一节的单对数权修正。两种调节的比在 \(s=0\) 面只需展开到一次，故不涉及截断点修正。

以下换元同时解决 \(\mathcal X\) 的射影积分和面配对。取五个独立正变量 \(M,R',Y,k,V\)，令
\[
 t_*=\frac{Mk}{1+M},\quad s=M(1+k),\quad 1+a=s/t_*,
 \quad r=(1+t_*)R',\quad y=(1+t_*)(1+R')Y,\quad v=V/(1+V).
\]
旧 t 已在式 (2) 积掉，\(t_*\) 是新变量的缩写。再设
\[
 B'=1+M+kM,\quad D'=(1+R')(1+Y)+M,\quad
 C'=(1+Y)(1+V)+R'YV .
\]
测度变成
\[
 W_0(1+cv)\frac{dv}{v}\,dy\,dr\,ds\,da
 =\frac{Y(1+M)C'\,dM\,dR'\,dY\,dk\,dV}
 {M(1+k)^2(B')^3(D')^4 V(1+V)^2(1+Y)} .
\]
三个对数记作
\[
 \ell_0=3\log\!\frac{C'}{(1+Y)(1+V)},\quad
 \ell_1=\log\!\left(1+\frac{R'M v}{1+R'+M}\right),\quad
 \ell_2=\log\!\left(1-\frac{v}{1+k}\right).
\]

[六个权积](../src/v20edgef1.py) 为 \(\ell_i(\ell_i/2-2\log v)\) 及 \(i<j\) 的 \(\ell_i\ell_j\)。每个只需基底 \(1,\delta L_1,\delta L_2,\delta^2 L_1L_2\)，乘 \(s^\delta\)。沿五条射线用有理分部积分，取常数需要在乘上 \(\delta^7\) 后算到七次。对 \((0,2)\) 改用 [另一换元](v20endFAstar.md)，避免末轴二次根。其它五组完全在本页坐标中计算。对照时从原测度中直接减去 \(s=0\) 的函数乘 \(1/(1+s)\)，该因子乘 \(s^{\delta-1}\) 的积分为 \(\pi/\sin(\pi\delta)\)，常数恰为零。[逐组独立求积](../results/v20edgesum_check.json) 最高阶最大差 \(3.05\times10^{-10}\)，仅为数值交叉检验。

加入 [三次边界项](v20edgeB2.md) 和 [有限角项](v20edgeGH.md) 后，\(\log2\) 与 \(\operatorname{Li}_4(1/2)\) 的各系数严格为零。对三次边界项，展开 \(L_v=A+B\) 时必须保留 \(-2(\log v)^2 A\)，遗漏它会把末行数值提高 \(1.41055\ldots\)。[总和](../results/v20edgesum.json) 给出
\[
 \boxed{[b^1]I_*=\frac{1188257}{972}+\frac{5969\pi^2}{108}
 -\frac{5165\zeta(3)}{18}-\frac{38897\pi^4}{6480}
 -\frac{781\pi^2\zeta(3)}{18}+184\zeta(5)}
 =514.36786853239968898677216394548\ldots .
\]
直接积完整维数权的 [五射线法](../results/v20endFAstar.json) 与显式拆分在全部五阶精确相同。两法共用 \(h_1\) 的积分，后者另有 [独立级数](v20edgeNum.md)。[局部测试](../tests/v20edgemaster_check.py) 核对原二次型、18 条射线以及实维数和复维数下的变量替换，含 \(R>1\) 的点。复算脚本是 [v20edgesum.py](../src/v20edgesum.py) 及 [v20edgesum_check.py](../tests/v20edgesum_check.py)。前者加 `--redo` 可重新演算四组外层系数和六组对数积。
