# 两个交叉三腿质量的四体投影

[小计和分组式](../results/v20jettwin_answer.json) 覆盖 [v20jet4 原表](../src/v20jet4.py) 中 \(I=(13,14)\) 的全部三组。编号从 0 起。总因子 \(8e^{-3\gamma_E b}/[h\Gamma(h)^3]\) 和两份 \(\Gamma(h)d^{2h}p/\pi^h\) 已计入，\(b=-\epsilon,\ h=1+b\)。没有用全投影的极点消去关系反推任何系数。

|组|J|FFF|FFA|FAA|FFf|FAf|共计|
|---:|---|---:|---:|---:|---:|---:|---:|
|[105](../results/v20jettwin_105_answer.json)|空|140|357|352|0|0|849|
|[106](../results/v20jettwin_106_answer.json)|13|76|138|436|0|80|730|
|[107](../results/v20jettwin_107_answer.json)|13,14|44|103|102|0|0|249|
|总计||260|598|890|0|80|1828|

\(b^{-5}\) 全部为零。其余六项的小数预览如下。结果表中的 b、epsilon 两字段给出七项精确式，仅含有理数、\(\pi^2,\zeta(3),\zeta(5)\) 及其乘积。FFf 没有输入行。

|色|\(b^{-4}\)|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|\(b^1\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|0|−0.318945|3.426795|−17.270479|53.960791|−124.390092|
|FFA|0|3.579736|−40.289453|217.053393|−687.789393|1078.512515|
|FAA|1.375|−24.835132|237.928362|−1704.865768|10775.457562|−65531.083126|
|FFf|0|0|0|0|0|0|
|FAf|0|0.666667|−8.888889|64.594074|−357.648917|1831.266846|

## 四体总静系与反冲两体静系

沿用[固定四体质量的推导](v20jetsquare.md)。补齐 \(d_{01}=-1-\sum_{ij\ne01}d_{ij}\)，把角幂改为 \(s_{ij}^{d_{ij}}\)，得到光锥分数幂 \(m_i=X_i^{\rm tab}+{\bf1}_{i=0,1}-\sum_{j\ne i}d_{ij}\)。全部 \(m_i\ge0\)，\(m_2+m_3\le3\)，\(\sum m_i=3+|J|\)。固定总质量为 1，多出探测器权 \((x_0x_1/s_{01})^{3b}\)。

记两探测器能量的两倍为 \(X,Y\)，
\[
 Z=s_{01},\quad q=1-\frac{Z}{XY},\quad W=s_{23}=1-X-Y+Z,\quad
 P=X-Z,\quad R=Y-Z,\quad z=\frac{XY-Z}{PR}.
\]
\(q,z\) 分别是总静系和反冲两体静系的探测器夹角余弦加一后除以二。两个三腿分母正好是 \(1-Y,1-X\)。另有 J 中的 \(1-x_1,1-x_0\)，它们仍取决于光锥方向。含固定质量测度而尚未乘原总因子的密度为
\[
 \frac{\Gamma(h)^4}{\Gamma(2h)^2}
 X^{2h-1}Y^{2h-1}[q(1-q)W]^b\,dX\,dY\,dq .
\]
这是依次取出两探测器，再对反冲两体用质量平方 W 的二体相空间所得。积分范围为 \(0<X,q<1,\ 0<Y<(1-X)/(1-X(1-q))\)。将 Y、q、X 依次积分，可得总量 \(\Gamma(h)^7/[\Gamma(3h)\Gamma(4h)]\)，与横向行列式计算一致。

令 \(L=s_{02}/P,\ M=s_{12}/R\)，于是 \(s_{03}=P(1-L),s_{13}=R(1-M)\)。固定光锥分数 \(x_0=Xp,\ x_1=Yd\) 时，\(x_2\) 的条件矩可由 Gram 投影计算。置
\[
 g=\begin{pmatrix}2&X&Y\\X&0&Z\\Y&Z&0\end{pmatrix},\quad
 a=(1,x_0,x_1),\quad f=(PL+RM+W,PL,RM).
\]
则其均值、方差为 \(ag^{-1}f^T\) 和 \((ag^{-1}a^T)(fg^{-1}f^T)/(1+2b)\)。第三中心矩为零，且 \(x_3=1-x_0-x_1-x_2\)。[105、106 的程序](../src/v20jettwin_ang.py) 使用总静系的等价空间投影，[107](../src/v20jettwin_107ang.py) 直接用上述矩阵。

由球面积分，
\[
 \langle L^iM^j\rangle=
 \frac{\mathrm B(h+i,h+j)}{\mathrm B(h,h)}\,{}_2F_1(-i,-j;h;z).
\]
换 \(M\) 为 \(1-M\) 时改用 \(1-z\)。先对 L、M 部分分式，只有 \(i=j=-1\) 时级数不终止。提出一个 \(1/b\) 后的三元基是
\[
 1,\quad H(z),\quad H(1-z),\qquad
 H(z)=(1-z)^b\,{}_2F_1(b,b;1+b;z).
\]
对数微分 \(dH=b[(1-H)d\log z+H\,d\log(1-z)]\) 只含常矩阵。[反冲平均](../src/v20jettwin_rational.py) 同时处理了单极点和多项式矩。

## 光锥角函数

先记
\[
 F={}_2F_1(-3b,-3b;1+b;q),\qquad G=qF'/b,\qquad
 V=(1+8b)\mathrm B(1+4b,1+4b)(1-q)^{-3b}(F,G).
\]
无外极点时，只需 \((F,G)\) 的整数移位。105 组单独提出不依赖 q 的 Gamma 比及 \(1/(1+8b)\)。其余两组直接用 V。

### 一个外极点

取 \(B=1/Y,\ s=d\)，先固定 s，对另一探测器的方位角积分。令 \(\lambda=1-q,\ \eta=qs/[\lambda(1-s)]\)。归一化前的角积分向量为
\[
 Y_s=[s(1-s)]^{4b}(\mathcal F,\theta_\eta\mathcal F/b),\qquad
 \mathcal F={}_2F_1(-3b,-4b;1+b;\eta).
\]
\(\eta>1\) 时，第一分量的物理解改为 \(\eta^{3b}\mathcal F(1/\eta)\)，第二分量仍取其对数导数。两个半区的物理解在 \(\eta=1\) 连续。外极点只增加 \(I_B=b\int_0^1Y_s\,ds/(s-B)\) 两个分量。

为写出闭合微分方程，令
\[
 M_0=\begin{pmatrix}0&1\\0&-1\end{pmatrix},\quad
 M_1=\begin{pmatrix}0&0\\-12&8\end{pmatrix},\quad
 R_0=4I+M_0,\quad R_1=4I-M_0-M_1,\quad R_\lambda=M_1 .
\]
定义 \(I_j=b\int Y_s\,ds/(s-j)\)。对 s 分部积分给出
\[
 R_0 I_0=V,\quad R_1 I_1=(-V_0,-3V_0)^T,\quad
 R_\lambda I_\lambda=(0,3V_0-V_1)^T .
\]
最后一个组合在内部根 \(s=\lambda\) 正则。故
\[
 \frac{d I_B}{b}=[M_0\,d\log q-(M_0+M_1)d\log(1-q)]I_B
 +\sum_{j=0,1,\lambda}R_j(I_B-I_j)\,d\log(B-j).
\]
[移位程序](../src/v20jettwin_fraction.py) 同时下移 \(\mathcal F\) 的两个上参数，再对 s 作多项式除法。[四维角系统](../src/v20jettwin_beam.py) 使用这些矩阵。

### 两个外极点

记 \(A=1/X\)。先分解 \(x_0^i x_1^j/[(1-x_0)(1-x_1)]\)，多项式和单极点项分别用上面的 2 维、4 维系统。唯一新增的双极点主函数记为 \(b\sqrt{-D}\,I_{AB}\)，其中
\[
 \Delta(p,d)=4q(1-q)p(1-p)-[d-(1-q)-(2q-1)p]^2,\qquad D=\Delta(A,B).
\]
\(I_{AB}\) 是相同角密度乘 \(1/[(p-A)(d-B)]\) 的积分。该密度与
\((pd)^{3b}\Delta^{b-1/2}/[q^b(1-q)^{4b}]\) 成正比。双极点的齐次对数微分为
\(b\,d\log[-D/(q(1-q)^4(XY)^3)]\)。非齐次项可由
\(\partial_p[p\Delta\,{\rm density}/((p-A)(d-B))]\) 的全导数及交换式求出。对 q 求导时，固定 p 和相对方位角，有
\[
 2q(1-q)\partial_qd=p-(1-q)-(2q-1)d .
\]
所需一次矩和倒数矩由同一球面 Gauss 函数的相邻关系给出。[七维角系统推导](../src/v20jettwin_double.py) 逐项构造非齐次系数。两个单极点各取两分量，共 \(2+2+2+1=7\) 维。

## 三次对数积分

各步都把整数幂约化为简单极点。若 \(dY=b\sum_j M_j d\log(x-a_j)\,Y\)，高次极点的分部积分只需在 \(n\ne-1\) 处逆 \((n+1)I+bM_i\)，多项式部分改用 \(\sum_jM_j\)。积分后的 \(b\int Ydx/(x-a_i)\) 在剩余变量上的微分，除原系统的显式依赖外，增加 \(\sum_{j\ne i}bM_j(J_i-J_j)d\log(a_i-a_j)\)。每一步的整数移位都在 \(b=0\) Taylor 正则。

**105、106 组** 取 \(x=X/(1-X),\ r=x qY/(1-Y)\)。依次积分 \(x\in(0,\infty),r,q\in(0,1)\)。置 \(C=(1+x)(qx+r)\)，则
\[
 Z=xr(1-q)/C,\quad W=qx(1-r)/C,\quad
 z=\frac{(1+x)(qx+r)}{(x+r)(1+qx)},\qquad
 1-z=\frac{x(1-r)(1-q)}{(x+r)(1+qx)} .
\]
x 层的根为 \(0,-1,-r/q,-r,-1/q\)，r 层为 \(0,1,q,1/q\)。对 \(r=q\) 只保留 \(-1,-r/q\) 两个 x 积分的差，该差带一个 \(r-q\) 因子。对 \(r=1/q\) 同样处理。程序精确检查所有剩余系数的投影。最后 q 层只有 \(0,1,-1\)。一处需保留的因子是 \(1+qx=q(x+1/q)\)，它在 \(d\log(1-z)\) 带来 \(-d\log q\)。[连接矩阵](../src/v20jettwin_conn.py) 与[有理约化](../src/v20jettwin_reduce.py) 已含该项。

在 \(q\to1\) 的起始边界，反冲平均的两个分支 \(k=0,1\) 分别来自 1 和 \((1-z)^b\)，探测器平均的两个分支 \(j=0,1\) 来自 Gauss 本解及其 \(7b\) 次项。合并指数为 \(\rho b,\ \rho=-2+k+7j\)。无外极点时继续取 \(r\to1\)，x 积分只余一个 Beta。有外极点时，主分支多出
\[
 K=\frac{\Gamma(1+7b)\Gamma(1+b)}{\Gamma(1+8b)},\qquad
 T=b\int_0^1\frac{s^{7b}(1-s)^b}{s-1-x/r}\,ds.
\]
它满足 \(dT=b[(7T-K)d\log(1+x/r)+(T+K)d\log(x/r)]\)。在 \(r=1,x\to0\)，\(T\sim-K+\Gamma(1+b)\Gamma(1-b)x^b\)。沿 \(x/(1+x),r,q\) 的三个区间传输就给出 [105](../src/v20jettwin_exact.py) 和 [106](../src/v20jettwin_106exact.py) 的精确式。

**107 组** 用两个有序根 \(0<V<U\) 消掉角 Gram 根式。这里 U、V 是标量，与上节的向量 V 仅在本段重名。令
\[
 U+V=1-W=H,\qquad UV=XY-Z,\quad t=V/U,\quad
 Y=\frac{U+V-UV-X}{1-X}.
\]
此时 \(\sqrt{-D}=(U-V)/(XY)\)，积分域为 \(V<X<U,\ 0<H,t<1\)。含 \(1/[(1-X)(1-Y)]\) 的标量测度成为
\[
 \frac{H(U-V)}{(1+t)^2(1-X)(1-U)(1-V)}(UVZW)^b\,dX\,dH\,dt .
\]
[X 层](../src/v20jettwin_alphabet.py) 的根为 \(0,1,H-UV,V,U,H,-UV/(1-H)\)。H 层的根为
\[
 0,\ 1,\ \frac{(1+t)^2}t,\ 1+t,\ \frac{1+t}t,\ \frac{(1+t)^2}{1+t+t^2}.
\]
最后 t 的因子为 \(t,t-1,t+1,t^2+t+1,t^2+1\)。[稀疏分部积分](../src/v20jettwin_107reduce.py) 的三个矩阵维数依次是 21、147、882。端点 \(t=0\) 的留数含零本征值。对每个实际收缩行写 \(c=u+wM_0\)，其中 \(uM_0^m=0\)，后一项用全导数消去。另对 u 及其剩余 Jordan 链计算零端的正则化值，[16731 个有序积分项](../results/v20jettwin_107_endpoint.json) 在权六以内按原字逐项消为零。

在 \(t\to1\) 取 \(X=V+(U-V)\xi\)，只有 X 层两端的简单极点留下主项。双极点主函数因显式 \(U-V\) 消失。记 \(w=H/2\)，上述 \(\rho=-2+k+7j\) 的幂给出
\[
 (1-t)^{2\rho b}
 [w^4(1-w)^{-\rho}(1-H)^{1+k}]^b [\xi(1-\xi)]^{\rho b}.
\]
两端的 \(\xi\) 积分分别为 \(\pm b\,\mathrm B(\rho b,1+\rho b)\)。单极点主分支由上式的 K、T 给出，T 的分母改成 \(s-2/H\)。继续取 \(H\to0\) 时 T 趋零。实际收缩保留下来的 H 层只用到 \(0,1,2\) 三个根。随后[有序积分传输](../src/v20jettwin_107exact.py) 会产生三次单位根对应的字，所有这些字在最终系数里抵消。全程没有以数值识别替代字的约化。

提取反冲角的 \(1/b\)、三个简单极点积分的 \(1/b^3\) 及有外极点时光锥角的 \(1/b\) 后，105 组总乘数为
\[
 \frac{8e^{-3\gamma_Eb}\Gamma(1+4b)^2}
 {b^4h\Gamma(h)\Gamma(2h)\Gamma(2+8b)} .
\]
106、107 组的相应乘数为 \(8e^{-3\gamma_Eb}/[b^5 h\Gamma(h)\Gamma(2h)]\)。故最高只需权六。

## 交叉检验和界限

* [角系统检验](../results/v20jettwin_angular_checks.json) 用有理恒等式核对了双极点方程的 18 个导数、Gram 根式、反冲对数导数与单极点曲率。最初 105、106 在拆 \(1+qx\) 时漏过 q 因子，曲率和边界关系揭示该错误。文中只使用修正后重算的结果。
* [原探测器坐标](../src/v20jettwin_checks.py) 在每组三个不同单项中各取一个 \(D_{23}^{-1}\) 项，行系数置为 1。对相对角 \(u-v\) 和加权中心作两个径向积分，再合并两质量。若 \(x,y\) 为两探测器分数，置 \(r=1-x-y,\ A=\max(x(1-x),y(1-y)),\ \eta=\min(x(1-x),y(1-y))/A\)，余下 Gauss 为 \({}_2F_1(b,2b;4b;1-\eta)\)。其前三个修正项为 \(L/2,-L^2/4,L^3/12+3[L(\zeta_2+\operatorname{Li}_2\eta)+2\operatorname{Li}_3\eta-2\zeta_3]\)，\(L=-\log\eta\)。直接对剩余两个分数用双指数求积。[三组的 b 负二次至一次](../results/v20jettwin_check.json) 最大 \(|x-y|/(1+|x|)\) 小于 \(2.4\times10^{-13}\)。这一路独立于四体静系的角平均。
* [共同分母恒等式](../results/v20jettwin_identity.json) 同时取两种双二体角极点，在积分前把 J 的分母和同一分子相乘。105、106、107 三条约化路线给出的七项 Laurent 系数逐项精确相等。此检查是另造的代数测试，未把测试行计入物理结果。
* [107 的收缩表](../results/v20jettwin_107_words.json.gz) 含 97893 个有序积分项。把 1811 个不同的字在两个半区间各用 260 项幂级数重算，三个颜色各七阶的最大绝对差低于 \(3.0\times10^{-59}\)。该检验共享有理约化和边界公式。上述差值均为实测，未作严格误差包围。外部独立积分没有逐项复算全部 1828 行。

将 build/lib、src 加入 PYTHONPATH，设 OPENBLAS_NUM_THREADS 为 1。按下列顺序运行。早期探索用的 v20jettwin.py 没有进入此求值。

~~~text
python src/v20jettwin_rational.py
python src/v20jettwin_reduce.py
python src/v20jettwin_exact.py
python src/v20jettwin_fraction.py
python src/v20jettwin_reduce.py 106
python src/v20jettwin_106exact.py
python src/v20jettwin_107rational.py
python src/v20jettwin_107reduce.py
python src/v20jettwin_107t.py
python src/v20jettwin_107project.py
python src/v20jettwin_107words.py
python src/v20jettwin_107exact.py
python src/v20jettwin_107numbers.py
python src/v20jettwin_sum.py
python src/v20jettwin_verify.py
python src/v20jettwin_107endpoint.py
python src/v20jettwin_checks.py
python src/v20jettwin_identity.py
python tests/v20jettwin_test.py
~~~
