# 四体有限干涉的 PS 全角级数

四体有限干涉中剩下的混合测量有四个等价的初级与次级探测对。把它们一起处理，本页和 [PP](v20ab_hpp.md)、[SS](v20ab_hss.md) 给出全部四体有限干涉的无剩余积分级数。每一类对固定 \(0<z<1\) 几何收敛。PP 的数值有逐角尾界，PS 与 SS 目前证明了几何收敛并作数值对照，尚未逐角计算严格的误差半径。

## 1 在切面圆周上先积掉自旋

仍取 \(a=s_{134},\ b=s_{234},\ u=s_{34},\ S=1-a-b+u\)。设 \(x=1-b\) 为初级腿 1 的能量分数，\(E=(a+b)/2\) 为次级系统的能量，\(y=2E_3\)。将次级对静系的衰变方向记为单位向量 n。由于 3、4 两腿交换对称，干涉 \(h=u\mathcal H/16\) 有
\[
 h=h_0+h_{11}D_1^2+h_{12}D_1D_2+h_{22}D_2^2,\qquad D_i=s_{i3}-s_{i4}.
\]
四个系数分别是 [PP 所用八个标量函数](v20ab_hpp.md)的有理组合，\(h_0\) 在本式仅表示自旋多项式的常数项。[符号程序](../src/v20ab_hspin.py) 从 ub12 的原始 34 项及 Born 转移项逐项抽出四行，保存为[有理系数表](../data/v20ab_hspin.json)。

写 \(D_i=\boldsymbol D_i\cdot n,\ Z=D_1+D_2,\ y=E+Z/2\)。角条件为
\[
 V\cdot n=L,\qquad V=\boldsymbol D_1-zx(\boldsymbol D_1+\boldsymbol D_2),
 \quad L=zx(a+b)-(a-u).
\]
从 \(|\boldsymbol D_1|=a-u,\ |\boldsymbol D_1+\boldsymbol D_2|^2=(a+b)^2-4u\) 以及
\(\boldsymbol D_1\cdot(\boldsymbol D_1+\boldsymbol D_2)=(a-u)(a+b)-2xu\) 得
\[
 N^2=|V|^2=L^2+4x^2uz(1-z).
\]
在归一球面上 \(\delta(V\cdot n-L)\) 的积分为 \(1/(2N)\)。原角测量的 delta 另给 \(2xy\)，每对权 \(xy/2\)，合计四对后得到 \(2x^2\langle y^2h\rangle_{\rm circ}/N\)。此处利用初级腿交换对称性是在整个 Dalitz 域积分的意义下。

切面圆周上有
\[
 \begin{gathered}
 y=\frac{ux}{N^2}(K+\sqrt J\cos\phi),\qquad
 K=2xz(1-z)(a+b)+(2z-1)L,\qquad J=4z(1-z)S(ab-u),\\
 D_1=2zxy-(a-u),\qquad D_2=2(1-zx)y-(b+u).
 \end{gathered}
\]
第一式将 \(\boldsymbol D_1+\boldsymbol D_2\) 分解到 V 和垂直平面即可得到。因此只需 \(\cos^2\phi,\cos^4\phi\) 的 \(1/2,3/8\) 两个矩。令
\[
 \mathcal W=\langle y^2h\rangle_{\rm circ}
 =\frac{(ux)^2}{(N^2)^4}\sum_{i=1}^8\frac{P_i(a,b,u,z)}{Q_i(a,b,u)}\,f_i.
\]
[圆周消元](../src/v20ab_hpspol.py) 用精确多项式最大公因子约分。原四行单项可带 \(u^{-1}(ab-u)^{-2}\)，约分后所有这类因子都消失，八个分母的形状回到 PP 的各个分母。完整的 \(P_i,Q_i\) 见[投影表](../data/v20ab_hpspol.json)。这一步也能用于同样依赖二次衰变张量的实发射混合测量。

## 2 同时有理化质量三角和角测量

置 \(e=1-z,\ (t,w,v)\in(0,1)^3\)，定义
\[
 \begin{gathered}
 g=wv,\quad d=1-g,\quad s=1-t,\quad R=1-tg,\quad
 M=e w+zv,\quad A=w+z(1-w)(1-v),\\
 B=1-A=(1-w)(e+zv),\quad C=A-g=(1-v)(z+ew),\qquad D=1-t A=s+tB .
 \end{gathered}
\]
则
\[
 \begin{split}
 u&=gt^2,\qquad S=sR,\qquad x=sR/D,\qquad a=t(g+sC/D),\qquad b=t(B+sg)/D,\\
 a-u&=t x A,\qquad b-u=t[B(1-t^2g)+s^2g]/D,\qquad 1-a=(sD+tBR)/D,\\
 a+b&=t(1+g),\qquad \sqrt{(a+b)^2-4u}=td,\qquad N=txM.
 \end{split}
\]
反向构造时先取初级对静系极角参数 \(r\)，有 \(a=t(g+dr), b=t(1-dr)\)。对固定 \(t,g\) 令 \(A=(a-u)/(t x)\)，则 \(g<A<1,\ r=s(A-g)/(dD)\)。接着 \(w\) 是
\[
 e w-zg/w=A-z(1+g)
\]
的唯一正根，随 A 从 g 递增到 1，\(v=g/w\)。这就同时消去了三角和圆周两个平方根。Jacobian 可分步求出
\[
 \left|\frac{\partial(a,b,u)}{\partial(t,g,r)}\right|=t^3d^2,\quad
 \frac{\partial r}{\partial A}=\frac{sR}{dD^2},\quad
 \left|\frac{\partial(A,g)}{\partial(w,v)}\right|=M .
\]
因此全混合测量恰为
\[
 \boxed{\displaystyle
 H_{\rm PS}(\nu)=\int_0^1dt\,dw\,dv\,
  (t^2 wv)^\nu\,\frac{2d (sR)^2}{gD^3}\ \mathcal W .}
\]
没有额外的角根或分支选择。这里的质量测度是 \(da\,db\,du/u\)。三角使用
\[
 C_\triangle=\frac{2[\operatorname{Li}_2(t)-\operatorname{Li}_2(gt)]
 +\ln u\ln(s/R)}{td}.
\]
两个盒仍用 PP 的 \(R_a,R_b\)。\(H_{\rm PS}(\nu)\) 的单极为 \((2/3)H_{0,\rm PS}\)，常数项是 v3 base 之外需要加回的 \(h_{\rm PS}\)。

## 3 三十一张坐标图

[有理化程序](../src/v20ab_hpsmap.py) 将 \(P_i\) 对 a、b 同次化后代入。先约去公共因子，并把三角的 \(1/(td)\) 并入该系数。剩余各项都是 \(2d wv\) 乘上多项式，再除以以下正因子的整数幂
\[
 D,\ d,\ M,\ A,\quad gD+sC,\quad B+sg,\quad B(1-t^2g)+s^2g,\quad sD+tBR .
\]
所有项共同含 \(D^{-3}M^{-8}\)。在第一版代数中把 \(b-u\) 的 \(1-t^2 g\) 误写成 \(1-tg\)。该误差在对照独立的 MCFM 角张量时暴露，已在分母、投影和检验式中修复，并补上逐列精确清分母恒等式。文件名带 initial 的 PS 记录只用于追溯该错误。

取 \(w,v,t\) 各自最靠近的端点，每个坐标写成 \(y_i/2\) 或 \(1-y_i/2\)，共八块。每块再作 \(y_i=\prod_{j=1}^3\xi_j^{m_{ji}}\)。[分区程序](../src/v20ab_hpsfan.py) 只在某个因子的幂支撑没有共同最低项时切开指数锥。具体而言，取两个竞争的单项式差向量 \(\ell\)，按 \(\ell\cdot r\) 对锥射线 r 分正负。异号两射线的交向量为
\[
 r'=\frac{|\ell\cdot r_2|r_1+|\ell\cdot r_1|r_2}{\gcd(\text{各坐标})}.
\]
每步连结新射线并三角剖分，不退出原锥。程序以精确有理数验证 \(\sum |\det m|/\prod_j\sum_i m_{ji}=1\)。八块按 \(w,v,t\) 的端点二进制顺序，张数依次为 \(2,6,2,3,2,7,2,7\)。

每一张图的 Jacobian 为
\[
 J_m=\frac{|\det m|\,y_1y_2y_3}{8\,\xi_1\xi_2\xi_3}.
\]
正因子均可写成 \(w,v,t\) 与补变量的非负系数多项式，主单项式提取后，闭立方上仍有严格正的解析因子。程序以多项式支撑和射线的最小内积逐列检查扣除分母、乘回 Jacobian 后的阶数。[全表](../results/v20ab_hpsfan.json)中只有以下两种负阶。

* 在 \(w,v\to0\) 的五张图中，射线 \((1,1,0)\) 上至多出现单极。它的坐标记为 \(\lambda\)，质量为 \(u=\lambda^2 U\)，U 与 \(\lambda\) 无关。另外两个变量的质量幂不能提前删去。
* 在 \(w,v\to1\) 的四张图中，同一射线上只有三角列的有理系数为 \(-1\) 阶。其分子严格带一阶零。若 \(s\ge1/2\)，直接在 \(g=1\) 取差可见。若 \(s\le1/2\)，该列改写为
\[
 2[\operatorname{Li}_2(R)-\operatorname{Li}_2(s)]+\ln g\ln(sR).
\]
此处 \(R=s+td\)，而 \(\ln g\) 也带因子 d，故连同各个端点对数的系数都可约去。该面无接触项。

## 4 质量常数与收敛

将所有对数中的单项式提出。若 \(\operatorname{Li}_2(x)\) 的 \(1-x\) 含零点单项式，先作二对数反射。\(x\) 与 \(1-x\) 不能同时在同一图中带非空的零点单项式，因为这会使两者在立方原点同时为零。普通区间得到解析系数乘总次数至多 2 的显式对数多项式。质量单极区间则可写为
\[
 \frac{d\lambda}{\lambda}\lambda^{2\nu}U^\nu
 [F_0(\lambda)+F_1(\lambda)\ln\lambda] .
\]
两个 F 隐含其余两个变量，对 \(\lambda\) 解析。所需的三个 Laurent 系数逐图为
\[
 \begin{aligned}
 [\nu^{-2}]&=-F_1(0)/4,\\
 [\nu^{-1}]&=F_0(0)/2-F_1(0)\ln U/4,\\
 [\nu^0]&=\int_0^1\frac{d\lambda}{\lambda}
 [F_0(\lambda)-F_0(0)+(F_1(\lambda)-F_1(0))\ln\lambda]\\
 &\quad+ F_0(0)\ln U/2-F_1(0)\ln^2 U/8 .
 \end{aligned}
\]
最后仅需 [PP 中的有理矩](v20ab_hpp.md)和普通三次以内的对数矩。程序对 \(\ln\lambda\) 的系数也做了端点移除，没有数值强制二重极为零。端区角度允许对非质量轴施加 \(\xi\mapsto\xi/[k+(1-k)\xi]\) 并吸收 Jacobian 和对数平移，参数记录于每一张图。

三重插值只作用于剥离后的解析系数。固定开角时，由闭立方上的正性和可去零点，存在 \(\rho>1\) 使它们在三重 Bernstein 椭圆上全纯。设各系数连同接触项解析因子的绝对值总和以上界 M 控制，记 \(q=\rho^{-1}, V=(1-q)^{-1}, S_n=\sum_{k\ge n}k^2 q^k\)。普通三次对数矩的乘积不超过 6，涉及质量单极的加分布矩乘积不超过 \(4k^2\)。用三元 Chebyshev 系数界 \(8M q^{i+j+k}\) 和混叠到不更高的次数，截到每个方向 n 项时单图的绝对误差可取
\[
 16M\left[18q^n V^3+4V^2(S_n+2q^nS_0)\right].
\]
这证明逐项解析求值的几何级数存在且给出误差随阶数的形式。当前 PS 求和没有计算这两个常数的区间上界。

## 5 实算和复现

[有限和](../src/v20ab_hps.py)先在有理 z 精确专化系数，变换后的稀疏多项式用[三次嵌套 Horner](../src/v20ab_hps_poly.cpp)批量求值。--quad 使整数多项式收缩在 binary128 执行，对数、多对数和最终数组仍用浮点双精度。数学公式对所有开区间实 z 有效。编程接口以传入的十进制文本为角度。

\(z=1/2\) 的 [32 阶结果](../results/v20ab_hps_0.5_32_q.json)给出
\[
 [\nu^{-2}]=4.84\times10^{-18},\qquad
 [\nu^{-1}]=-3.097664144643178,\qquad
 h_{\rm PS}=8.549838908949726 .
\]
单极加上 PP 的单极，与独立的无质量 \(2H_0/3\) 差约 \(10^{-15}\)。[MCFM 对照](../tests/v20ab_hps_check.py)从四个独立方向恢复自旋张量，再用原球面圆环积分，逐张同精确系数表核对。在半角的 [31 个点](../results/v20ab_hps_check_0.5.json) 上，最大绝对差 \(4.33\times10^{-14}\)。这项检查不使用二对数压缩式或分母约分结果。

两端角度的 M 最容易造成收敛慢。若某个非质量轴只压低 M 中系数较大的那一项，--squared 先把该轴换成 \([x/(k+(1-k)x)]^2\)，其中 \(k=\max(z/e,e/z)^{1/4}\)。Jacobian 另外吸收，每次显式对数的矩权乘 2。该代换不移动质量极点。它与简单有理代换的差保存在整色重组表中。

已有 data 与 results 表时，直接运行 python src/v20ab_hps.py .5 32 --quad 即可。首次运行按给定 z 在 build 下生成可重建的多项式表，用 GNU C++17 与 libquadmath 编译三元求值器。若需从原始 34 项重建，依次运行 src/v20ab_hspin.py、src/v20ab_hpspol.py、src/v20ab_hpsfan.py。多个角度可用 src/v20ab_hpstab.py 一次传入，共用符号代换。
