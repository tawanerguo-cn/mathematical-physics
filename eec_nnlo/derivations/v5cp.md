# A、B、C、F 的积分天线闭合与四体有限核

与 [D、E 的独立检验](v5dp.md) 合并，可在同一归一化下检验六个非单态色层的三体、四体显式极点与有限补偿项。[代数程序](../src/v5cp.py) 和 [结果](../results/v5cp.json) 处理 Laurent 系数，[独立四体程序](../src/v5cp_finite.py) 和 [数据](../results/v5cp_finite.json) 检查四体有限项。这里没有对剩余四体和五体 EEC 测量作解析积分。

## 一、两个不同的归一化

沿用 \(a=\alpha_s/(2\pi),\ Q^2=\mu^2=1,\ N=C_A,\ n=n_f\)。除去 \(a^3 C_F\) 及 Born 截面后，色层定义为
\[
 N^2 A+B+C/N^2+NnD+(n/N)E+n^2 F .
\]
于是 \(C_{FFF}=4 C,\ C_{FFA}=-2B-4C,\ C_{FAA}=A+B+C,\ C_{Fff}=4F\)。项目 EERAD3 接口还剥去因子 2，例如第三层是 \(C/2=C_{FFF}/8\)。下文三体插入、四体极点公式用前一种，第四节四体有限数值用后一种。

## 二、三体的四种独立插入

令 \(w=\ln s_{12}, y=\ln s_{13}, z=\ln s_{23}\)。\(r_i=e^{-\epsilon i}\)，其中 \(i=y,z\) 表示两种对数值。\(A_w,D_i,E_i,V_N,V_E,V_f\) 同 [D、E 检验](v5dp.md)，此处 \(V_N,V_E\) 的硬余项保留到 \(\epsilon^2\)。三体各式均再除以维数正规化的完整树 \(T_\epsilon\)。按 [0710.0346v3](https://arxiv.org/pdf/0710.0346v3) 式 (6.5)–(6.6)、(7.4)–(7.5)、(8.4)–(8.5)、(11.2)–(11.3) 有
\[
\begin{aligned}
 I_A={}&\tfrac12\sum_i[\mathcal D_4^0(i)+\mathcal D_3^1(i)+D_i V_N+b_c D_i(r_i-1)/\epsilon]
 -\tfrac18(D_y-D_z)^2\\
 &-\tfrac12(\widetilde{\mathcal A}_4^0(w)-A_w^2)-\widetilde{\mathcal A}_3^1(w),\\
 I_B={}&-\mathcal A_4^0(w)-\tfrac12\widetilde{\mathcal A}_4^0(w)-2\mathcal C_4^0(w)
 -\tfrac12 A_w(D_y+D_z)+A_w^2-\mathcal A_3^1(w)-\widetilde{\mathcal A}_3^1(w)\\
 &+\tfrac12(D_y+D_z)V_E-A_w V_N-b_c A_w(r_w-1)/\epsilon,\\
 I_C={}&\tfrac12\widetilde{\mathcal A}_4^0(w)+2\mathcal C_4^0(w)
 +\widetilde{\mathcal A}_3^1(w)-A_w V_E,\\
 I_F={}&\tfrac12\sum_i[\widehat{\mathcal E}_3^1(i)+E_i V_f+b_f E_i(r_i-1)/\epsilon].
\end{aligned}
\]
这里 \(b_c=11/6,\ b_f=-1/3\)。三体树天线至 \(\epsilon^2\)，其他积分天线至常数项。输入见 [hep-ph/0505111v3](https://arxiv.org/pdf/hep-ph/0505111v3) 式 (5.6)、(5.18)–(5.19)、(5.31)–(5.32)、(5.44)、(6.9)、(6.15)、(6.22)、(6.36)、(6.45)。两个原式差异会直接造成非零极点。

- (7.5)、(8.5) 最后乘未积分一圈三体的 \(\mathcal A_3^0\) 印为 \(s_{13}\)。在 (7.4)、(8.4) 积掉 \(A_3^0(1,i,2)\) 后，辐射体是映射后的 \(q,\bar q\) 两腿，应取 \(s_{12}\)。保留 \(s_{13}\) 会在 B、C 各留下 \((A_w-A_y)V_N,(A_w-A_y)V_E\)，最早在三阶极点出现。完整干涉均含 (4.28) 的二体虚因子。
- (5.31) 的 \(-137\pi^2/(12\epsilon^2)\) 与 [hep-ph/0403057v2](https://arxiv.org/pdf/hep-ph/0403057v2) (4.53) 的 \(-13\pi^2/(12\epsilon^2)\) 不同。取后者，亦符合 [两腿全积分](ibp_vv.md)。仅在这里改回前者会在 B 增加 \(124\pi^2r_w^2/(12\epsilon^2)\)。程序保留两类非零差异。

独立用 [VV](ibp_vv.md) 的 \(q^2/2+L_2+qH\) 和零阶 \(X_0-I_0^2/2+I_0 H(0)\) 核对。\(H=N(h_N+\epsilon h_{N1}+\epsilon^2 h_{N2})+N^{-1}(h_E+\epsilon h_{E1}+\epsilon^2 h_{E2})\)。四个色层各自消掉从四阶到一阶的全部极点，零阶中的 \(h_{N1},h_{E1},h_{N2},h_{E2}\) 也相消。以第三层为例，未加 20、11 有限余项前剩
\[
 P_C=-\frac{19}4 h_E+\frac{19}8w^2+
 \left(\frac{\pi^2}4-3\zeta_3-\frac{117}{16}\right)w
 +\frac{11\pi^4}{360}-\frac{27\pi^2}8+\frac{15\zeta_3}4+\frac{699}{64}.
\]
F 剩 \(P_F=\pi^2/72+(y-z)^2/72-13(y+z)/54+91/81\)。四层各自的完整系数见 JSON 的 three。对钉住版本 vvirtZQ.f 的所有 \(R=AR,BR,CR,FR\)，按 [v5dp.md](v5dp.md) 的权二函数恒等式化简后，都有 \(R(Y,Z)+R(Z,Y)=4 T_0 P_k\)，分子在有理多项式环中为零。此步未借助有限样本拟合。

## 三、四体显式极点

### 直接测量 \(J^{(4)}\)

取三种纯色裸干涉 \(p_1,p_2,p_3\) 依次对应 FFF、FFA、FAA。先令 \(p_2'=p_2-11U/(3\epsilon),\ p_3'=p_3-11V/(3\epsilon)\)，其中 \(U,V\) 为 FF、FA 的四体树。A、B、C 层相应为 \(p_1/4+p_2'/2+p_3',-(p_1+p_2')/2,p_1/4\)。

\(q\bar qgg\) 的树色序对角、非对角和另一对角内积记 \(h,t,k\)，则 \(U=h+2t+k,\ V=-t\)。四夸克用干涉 \(x,\ (U,V)=(x,-x/2)\)。下表 \(A_{ij},D_{ij},F_{ij}\) 为相应积分树三体天线，含 (7.9) 的 \(\mathcal F_3^0\)。上面的重整化干涉需加

|色层|两胶子|四夸克|
|---|---|---|
|A|\(h(D_{13}/2+F_{34}/3+D_{24}/2)/2+k(D_{14}/2+F_{34}/3+D_{23}/2)/2\)|0|
|B|\(-U(D_{13}+D_{14}+D_{23}+D_{24})/4-V A_{12}\)|\(-x(A_{13}+A_{24})/2\)|
|C|\(U A_{12}/2\)|\(x(A_{12}+A_{14}+A_{23}+A_{34}-A_{13}-A_{24})/2\)|

[树色相关](v4q.md) 给出的结果对任意内积和六个独立对数均无极点。再从三个有理相点保存的 IBP 基底读取每个泡，结合独立 \(d\) 维树重新展开。双极点、单极点常数和每个对数系数分别相消。F 仅有四夸克，\(p_{Fff}/4+d/(3\epsilon)\) 本身有限，\(d\) 是直接树。

### 映射 \(J^{(3)}\) 和大角软项

用 \(L_{ij}=\ln s_{ij}\)，小写 \(w,y,z\) 此处表示映射后的三体对数。两类映射分别是 \(d=(1,3,4)\to(q,g)\) 与 \(a=(1,3,2)\to(q,\bar q)\)。在前者 \(y=\ln s_{134}\)，在后者 \(w=\ln s_{123}\)。按 (6.5)、(7.4)、(8.4) 组合一圈天线、积分树天线和 \(b_c\) 尺度项。对 C 有
\[
 \left[\widetilde V_m+\widetilde A_{3,\ell}^1/A_{3,\ell}^0 + A_{12}\right]_0
 =\widetilde H_m+\widetilde H_\ell+\tfrac34,
\]
其中 \(m,\ell\) 区分映射后三体与局部天线，\(\widetilde V_m\) 是含二体虚因子的正号组合，\(\widetilde H\) 是 (5.15) 的有限函数除以树。F 同理剩 \(-10/9+2L_{34}/3\)。这两层都不需另加大角软项。

在 A、B 省略大角软项时，扣除共同排列权后剩
\[
 K_d=-L_{14}+L_{12}+L_{24}+y-z-w,\quad
 K_a=L_{12}-L_{14}-L_{24}-w+y+z,\qquad
 (A_d,A_a,B_a)_{\rm rem}=-\frac1{2\epsilon}(K_d,K_a,2K_a).
\]
为固定符号和归一，独立计算夹角固定的软积分。设硬轴 \(I,K\) 的总动量 \(P\)，\(s=P^2\)，软胶子 \(j\)，\(\xi=2P\cdot j/s\)，\(x=(1-\cos\theta_{ac})/2=s_{ac}s/[(s_{aI}+s_{aK})(s_{cI}+s_{cK})]\)，角在 \(P\) 静止系取。令 \(u_a=(1-\cos\theta_{aj})/2\)。eikonal 为 \(2x/(s\xi^2u_a u_c)\)。按与 \(A_3^0\) 相同的归一，积分测度是
\[
 \frac{s^{1-\epsilon}e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{2\Gamma(2-2\epsilon)}
 \xi^{1-2\epsilon}(1-\xi)^{-\epsilon}d\xi\,\frac{d\Omega}{\Omega}.
\]
能量给 \(B(-2\epsilon,1-\epsilon)\)。角因子 \(J(x)=\langle x/(u_a u_c)\rangle\)，用一个 Feynman 参数 \(t\) 合分母后取 \(v=4t(1-t)\)，得到
\[
 J(x)=4x\int_0^1\frac{dv}{2\sqrt{1-v}}
 {}_2F_1(1,3/2;3/2-\epsilon;1-vx).
\]
对 \(\epsilon<0,\ 0<x\le1\) 可按 \(1-x\) 展开。第 \(n\) 个系数中的 \(v^n\) 积分给 \((1)_n/(3/2)_n\)，剩下 Gauss 和 \({}_2F_1(1+n,1/2;3/2-\epsilon+n;1)\)。故
\[
 J(1)=-2(1-2\epsilon)/\epsilon,\quad
 \frac{J(x)}{J(1)}=x\,{}_2F_1(1,1;1-\epsilon;1-x)
 =x^{-\epsilon}{}_2F_1(-\epsilon,-\epsilon;1-\epsilon;1-x).
\]
三个负 \(\epsilon\) 点以 47 位算术直接积分 \(v\)，最大绝对差 \(1.4\times10^{-48}\) 以内。于是完整的归一化软积分为
\[
 \mathcal S(x)=\frac{s^{-\epsilon}e^{\gamma_E\epsilon}\Gamma^2(1-\epsilon)}
 {\Gamma(1-3\epsilon)}
 [\epsilon^{-2}-\epsilon^{-1}\ln x+\tfrac12\ln^2x+\operatorname{Li}_2(1-x)+O(\epsilon)].
\]
此处的 \(\mathcal S\) 等于 (3.33) 右边的一半。该相对归一也可由 \(x=1\) 时的双极点与 \(A_3^0\) 一致来固定。在 (3.35)–(3.36) 的六个有符号项中，常数和能量分母对数相消。以源码 softfinite 的次序，符号取 \((+,-,-,-,+,+)\)，组合 \(\sum\sigma\ln x\) 分别为 \(-K_d,K_a\)。取 \(-\sum\sigma\mathcal S\) 的常数项就是该源码的有限函数，单极点系数为 \(\sum\sigma\ln x\)。它在 \(A_d,A_a,B_a\) 的乘数依次为 \(-1/2,1/2,1\)。由此所有映射括号极点相消。程序还逐项比对 aversub2ZQ.f 中的有限多项式，保留一圈局部函数和 softfinite 为具名变量。未对所有映射的数值实现作全局可积性证明。

## 四、IBP 与四体有限函数逐路由比较

以下核均除以 \(2C_F\)。对树多项式 \(b_0+b_1\epsilon+b_2\epsilon^2+\cdots\)，与单个积分天线乘积的有限部分为
\[
 b_2+(k-L)b_1+
 (c-7\pi^2/12-kL+L^2/2)b_0 .
\]
三种天线 \(A,D/2,F/3\) 的 \((k,c)\) 分别为 \((3/2,19/4),(5/3,17/3),(11/6,73/12)\)。以此处理第三节的所有项，另加 UV 系数乘树的一次项。两胶子直接读取已约化的泡、三角、盒和五边形，胶子树用含鬼的色序内积。一圈函数端编译钉住版本 virtZQ.f 的 fLA34、fLB34、fLA、fLB、fLC、fua14、fub14、fuc14，使用 [D 的四倍精度设置](../src/v5ad4.py) 并同时提升默认单精度。LA34 中有 368./3. 一类默认实数常数，只提升显式双精度时，首点 \(A/2\) 仍有约 \(1.07\times10^{-6}\) 绝对误差。两种实数一并提升后，三组相点三色最大 \(|\Delta|/(1+|\mathrm{CDR}|)\) 小于 \(5.59\times10^{-32}\)。F 的四夸克还独立核对了 \([p_{Fff}]_0/8+d_1/6=d_0(-10/9+2L_{34}/3)/4\)。

四夸克纯色部分继续拆开。按 [有序干涉的定义](v4q.md)，在原始 FFF、FFA、FAA 分子行中筛出 X 与 Y 两组，各自 116 行，独立重做 IBP。两种树也由自旋迹直接取出。在 [D、E 交换标号证明](v5dp.md) 的记号下，令 \(c(S)=C40(S), \mathscr C=(12)(34)\)，以及
\[
 \ell=L_{12}+L_{14}+L_{23}-L_{34}-L_{13}-L_{24}.
\]
核对后的单个有序表示为
\[
\begin{aligned}
 B_{\rm ord}(S)&=\frac{fuc14-fua14}{8}
 +\left[-\frac{19}{4}+\frac34(L_{13}+L_{24})+\frac13 L_{34}-\frac{31}{18}\right]c(S),\\
 C_{\rm ord}(S)&=-\frac{fua14+fub14}{8}
 +\left[\frac{19}4-\frac34\ell\right]c(S).
\end{aligned}
\]
注意这里带 f 的包装函数各自已经包含 \(-1/8\)。对于 \(B/2\)、\(C/2\)，X 贡献分别为上式的一半，Y 贡献为将上式的所有参数换成 \(\mathscr C S\) 后的一半。两路分别和合并后均与 CDR 在上述三个点匹配。

相比指定版本 sigZQ.f 的字面式，需要同时处理两点。其一，树用真实外腿置换，去掉 [补边项](soft_dual.md)。其二，在 ff2x 与 ff4x 中，只有包装函数的差或和乘 \(1/2\)，别给随树的对数和常数再乘 \(1/2\)。例如第一相点，按 X 的归一，CDR 给 \(C/2\) 的分项 \(-1.70529493480436\)，照原式单个排序分配则为 \(-18.01331833017077\)。修订后单独这一路的缩放误差小于 \(6\times10^{-33}\)。这是对指定实现的有理点检查，尚未将独立 IBP 的完整有限函数与参考表达作符号恒等证明。

## 五、复算

项目根目录下使用既有四体核和相同版本的参考归档。测试依赖 SymPy、python-flint、NumPy 和 mpmath。完整比对还需要项目配置的 gfortran、gcc 和 libquadmath。

~~~bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
python src/v5cp.py
python src/v5cp_finite.py
V5CP_FULL=1 python tests/v5cp_test.py -v
python tests/v5dp_test.py -v
~~~

四项完整测试通过。省略 V5CP_FULL 只跳过重编译与四体有限项的重算。D、E 快速回归亦通过。所有参考函数只在构建目录内编译，原件保持不变。
