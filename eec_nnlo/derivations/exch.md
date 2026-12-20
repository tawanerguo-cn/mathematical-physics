# 同味交换四夸克树干涉中的单泡及反项

## 定义和结论

沿用[统一约定](conventions.md)，设 \(f=T_F n_f\)，\(L=\ln(\mu^2/Q^2)\)。本页用 \(0<z<1\)，有标号末态为 \(1_q,2_{\bar q},3_q,4_{\bar q}\)。下述系数是
\[
 \mathcal E_{\rm X}=
 a^2 C_F(C_A-2C_F) B_{\rm X}
 +a^3 C_F(C_A-2C_F) f\, C_{\rm X}(z;L).
\]
选定的三阶图是同味四夸克交换干涉中任一侧内胶子的一次夸克泡，外加对应该干涉的耦合一次反项。把该子项加入六色数组时，\(C_F^2 f\) 加 \(-2C_{\rm X}\)，\(C_F C_A f\) 加 \(+C_{\rm X}\)。本项在开区间单独有限，其他图仍须计算。它给出一个边界及分支已固定的二重积分表示。另见[小角](exch_small.md)与[背对背](exch_back.md)的 leading power 闭式，以及[全角线性可约化与字母表](exch_linear.md)。

令 \(Q=1\)，全部 \(s_{ij}\) 以 \(Q^2\) 为单位。设 \(W(z)=\sum_{i<j} x_i x_j\delta(z-z_{ij})/2\)，定义
\[
 \mathcal P[F]=(16\pi^2)^2\int\frac{d\Phi_4}{\Phi_2}\,W(z) F.
\]
最终投影为
\[
 \boxed{B_{\rm X}=-\mathcal P[C_4^0],\qquad
 C_{\rm X}(z;L)=-\frac23\mathcal P\!\left[C_4^0
 \left(\ln(s_{23}s_{34})-\frac{10}{3}-2L\right)\right]} .
\]
核 \(C_4^0\) 的具体有理式见下一节。\(B_{\rm X}\) 已包含在全 NLO 解中。三阶的对数权重需要新的有标号积分，不能只从已求和的 NLO 角分布读出。数值实现 [exch.py](../src/exch.py) 的 evaluate(z,L=0) 返回两个颜色增量，依次对应 \(C_F^2 f,C_F C_A f\)。函数为数值求积，近极端端点时应加密网格。

## 1. 固定配对和归一化

定义 \(X_i=q-p_i\) 和剥去耦合色矩阵的电流
\[
 V_{ij}^{\alpha\mu}=
 \frac{\gamma^\alpha\gamma\cdot X_j\gamma^\mu}{X_j^2}
 -\frac{\gamma^\mu\gamma\cdot X_i\gamma^\alpha}{X_i^2},\qquad
 J_{12}^{\mu}=\frac{(\bar u_1 V_{12}^{\alpha\mu}v_2)(\bar u_3\gamma_\alpha v_4)}{s_{34}}.
\]
\(J_{14}\) 由 \(2\leftrightarrow4\) 给出。直接配对的流为 \(J_{12}+J_{34}\)，交换配对为 \(J_{14}+J_{32}\)，两者在振幅中相减。色张量分别取 \(D=t^a_{12}t^a_{34}\)、\(E=t^a_{14}t^a_{32}\)，因此
\[
 \frac{\langle D,E\rangle}{N_c}=C_F(C_F-C_A/2).
\]
交换部分的四个交叉项，经测量对称的重标记和电荷共轭，积分相同，抵消 \(1/(2!2!)\)。每项保留两倍实部和交换负号。两个电磁顶点投影在同一个缝合的费米环上，味电荷和与 Born 相消，原交换干涉无独立 \(n_f\)。在插泡时必须把相应的内胶子虚度随同标号一起移换。

用 [Gehrmann-De Ridder、Gehrmann 和 Glover，hep-ph/0505111v3](https://arxiv.org/pdf/hep-ph/0505111v3) 正文第 77–78 页（PDF 78–79）式 (9.5)–(9.6)、(9.10)–(9.13)。原文色流基的振幅等于 \(J/2\)，因为 Fierz 恒等式中有 \(T_F=1/2\)。在四维取
\[
 C_4^0(1,3,4,2)=-\frac1{16}\sum_{\rm spin}(-g_{\mu\nu})\,
 \operatorname{Re}(J_{12}^\mu J_{14}^{\nu*}).
\]
直接计算时是一条迹。令 \(P_i=\gamma\cdot p_i\)，\(\bar V=\gamma^0 V^\dagger\gamma^0\)，则
\[
 C_4^0=\frac{g_{\mu\nu}}{16 s_{34}s_{23}}
 \operatorname{Re}\operatorname{tr}
 [P_1 V_{12}^{\alpha\mu}P_2\gamma_\beta P_3\gamma_\alpha P_4\bar V_{14}^{\beta\nu}].
\]
在归一化中，\(g_s^4=(8\pi^2)^2 a^2\)，Born 自旋和为 4，故 \(B_{\rm X}\) 中的常数为 \(-(16\pi^2)^2\)。测量含全部六个无序对。

定义 \((a,b,c,d,h,j)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})\)，仅本段 \(a\) 表示不变量。取
\[
 T=a+b+d,\quad U=b+c+j,\quad V=d+h+j,\quad K=(aj-cd)(a+c+d+j),
\]
\[
 N=-\{2b(a+d)(c+j)V^2+[K+bh(c-a-d-j)]UV
 +[-K+bh(a-c-d-j)]TV+2h[bh-(a+c)(d+j)]TU\}.
\]
则 \(C_4^0=N/(2djTUV^2)\)。[exch_kernel.py](../src/exch_kernel.py) 同时实现上述紧凑式和原文第 36–37 页（PDF 37–38）式 (5.42)–(5.43) 的两项相加，用符号化简证实相等及 \(2\leftrightarrow4\) 对称性。交叉参照 EERAD3 本地源 `src/core/ants.f` 第 958 行起的 C40，调用时 \(s_{1234}=1\)。[直接迹核验](../results/exch_validate.json) 对 20 个相点与上式作独立比较，最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 为 \(1.31\times10^{-13}\) 以内，两个有序流的最大归一化 Ward 余量为 \(1.24\times10^{-16}\) 以内。

## 2. 重整化和单独有限性

由[单泡谱](ibp_pp.md)的实部公式，作用在任一侧振幅的真空极化为
\[
 -\frac{a f}{\epsilon}K_\epsilon e^{L\epsilon}(s_{ij})^{-\epsilon},\qquad
 K_\epsilon=\rho_\epsilon\pi\epsilon\cot(\pi\epsilon)
 =\frac23(1+5\epsilon/3+O(\epsilon^2)).
\]
树级交换迹为实，时间样虚部不进入。两侧虚度分别为 \(s_{34},s_{23}\)，一般并不相等。对裸耦合平方的一次 UV 反项是 \(-a\beta_0/\epsilon\)，其 \(f\) 部分为 \(+4 a f/(3\epsilon)\)。所以乘在完整 CDR 树干涉上的相对系数为
\[
 \frac1\epsilon\left[\frac43-K_\epsilon e^{L\epsilon}
 \left(s_{34}^{-\epsilon}+s_{23}^{-\epsilon}\right)\right].
\]
常数级括号为零，故任意 \(O(\epsilon)\) 树迹、相空间和 Born 归一化项都在此点相消。剩下开篇的对数权重。符号表见 [exch_validate.json](../results/exch_validate.json) 的 UV_VP。尺度导数为 \(-4B_{\rm X}/3\)，与 \(\beta_0\vert_f\) 一致。

交换项的唯一领先双未分辨极限是 \(2,3,4\) 三共线，见 hep-ph/0505111v3 第 65 页（PDF 66）式 (8.30) 和随后文字。它把态缩为两条相反方向硬腿。对支集远离 \(z=0,1\) 的测试函数，三共线区域若各能量分数有限，则测量严格为零。能留在支集中的非共线软粒子至少带一次能量抑制。对单一 \(s_{23}\to0\) 或 \(s_{34}\to0\)，只有一侧的树振幅有该劈裂极限，另一侧正规，干涉至多像 \(1/\sqrt{s_{ij}}\)。单软夸克没有软胶子的 eikonal 双极点。两软夸克若来自同一软胶子，也只有一侧有该软增强，另一侧只含被交换的软旋量或单一硬共线母线。于是相空间中的非积分性只可能来自共同的三共线极限。乘任意一个切口的单对数不改变这些幂次结论。对单一共线项若先拆去有理式分子中的相消，可能出现虚假的角发散。

本子类与 [Abelian 次级矢量流修正](abvp.md) 的初级标号和味迹不同。后者没有同味交换，使用的是三体树的 \(\beta_1\) 反项。本页只使用 \(a^2 B_{\rm X}\) 这一部分的 \(\beta_0\vert_f\) 反项。若使用已 UV 重整的四体一圈振幅，或者统一加入 \(-\beta_0 B/\epsilon\)，不得再把本页反项加第二次。剥色后交换项可在此定义下分离，若改变有限耦合方案或真空极化有限减除，子项会改变。未给出同一颜色的其余图。

## 3. 用测量消去自由度

选一被测对 \((i,j)\)，未测对记作 \((k,l)\)。取
\[
 m=s_{kl},\quad u=1-m,\quad 0<m,t<1,\quad
 x=x_i=ut,\quad y=x_j=\frac{u(1-t)}{1-zut},\quad
 g=zxy,\quad A=x-g,\quad B=y-g.
\]
因此 \(g+A+B+m=1\)，余下动量 \(M=q-p_i-p_j\) 未来指向，\(M^2=m\)。测量 delta 产生 \(xy\)，变量变换给 \(u/(1-zut)\)。从两体衰变分解可得单个配对的 \(\mathcal P\) 权重
\[
 \int_0^1 dm\,dt\;\frac{u(xy)^2}{2(1-zut)}
 \int_0^1 d\lambda\int_0^{2\pi}\frac{d\phi}{2\pi}.
\]
在 \(M\) 静系定义 \(\lambda=(1-\hat p_i\cdot\hat p_k)/2\)，\(Z=gm/(AB)=zm/(1-zu)\)，另令
\[
 r=A\lambda,\quad p=A(1-\lambda),\quad
 Y=B[(1-Z)\lambda+Z(1-\lambda)]+2B\sqrt{Z(1-Z)\lambda(1-\lambda)}\cos\phi.
\]
这样 \((s_{ik},s_{il},s_{jk},s_{jl})=(r,p,Y,B-Y)\)。\(2\leftrightarrow4\) 的对称性将六个配对压为四行。表中 \(H\) 是对数的参数，即权重为 \(\ln H\)。

|配对|\((i,j,k,l)\)|\((a,b,c,d,h,j)\) 的值|重数|\(H\)|
|---|---|---|---|---|
|12、14|\((2,1,3,4)\)|\((g,Y,B-Y,r,p,m)\)|2|\(rm\)|
|13|\((3,1,4,2)\)|\((B-Y,g,Y,p,m,r)\)|1|\(pr\)|
|23、34|\((3,2,4,1)\)|\((B-Y,p,m,g,Y,r)\)|2|\(gr\)|
|24|\((4,2,3,1)\)|\((B-Y,m,p,Y,g,r)\)|1|\(r^2\)|

在 24 行，原对数是 \(\ln(Yr)\)。测量 24 本身不区分 2、4，故在相空间积分中两项相等，可换为 \(2\ln r\)。该替换在固定其余变量时通常不逐点成立。

## 4. 解析消去两个内角

记 \(R=g+r,P=g+p+B\)，\(Y=c_0+c_1\cos\phi\)。逐行将 \(2djTUV^2\) 写成与 \(\phi\) 无关的乘子和多项式
\[
 \big(R+Y,\ (R+Y)(P-Y),\ (R+Y)^2(P-Y),\ Y(R+Y)^2\big).
\]
分子 \(N(Y)\) 的次数依次为 3、2、4、2。先作多项式长除及部分分式。多项式只需 \(1,c_0,c_0^2+c_1^2/2\) 三个平均，极点项用
\[
 \left\langle\frac1{R+Y}\right\rangle=\Delta_+^{-1},\quad
 \left\langle\frac1{P-Y}\right\rangle=\Delta_-^{-1},\quad
 \left\langle\frac1{(R+Y)^2}\right\rangle=\frac{R+c_0}{\Delta_+^3},\quad
 \langle Y^{-1}\rangle=\frac1{B|\lambda-Z|}.
\]
\(\Delta_+^2=(R+c_0)^2-c_1^2\)，\(\Delta_-^2=(P-c_0)^2-c_1^2=\Delta_+^2(1-\lambda)\)。取实正根。24 行分子 \(N(0)\) 含因子 \(Br-gm=AB(\lambda-Z)\)，因而对 \(Y^{-1}\) 的表观发散约去后只剩符号跳跃。固定 \(\lambda=Z\) 取哪侧值不影响积分。

[exch_reduce.py](../src/exch_reduce.py) 的 fields 实现上述有理约化。令 \(D=\Delta_+\)，写 \(D^2=a_0^2+2 b_0\lambda+c_2\lambda^2\)，则
\[
 a_0=g+BZ,\qquad c_2=(A+B)^2-4gm.
\]
每个角积分的被积函数现为
\[
 R_0(\lambda)+\frac{R_+(\lambda)}{D(\lambda)}
 +\frac{R_-(\lambda)}{D(1-\lambda)}
 +\operatorname{sgn}(\lambda-Z)R_s(\lambda)
\]
乘 1 或 \(\ln H\)，四个系数均为有理函数。各分支在 0、1 至多剩表观单极点。逐支减去 \(a/\lambda+b/(1-\lambda)\)，其中 \(a,b\) 是两端的相应极点系数，**在换元前**代数验证每行 \(\sum a=\sum b=0\)，所以不引入任意有限部。符号分支从 \(Z\) 分开后分别线性映到单位区间。对正根分支用
\[
 v=\frac{\lambda}{D+a_0},\quad w=(2g+A+B)v,\qquad
 \lambda=\frac{2v(a_0+b_0v)}{1-c_2 v^2},\quad D=\frac{a_0(1+c_2v^2)+2b_0v}{1-c_2v^2}.
\]
负号标记的根先反射 \(\lambda\to1-\lambda\)。两者均有 \(0<w<1\)。这一步把内角积分降为有理函数与有理参数对数的乘积，权重不超过二。对于一般非退化的物理有理数输入，程序通过精确部分分式分出所有极点，复极点成共轭对出现。

具体而言，定义
\[
 I_b=\int_0^1\frac{dw}{w-b}=\ln(1-1/b),\quad
 G_{ba}=\int_0^1\frac{\ln(1-w/a)}{w-b}dw.
\]
对 \(a\ne0,1,b\) 令 \(u=1-1/a,v=1-b/a\)，有
\[
 G_{ba}=\ln u\ln(1-u/v)+\operatorname{Li}_2(u/v)-\operatorname{Li}_2(1/v).
\]
沿单位区间连续取支，程序用主值并将共轭项合并，最后检验虚部。对数为 \(\ln w\) 时用 \(\operatorname{Li}_2(1/b)\)，对 \(a=1\) 用 \(-\operatorname{Li}_2(1/(1-b))\)，对 \(a=b\) 用 \(\ln^2(1-1/a)/2\)。高次极点可对 \(b\) 微分，程序改用分部积分及降幂递推。对数两端若有发散，先从原函数中减去对应端点值，避免分项发散。

令 \(I_j^{(0)}, I_j^{(1)}\) 为每行消去两个角后的无对数和有对数结果。于是只余
\[
 C_{\rm X}(z;L)=-\frac23\int_0^1 dm\,dt\,
 \frac{u(xy)^2}{2(1-zut)}\sum_j n_j\left[I_j^{(1)}
 -(10/3+2L)I_j^{(0)}\right].
\]
这是角变量的精确积分表示。外层两积分尚未化闭式。calculate(g,A,B,m) 用 SymPy 有理数输入，返回四行的两个内角结果，适于核验，不适合大规模网格。三个有理相点的二重对数结果与原极角变量的直接积分对比，38 位工作精度下最大绝对差为 \(3.53\times10^{-37}\) 以内。直接极角求积若把分开的表观极点用普通工作精度累加，会在例如 \((g,A,B,m)=(0.1,0.3,0.4,0.2)\) 的 13 行产生约 \(10^{-3}\) 偏差。程序对各节点临时提高精度处理这一消去。结果见 [exch_reduce.json](../results/exch_reduce.json)。

## 5. 九点求积和检验

生产用 [exch.cpp](../src/exch.cpp) 采取另一路线，仅解析消去 \(\phi\)，对 \(m,t,\lambda\) 做三维 Gauss–Legendre 求积。因为分子最多四次，五节点离散余弦变换精确展开该多项式。对各余弦频率 \(n\) 使用
\[
 \left\langle\frac{\cos n\phi}{a+b\cos\phi}\right\rangle
 =\frac{[-b/(a+\Delta)]^n}{\Delta},\qquad \Delta=\sqrt{a^2-b^2}.
\]
对 \(a\) 微分生成二次极点。24 行直接用 \(N(0)\) 中约去的因子消掉表观极点。三个相点用原天线角度直接求积比对四行，最大归一化差 \(1.88\times10^{-16}\) 以内。

每个积分区间都从中点切成两半，各端用 \(v^p/2\) 映射，\(\lambda\) 还先在 \(Z\) 分段。调试时只向 0 和 1 加密，\(z=0.01\) 在 32 个点时给出错误的 \(B_{\rm X}=-2.59\)，而独立 NLO 为 \(-5.9061\)。对内跳跃点的两侧同时加密后收敛大幅改善。最终用 \((n,p)=(16,4),(28,5),(40,5),(52,5)\)，每个基础区间有 \(n\) 个 Gauss 节点。[exch.json](../results/exch.json) 记录九点及各行贡献。末两档 \(C_{\rm X}\) 最大绝对变化为 \(4.54\times10^{-7}\) 以内。以 [Dixon 等 1801.03219v2](https://arxiv.org/pdf/1801.03219v2) 第 9 页式 (20a)–(22a) 与附件的 \(2 B_{qq_{\rm int}}\) 作为外部参考，使用项目的 nlo.identical 读出，最高一档 \(B_{\rm X}\) 的最大绝对偏差约 \(4.43\times10^{-8}\)。该偏差在背对背一侧未随网格单调变小，因此不把网格变化量解释为严格误差界。三阶的对数插入无独立公开角度表。半角值约为 \(C_{\rm X}(1/2;0)=2.83377779\)。

从项目根目录依次运行下列命令，其中验证程序会在 build 生成本地 C++ 产物。

```bash
python src/exch_validate.py
python src/exch_reduce.py
python src/exch.py
python tests/test_exch.py -v
```

## 6. 固定内胶子虚度和 EERAD3 中的两种排序

本节专门审核项目本地参考源码中的 `ee2y` 一项。为免与耦合和味数混淆，这里用
\[
 (a,b,c,d,e,j)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34}),\qquad
 h(v)=-10/9+(2/3)\ln v,\quad \mu=Q.
\]
记 \(C=C_4^0(a,b,c,d,e,j)\)，其中六个参数直接按 C40 的函数顺序写出。第 1 节的迹是单个 \(234\) 三共线排序。其内胶子为 \(d,j\)，本身只对 \(2\leftrightarrow4\) 对称。两侧真空极化的相对系数为 \(h(d)+h(j)\)。由于完整测量在交换 \(2,4\) 下不变，\(\mathcal P[C h(d)]=\mathcal P[C h(j)]\)。若希望只保留 \(\ln s_{34}\)，则在剥掉 \(C_F^2 T_F n_f\) 后得到
\[
 2\mathcal P[(h(d)+h(j))C]=4\mathcal P[h(j) C].
\]
右边也等于 \(2\mathcal P[h(j)(C+C')]\)，其中
\[
 C'=C_4^0(a,e,d,c,b,j).
\]
这是腿置换 \((1,2,3,4)\mapsto(2,1,4,3)\) 加整体电荷共轭所给的 \(134\) 三共线排序。\(C'\) 的内胶子为 \(c,j\)，有 \(1\leftrightarrow3\) 对称性。这个平均在六对全部相加并积分后才可采用。无标号化的树级 EEC 与有标号的内胶子权重须同步变换。

本地 `src/Zqq/sigZQ.f` 的 NLO 部分第 427 行起使用单个 \(C\)，并在注释中列出 \(234\) 和 \(134\) 的倍数。NNLO 部分第 494 行附近有另一种平均，第二项为
\[
 C_{\rm d}=C_4^0(j,e,d,c,b,a).
\]
该顺序将每条边映为四顶点完全图中的补边。以腿 1 为端点的三条边的像组成三角形，故任何腿的重标记都无法实现此变换。[exch_dual.py](../src/exch_dual.py) 还逐一枚举了全部 24 种置换。该源码中的 \((-4/N_c)\times(2\,\mathrm{tr})\,\mathrm{ee2y}\) 乘外部 \(C_F/4\)，其中 \(\mathrm{tr}=T_F n_f\) 且 \(1/N_c=C_A-2 C_F\)。投影到 \(C_F^2 T_F n_f\) 后得到 \(2 h(j)(C+C_{\rm d})\)。这和上段物理插泡的积分有实质差别。

取物理软路径 \(\rho=x_1\)，\(a=b=c=\rho/3\)，\(d=e=j=(1-\rho)/3\)。可在三硬腿的静系取等能且夹角 \(120^\circ\) 的硬动量，使软腿垂直其平面，然后把全体系 boost 到质心系。直接代入有
\[
 C=\frac{\rho^2(2-\rho)}{(1-\rho)^2(1+\rho)^2},\quad
 C'=\frac{3\rho^2}{(1-\rho)(1+\rho)^2},\quad
 C_{\rm d}=\frac{(1-\rho)^2(1+\rho)}{\rho^2(2-\rho)^2}.
\]
在软极限，三条硬腿两两的测量角都趋于 \(z=3/4\)。补边核具有 \(1/(4\rho^2)\) 项，乘上 \(\rho\,d\rho\) 后就有对数敏感性。下节检验角度平均和三体积分是否会使其系数消失。

## 7. 补边核的软面和独立 Mellin 积分

这里只给出上述孤立项中腿 1 软面的系数。此数值不加入物理角分布，也不能直接用来改动其他颜色的扣除。令 \((D,E,F)=(s_{23},s_{24},s_{34})\) 表示三硬腿在 \(\rho=0\) 的极限，\(D+E+F=1\)，\(A=D+E,H=E+F,Z=E/(AH)\)。置
\[
 a=\rho x,\quad c=\rho y,\quad b=\rho(1-x-y),\qquad
 x=A t,\quad y=H[Z+(1-2Z)t+2\sqrt{Z(1-Z)t(1-t)}\cos\phi].
\]
相空间首项为
\[
 (16\pi^2)^2\frac{d\Phi_4}{\Phi_2}=\rho\,d\rho\,dD\,dE\,dt\,\frac{d\phi}{2\pi}.
\]
将 \(R=\lim_{\rho\to0}\rho^2 C_{\rm d}\) 按 \(y\) 部分分式分解，只有一次、常数和倒数。利用 \(\langle 1/y\rangle=1/(H|t-Z|)\)，以 \(\sigma=\operatorname{sgn}(t-Z)\) 记，得到
\[
 \langle R\rangle_\phi=-2+\frac HA(2Z-1)-\sigma\frac AH+
 (1+\sigma)\frac{1+E^2}{2AH t}.
\]
因此软方向平均和三体矩权重分别为
\[
 M=-2+(2Z-1)\left(\frac AH+\frac HA\right)-\frac{1+E^2}{AH}\ln Z,
 \qquad W=\int_0^1 2z(1-z)W(z)dz=\frac{2DEF}{AH(D+F)}.
\]
在固定硬运动学和普通软方向，成对下限 \(s_{ij}>y_0\) 仅将 \(\rho\) 下限改成随方向变化的 \(y_0\) 倍数。于是 \(2 h(F) C_{\rm d}\) 对应这一软面的 \(\ln(1/y_0)\) 系数为
\[
 S=-\frac{20}9 M_0+\frac43 M_1,\qquad
 M_k=\int_{D,E>0,\,D+E<1} dD\,dE\, W M \ln^k F .
\]
角方向单共线端的分子抵消使倒数平均的一侧变为符号跳跃。硬三体的端点在矩权重下也可积。上述结论针对该软面，不推断完整程序在所有未分辨区域及其他项合并后的行为。

固定 \(F\)，换元 \(w=Z\)，则 \(E=FAw/(1-Aw)\)，\(dE/dw=FA/(1-Aw)^2\)。对 \(w\) 的有理部分作部分分式，含对数的基本积分为
\(\int_0^1\ln w\,dw/(1-rw)=-\operatorname{Li}_2(r)/r\)，其高阶极点由微分给出。记 \(T=\operatorname{Li}_2(1-F),U=\operatorname{Li}_2(1-F^2), P=1+F\)。积分后的 \(M_k\) 为 \(\ln^k F\) 乘下式在 \(0<F<1\) 上的积分
\[
 \begin{aligned}
 &-6F+3-6/P+4/P^2-1/A\\
 &+\left(5F+12+6/P-10/P^2+4/P^3-15/A+3/A^2\right)\ln F\\
 &+\left(2F+6-12/A+6/A^2\right)T-\frac{4 F^2}{(1-F^2)^2}U .
 \end{aligned}
\]
全式在 \(F=1\) 的对数发散相消。分项计算时统一把上限取成 \(1-\delta\)，FP 取 \(\delta\to0\) 展开中的常数。对 \(u^{x-1}\operatorname{Li}_2(1-u)\) 除以 \((1-u)^j\) 的 Mellin 积分记为 \(D_j(x)\)。对 \(j=2\) 用同样的有限部定义。分部积分得
\[
 D_0(x)=\frac{\psi_1(x+1)}x,\quad
 D_1(x+1)=D_1(x)-D_0(x),\quad
 D_2(x)=2+(1-x)D_1(x)-x\psi_1(x)-\psi(x)-\gamma_E.
\]
特别是 \(U\) 一项换成 \(u=F^2\) 后上限变为 \(1-2\delta+O(\delta^2)\)，贡献为
\[
 -2^{1-k}D_2^{(k)}(3/2)+2\ln 2\,\delta_{k0}.
\]
遗漏上限改变量会改变有限常数。其余有理项按几何级数及 \(d[F/(1+F)^j]/dF\) 递推。

有 \(D_1(1)=\zeta_3,D_1'(1)=-\zeta_2^2/2\)，后者由 \(T'=\ln F/(1-F)\) 直接给出。半整数处用
\[
 D_1(x)=\sum_{m>n\ge0}\frac1{(m+x)^2(n+x)},\qquad
 t(p,q)=\sum_{m>n>0\atop m,n\ \mathrm{odd}}\frac1{m^p n^q},
\]
\[
 D_1(1/2)=8t(2,1),\qquad D_1'(1/2)=-16[t(2,2)+2t(3,1)].
\]
程序对 \(L_{p,q}(a,b)=\sum_{m>n>0}a^m b^n/(m^p n^q)\)，\(a,b=\pm1\)，联立乘积的级数与迭代积分形式及偶数投影。只可能有一个最外层 \(\operatorname{Li}_1(1)\) 的正则化，取其常数为零，在一次发散时两种乘积的常数一致。偶数投影仅对 \(p>1\) 使用。权重四还需
\[
 K=L_{3,1}(-1,1)=\frac12\int_0^1\frac{\ln^2(1+t)(-\ln t)}{t}dt
 =-\frac{15}8\zeta_4-\frac12\zeta_2\ell^2+\frac74\zeta_3\ell+\frac{\ell^4}{12}+2\operatorname{Li}_4(1/2),\qquad \ell=\ln2 .
\]
为得此式，置 \(x=1/(1+t)\)，对 \(1/(1-x)\) 项分部积分并在 \(x\mapsto1-x\) 下合并。所得积分为 \(K=\ell^4/4+\zeta_4/8+\int_{1/2}^1 \ln^2x\ln(1-x)dx/x\)，最后一项逐次分部积分即可。解得
\[
 t(2,1)=\tfrac34\ell\zeta_2-\tfrac7{16}\zeta_3,\quad
 t(2,2)=\tfrac{15}{64}\zeta_4,\quad
 t(3,1)=\tfrac78\ell\zeta_3-K/2-\tfrac{37}{64}\zeta_4 .
\]

独立结果为
\[
 \begin{aligned}
 M_0&=-\frac{31}2\zeta_3-\frac{29}2+\pi^2\ell+\frac83\pi^2,\\
 M_1&=-\frac{79}2\zeta_3-\frac74\pi^2-\frac23\pi^2\ell^2+\frac23\ell^4+\pi^2\ell+
 \frac{59}{720}\pi^4+16\operatorname{Li}_4(1/2)+\frac{357}8,\\
 S&=-0.10593514170223636804024579841013014689925\ldots .
 \end{aligned}
\]
与项目内 [soft_dual.py](../src/soft_dual.py) 的 HPL 方法所得闭式一致。直接在 \((F,E/(1-F))\) 方形上进行两维 Gauss–Legendre 求积，用每半区 96 个点的四次端点映射，三个量的绝对差均小于 \(3\times10^{-16}\)。精确式和数表见 [exch_dual.json](../results/exch_dual.json)。

```bash
python src/exch_dual.py
python tests/test_exch.py -v
```
