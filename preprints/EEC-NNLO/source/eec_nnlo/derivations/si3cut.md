# 四体矢量 singlet 盒图的双胶子探测项

## 范围与结果

这里算出 \(q\bar qgg\) 的矢量 singlet 树乘一圈干涉中，探测器同时命中两胶子的完整部分，包含全部螺旋度和三质量三角积分。记结果为 \(S_{gg}(z)\)。它给开区间的 \(C(z)\) 增加

\[
 \kappa S_{gg}(z),\qquad
 \kappa=\frac{(\sum_f e_f)^2}{N_c\sum_f e_f^2}\frac{(N_c^2-1)(N_c^2-4)}{N_c}.
\]

沿用 [singlet_box.md](singlet_box.md) 的归一化和引用，\(Q=1,\ a=\alpha_s/(2\pi)\)，对 \(\sigma_0\) 归一，分布变量为 \(dz\)。两相同胶子已除 \(2!\)，无序对 \(34\) 只取一次，能量权为 \(x_3x_4/2\)。五轻味物理电荷且 \(N_c=3\) 时 \(\kappa=40/99\)。本项无同电荷结构的低阶源，所用盒振幅在四维有限，不加耦合反项。这里不含 \(qg,q\bar q\) 探测对、其它 cut 及端点分布。

先用同一盒图的 \(s_{12}\) 割消去未测夸克的取向，构造一个有理矩阵。再把三质量三角形根式有理化，得到有实支和显式边界的二维积分。最后把它写为对数矩的收敛级数。级数每项为有限和，无相空间积分或拟合系数。这里没有将整个答案展开成有限张 GPL 表。

## 两体割如何给出干涉积分

采用 [BDK hep-ph/9708239v1](https://arxiv.org/abs/hep-ph/9708239v1) 第 6–12 页、第 43–46 页、第 58–61 页和附录 II，具体方程、树核 \(T\)、盒核 \(F\)、MCFM 交叉核对见 [singlet_box.md](singlet_box.md)。记 \(P=p_1+p_2,\ x=x_3,\ y=x_4\)，并设

\[
 s=s_{34}=zxy,\quad v=P^2=1-x-y+s,\quad
 t=s_{123}=1-y,\quad u=s_{124}=1-x,\quad s_{56}=1.
\]

测量 delta 对 \(v\) 积分给 \(xy\)，从而

\[
 S_{gg}(z)=\int_0^1 dx\int_0^{(1-x)/(1-zx)}dy\ \frac{(xy)^2}{2}\bar K,\qquad
 \bar K=\frac{1}{32}\sum_{\mathbf n,h_5,h_3,h_4,h_1}
  \int\frac{d\Omega_*}{4\pi}\Re(T^*F).
\]
\(\mathbf n\) 为三正交轻子轴，\(\Omega_*\) 为夸克在 \(P\) 静系的球面角。

取盒图的单通道割。用 \({\cal D}\) 提取从 \(v=0\) 起始的 \(\log(-v)\) 系数，再解析延拓到时样衰变区。其余时样虚部取同侧，割不作用于外部旋量和有理因子。这里 \({\rm Disc}_v=-2\pi i {\cal D}\) 指仅跨过该割，不能对整个时样衰变振幅直接取虚部。可先在 \(v=0\) 邻域用 \(s,t,v\) 独立，\(u=1+v-s-t\)，其余对数和根的支保持连续。以下标量函数在这里至多含一次 \(\ln(-v)\)。

固定轻子与胶子螺旋度，在 \(P\) 静系写 \(J_h^i=\bar u_h(p_1)\gamma^i v_{-h}(p_2)\)，用空间指标求和。盒核为 \(F_h=J_h^i B^i/v\)，\(B^i\) 与 \(\Omega_*,h\) 无关。切开虚胶子邻接的两条夸克线，得到

\[
 {\cal D}F_h=\frac{J_h^i}{4v}\sum_{h'}\int\frac{d\Omega'_*}{4\pi}
                      (J_{h'}^i)^*T_{h'}.
\]

归一化可逐项看出。胶子交换给 \(g_s^2J_\mu J'^{\mu*}/v\)，静系出现空间负号，正与 \({\rm Disc}\ln(-v)=-2\pi i\) 的负号相消。两体相空间 \(d\Phi_2=d\Omega'_* /(32\pi^2)\)，除以 \(2\pi c_\Gamma(0)=1/(8\pi)\) 后为球面平均。色因子按 \(T^a=\sqrt2\,t^a\) 计算，一种次序的割为
\[
 t^c\operatorname{tr}(t^c T^aT^b)
 =\tfrac12(T^aT^b-\delta^{ab}\mathbf 1/N_c).
\]
反转费米子流并交换未测夸克两腿，四个矢量顶角给偶号，故两种次序的缝合积分相同。提出盒图色张量 \(T^aT^b+T^bT^a-2\delta^{ab}\mathbf 1/N_c\) 与两树之和 \(T\)，留下 \(1/4\)。

由 Dirac 迹 \(\sum_h J_h^i J_h^{j*}=2v(\delta^{ij}-n_*^i n_*^j)\)，方向平均给 \(4v\delta^{ij}/3\)。所以

\[
 \boxed{\displaystyle
 \bar K=\frac3{32}\sum_{\mathbf n,h_5,h_3,h_4,h_1}
 \int\frac{d\Omega_*}{4\pi}\Re\big[({\cal D}F)^*F\big].}
\]
现在积分仅作用于两个线性矢量流之积，三条正交轴即可完成平均。利用宇称把 \(h_1\) 固定为 \(+\) 时，需同时保留其余螺旋度配对。上述 \(3\) 是自旋投影给出的，未用数值拟合。

## 复旋量投影和精确有理矩阵

固定胶子外态，取解析延拓的旋量规范 \(p=\lambda\tilde\lambda\)，列向量与行向量分别为
\[
 \lambda_3=(1,0)^t,\quad\tilde\lambda_3=(x,0),\qquad
 \lambda_4=(1,1)^t,\quad\tilde\lambda_4=(y(1-z),yz).
\]
总动量矩阵为单位矩阵。费米子对 \(1,2\) 取 \(U\) 两列、\(U^{-1}P\) 两行，轻子对 \(5,6\) 取 \(L\) 两列、\(-L^{-1}\) 两行。\(U,L\) 分别遍历

\[
 \mathbf 1,\quad \sigma_1,\quad H=\begin{pmatrix}1&1\\-1&1\end{pmatrix}.
\]
对共轭因子先在物理域交换角括号、方括号，再延拓。这里两负能腿及总括号次数均给偶号，不能对延拓后的数字逐项取复共轭。

去掉公共的 \(P\)，电流的一对旋量矩阵为 \(UE_{21}U^{-1}\) 和 \(UE_{12}U^{-1}\)，其中 \(E_{ij}\) 仅第 \(ij\) 元为 1。前者在三个规范下分别为 \(E_{21},E_{12},(E_{21}-E_{12}+\sigma_3)/2\)，后者交换 \(E_{12}\) 与 \(E_{21}\)。故用 \(c=(-1,1,2)^t\) 均恢复 \(\sigma_3\)。在无迹矩阵空间按 \(\operatorname{tr}(AB)\) 的逆度量缩并，两种样值之间应插入

\[
 {\cal P}=\operatorname{diag}(1,1,0)+cc^t/2.
\]

夸克的一个螺旋度球面平均给 \({\cal P}/3\)，三轴两螺旋度轻子之和给 \(2{\cal P}\)。胶子 \((++),(+-)\) 各取两倍。乘 \(3/16\) 后，总系数为 \(1/4\)。代码 si3scalar.py 在 \(\mathbb Q(x,y,z)\) 上直接投影 BDK 振幅，将结果收集为

\[
 \bar K=V^t M D,\qquad
 V=(1,\ln v,\ln s,\ln t,\ln u,B_e,B_t,B_u,I)^t .
\]
results/si3matrix.json 给出全部 38 个非零元。键为从零计的行列号，值为分子项列表和分母因子列表。分子项 \([A,B,i,j,k]\) 表示 \((A/B)x^iy^jz^k\)，分母为各因子按列出的幂次相乘。每一行列的 \(x\leftrightarrow y\) 对应关系和软阶数都由 si3check.py 作有理恒等式核验。

取 \(L(X)=\operatorname{Li}_2(1-X)\)，所有对数使用正参数实支。将 BDK 的 \(L_0,L_1\) 展开成有理项和单对数，将 hard box 的 \(((s-v-1)/2+v/t)I\) 并入 \(I\) 行。余下

\[
 \begin{aligned}
 B_e={}&-L(v/t)-L(v/u)-L(1/t)-L(1/u)+L(v/(tu))-\tfrac12\ln^2(t/u),\\
 B_t={}&-L(v/t)-L(1/t)-\tfrac12\ln^2(s/t)+\tfrac12\ln(s/v)\ln s,\quad
 B_u=B_t\big|_{t\to u}.
 \end{aligned}
\]

## 三角根有理化及割

以下用 \(r\) 作径向参数。令
\[
 x=rp,\quad y=rq,\quad q=\frac{1-p}{1-zp},\quad
 m=zpq=p+q-1,\qquad 0<r,p<1 .
\]
于是 \(s=mr^2,\ v=(1-r)(1-mr)\)，
\(\sqrt{\Delta}=\sqrt{(x+y)^2-4s}=r(1-m)\)，
\(r=(x+y+\sqrt{\Delta})/2\)，Jacobian 为 \(r(1-m)/(1-zp)\)。
取 \(k=1/(1+\sqrt{1-z})\)。对称折叠 \(p\le k\) 正好消去测量的 \(1/2\)，且 \(q\ge k,\ m\le(1-\sqrt{1-z})/(1+\sqrt{1-z})<1\)。所以

\[
 \boxed{S_{gg}(z)=\int_0^k dp\int_0^1 dr\
       \frac{r^5(pq)^2(1-m)}{1-zp} V^t M D.}
\]

BDK 三质量三角积分的两参数为 \(\alpha=(1-r)/r,\ \beta=mr/(1-mr)\)。代入其附录 II 的时样公式并用二对数反演、反射，得
\[
 G_A=\ln r\ln(1-Ar)+\operatorname{Li}_2(Ar),\qquad
 I=-\frac{2(G_1-G_m)+\ln m[\ln(1-r)-\ln(1-mr)]}{r(1-m)} .
\]
在 \(v=0\) 处 \(r\to1\)，\(G_1=\zeta_2-\operatorname{Li}_2(1-r)\) 解析。因而三角割为 \(-\ln m/\sqrt\Delta\)，亦即 \(2\operatorname{atanh}(\sqrt\Delta/(1+s-v))/\sqrt\Delta\)。另外 \({\cal D}L(v/t)=-\ln(1-v/t)\)，用 \((t-v)(u-v)/(tu-v)=1+zv/(1-z)\) 即得全部五个非零割
\[
 D=({\cal D}\ln v,{\cal D}B_e,{\cal D}B_t,{\cal D}B_u,{\cal D}I)^t
 =\left(1,\ln(1+zv/(1-z)),\ln(1-v/t)-\tfrac12\ln s,
       \ln(1-v/u)-\tfrac12\ln s,-\frac{\ln m}{r(1-m)}\right)^t.
\]


## 去掉表观极点

矩阵下标从零起。令 \(M'_{i4}=M_{i4}+(1-s)(M_{i2}+M_{i3})/2\)，\(M'_{ij}=vM_{ij}\) 对 \(j=1,2,3\)，其余不变。等价的 \(D'\) 为

\[
 \begin{aligned}
 D'_0&=1,\qquad D'_4=D_4,\qquad D'_1=D_1/v,\\
 D'_2&=\frac{\ln p+\ln(1-zy)-\ln t}{v}+h,\qquad
 h=\frac{(1+mr)\ln m}{2r(1-m)(1-mr)},\qquad D'_3=D'_2\big|_{p\leftrightarrow q,\;x\leftrightarrow y,\;t\leftrightarrow u}.
 \end{aligned}
\]
这里用到 \(1-s-r(1-m)=(1-r)(1+mr)\)。\(D'_2\) 的分子对数也可写为 \(\ln(1-(1-r)(1-p)/t)\)。在 \(v=0\) 的一般点它线性消失，数值计算用 log1p。矩阵经约分后，所有分母均只含
\[
 x,\quad y,\quad z,\quad 1-z,\quad 1-zx,\quad 1-zy,\quad \Delta .
\]
其中 \(x,y,\Delta\) 各至多二次。si3spectrum.py 逐个除尽这些因子，若有剩余的非平凡多项式程序会报错。固定内部 \(z\)，\(x,y\) 的幂由能量权消去。按 \(x,y\) 同阶缩放，矩阵元素的总阶不低于 \(-4\)，三角行不低于 \(-2\)。乘以 \(r^5\) 后，即使 \(I\) 和 \(D'_j\) 各至多产生一个 \(r^{-1}\) 及对数，\(r=0\) 也不剩幂发散。

## 对数矩级数

把 \(p,r\) 平面划分为三个单位方格的像。每格各自取 \(0<a,b<1\)，此处 \(a,b\) 只是积分变量。

|格| \(p\) | \(r\) | 绝对 Jacobian |
|---|---|---|---|
|A| \(ka\) | \(b/2\) | \(k/2\) |
|B| \(ka\) | \(1-ab/2\) | \(ka/2\) |
|C| \(kab\) | \(1-a/2\) | \(ka/2\) |

使用 \(M',D'\) 的上式被积函数乘本格 Jacobian，展开为

\[
 \sum_{i+j\le3} f^{(\sigma)}_{ij}(a,b;z)\ln^i a\,\ln^j b,\qquad
 \sigma=A,B,C .
\]
si3series.cpp 的 series 函数把 \(\ln a,\ln b\) 作为两个形式变量实现此公式，不用数值拟合。抽取方法如下。

1. 对 \(p,r,1-r\) 抽出零点的单项式。B、C 格有 \(t=a\tau\)，
   \(\tau=(1-r)/a+r(1-z)p/[a(1-zp)]\) 在闭格上严格为正。因此 \(\ln t=\ln a+\ln\tau\)，且 \(u\ge1-k>0\)。
2. 用 \(L(1/t)=-L(t)-\ln^2 t/2\)。对 B 格的 \(v/t,v/(tu)\) 以及 B、C 格的 \(v/u,t\) 用
   \(L(X)=\zeta_2-\operatorname{Li}_2(X)-\ln X\ln(1-X)\)。这些 \(X\) 的最大值皆小于 1，必要时已消去公共因子 \(a\)。其余 \(L(X)\) 的 \(X\) 与零有正距离，可直接保留。B、C 上的 \(G_1\) 用反射式，\(mr<1\) 的 \(G_m\) 用原式。
3. B 格的 \(D'_2\) 用 \(\ln(1-(1-r)(1-p)/t)\)。其中 \((1-r)(1-p)/t=b(1-p)/(2\tau)\) 在闭格上小于 1，故可消去 \(v\) 的因子 \(b\)。C 格用 \(\ln p+\ln(1-zy)-\ln t\)，消去 \(\ln a\) 后留下 \(\ln b\) 和正则项。A 格的 \(v\) 有正下界。另一个 \(D'_3\) 中 \((1-r)(1-q)/u\) 有因子 \(1-r\) 且与 1 有正距离。\(D'_1\) 在 \(v=0\) 的商是可去奇点。
4. B、C 中的单个 \(1/a\) 被 Jacobian 消去。A 格 \(r\to0\) 的逐项正则性由上节次数界保证。盒核权至多二，割核权至多一，所以不会产生四次对数。

从而对每个固定 \(0<z<1\)，各 \(f_{ij}^{(\sigma)}\) 在闭格上具有解析邻域。固定 \(z\) 很重要，后面的指数收敛率对趋向端点的 \(z\) 不保证一致。

设 \(P_j(a)=T_j(2a-1)\) 为移位 Chebyshev 多项式。其对数矩完全由有理数给出
\[
 \mu_{ji}=(-1)^i i!\sum_{\ell=0}^j
 \frac{[a^\ell]P_j(a)}{(\ell+1)^{i+1}} .
\]
对任意 \(N\ge2\) 和 \(0\le l<N\)，令
\[
 \theta_l=(l+\tfrac12)\pi/N,\quad a_l=\tfrac12(1+\cos\theta_l),\qquad
 \lambda^{(N)}_{li}=\frac{\mu_{0i}+2\sum_{j=1}^{N-1}\mu_{ji}\cos(j\theta_l)}{N}.
\]
定义有限和
\[
 S_N(z)=\sum_{\sigma}\sum_{l,h=0}^{N-1}\sum_{i+j\le3}
   f^{(\sigma)}_{ij}(a_l,a_h;z)\lambda^{(N)}_{li}\lambda^{(N)}_{hj}.
\]
则一个无积分的解析表示为
\[
 \boxed{\displaystyle S_{gg}(z)=S_{N_0}(z)+
 \sum_{n=0}^{\infty}\big[S_{2^{n+1}N_0}(z)-S_{2^nN_0}(z)\big] .}
\]

证明用每格上解析部分的 Chebyshev 展开。闭格的复邻域包含一对足够小的 Bernstein 椭圆的直积。两个复变量依次取 Cauchy 估计，系数绝对值受 \(C\rho^{-l-h}\) 控制，某个 \(\rho>1\)。\(N\) 点离散余弦变换在每变量的次数小于 \(N\) 时精确，更高模式在这些节点上等于带符号的低次模式或零。由于 \(\lvert T_j\rvert\le1\)，二维插值误差不超过高模绝对尾和的两倍。乘上端点对数后积分，界只多出 \(i!j!\)。所以 \(S_N-S_{gg}=O_z(\rho^{-N})\)，级数绝对收敛。计算有限截断只需上述函数值与矩，此证明没有对真实角分布作拟合。这里未给出逐点的严格误差常数。

## 与未切树乘圈的独立检查

si3verify.py 直接调用旧树乘圈核。以 \(P\) 静系中胶子 3 为轴，固定夸克极角余弦后 \(s_{13},s_{23}\) 固定，其余四个可能的树分母为
\(s_{14},s_{24},s_{134},s_{234}\)，各为 \(A_i+B_i\cos\phi\)。乘去这四项后仅余多项式。两个夸克自旋和及两个树传播子分子最多给四次动量，补齐分母再给至多四次。无偏振求和后反射奇项消失，故方位角余弦次数至多八。离散余弦恢复分子，分母作部分分式，逐项使用

\[
 \int_0^{2\pi}\frac{d\phi}{2\pi}\frac{\cos(j\phi)}{A+B\cos\phi}
 =\frac1{\sqrt{A^2-B^2}}
 \left(\frac{-B}{A+\sqrt{A^2-B^2}}\right)^j .
\]
极角余弦按 \(0,\ \pm(1-2vs/[(x-s)(y-s)])\) 分段，分别取 28 与 44 阶 Gauss。该检查针对一般非重合极点，避开重合分母及端点。七个内部点直接积分与割矩阵的最大绝对差为 \(6.05\times10^{-12}\)。此法与割投影共享输入 BDK 公式，但未在直接积分中使用割关系。

另一条积分路径 si3angle.cpp 在 \(p=ka,1-r=ab\) 和 \(p=kab,1-r=a\) 两区中，对两个变量均先用归一化 Beta(5,5) 累积分布映射，再用 Gauss–Legendre 求积。三角积分直接保留 BDK 的 \(\alpha,\beta\) 表示。它与级数共用同一个有理矩阵，验证的是特殊函数转换、区域分解和积分，不能当作独立振幅来源。

| \(z\) | \(S_{gg}\) 级数 | 与 92 阶二维积分绝对差 | 旧四维 Sobol 标准误 | 新减旧除标准误 |
|---:|---:|---:|---:|---:|
|0.01|0.061548358583202|3.32e-16|2.55e-4|−0.202|
|0.05|0.034480334370238|1.84e-16|6.12e-5|−1.564|
|0.10|0.025941311050090|1.37e-16|6.60e-5|0.249|
|0.25|0.017137591479080|8.65e-17|9.39e-5|1.003|
|0.50|0.009539747598354|3.66e-17|8.48e-5|0.943|
|0.75|−0.014090800987206|1.28e-16|8.39e-5|0.464|
|0.90|−0.121068201107120|8.53e-16|2.01e-4|1.301|
|0.95|−0.321864948657099|2.23e-15|5.69e-4|1.332|
|0.99|−1.579933779443435|1.15e-14|3.35e-3|−0.351|

最后一行为 126 阶，其余为 84 阶。全部取 84 阶时与 92 阶积分最大差为 \(9.38\times10^{-15}\)。\(z=0.99\) 的 12 阶截断给 \(+30.285\)，32 阶为 \(-1.57965084\)，84 阶与 126 阶之差约 \(2.06\times10^{-15}\)，104 阶与 126 阶之差约 \(5.5\times10^{-18}\)。不能把低阶截断延伸到背对背端点。保留试跑结果 si3series_pilot.json。原四维 Sobol 值、标准误及差异见 si3spectrum.json，原抽样的不稳定性说明见 singlet_box.md。

C++ 使用 GCC 的 __float128，Gauss 节点来自双精度 SciPy。独立 75 位核使用未平移的原矩阵和有理数精确代点。对 \(z=0.999999,p=0.998,r=0.98\)，原核为约 \(-4441.67\)，128 位浮点给约 \(-1.41\times10^7\)，已失效。对 \(z=0.95,p=0.61,r=10^{-9}\)，未加权核也失效，此处能量和 Jacobian 另带 \(r^5\)。用 si3precision.reference 提高精度处理孤立点。九个测试角度上的收敛检查不作为端点精度证明。

## 复算

在项目根目录，已安装项目依赖，另需 g++ 和 libquadmath。先用已有结果快速测试，也可从头再生全部结果。单线程，九点 40/64/92 阶约 43 秒，32/56/84 阶约 76 秒。首轮检查中 FLINT 整数不能由 JSON 直接编码，已转 Python 整数，错误日志保留在 data/si3check_failed.log。

~~~sh
export PYTHONPATH=build/lib:src
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/si3scalar.py
python src/si3check.py
python src/si3spectrum.py 40 64 92
python src/si3verify.py
python src/si3series.py 32 56 84
python src/si3tail.py
python src/si3precision.py
python tests/si3test.py
~~~

任选内部点的有限截断可直接运行

~~~python
import si3series as series
series.compile()
for n in (24, 40, 64):
    print(n, series.spectrum("0.37", n)[-1])
~~~


另见 [si3small.md](si3small.md) 给出的单独小角展开。双对数、单对数、常数均已通过精确递推算出。

后续 [si3gpl.md](si3gpl.md) 已由同一矩阵建立权至多五的有限 GPL 递推。此文件的对数矩级数保留为独立积分方法。
