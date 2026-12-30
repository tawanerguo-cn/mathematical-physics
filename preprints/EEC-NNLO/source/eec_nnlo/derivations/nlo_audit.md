# 最高味数的独立审计

下文仅讨论开区间、Born 归一化、电磁矢量流的
\(C_F T_F n_f B_f\) 和 \(C_F (T_F n_f)^2 C_{ff}\)。
本节复核通道完备性及用四维角核的条件。一般色及 singlet 记号见 [amplitudes.md](amplitudes.md)。
令 \(u=k^2/Q^2\) 为次级对总动量的虚度，
\(b=2/3,\ c=5/3,\ L=\log(\mu^2/Q^2)\)。下文的 \(\delta(u)\) 在开角区间仍有贡献，
与 \(\delta(z)\)、\(\delta(1-z)\) 的端点接触项含义不同。

## 按缝合后的线计数

对裸图把两侧振幅沿 cut 连接，先保留独立的电荷多项式。在 NS 上，
一条有向费米子环含两个电流，给 \(\sum e_f^2\)。另需两个各自带 \(n_f\)
的闭环。三环各至少有两个夸克胶子顶点，单个色生成元的迹为零。
三阶平方共六次 \(g_s\)，故每环恰有两个顶点，不能再有三胶子或四胶子顶点。
把每环缩成度为二的点，连通性迫使三点成环。于是两个无电流环恰构成同一胶子线的串联两泡。
同味交换干涉使独立环数下降。两条电流分居不同环时电荷多项式改变，且
电荷共轭使一个矢量电流加两个胶子的环在取向求和后相消。这里需要测量不区分夸克和反夸克。
每条单电流环至少三个胶子才能留下贡献，三阶没有额外带 \(n_f\) 的环。

- 三体 \(q\bar qg\) 的裸最高味数图只剩壳上外腿自能，在无质量维数正则化中无标度。
  令 \(f=T_F n_f\)，\(Z_a|_{\rm leading}=1+abf/\epsilon+a^2b^2f^2/\epsilon^2\)，
  其中未写出低次味数项。振幅上 \(\sqrt{Z_a}\) 的两圈和一圈平方分别给
  \(3b^2/(4\epsilon^2)\)、\(b^2/(4\epsilon^2)\) 乘三体树级核。
- 四体 \(q\bar q q'\bar q'\) 的直项切开一个泡，另一个在 cut 任意一侧。
  其重整化反项来自树级平方上的 \(Z_a^2\)。同味直项已按全 \(n_f\) 求和。
  三类无序探测对 PP、PS、SS 的重数为 1、4、1，每对权重是
  \(x_i x_j/2\)。四体 \(q\bar qgg\) 在这一阶至多一次自由味数求和。
- 五体树级至多一对次级夸克。串联两泡没有同时切开两对次级夸克的物理正能 cut。
  两体的角度支撑在端点。三胶子的诱导振幅属另一电荷结构。
  至此还需计算上述三、四体之和，不能只取四体的有限部分。

## 先保留维数依赖，再合并切割

按 \(a=\alpha_s/(2\pi)\) 展开，去掉 \(af\) 的单个裸泡相对插入为

\[
 -\frac{b}{\epsilon} R_L(\epsilon)(-u-i0)^{-\epsilon},\qquad
 R_L= e^{(L+\gamma_E)\epsilon}\Gamma(1+\epsilon)
      6\int_0^1 [x(1-x)]^{1-\epsilon}dx
    = 1+(c+L)\epsilon+r_2\epsilon^2+\cdots.
\]

对费米子圈做 Dirac 迹，合并两分母并移圈动量，横向张量系数正比
\(8\Gamma(\epsilon)\int_0^1 dx\,x(1-x)[-k^2x(1-x)-i0]^{-\epsilon}\)。
费米子圈负号及 \(g_s^2/(4\pi)^2=a/2\) 给上式。
线性系数从 \(-2+2(1+1/2+1/3)=5/3\) 得到。

以物理两体相空间交叉检查归一化。令 \(p_{3,4}=(k\pm\sqrt{k^2}\,n)/2\)，
\(n^2=-1\)、\(k\cdot n=0\)，\(P^{\mu\nu}=-g^{\mu\nu}+k^\mu k^\nu/k^2\)。
切开自能，次级线迹为 \(2k^2(P^{\mu\nu}-n^\mu n^\nu)\)。
对方向归一化积分给 \(2k^2(d-2)P^{\mu\nu}/(d-1)\)。
两体相空间体积是
\((4\pi)^\epsilon(k^2)^{-\epsilon}\Gamma(1-\epsilon)/(8\pi\Gamma(2-2\epsilon))\)。
乘 \(dk^2/(2\pi)\)、两条传播子及耦合，去掉 \(af\,du/u^{1+\epsilon}\)
得到

\[
 \frac{d-2}{d-1}e^{(L+\gamma_E)\epsilon}
 \frac{\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)}
 = b R_L\,s_1,\qquad
 s_m=\frac{\sin(m\pi\epsilon)}{m\pi\epsilon}.
\]

等式来自 Gamma 反射和递推。对角测量保留
\((d-1)(P^{\mu\nu}-n^\mu n^\nu)/(d-2)\) 的归一化自旋密度，逐腿代入测量。
将此归一化下的生产和衰变核记作 \(H_d(u)\)，包含去色的三体相空间、Born 比和外层公因子。
在 \(u=0\) 的极限，PS 两条次级腿能量相加，SS 只支撑 \(z=0\)，
归一化自旋平均后恰是同一维数下的三体核 \(H_d(0)\)。
核可分别作用于 PP、PS、SS，也可先求和。

把 \(B_f,C_{ff}\) 分别写成 \(\int_0^1du\,K H_d\)。裸的实切泡乘上另一侧虚泡及其共轭
给 \(2\operatorname{Re}[-bR_L(-u-i0)^{-\epsilon}/\epsilon]\)，
利用 \(s_1\cos(\pi\epsilon)=s_2\) 有

\[
 K_B = \frac b\epsilon\delta(u)+ b R_L s_1 u^{-1-\epsilon},
\qquad
 K_C = \frac{b^2}{\epsilon^2}\delta(u)
     +\frac{2b^2}{\epsilon}
       \left[R_L s_1 u^{-1-\epsilon}-R_L^2 s_2 u^{-1-2\epsilon}\right].
\]

令 \(D_d(u)=H_d(u)-H_d(0)\)，从 \(\epsilon<0\) 积分
\(\int_0^1 u^{-1-j\epsilon}du=-1/(j\epsilon)\)。
常量测试函数的系数是
\(b(1-R_L s_1)/\epsilon\) 与
\(b^2(1-2R_Ls_1+R_L^2s_2)/\epsilon^2\)。
第二式的双极点、单极点及有限项内的 \(r_2\) 全部消去。
\(D_d\) 部分在相同 \(u\) 合并后也没有极点。写 \(H=H_4,D=D_4\)，于是

\[
 B_f=b\left[\int_0^1\frac{D(u)}{u}du-(c+L)H(0)\right],
\quad
 C_{ff}=b^2\left[
  2\int_0^1\frac{D(u)}{u}(\log u-c-L)du+
  \left((c+L)^2-\frac{\pi^2}3\right)H(0)
 \right].
\]

若用 Mellin 核 \(\int_0^1 u^{s-1} H(u)du=A/s+F+sG+\cdots\)，则
\(H(0)=A\)、\(F=\int D/u\)、\(G=\int D\log u/u\)。
在任意外层参数下改用 \(u=u_{\max}\lambda\) 时，外层被积式的常数与一阶项
各增加 \(H(0)\log u_{\max}\) 和 \(H(0)\log^2 u_{\max}/2\)，并在差值积分中保留
\(\log(u_{\max}\lambda)\)。这给出 [bubbles.cpp](../src/bubbles.cpp) 的
`contact` 和 `cut`。SS 在开角区间没有 \(u=0\) 留数。
符号核查命令为 `python data/nlo_poles.py`，逐项极点在
[results/nlo_poles.json](../results/nlo_poles.json)。
程序保留未知 \(H_d(0)=h_0+\epsilon h_1+\epsilon^2h_2+\cdots\)、
\(D_d=d_0+\epsilon d_1+\cdots\) 及 \(r_2\)，检验每个和与尺度平移关系。
该颜色的开区间最高只有二重极点。

## 减除的局部可积性

以下证明在光滑紧支测试函数 \(\varphi\in C_c^\infty(0,1)\) 上成立，可用于任意固定的内区间。
用 \(Q^2\) 归一化不变量，记 \(A=1-x_1,B=1-x_2,S=1-A-B+u\)，
\(S_0=1-A-B\)。三体生产相空间是 \(0<A,B<1,\ AB\ge u,\ S\ge0\)，
除维数常量外测度为 \([S(AB-u)]^{-\epsilon}dA\,dB\)。
三体的 Gram 行列式正比 \(S[(A-u)(B-u)-uS]=S(AB-u)\)。
对 \(u>0\) 横向投影后，去色生产核为

\[
 F_d=(1-\epsilon)(AB-u)(A^{-2}+B^{-2})
    +\frac{2(1+u)S}{AB}-\frac{2\epsilon(AB-u)}{AB}.
\]

对此可把 [nlo_ss.md](nlo_ss.md) 的两条辐射图分别与自身和彼此干涉。
只看 Dirac 迹，每个对角分子给 \(2(d-2)^2(AB-u)\)，相对负号计入后
每个交叉分子给 \(4(d-2)(1+u)S+2(d-4)(d-2)(AB-u)\)。
乘各自分母并除 \(4(d-2)\) 即上式。因而在小负 \(\epsilon\) 下有
\(|F_d|\le K/(AB)\)。保留次级方向的核也服从同阶上界。
整数 \(d\ge4\) 时由正定自旋和及归一化衰变投影的最大本征值得此结论。
连续延拓时固定 \(n\) 在生产平面两轴上的投影，剥去只依赖维数的归一化因子后，
未积分迹是 \(d\) 的有限次多项式，可用有限个整数维度点插值得一致界。
这两个投影在单位圆盘上的方向权重正比 \((1-|n_\parallel|^2)^{(d-5)/2}\)，
在 \(d=4\) 附近可积。

程序还用显式 Clifford 生成元在 \(d=4,6,8\) 各四个运动学点验证 \(F_d\)。
将 Dirac 迹归一到 \(\mathrm{tr}(1)=4\)，直接收缩与公式的最大相对差
为 \(3.11\times10^{-15}\)。用 \(k\) 或 \(q\) 收缩辐射顶点的对应指标，
左右乘 \(\gamma\cdot p_1,\gamma\cdot p_2\) 后矩阵 Frobenius 范数均小于
\(2.02\times10^{-15}\)。这些是双精度抽样验证。

设 \(W=\sum_{i<j}x_i x_j\varphi(z_{ij})/2\)。
支撑离两端有正距离，故 \(|\varphi(z)|\le K\min(z,1-z)\)。
把腿 1 单独列出，余腿内部的不变量和为 \(A\)。余腿内部各对用 \(z\) 界；
跨出腿 1 的对使用
\(x_1x_j(1-z_{1j})\le x_j-s_{1j}/Q^2=\sum_{i\ne1,j}s_{ij}/Q^2\)。
于是 \(|W|\le K A\)，同理也有 \(|W|\le K B\)。这消除了两个喷注极限对内角测试的奇性。

接着固定 \(A,B\)，在与 \(u=0\) 的公共域内合并次级腿。记 \(x_k=x_3+x_4=A+B\)，
则 \(z_{ik}=\sum_{j=3,4}x_jz_{ij}/x_k\)，并且

\[
 \sum_{j=3,4}x_j(z_{ij}-z_{ik})^2
   =\frac{x_3x_4}{x_k}(z_{i3}-z_{i4})^2
   \le\frac{x_3x_4 z_{34}}{x_k}=\frac{u}{x_k}.
\]

这里用 \(z_{ij}=(1-\hat p_i\cdot\hat p_j)/2\)。
Cauchy 不等式给出 PS 合并的权重误差至多 \(K\sqrt u\)。
合并角 \(z_{1k}=(B-u)/(x_1x_k)\) 与相应零质量角的偏移在乘能量权重后贡献 \(O(u)\)；
其余一条初级腿、PP 和 SS 也有同样的 \(O(u)\) 界。故整个测量差为 \(O(\sqrt u)\)。
替换成合并后的测量时，衰变角可先积掉，留下上式 \(F_d\)。

将每个域按下述方式分块。

1. \(AB<\sqrt u\) 时 \(\min(A,B)<u^{1/4}\)，受
   \(K\min(A,B)/(AB)\) 控制，该块绝对积分为 \(O(u^{1/4}(1+|\log u|))\)。
2. \(S_0<\sqrt u\) 而 \(S\ge0\) 的薄层宽 \(O(\sqrt u)\)。
   其中 \(\max(A,B)\) 有正下界，故绝对积分为 \(O(\sqrt u)\)。
3. 余下公共域内，两个 Gram 因子的相对变化均为 \(O(\sqrt u)\)，
   \(|F_d(u)-F_d(0)|\le K\sqrt u/(AB)\)。
   连同测量差总计 \(O(\sqrt u(1+|\log u|^2))\)。

于是有一致估计
\(H_d(u)-H_d(0)=O(u^{1/4}(1+|\log u|))\)。
合并反项后至多再乘 \((1+|\log u|)/u\)，在零点可积。
这说明用四维分子取有限项的步骤在开角区间合理。
该估计不控制支撑触及 \(z=0,1\) 的测试函数，闭区间仍需另外确定接触项。

## 与已有计算的重叠

以下按 2026-12-13 已查到的原文范围记录，不据检索空白作优先权主张。

- [Schindler、Stewart、Sun，2305.19311v2](https://arxiv.org/pdf/2305.19311v2)，正文第 7 页式 (2.11) 后，切开泡仍对总能量 \(k^0\) 作测量。
  该处的测量与逐个检测泡内夸克在 \(u>0\) 时不同。第 8 页式 (2.12) 的单泡常量可检验 \(c=5/3\)。
- [Dasgupta、Magnea、Smye，hep-ph/9911316v2](https://arxiv.org/pdf/hep-ph/9911316v2)，
  PDF 第 9–11 页对 C 参数分离初级和次级动量的贡献，重点为 \(1/Q\) 幂修正。
  [Smye，hep-ph/0101323v1](https://arxiv.org/pdf/hep-ph/0101323v1)，PDF 第 8 页也讨论非包容对特征函数的影响。
  这些是已知的逐粒子测量先例。
- [Abreu 等，2612.15376v1](https://arxiv.org/pdf/2612.15376v1)，正文第 22 页式 (5.2) 下，
  \(O(\alpha_s^3)\) 固定阶采用 NNLOJET 的 \(\Delta C=0.01,\ n_f=5\) 直方图。
  三圈软函数和匹配结果不能单独给出一般色的精确全谱一阶矩。
- [Schwartz、Zhang，2610.10734v1](https://arxiv.org/pdf/2610.10734v1)，第 1 页摘要明确完整的椭圆部分针对
  \(\mathcal N=4\) 超杨米尔斯理论。
