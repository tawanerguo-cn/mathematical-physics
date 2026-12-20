# 次级矢量流的五体实辐射与四体虚图如何合成固定角分布

本页和 [解析级数](abss_series.md) 计算同一量。先得到无未知常数的三重实积分，再独立按径向算符求解。所有式子采用 [约定](conventions.md)。去掉 \(a^3 C_F^2 T_F n_f\)，只取次级流的 Abelian 修正，包含额外胶子从次级线发射的平方及相应虚图。记两探测器都在次级系统的贡献为 \(C_{SS}^{V}\)。本页的 SS 可以击中胶子。本页给出的全是开区间密度。

## 1. 先合并衰变的虚实贡献

初级夸克对辐射动量 \(k\)，\(u=k^2/Q^2>0\)。以下取 \(Q=1\)。用次级静止系的方向 \(n,m\)，\(w=(1-n\cdot m)/2\)，归一化方向测度 \(d\Omega_n d\Omega_m/(4\pi)^2\)。固定一个方向后，后者化为 \(dw\,d\alpha/(2\pi)\)。在此测度下取能量探测器的有序对，记去色的一阶衰变张量为 \(T\)，使二体树级为 \(G(n)\delta(1-w)/2\)，\(G(n)=3(\mathbf1-nn^t)/2\)，暂略自关联。对三体实图，参见 [张量推导](polar_tree.md)。在平分线、差向、法向三个单位向量构成的正交系下，
\[
 T=\mathrm{diag}(P,M,N)=\frac32\mathrm{diag}
 (w A-R,(1-w)A+R,A),\qquad A=A(w)/C_F,
\]
\[
 R=\frac{2}{w^4}\{w(6-5w)+2(1-w)(3-w)\ln(1-w)\}.
\]
因此 \(\mathrm{tr}\,T=3A\)。这里的 \(A\) 专指去色函数。\(a_n=n^tTn=(1-w)P+wM\)，固定 n 平均第二方向给本征值 \(a_n,(3A-a_n)/2,(3A-a_n)/2\)。

虚图的两体方向结构正比于 G。对每个三体事件有 \(\sum_j x_j^* w_{ij}=1\)，星号表示次级系能量按其质量归一。由衰变单点谱和包容修正，
\[
 \int_0^1dw\ w\langle T_{R+V}\rangle_{\alpha|n}=\frac94 nn^t,
 \qquad \int_0^1 dw\ w A_{R+V}=\frac34.
\]
第一式还可由显式积分 \(\int w a_n\,dw=9/4\) 和虚图纯横向得到。这里使用 Born 分母，若除以修正后的衰变宽度则要再减去 \(3G/4\)。因此与在零角消失的测试张量配对时，可在实图中减去 w 乘以测试张量在 \((n,-n)\) 的值，再用上式恢复。这保留了衰变一圈与实发射共同产生的有限项。[真空极化](abvp.md) 给出相同的 d 维包容系数，并处理了母胶子零虚度的极点。开区间的 SS 对该零虚度局域项无贡献。

## 2. 把两个实测方向固定在实验室

记 \(U=k/\sqrt u\)，\(U^2=1,U^0=\gamma\ge1\)，\(r=\sqrt{1-\gamma^{-2}}\)。令 \(K=2k^0=2\gamma\sqrt u\)，\(S=(q-k)^2=1-K+u\)。由正能三体相空间有 \(0<K<2/(1+r)\)。用 [两体衰变的初级角平均](nlo_ss.md) 中的平均初级张量 H。给定 K 和 u，初级能量分配宽度是 Kr。对母粒子的方向作单位平均得到
\[
 \frac{du}{u}\,dK\,Kr\,\frac{d\Omega}{4\pi}
 =4\,du\,\frac{d^3U}{4\pi\gamma}.
\]
实测两条光线为 \(\ell=(1,\hat n),\ell'=(1,\hat m)\)，\(\ell\cdot\ell'=2z\)。从次级系到实验室，单个能量乘 \(\sqrt u/(U\cdot\ell)\)，从实测方向换回静止方向带绝对 Jacobian \((U\cdot\ell)^{-2}\)。因此双探测的总因子为
\[
 u\frac{w^3}{z^3},\qquad w=\frac{z}{(U\cdot\ell)(U\cdot\ell')}.
\]
整体转动平均给 \(d\Omega_{\hat n}d\Omega_{\hat m}/(4\pi)^2=dz\,dR\)，\(\int dR=1\)。固定 z 后可选任意一对方向，在它们的对称系中令 \(\ell,\ell'=\sqrt z(1,0,0,\pm1)\)。取
\[
 U=\frac1{\sqrt w}(\cosh\eta,\sqrt{1-w}\cos\phi,\sqrt{1-w}\sin\phi,\sinh\eta),\qquad
 \gamma=\frac{\cosh\eta+\sqrt{(1-z)(1-w)}\cos\phi}{\sqrt{zw}}.
\]
前者是对称系分量，后者仍是实验室能量。直接换元得 \(d^3U/\gamma=dw\,d\eta\,d\phi/(2w^2)\)。\(0<w<1,-\infty<\eta<\infty,0\le\phi<2\pi\)。这里不需要解角方程的两个根。固定 U 时 \(4u\,du=K^3dK/(2\gamma^4)\)，乘上 \(2/3\) 的割泡系数。

## 3. 初级极化与固定角公式

令 \(y=\operatorname{arcosh}\gamma\)，\(h=e^{-2y},\ L=2y\)，\(b\) 是初级张量的对称轴，即静止系中观察者的空间方向，正负号无关。将 [nlo_ss.md](nlo_ss.md) 的五项 \(I_j,A_j\) 逐项乘 \(\gamma^{-4}(2/(1+r))^j/j\) 后求和，得径向因子
\[
 I=\frac{8h^2[(11h^2+26h+35)L+30(h^2-1)]}{15(1-h^2)},
\]
\[
 D=\frac{2h^2[(11h^4-20h^3-30h^2+76h+35)L+
 18h^4-72h^3+72h^2+72h-90]}{15(1-h)^3(1+h)}.
\]
对 G 的缩并是 \(I+D(3(b\cdot n)^2-1)\)，故初级张量为 \(I\mathbf1/3-2D(bb^t-\mathbf1/3)\)。用静止方向四矢量 \(\ell/(U\cdot\ell)-U\) 及其伙伴作投影可得三个平方分量
\[
 b_+^2=\frac{(\sqrt{1-w}\cosh\eta+\sqrt{1-z}\cos\phi)^2}{wz(\gamma^2-1)},\qquad
 b_-^2=\frac{\sinh^2\eta}{z(\gamma^2-1)},\quad b_\perp^2=1-b_+^2-b_-^2.
\]
此处 \(\gamma=1\) 的极限由 \(D=O(y^2)\) 定义。记
\[
 U_T=IA+2D(A-P b_+^2-M b_-^2-N b_\perp^2),\qquad
 D_*=[D(3 b_-^2-1)]_{w=1},\quad I_*=I|_{w=1}.
\]
在积分掉其余角变量后再对 w 作分布减除。用 §1 得
\[
 \boxed{C^V_{SS}(z)=\frac{1}{12z^3}\int_{-\infty}^{\infty}d\eta
 \left[\frac34(I_*-2D_*)+
 \int_0^1 w\,dw\left\langle U_T-A I_*-(A-a_n)D_*\right\rangle_\phi\right].}
\]
等价地，去掉减项中的 \(-a_n D_*\) 并将首项换成 \(3(I_*+D_*)/4\)。这利用 \(\int w a_n=9/4\)。后一个形式可直接对虚图的纯横向结构施加标量加号处方。测量中的 \(w^3\) 消去了固定有限 U 时的自关联。非紧区域也可控，固定内部 z，\(\gamma\ge (1-\sqrt{1-z})\cosh\eta/\sqrt{zw}\)，\(I,D=O(\gamma^{-4}(1+\ln\gamma))\)。在 w 趋零时 \(w A\) 有限。在 w 趋一时两个方位反射相加使线性 \(\sqrt{1-w}\) 项消失，括号至多为可积对数。背端 z 趋一时，这些估计可取一致常数。对 \(\gamma\) 接近一的区域，用 \(I=16/5+O(y^2),D=36y^2/25+O(y^3)\)，张量的一阶导数有界，已足以给出 \((1-w)^{-1/2}(1+|\ln(1-w)|)\) 控制。因此 SS 在背端有有限极限。

检验时将衰变换回两体，得到 \(B_{SS}=\int d\eta(I_*+D_*)/(24z^3)\)。令 \(t=\tanh\eta\) 即逐项还原上一轮四体一维积分。src/abss.py 直接做三重求积，截在 \(|\eta|=15\)，使用反射角 \(0\le\phi\le\pi/2\) 和两个余弦符号，各权 \(d\phi/\pi\)。早期只做符号平均，错用了 \(d\phi/2\)，从而将实图减除积分放大 \(\pi/2\)。最小复现见 data/abss_failures.md。最终数值以独立的解析递推为准。
