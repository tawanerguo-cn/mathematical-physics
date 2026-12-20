# 次级矢量流的双探测四体切口

考虑 \(q\to q+g^*(\to q'\bar q'g)\) 的 \(C_F^2F\) 树级平方，其中额外胶子只由次级费米线发射。SS 指两个探测器都在次级系统上，包含探测胶子的两种配对。这里算裸喷注 \(K_{3q;4}\) 的一部分，沿用 [v20end](v20end.md) 定义，按 \(h=\alpha_s/(4\pi)\) 展开。[结果文件](../results/v20endface_ss.json)把实图和虚图分开列出。

新增 SS 实图的有限投影为
\[
 [\epsilon]K_{3q;4}^{\rm sec,SS}
 =\frac{626588132993}{32400000}-\frac{36909941\pi^2}{36000}
 -\frac{400327}{90}\zeta_3-\frac{14483\pi^4}{1800}.
\]
与先前 [PS 实虚、SS 虚](v20end.md) 合并得
\[
\begin{aligned}
 K_{3q;3+4}^{\rm sec}
 ={}&\frac{49}{30\epsilon^2}+\frac{90437}{5400\epsilon}
 +\frac{13188259}{108000}-\frac{833\pi^2}{120}+\frac{128}5\zeta_3\\
 &+\epsilon\left(\frac{16267756217}{19440000}
 -\frac{1883029\pi^2}{21600}+\frac{32\pi^4}{75}+\frac{7123}{50}\zeta_3\right)+O(\epsilon^2).
\end{aligned}
\]
各项均去掉 \(C_F^2F\)。三阶极点消掉。该和仍有低阶极点，不能作为单独物理分布使用。它只计入[正向留数](v20endface.md)的 \(X_{\rm done}\)。初级修正及其与其它切口的合并见[整色闭式](v20endface_FFf.md)。

## 1　初级分裂的两个投影

设 \(H=1-\epsilon,\ M=3-2\epsilon,\ p=1-3\epsilon\)。初级末态夸克的轻锥分数为 \(t\)，次级系统分数 \(Y=1-t\)，虚度比 \(X=s_{\rm sec}/s_{1234}=Y u\)。在次级静止系中用单位向量 \(b\) 表示分数的投影轴。次级系统的初始极化矩阵在绕轴平均后只需 \(\mathbf1/M\) 和 \(bb^T\) 两个张量。

由 [Catani、Grazzini 式 (57)](https://arxiv.org/pdf/hep-ph/9908523#page=14) 的树级核先取二体次级衰变。写 \(r=(1+b\cdot n)/2\)，其中 \(n\) 是一个次级夸克的方向，另一个方向为 \(-n\)。取未测横向方位角平均 \(\langle\cos^2\phi\rangle=1/(2H)\)。[v20end 第 4 节](v20end.md)的二倍去色核化为 \(C+D(b\cdot n)^2\)，
\[
 D=\frac1u-\frac{(1+t)^2}{Y^2}+\frac{2t(1-u)}{H Y^2u},\qquad
 C+D=\frac{1-u}{u}\left[\frac{(1+t)^2}{Y^2}+1-2\epsilon\right].
\]
二体衰变张量为 \(M(\mathbf1-nn^T)/(M-1)\)。所以初始矩阵两系数为 \(C+D,-(M-1)D/M\)。定义
\[
 (P_0,P_b)=\frac{4 e^{2\gamma_E\epsilon}}{\Gamma(2H)}
 \int_0^1dt\,du\; t^{-\epsilon}Y^{3-6\epsilon}
 u^\epsilon(1-u)^{-\epsilon}
 \left(C+D,-\frac{M-1}{M}D\right).
\]
这些都是 Beta 积分。质量测量给 \(X^{3\epsilon}\)，次级三体相空间相对二体多 \(X^{-\epsilon}\)，使初级权含 \(u^\epsilon\)。把二体衰变放回时应得到
\[
 P_0\frac{B(H+p,H+p)}{B(H,H)}
 +\frac{4M P_b}{M-1}\frac{B(H+p+1,H+p+1)}{B(H,H)}.
\]
[程序](../src/v20endface_ss.py)确认它从 \(\epsilon^{-1}\) 至 \(\epsilon^3\) 与独立的 SS_before_bubble 全部相等。

## 2　球面平均与三体张量

对实测次级腿 \(i,j\) 取静止系分数 \(x,y=2E^*/\sqrt{s_{\rm sec}}\)，未测腿为 \(k\)，分数 \(2-x-y\)。定义
\[
 a=1-x,\quad d=1-y,\quad c=x+y-1,\quad
 w=\frac{1-n_i\cdot n_j}2=\frac{c}{xy},\quad v=1-w .
\]
此处 \(a\) 仅是积分变量。写 \(\ell_i=(1+b\cdot n_i)/2\)，则实际轻锥分数是 \(Yx\ell_i\)。去掉初级权后测量为 \(xy\,w^{3\epsilon}(\ell_i\ell_j)^p\)。利用夸克与反夸克交换对称，固定候选测量对后遍历胶子所在的三种位置，恰好覆盖三个无序对。整体有序因子沿用上节的二倍去色核归一化。

设 \(\Phi_r(\lambda,\mu;v)\) 是 \(2r+1\) 维单位球面上 \(\ell_i^\lambda\ell_j^\mu\) 的平均，球面测度归一。其表达式为
\[
 \Phi_r=\frac{(r)_\lambda(r)_\mu}{(2r)_{\lambda+\mu}}
 {}_2F_1(-\lambda,-\mu;r;v).
\]
可先把一个方向取为极轴，将另一方向投到与其正交的子空间，按该投影的偶次幂做 Beta 积分，再行解析延拓。沿轴张量用恒等式
\[
 \langle b_a b_d f(b)\rangle_M=
 \frac{\delta_{ad}}{M}\langle f\rangle_{M+2}
 +\frac{\langle\partial_a\partial_d f\rangle_{M+4}}{M(M+2)} .
\]
先对多项式按旋转不变的偶次矩配对即可证明。对于本节幂函数，可先将两个方向的系数同时缩至 \(0<\eta<1\)，逐项配对再取 \(\eta\to1\)。

令 \(T_{\rm dec}\) 为三种指派相加的衰变矩阵。用 [v20end 第 5 节](v20end.md) 的 \(d\) 维纵向缩并及未极化迹，令 \(s_i=a,\ s_j=d,\ s_k=c\)，
\[
\begin{aligned}
 T&=adc\,\operatorname{tr}T_{\rm dec}/M
 =H\sum_{\rm cyc}c(a^2+d^2)+2(a^2+d^2+c^2)-6\epsilon adc,\\
 D_\nu&=1+(2/H-1)s_\nu,\qquad
 n_i^TT_{\rm dec}n_i=2M D_i/x^2,\qquad
 n_i^TT_{\rm dec}n_j=M(D_k-D_i-D_j)/(xy).
\end{aligned}
\]
最后一式来自静止系三动量之和为零。球面平均所需的四项为
\[
\begin{aligned}
 B_0 &=T\Phi_H(p,p;v),\\
 B_1 &=T\Phi_{H+1}(p,p;v),\\
 B_2 &=wv(y^2D_i+x^2D_j)
   \frac{p(p-1)}{2(M+2)}\Phi_{H+2}(p-2,p;v),\\
 B_3 &=wvxy(D_k-D_i-D_j)
   \frac{p^2}{2(M+2)}\Phi_{H+2}(p-1,p-1;v).
\end{aligned}
\]
取 \(y=(1-x)/(1-wx)\)，则 \(adc=(xy)^2 wv\)，\(dx\,dy=xy\,dx\,dw/(1-wx)\)。最终的裸实值为
\[
 K^{\rm sec,SS}_{3q;4}=2[P_0 I_0+P_b(I_1+I_2+I_3)],\quad
 I_k=\frac{e^{\gamma_E\epsilon}}{\Gamma(H)}
 \int_0^1 w^{2\epsilon-1} v^{-\epsilon-1}\,dw
 \int_0^1\frac{(xy)^{-2\epsilon} B_k}{1-wx}\,dx .
\]
这里的 2 将次级实辐射的 \(a C_F\) 化为 \(h C_F\) 计。上下两端的收敛半平面不相交，式中积分指两端分别解析延拓，亦可引入独立角幂再消去。

## 3　如何解析到所需阶数

令 \(m=1-2\epsilon\)，对每项 \(x^i y^j\) 作积分
\[
 U_{ij}=B(m+i,m+j){}_2F_1(m+i,m+j;2m+i+j;w).
\]
这是零平衡 Gauss 函数。由 \(x+y=1+wxy\) 及对 \(x\) 分部积分得
\[
 w U_{i+1,j+1}=U_{i+1,j}+U_{i,j+1}-U_{ij},\qquad
 (m+i)U_{i+1,j}=(i-j)U_{ij}+(m+j)U_{i,j+1}.
\]
还需 \(U_{10}=U_{00}-vU'_{00}/m\)。令 \(f=wU_{00}\)，\(g=v(f'-4\epsilon f/w)\)，Gauss 方程化为
\[
 f'=g/v+4\epsilon f/w,\qquad
 g'=4\epsilon^2 f/w,\qquad f(0)=0,\quad g(0)=(1-4\epsilon)B(m,m).
\]
这使所有普通积分只需字母 \(0,1\) 的迭代积分。

令 \(\phi_k\) 为四项中含自旋常系数的 \(\Phi\) 因子。将 \(\phi_k(0)w+\phi_k(1)v\) 按原样保留，端点值由 Gamma 函数给出。高阶幂的剩余一律从 \(\epsilon^2\) 起，
\[
 \phi_k-\phi_k(0)w-\phi_k(1)v
 =\epsilon^2\sum_{n\ge2}D_{k,n}(v^n-v)+O(\epsilon^3),
\]
\[
 (D_{0,n},D_{1,n},D_{2,n},D_{3,n})=
 \left(\frac{3}{2n^2(n-1)^2},\frac{9}{5(n+1)n^2(n-1)^2},
 \frac{27}{10(n-1)n(n+1)(n+2)},\frac9{5n^2(n+1)(n+2)}\right).
\]
在 \(n\) 上部分分式后只需有理函数、\(\ln w\) 和 \(\operatorname{Li}_2(v)\)。最后逐字分部积分，端点常数以多重 zeta 值化简。

具体地，设内层积分在 \(w=0\) 的值为 \(A\)，在 \(v=0\) 为 \(B+C\ln v+o(1)\)。\(U_{ij}\) 的相应三值是 \(B(m+i,m+j)\)、\(2\psi(1)-\psi(m+i)-\psi(m+j)\)、\(-1\)。按幂展开取两端 Hadamard 有限部后，再加
\[
 A/(2\epsilon)-B/\epsilon-C/\epsilon^2.
\]
所以 \(A,B\) 需至三阶，\(C\) 需至四阶，内部有限积分只需至二阶。最后乘以 \(e^{\gamma_E\epsilon}/\Gamma(H)\)。此分拆分别存在[逐项表](../results/v20endface_ss.json)的 edge 和 finite 字段。

## 4　独立核对

[数值程序](../src/v20endface_ss_check.py)直接按三种胶子位置累加原始极化投影，以高精度 Gauss 函数计算 \(U_{ij}\) 和四个球面平均，没有使用上面的迭代积分递推。对被积函数减去
\(w^{2\epsilon-1}A+v^{-\epsilon-1}(B+C\ln v)\)，在 \(\epsilon=0,\pm10^{-11}\) 计算后作对称差分。四个张量共十二项的最大绝对差随每个半区节点数 \(14,22,34,46\) 依次为 \(4.61\times10^{-8},6.14\times10^{-11},5.19\times10^{-13},2.14\times10^{-14}\)。这是数值差异的量级，非严格误差界。[逐项记录](../results/v20endface_ss_check.json)可复查。

另用次级 SS 开角结果检查低阶极点。取 \(A_3=K^{\rm sec,SS}_{3q;3+4}/16\)，\(A_2=K_{2g}^{C_F F}D_{1g|2}^{C_F}/8\)，两者均已去色。固定角度的极点相消后有
\[
 [\epsilon^{-2}](A_2+2A_3)=0,\quad
 [\epsilon^{-2}]A_3=49/480,\quad
 -[\epsilon^{-1}](A_2+2A_3)=-2231/14400 .
\]
后两项逐一复现[独立谱展开](ab_secondary.md)中 \(z^{-1}\ln^2 z,\ z^{-1}\ln z\) 的系数。该交叉检验约束低阶极点。新有限投影的数值检查来自上一段。
