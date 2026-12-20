# 宽角混合项的方向有限部

接 [分数有限部](v14mixed.md)。固定正三硬边，\(H_{01}+H_{12}+H_{02}=1\)。下面在四维对每个软偶极明确指定方向端点扣除。没有把该顺序有限部等同于 CDR 常数。

## 方向变量和端点

对 \(i<j\) 的边，令 k 为第三腿，\(a=H_{ik}/H_{ij},b=H_{jk}/H_{ij}\)。这里 b 仅为正硬边比。置 \(t=A_i/A_j,\ l=\ln t\)。在 ij 质心系以 i 为极轴，k 的横向方向为方位原点，\(t=\tan^2(\theta/2)\)。由无质量标积
\[
 B=A_k/A_j=a+bt-2\sqrt{abt}\cos\phi,\qquad
 D_t=1+t+B,\quad A_j=1/D_t,\quad m=\min(1,t,B)/D_t.
\]
角测度和 eikonal 的乘积在 boost 下不变（两个软标积的能量缩放抵消光线立体角 Jacobian）。在该系直接有
\[
 \frac{d\Omega}{4\pi}\frac{H_{ij}}{A_i A_j}=dl\,\frac{d\phi}{2\pi}.
\]
这给出前篇**裸核**的方向积分规范，未乘额外五体相空间常数。

取角平均后对 \(l<0,l>0\) 分别减掉两端非衰减多项式再积全实轴，记作 FP。令 \(\Lambda=\ln D_t\)，定义
\[
 ({\cal L},{\cal M},{\cal V})={\rm FP}\int dl\,\langle(\Lambda,\ln m,\ln^2 m)\rangle.
\]
两端减去的 \(\Lambda_*\) 为 \(\ln(1+a),l+\ln(1+b)\)，\((\ln m)_*=\min(0,l)-\Lambda_*\)，第三项减其平方。平均后尾部为 \(O((1+|l|)e^{-|l|})\)。因此积分真实收敛。阈值取 t=1，是有限部定义的一部分。

设 D 为前篇中的正规分数积分，\(P=p_0/r+p_1/(1-r)+\sum R_n r^n\)。定义
\[
 {\cal C}_P=p_1\zeta_3+\sum_n R_n\left[\frac1{(n+1)^3}-\frac{\zeta_2}{n+1}\right].
\]
前篇的标记项记为 \(M_P(t)\)。它在 t 小时为 \(O(t|\ln t|)\)，在大 t 时需扣
\(p_0l^2/2+D l-(p_0+p_1)\zeta_2-\sum_n R_n/(n+1)^2\)。验证方法是对 \(tr\ln(tr)/(1+tr)\) 取 Mellin 变换。在 \(-1<s<0\) 有
\[
 \int_0^\infty dt\,t^{s-1}M_P(t)
 =\frac{\pi^2\cos\pi s}{\sin^2\pi s}
 \left[-\frac{p_0}s+p_1(-\gamma_E-\psi(1-s))+\sum_n\frac{R_n}{n+1-s}\right].
\]
常数恰为 \({\cal C}_P\)，因为大 t 多项式从 1 起积只给纯极点。未触及母腿的边另有 \({\rm FP}\int l/(1+e^l)\,dl=\zeta_2\)。所以去掉 \(T_gc_{ij}/3\) 和总 F 后，顺序有限部为
\[
 \boxed{({\bf1}_{i\ne0}D\zeta_2-{\bf1}_{i=0}{\cal C}_P)
 -D{\cal L}-Q_c{\cal V}-2 Q_c{\cal M}\ln w.}
\]
常数的方向 FP 为零，故原来的二次对数移入端点，剩下一次对数。后续 \(dw/w\) 的原函数直接得到。若在还原端点前取软能量下限为零，仍然发散。

## 全区级数与紧区修正

置 \(A=1+a,C=1+b,\ K=ab/(AC)<1\)，得到
\[
 {\cal L}=\zeta_2+\tfrac12\ln^2(C/A)-{\rm Li}_2(K).
\]
先积 \(\ln(A+Ct)\) 得前两项。余项按 \(\cos\phi\) 展开并以 \(Ct/A\) 为变量。第 2n 项是 \(-{2n\choose n}K^n{\rm B}(n,n)/(2n)=-K^n/n^2\)。

先忽略 B 作为最小边的可能性，得 \({\cal M}_0=-{\cal L}\)。为算 \({\cal V}_0\)，分 t 两半，取 \(x=t\) 或 \(1/t\)，后者交换 a,b。令 \(g=C/A,z=gx/(1+gx)\)，
\[
 d=\ln(1+gx)+\ln[1-2\sqrt{Kz(1-z)}\cos\phi].
\]
每半轴贡献 \(\int_0^1 dx/x\,\langle d^2+2(\ln A-\ln x)d\rangle\)。对第二个对数及其平方，平均后 \([z(1-z)]^n\) 系数分别为 \(\alpha_n=-{2n\choose n}K^n/(2n),-2H_{2n-1}\alpha_n\)。因此只需 \({\rm B}_{g/(1+g)}(n,n)\) 及两参数一阶导数。[实现](../src/v14base.py) 从 \(n=1\) 起用分部积分递推并同时微分。零次部分使用
\(\int\ln(1+gx)dx/x=-{\rm Li}_2(-g)\)，带 \(\ln x\) 给 \({\rm Li}_3(-g)\)，平方项换元 \(y=\ln(1+gx)\) 后为 \(\int_0^{\ln(1+g)}y^2dy/(1-e^{-y})\)。每个固定非退化几何均有 \(K<1\)，积分后的级数几何收敛。不能用同一截断阶数推断靠近退化硬边的精度。

唯一的修正来自 \((\sqrt a-\sqrt{bt})^2<M=\min(t,1)\)，在 l 轴是有界区。方位平均亦可解析。记 \(u=(\sqrt a+\sqrt{bt})^2,v=(\sqrt a-\sqrt{bt})^2\)。对 \(c+B\) 的对数用
\[
 \ln(c+B)=2\ln[(\sqrt{c+u}+\sqrt{c+v})/2]
 -2\sum_{n\ge1}q_c^n\cos(n\phi)/n,\qquad
 q_c=\frac{\sqrt{c+u}-\sqrt{c+v}}{\sqrt{c+u}+\sqrt{c+v}} .
\]
两对数协方差即 \(2{\rm Li}_2(q_c q_{c'})\)。包括 \(v=c=0\) 时的平方可积极限。先按全角取 B 最小。若 \(v<M<u\)，在 \(B\ge M\) 弧上恢复 M。置 \(y=\cos^2(\phi/2)\)，弧为 \(y\le y_*=(u-M)/(u-v)\)。按 \(y/y_*\) 展开 \(\ln B,\ln D_t\)，幂底分别为 \((u-M)/u,(u-M)/(1+t+u)\)，均小于一。乘积用卷积，第 n 矩为
\({\rm B}_{y_*}(n+1/2,1/2)/(\pi y_*^n)\)。于是只余有限 l 区间上的两个实一维积分。分点包括 \(t=1,a/b\) 和 \(u=M,v=M\)。[程序](../src/v14direction.py) 还提供直接对方位积分的独立路径。

## 数值边界

[结果](../results/v14direction.json) 的 polynomial 是前述顺序 FP 在一个固定硬构型、裂开硬腿 0 时的五色系数，列从常数到 \(\ln^2 w\)。数值路径在 \(|l|<36\) 计算，另与 \(|l|<33\) 的直接方位求积比较，三边几何矩差低于 \(2.69\,10^{-10}\)。Mellin 常数用两种母腿的实轴求积复核，差小于 \(4\,10^{-13}\)。[完整半轴级数加紧区修正](../results/v14base.json) 无需 l 截断，在五种正边比上与 \(|l|<35\) 求积的最大差小于 \(1.82\,10^{-12}\)。截断变化均为数值诊断。没有把该顺序 FP 加到物理谱。下一项需要在 CDR 中还原 \(l\to\pm\infty\) 和 \(x\to0,1\) 两组非衰减多项式，并与双软和三共线的同一区域逐项相减，尤其要跟踪 \(m\) 同时变小的边。
