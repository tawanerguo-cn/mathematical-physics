# 五边形残余方向的第 3 号收缩

这里专门计算 [last(3,j)](../src/v20jpent_last.py)，沿用 FAA 方向的归一化。结果在 [12 测量](../results/v20jreik_last0.json)、[02 测量](../results/v20jreik_last1.json)、[01 测量](../results/v20jreik_last2.json)，都是包含公共归一的 \(A_{3,\mathrm{RV}}\) 的 \(b=-\epsilon\) 级数。应按原始五边形的余项方向整体归并，不计入 [117 个直接积分族](v20jreik.md)。02 测量的 537 行逐项为零。其 Kummer 角积分中至少有一个终止的多项式因子，且全体整数幂之和非正，故相应 Gamma 倒数为零，没有大参数边界项补偿。

## 立体投影与有限球面矩

沿用 \(p+q+f=x+y+r=1\)，令
\[
 \lambda=\frac{p}{1-f},\qquad s=\frac f{1-f},\qquad z=\frac{y}{1-x},\qquad
 H_\sigma(u)={}_2F_1(1,\sigma b;1+\sigma b;u).
\]
这里 z 只作能量比。余下测量 12 和 01 分别取 \((\sigma,\delta)=(1,-3),(-2,0)\)。角依赖为
\(p^{a+\sigma b}f^{m+\delta b}H_\sigma(\lambda)/(1-f)\)，另含一次 Gram 倒数。实际 \(a=-1,0\) 且 \(0\le m\le 1-a\)。以 \(G=(xf-pr-qy)^2-4pqry\) 表示负的 Gram 因子，则
\[
 (1+s)^2G=(xs-r\lambda-y(1-\lambda))^2-4ry\lambda(1-\lambda).
\]
因此 \(s=(1-x)T/x\)，
\[
 T=z+(1-2z)\lambda+2\sqrt{z(1-z)\lambda(1-\lambda)}\cos\theta ,
\]
其中 \(\cos\theta\) 按归一化 \((1-u^2)^{b-3/2}du\) 平均。由于 \(\sigma+\delta=-2\)，雅可比、Gram 和上述权的 \((1+s)\) 总幂只有 \(1-a-m\)。除去与 [Kummer 角基](../src/v20jpent_kummer.py) 相同的能量幂 \((xyr)^b\)，得到
\[
 \frac{-b}{4b-2}\frac{x^{-1-b}}{ry}
 \sum_{k=m}^{1-a}\binom{1-a-m}{k-m}
 \left(\frac{1-x}{x}\right)^{k+\delta b}Y_{a,k},
\quad
 Y_{a,k}=\int_0^1 [\lambda(1-\lambda)]^{b-1}\lambda^{a+\sigma b}H_\sigma(\lambda)
 \langle T^{k+\delta b}\rangle\,d\lambda .
\]

当 \(\sigma=-2\) 时直接对 T 的零、一、二次幂作角平均。利用
\(\lambda H_\sigma'=\sigma b[(1-\lambda)^{-1}-H_\sigma]\) 和分部积分，令 \(J_a=Y_{a,0}\)，则
\[
 J_0=-2b\,\Gamma(b)^2\Gamma(1-2b),\qquad
 J_{-1}=\frac{1-2b}{1-b}J_0,\qquad J_1=J_0/2 .
\]
\(J_0\) 可由展开 H、逐项积 Beta 后求 Gauss 和得到。

## 非整数 T 幂的三分量连接

当 \(\sigma=1\)，定义 \(C=2bY_{0,0},\ D=2bY_{0,1},\ E=2bY_{-1,1}\)，以及
\[
 R=3\frac{\Gamma(1+b)^2\Gamma(1-2b)\Gamma(1+2b)}
 {\Gamma(1+3b)\Gamma(1-b)}z^{-b}(1-z)^{-2b},\qquad
 H=\frac{(1-b)E-bD}{(1-3b)(1-z)} .
\]
列向量 \((R,C,H)^T\) 的微分方程为
\[
 d\begin{pmatrix}R\\C\\H\end{pmatrix}
 =b\left[
 \begin{pmatrix}-1&0&0\\0&0&0\\0&2&-2\end{pmatrix}d\log z
 +\begin{pmatrix}-2&0&0\\-1&0&0\\0&-2&-1\end{pmatrix}d\log(1-z)
 \right]\begin{pmatrix}R\\C\\H\end{pmatrix}.
\]
在零端，R 取去掉显式 \(z^{-b}\) 后的系数，C、H 正则支均为
\(2\Gamma(1+b)^3\Gamma(1-b)/\Gamma(1+2b)\)，H 的 \(z^{-2b}\) 支为零。余下矩为
\[
 \begin{aligned}
 D&=2C-zR,\\
 2bY_{-1,0}&=\left[C-\frac{1+b}{1-3b}E+\frac{2b}{1-3b}D\right]/z,\\
 2bY_{-1,2}&=(3-2/b)z E+D+\frac{2(1-3b)}b z(1-z) R.
 \end{aligned}
\]

为推导这些恒等式，取 \(\lambda=1/(1+|\mathbf u|^2)\)，置 \(|\mathbf e|^2=(1-z)/z\)，
\(F=|\mathbf u-\mathbf e|^2\)，则 \(T=z F/(1+|\mathbf u|^2)\)。用测度 \(\Gamma(b)d^{2b}u/\pi^b\)，记
\[
 I_P=\int H_1(\lambda) F^P,\qquad J_P^*=\int \lambda H_1(\lambda) F^P.
\]
此时 \(Y_{0,0}=z^{-3b}I_{-3b}\)，\(Y_{-1,1}=z^{1-3b}I_{1-3b}\)，\(Y_{0,1}=z^{1-3b}J^*_{1-3b}\)。对 \(\mathbf u H_1 F^P\)、\(\mathbf e H_1 F^P\) 分别取散度。因
\(\partial_{|u|^2}H_1=b\lambda H_1-b/|u|^2\)，只多出无质量泡图与无标度积分。记 \(w=|\mathbf e|^2\)，前一个散度给出
\[
 w\partial_w I_P=(2b+P)I_P-bJ_P^*,
\quad
 P\int |u|^2 H_1 F^{P-1}=Pw I_{P-1}-(4b+P)I_P+2bJ_P^* .
\]
后一个散度给出
\[
 J_{P+1}^*=-(3+2P/b)I_P+(1+w)J_P^*+R_{P+1}-w R_P,
\quad R_P=\int F^P/|u|^2
 =w^{b+P-1}\frac{\Gamma(b)\Gamma(b-1)\Gamma(b+P)\Gamma(1-b-P)}
 {\Gamma(-P)\Gamma(2b+P-1)} .
\]
再对球面矩用旋转恒等式 \(2z(1-z)\partial_z\lambda=z-T+(1-2z)\lambda\)，在 T 固定的坐标中求导，得 \(C'=bR/(1-z)\)、\(D'=-(1-3b)R\)。当 \(z\to0\) 时，正则支取 \(T=\lambda\) 后由前述 Beta 和给出。对 \(I_{1-3b}\) 在大 w 的区域分别取 \(u=O(1)\)、\(u=O(\sqrt w)\)，前者给正则支，后者的 H 常数项无标度，从下一阶开始为 \(z^{1-b}\)，没有 \(z^{-2b}\) 项。

[实现](../src/v20jreik_last.py) 将两套角结果直接与原 15 的线性分母相乘，按 [两层能量 Euler 约化](v20jreik.md) 求周期。[独立检查](../tests/v20jreik_last_test.py) 先把 H 展成幂级数，对每个幂用通常的球面 Gauss 公式
\[
 \int [\lambda(1-\lambda)]^{b-1}\lambda^A\langle T^P\rangle d\lambda
 =B(b+A,b+P)\,{}_2F_1(-A,-P;b;1-z).
\]
利用 Gauss 相邻关系求 1000、2000、4000、8000 项和，消去前三个 \(N^{-b-j}\) 尾项。取 \((b,z)=(1.63,.37),(2.21,.44)\)，两个测量共 20 个矩的最大 \(|v-u|/(1+|u|)\) 小于 \(4.02\times10^{-13}\)。比较的两个积分方向均按参数解析延拓，未给出严格余项界。复算用 `python src/v20jreik_last.py`、`python tests/v20jreik_last_test.py`。
