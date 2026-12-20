# \(q\bar qgg\) 矢量电流盒的标量化与全部探测对

沿用 [singlet_box.md](singlet_box.md) 的 BDK 振幅、颜色、两胶子对称因子和轻子自旋约定。剥离 \(\kappa\)，核的测度为 \(d\Pi_4\)，未乘测量权。所有脚标从 1 算起。此处处理三个测量轨道，双胶子探测对已有 [独立权五的 GPL 路线](si3gpl.md)。两个版本只能取一个。

## 1. 代数消除旋量

用 \(v,a,b,c,d,e=s_{12},s_{13},s_{14},s_{23},s_{24},s_{34}\)，\(w=\sum s_{ij}\)，
\[
 r=v+a+c,\quad u=v+b+d,\quad p=e+a+b,\quad q'=e+c+d,\quad
 H=(a+c)(b+d)-ve,\quad D=(w-v-e)^2-4ve.
\]
这里保留 w 齐次化有理系数，最后 \(w=1\)。采用 \(s_{ij}=-\langle ij\rangle[ij]\)。在复 Lorentz 标架中取
\[
 \lambda=((1,0),(0,1),(1,1),(1,t)),\quad
 \tilde\lambda=((1,0),(0,v),(c/v,a),(d/v,b/t)).
\]
尖括号是两列的行列式，方括号取两行行列式的负值。前五个不变量自动满足。最后一个等价于
\[
 ad\,t^2-(ad+bc-ev)t+bc=0.
\]
宇称交换两个根。令 \(Q=\sum_{i\le4}\lambda_i\tilde\lambda_i\)。两入射轻子按所有动量向外定义，取矩阵
\((\lambda_5,\lambda_6)=R,\ (\tilde\lambda_5,\tilde\lambda_6)^T=-R^{-1}Q\)。分别选
\[
 R=1,\quad \begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 \begin{pmatrix}1&1\\-1&1\end{pmatrix}.
\]
记某一胶子螺旋度下这三个复构型的树为 T，有限盒为 F。对 T 将尖、方括号互换得到 \(\bar T\)，入射轻子和整体负号按偶数个括号相消。令 \(c_*=(-1,1,2)\)，用
\[
 \frac18\sum_{h_3,h_4} F^T
     \big[\operatorname{diag}(1,1,0)+c_*c_*^T/2\big]\bar T
\]
完成轻子投影，再取 t 两根的偶部。括号里的矩阵来自两种横向构型及其线性组合给出的第三个正交极化，等价于对 traceless \(2\times 2\) 矩阵求完整内积。投影源于归一化轻子流，无需选择参考光子轴。数值测试与原始三实轴、交换轻子的六方向求和直接比较。

[实现](../src/sbox3.py) 在构造表达式时把 \(1/\langle ij\rangle\) 换成 \(-[ij]/s_{ij}\)，方括号同理。对夹链
\(\langle3|(1+2)|4]\) 乘反向链，乘积为 H。变化后的代数分母只剩上述不变量及辅助 v、t 的幂。正次幂 t 的偶部由 \(P_n/(ad)^n\) 给出，负次幂 \(t^{-n}\) 用 \(P_n/(bc)^n\)，
\[
 P_0=1,\quad P_1=(ad+bc-ev)/2,\quad
 P_n=(ad+bc-ev)P_{n-1}-abcd P_{n-2}.
\]
最后在六元有理多项式环精确约分。没有在 Gram 根附近作浮点求逆或用采样猜测系数。

结果 [sbox3.json.gz](../results/sbox3.json.gz) 每项是一个标量核乘 \([P,\{d:m_d\}]\)，即 \(P/\prod d^{m_d}\)。单项行的前六个整数为指数，最后两个为有理数的分子、分母。由四种螺旋度得到常数、五个对数、八个 \(L_0,L_1\)、两个 hard box、一个 easy box 和一个三角，共 18 类。表中的 lnw 在 \(w=1\) 时为零。\(L_0(x)=\ln x/(1-x), L_1=(1+L_0)/(1-x)\)，例如 L1uv 就是 \(L_1(u/v)\)。I 为带负号的 BDK 三角 \(-C_1(v,e)\)，E、Br、Bu 分别为 easy\((r,u,v,w)\)、hard\((e,r,v,w,I)\)、hard\((e,u,v,w,I)\)。原始定义及标量求值见 [sbox3_check.py](../src/sbox3_check.py)。

## 2. 两个截断指标

[精确系数程序](../src/sbox3_series.py) 用 \(W_L(d)=1-(1-d)^L\)。对整张有理表取公共乘数
\[
 \prod_d W_L(d)^{m_d},\qquad
 \prod d^{m_d}=v a b c d\,e^4\,r u p q'\,H^4 D^2 .
\]
这里的 d 在乘积下标中泛指各因子。分母中少的幂由对应多项式补足。原不变量均在 \([0,1]\)，其中 \(H=x_3x_4(1-z_{34})\)，\(D=(x_3-x_4)^2+4H\)。截掉单独的逆 Gram 幂而破坏振幅相消会改变极限，故必须用共同乘数。

内层 J 取 [正参数矩](primary_series3.md)。对数用 \(-\sum_{j=1}^J(1-t)^j/j\)，
\[
 \begin{aligned}
 L_n(A/B)&=-B\int_0^1\frac{t^n dt}{B(1-t)+At},\quad n=0,1,\\
 \operatorname{Li}_2(1-A/B)&=(B-A)\int_0^1\frac{-\ln t\,dt}{B(1-t)+At}.
 \end{aligned}
\]
分母倒数换为 \(G_J\)。\(-\ln t\) 的矩是
\(\mathrm B(i+1,j+1)(H_{i+j+1}-H_i)\)，这里 \(H_n\) 为调和数。hard box 内显式 \(1/r,1/u\) 同步用 \(G_J\) 展开。内层极限后标量函数的绝对值至多对数平方，三角可用已给出的任意小负幂界。其余因子仍有外层公共调节。交换平均后送入 [测量算子](phase_mom3.md)，取 \(12,13,34\) 及重数 \(1,4,1\)。

## 3. 验证

- [64 位十进制精度对照](../results/sbox3_check.json) 在 10 个物理事件上，直接旋量式与有理标量表最大 \(|\Delta|/(1+|K|)=4.51\times10^{-57}\)。
- [独立振幅积分](../src/sbox3_quad.py) 在 \(L=J=1,z=1/2\) 直接调用不同标架的原始复螺旋度公式，先对每条轻子轴和四螺旋度求和。外能量各 22 点，余对方向 15 个极角和 31 个等距方位。三个测量轨道与有理表投影的相对差为 \(3.8\times10^{-15},2.14\times10^{-14},2.0\times10^{-13}\)。同时保留较低阶直接求积的误差，见 [sbox3_quad.json](../results/sbox3_quad.json)。
- 有限 \((1,1)\) 和 \((1,2)\) 两级精确结果见 results/sbox3_11.json、sbox3_12.json。第二级的混合对只约 \(2.04\times10^{-15}\)，强阻尼使小指标不能用于物理估计。去调节的额外条件见 [矢量单态总装](singlet_series3.md)。
