# 额外五线余项中的第 1 号线收缩

[此前的 48 族](v20jric.md) 只含已经生成的收缩。本文继续处理五线余项在同一子图上的投影。颜色组合、探测器和输入函数分别标明，不能按单一原始族再次相加。所有结果沿用 \(A_{3,\mathrm{RV}}(b)\)，\(b=-\epsilon\)，未乘 16。

## 颜色差 FFF 减两倍 FAA

在[额外来源](../src/v20jpent_rpole.py)的分解下，只有探测器 02 的 \(r=1\) 极点需增加一个函数。记
\[
 H(s)={}_2F_1(1,4b;1+4b;s),\qquad
 K=H-1,\qquad dK=-4bK\,d\log s-4b\,d\log(1-s).
\]
取 \(s=r\) 时，其原函数为 \(R=-K/(4br)\)，满足
\[
 (1+4b+r\partial_r)R=\frac{1}{r-1},\qquad
 R=\int_0^1\frac{\xi^{4b}}{r\xi-1}\,d\xi .
\]
因此给原六分量圈积分系统乘上 \((1,K)^T\) 即可。在 \(r=t(1-u)/(1-tu)\) 下，\(d\log r\) 只用 \(t,1-u,1-tu\)，而 \(d\log(1-r)\) 只用 \(1-t,1-tu\)。因 \(0\le r\le t\)，当 \(t\to0\) 时，新增分量在所有 u 区间上一致为 \(O(t)\)。切向初值只需在旧向量各项后插入零。\(t\to1\) 时 K 含对数支，必须保留该端点的留数投影。

[输入与分部积分](../src/v20jric_r.py) 和[正则化端点](../src/v20jric_rend.py) 给出[八阶结果](../results/v20jric_rpole_cut1.json)。前三项为零，首个非零项是
\[
 [b^{-3}] A_{3,\mathrm{RV}}=\frac{2285}{1152}-\frac{\pi^2}{4}.
\]
[独立检查](../results/v20jric_rpole_check.json) 对原函数微分，在两个有理点、两个独立 H 值下与未分解的颜色差核精确比较。另由实积分在六个 \((b,r)\) 点核验，差小于 \(10^{-48}\)。扩大后的对数矩中，旧分支的 4536 个系数与原端点表一致。

## FAA 探测器 02 的直接横向积分

取[另两个测量共用的立体坐标](v20jric_p.md)，仍用 \(K=k^2,V=(k-e)^2,A=1+K/Y+V/X,\ X=x/r,\ Y=y/r,\ S=1+X+Y\)。这里的 K 表示横向长度平方。测量权为 \(xr K^{-3b}\)。额外核是 \(H(s)-1\)，分别取
\[
 s_r=1/S,\qquad s_v=1/(1+Y),\qquad s_z=-1/X.
\]
所有单位项加到同一组，余下三组单独计算。这三个核都与横向积分变量无关。

对 \(p^n q^l f^m\) 令 \(J=2-n-l-m\)，展开 \(A^J=\sum_j\binom Jj(-a)^{J-j}(A+a)^j\)，用两个参数 \(\ell,\mu\) 合并 \((A+a)^{b-2+j},(K/Y)^{l-3b},(V/X)^m\)。令
\[
 U=X(1+\ell)+Y(1+\mu),\quad
 D=(1+a)U+(1+\ell)(1+\mu),\quad B=2-j-l-m+b .
\]
横向高斯积分产生 \(\Gamma(B)U^{B-b}D^{-B}\)，并有 \(\ell^{3b-l-1}/\Gamma(3b-l)\) 和 \(\mu^{-m-1}/\Gamma(-m)\) 两个测度。\(B-b\) 为非负整数，对 \(\ell\) 展开分子后逐项作 Beta 积分。随后第二个测度的解析延拓等价于取 \((-1)^m m![\mu^m]\)。再完成 d 的积分，余下的非整数权为
\[
 \left[\frac{X^{4}Y\,\{1+(1+a)(X+Y)\}^{2}}
 {S^8(1+a)\{1+(1+a)X\}^{3}}\right]^b .
\]
所需的两个向量分量为 \(1,g\)，其中 g 和 12 测量相同。含额外核时再与 \(1,H(s)-1\) 取张量积。[直接程序](../src/v20jric_dx.py) 用 \(X,Y,a\) 的顺序消元，所得[八项](../results/v20jric_last_det1.json) 前几阶为
\[
 A^{02}_{3,\mathrm{RV},i1}
 =-\frac{37}{60b^4}
 +\frac1{b^3}\left(\frac{464567}{57600}-\frac{5\pi^2}{24}\right)
 +\frac1{b^2}\left(-\frac{317258707}{3456000}+\frac{653\pi^2}{180}
 +\frac{93\zeta(3)}4\right)+O(b^{-1}).
\]

[反序计算](../src/v20jric_dxrev.py) 对 \(s_v\) 分支先积分 Y 再积分 X，八阶均与直接式精确一致。两次计算共用横向高斯约化。[另一项独立检查](../src/v20jric_dxcheck.py) 取颜色差 FFF 减两倍 FAA 的全部 96 个来源，用这一套坐标重算，八阶都与上一节的角坐标结果相等。

## FAA 探测器 02 的旧角坐标交叉检查

下面保留角坐标程序及其局部核验，便于定位差异。[逐阶比较](../results/v20jric_dx_cross.json) 中单位项、\(s_r,s_z\) 三组均与新路线相等，\(s_v\) 从 \(b^{-5}\) 开始不合，旧路线多出 \(213/4096\)。因此 FAA 的探测器 02 四组均以直接横向积分为准，旧路线只供诊断。

[该来源](../src/v20jpent_last.py) 除 \(H(r)\) 外还需要 \(H(r/v)\) 和 \(H(-r/x)\)，其中 \(v=1-x\)。令
\[
 \omega=\frac{1-tu}{1-t},\qquad \delta=\omega-1,\qquad \xi=\frac{1-w}{\delta}.
\]
前者直接给 \(r/v=\delta/(\omega-w)=1/(1+\xi)\)。后者交换 0、1 两腿后得到 \(-1/\xi\)。下文按此顺序记 \(j=1,2\)。对 \(j=1\)，遇 \(q^{-1}\) 时只在角矩内取 \(z'=1-z,w'=1-w\)，将 \(D'= -E_z,E_z'=-D\) 代回，保留 H 的原参数。原 \(w\) 系统只须在 \(1,\omega\) 两个根和 \(\delta\) 的外部导数上增加 \(2\times2\) 矩阵。设
\[
 R_0=\begin{pmatrix}0&0\\-4&0\end{pmatrix},\quad
 R_1=\begin{pmatrix}0&0\\4&4\end{pmatrix}.
\]
\(j=1\) 时 H 系统连接为 \(b[R_0\,d\log(1-w)+R_1\,d\log(\omega-w)+\mathrm{diag}(0,-4)d\log\delta]\)，\(j=2\) 时交换 \(R_0,R_1\)。移动根的消元还要把 \(M_\omega W_\omega\) 加入 w 的总导数约束。

### \(t\to0\) 的碰撞边界

写 \(a=-3[j=2],c=-3[j=1],C=1+3[j=2]\)。远离 \(w=1\) 时 \(K=O(t)\)。取 \(1-w=\delta\xi\) 后，只有 \(W_1\) 和 \(W_\omega\) 产生非零初值。记
\[
 \Psi_{D,L}(J)=-b\int_0^\infty\frac{\xi^{Db}}{\xi+L}\,J(\xi)\,d\xi,
 \qquad L=0,1
\]
分别对应 \(W_1,W_\omega\)。对固定 u，角向量趋于 \((1,-1,-1)^T(1-u)^{ab}u^{cb}\)，\(j=2\) 只取前两分量。w 碰撞给 \(\Psi_{C,L}(K)\)，余下 u 的两个 Beta 指数斜率为 \(1+c,4+C+a\)，圈积分初值中的非整数支还给后者加一。

\(j=1\) 时还要补上 \(u\) 与 \(1-w\) 同时为小量的区域。第一种 u 矩含 \(du/u\)。将 \(u=(1-w)\ell\) 后，角积分给出原来的无质量欧氏泡图矩，w 权改为 \(\Psi_{C+c+1,L}(K)\)。第二种 u 矩来自移动根，权为 \(du/[u+t/(1-2t)]\)。令 \(u=tU,\ 1-w=t\xi\)，则角平均变成欧氏 \(2+2b\) 维的单质量泡图。设 \(\nu=3b\)，有
\[
 V_\nu(\xi)=b\int_0^\infty\frac{U^b\,dU}{1+U}
 \left\langle(U+\xi-2\sqrt{U\xi}\cos\phi)^{-\nu}\right\rangle
 =b\,\Gamma(\nu-b)\Gamma(1+b-\nu)\,
 {}_2F_1(\nu-b,\nu;1+b;-\xi).
\]
第三个角分量的分子是 \(\xi-U\)。写成 \(\xi+1-(U+1)\)，最后一项平移后无尺度。由 Gauss 邻接关系得到
\((1+\xi)V_{\nu+1}=-V_\nu-\frac23\theta_\xi V_\nu/b\)。因此碰撞向量为
\[
 \Psi_{C,L}\!\left(K\,(V_\nu,-V_\nu,-V_\nu-\tfrac23\theta_\xi V_\nu/b)^T\right).
\]

[边界实现](../src/v20jric_lastbnd.py) 在 K 换成 1 后逐阶复原旧系统所有 \(W_\omega-W_1\) 的初值。两个分支的 u 总导数、t 两端的投影以及未加 H 的各个分量也作检查。[局部核验](../results/v20jric_last_det1_check.json) 以有理数验证四组换向与分母变换，另对 36 组角矩作 Gauss–Jacobi 数值积分，最大归一差小于 \(8\times10^{-13}\)。换向后旧的 \((1-x)^v\) 变为 \((1-y)^v=(x+r)^v\)，展开时增加新 x 的幂次。此检查发现并更正了初版中误加到 y 上的问题。受影响的两个权表均已重新计算。

\(H(r/v)-1\) 的约化中有 120 行的移位幂是零，给 \(b^1\) 引入权七矩。将这些行按三个末端根 \(i=0,1,1/2\) 记成行向量 \(R_i\)，有 \(R_1=0\)，只需计算
\[
 R_0 M_0^\# c_{0,7}
 +\sum_{n=1}^{7}\sum_{i=0,1/2}\sum_{|w|=n-1}
 G(iw)\,R_i M_w c_{0,7-n}.
\]
[投影程序](../src/v20jric_lastseven.py) 对权零至六的复算与完整矩阵乘积一致。权七的交错 Euler 字通过 3706 条有理关系消元，972 个可积字的秩为 970。[旧路分项](../results/v20jric_last_det1_parts.json) 仍保留 \(G_{01111M},G_{011110M},G_{011111M}\)，其中 M 表示 \(-1\)。这三个常数都没有进入直接横向积分结果。

复算 02 测量的直接投影请运行

~~~text
python src/v20jric_dx.py 0
python src/v20jric_dx.py v
python src/v20jric_dx.py z
python src/v20jric_dx.py r
python src/v20jric_dxrev.py
python src/v20jric_dxcheck.py
python src/v20jric_det1.py
~~~
