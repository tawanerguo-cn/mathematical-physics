# 双次级探测的解析解 · 双曲空间径向方程与留数和

本页解出 [有限角卷积](abss.md) 中的全部积分。以下是本项目推导。与原始积分共用初级迹和次级张量。没有使用三阶数值数据、矩或端点拟合系数。结果是收敛的解析级数。未证明存在有限个普通多对数的表示。

## 1. 两个标量源

正单位双曲面用柱坐标 \(w=\mathrm{sech}^2\rho,\eta,\phi\)，度量
\[
 ds^2=d\rho^2+\cosh^2\rho\,d\eta^2+\sinh^2\rho\,d\phi^2.
\]
观察者 O 位于 \(z=\mathrm{sech}^2\rho_0,\eta=0,\phi=\pi\)。点 U 到 O 的距离 y 满足 \(\cosh y=\gamma\)。固定柱坐标的局部正交系与上页的平分线、差向、法向相同，略去不影响投影的符号。记卷积测度 \(dV/(4\pi)=dw\,d\eta\,d\phi/(16\pi w^2)\)。径向标量场的柱对称 Laplacian 为
\[
 \mathcal L=\Delta/4=w^2\partial_w[(1-w)\partial_w].
\]
令 \(P_*(\gamma)\) 是二阶导数为 \(-2D/(\gamma^2-1)\) 且无穷远处函数和一阶导数均消失的函数。由 \(\nabla\nabla\gamma=\gamma g,\ |\nabla\gamma|^2=\gamma^2-1\)，其无迹 Hessian 正是 \(-2D(bb^t-g/3)\)。作两次分部积分，得到
\[
 W(z)=3z^3 C^V_{SS}(z)=I*S+P_* *B,\qquad
 S=w^3 A_{R+V},\quad
 B=\nabla_b\nabla_a\left[w^3(T_{R+V}^{ab}-A_{R+V}g^{ab})\right].
\]
这里 B 只记标量源。积分按分布作用定义，保留 w=1 上的所有边界项。光线重合的接触项被 \(w^3\) 消去。I 和 D 包含 \(\gamma^{-4}\)。按两体极限，树级对应 \(W=3z^3 B_{SS}\) 和 \(S=\delta(1-w)/2\)。

## 2. 用勒让德函数求源的变换

置 \(\lambda=p(p-1),\ \Phi_p(w)=P_{p-1}(2/w-1)\)，则 \(\mathcal L\Phi_p=\lambda\Phi_p,\ \Phi_p(1)=1\)。定义 \(\widehat F(p)=\int_0^1 dw\,\Phi_p F/w^2\)，先在 \(1<\operatorname{Re}p<2\) 中对完整源计算。记 \(\ell=\log(1-w)\)，并引入
\[
 F=\frac{\pi}{\sin\pi p},\qquad H=\int_0^1\frac{\ell\,\Phi_p}{w}dw,\quad
 (J,K)=\int_0^1\frac{\Phi_p-1}{1-w}(1,\ell)\,dw.
\]
F 是 \(\int\Phi_p\,dw/w\) 的解析延拓。最终只用这些函数在整数附近的递推。结果为
\[
 \widehat S=-2-\zeta_2-K-\frac32J-H-\frac32F
 -\frac3{\lambda-2}+\frac{3/2}{\lambda-6}-\frac{3/2}{\lambda},
 \qquad \widehat B=2\lambda\widehat S+\frac{27}{\lambda-2}-\frac{81}{\lambda-6}.
\]
树级检验用 \(\widehat S=1/2,\widehat B=\lambda\)。

以下给出推导。\(A\) 在 w=1 的奇异项按 \(\int wA_{R+V}=3/4\) 定标，
\[
 \widehat S=\tfrac34+\int_0^1 wA(\Phi_p-1)dw,\qquad
 wA=-\frac{\ell+3/2}{1-w}-\frac{\ell+3/2}{w}
 +\frac{3\ell-21/2}{w^2}+\frac{9-15\ell}{w^3}+\frac{9\ell}{w^4}.
\]
为防止各项单独在 w=0 发散，可先统一乘 \(w^\delta\)。用
\(\Phi_p=w^p\,{}_2F_1(p,p;1;1-w)\) 做 Beta 积分并用 Gauss 公式求和，
\[
 F_j=\int_0^1 w^j\Phi_p\,dw
 =\frac{\Gamma(j+1+p)\Gamma(j+2-p)}{\Gamma(j+2)^2}.
\]
对一般 p，\(F_{-2},F_{-3},\ldots\) 的延拓为零。设 \(H_j=\int w^j\ell\Phi_p\,dw\)，将 \(\mathcal L\) 移到 \(w^a\ell\) 得
\[
 [\lambda-a(a-1)]H_{a-2}+a^2 H_{a-1}=1-2a F_{a-1}.
\]
右侧 1 来自 w=1，故 \(H_{-2}=1/\lambda,\ H_{-3}=(1-H_{-2})/(\lambda-2),\, H_{-4}=(1-4H_{-3})/(\lambda-6)\)。减去背端奇异项的 \(wA\) 的普通积分为 \(11/4+\zeta_2\)，也可把组合延拓至 p=1 求得。所有辅助 regulator 都在合并后消失。

对 B，正交基中 \(\Phi\) 的 Hessian 本征值依次为 \(\Phi_{\rho\rho},\tanh\rho\,\Phi_\rho,\coth\rho\,\Phi_\rho\)。设 \(Y=-2w^2[(1-w)(M-P)+N-P]\)，用上页的 P、M、N，有
\[
 \widehat B-2\lambda\widehat S=\int_0^1dw\,\left[4\lambda w(P-3A/2)\Phi_p+Y\partial_w\Phi_p\right].
\]
此差的虚图完全相消，\(Y(1)=-6,Y(w)=-9w/2+O(w^2)\)。把导数移到 Y 后，除边界 \(-6\) 外得到
\[
 6F_0+6\lambda F_{-1}-12(\lambda+3)H_{-2}
 +(72\lambda+180)H_{-3}-54(\lambda+3)H_{-4}.
\]
合并即上式。

用下标表示参数 p。当 \(X=J,K,H\) 时勒让德递推给出
\[
 pX_{p+1}=(2p-1)(X_p+2Y_p)-(p-1)X_{p-1},\qquad
 Y_p= F_p,\ H_p,\ \lambda^{-1}-H_p
\]
分别对应三个 X。这里 F、H 的下标已改指 p。种子由
\(\Phi_{1+s}=w^{-s}{}_2F_1(-s,-s;1;1-w)\) 展开，并用 \(X_s=X_{1-s}\)：
\[
 J_{1+s}=\zeta_2s+2\zeta_3s^2+O(s^3),\qquad
 K_{1+s}=-\zeta_3s-5\zeta_4s^2/4+O(s^3),\quad
 H_{1+s}=-\zeta_2-\zeta_3s-7\zeta_4s^2/4+O(s^3).
\]
例如二阶项含 \(\ln^2w/2+\operatorname{Li}_2(1-w)\)，用正幂展开积分，\(\zeta(3,1)=\zeta_4/4,\ \zeta(2,2)=3\zeta_4/4\)。开区间仅需到线性项，二阶项留给接触项。

## 3. 径向乘子和边界

取 \(l_m=m(m-1)\)。在双曲三空间
\[
 G_m(y)=\frac{e^{-(2m-1)y}}{\sinh y},\qquad
 G_m*F=\frac1{4(l_m-\mathcal L)}F .
\]
对 \(y>0\) 直接微分即可验证。小球面通量由 \(G_m\sim1/y\) 给出单位源，正好抵消测度中的 \(4\pi\)。这也确定了解的号与归一化。在柱轴上使用正则解，远端使用衰减解。对轴上的 delta 源，正则条件指扣除它的 Green 函数之后的余项。

将 \(I,P_*\) 展开为 \(\sum_{m\ge2}(a_m y+b_m)G_m\)。用 \(1/(1+h)\) 的几何级数，I 的通项 \(a_m=32(-1)^m/3,\ b_m=0\)。再加两行修正。对于 \(P_*\)，可直接二次微分检验以下通项和修正，衰减条件排除两项齐次解：
\[
 a_m=\frac{8(-1)^m}{3(4l_m-3)},\qquad
 b_m=\frac{16(-1)^m(2m-1)}{3(4l_m-3)^2}.
\]

|m|I 的额外 a|I 的额外 b|\(P_*\) 的额外 a|\(P_*\) 的额外 b|
|---|---:|---:|---:|---:|
|2|8|−8|−1|−1/4|
|3|88/15|8|−11/45|−37/108|

因 \(yG_m=-\partial_mG_m/2\)，每行在变换后的贡献是
\[
 T_m(a,b)=\frac b{4(l_m-\lambda)}+
 \frac{(2m-1)a}{8(l_m-\lambda)^2}.
\]
设 \(D_2(x)=\sum_{j\ge0}(-1)^j/(x+j)^2\)。通项的和为
\[
 I_\infty(p)=\frac{4[D_2(2-p)-D_2(1+p)]}{3(2p-1)},\qquad
 P_\infty(p)=\frac{I_\infty(p)-64/27}{4(4\lambda-3)}.
\]
第二式用部分分式和 \(I_\infty(3/2)=64/27\)。\(\lambda=3/4\) 是可去奇点。加上表中修正得到 \(\widehat I,\widehat P_*\)。在整数附近只需 \(D_2(x+1)=x^{-2}-D_2(x),D_2(1)=\zeta_2/2\)。这些乘子均指卷积对应的本征值。于是
\[
 \widehat W(p)=\widehat I(p)\widehat S(p)+\widehat P_*(p)\widehat B(p).
\]
可先在 \(\operatorname{Re}p\) 处于原收敛带时证明，或对每个 Green 方程分部积分。虚实合并后实空间的轴奇点只是可积对数，不能删去源内的轴接触项。

## 4. 开区间解及收敛

令 \(c(p)=\Gamma(p)^2/\Gamma(2p-1)\)，\(h_p(z)=z^p{}_2F_1(p,p;2p;z)\)，取正实对数。精确结果为
\[
 \boxed{\displaystyle C^V_{SS}(z)=
 -\frac1{3z^3}\sum_{n=2}^{\infty}
 \operatorname{Res}_{p=n}\left[c(p)\,h_p(z)\,\widehat W(p)\right].}
\]
每个留数至多三阶极点，仅含 \(\log z\) 到二次。下面的局部方程论证避免以未经估计的无穷远闭合弧为依据。

1. 对单个非整数 m 的 Green 核，考虑 \((l_m-\mathcal L)U=F/4\)。远端正则级数的递推为 \((l_m-l_j)u_j=f_j/4-(j-1)^2 u_{j-1}\)。F 取 S 或 B，在开区间邻近零点时从 \(w^2\) 开始解析。衰减齐次项是 \(h_m\)。其系数为 \(c(m)\widehat F(m)/[4(2m-1)]\)。这由用 \(\Phi_m\) 作测试函数积分到零点得出，因 \(\Phi_m\sim z^{1-m}/c(m)\)。先取 \(1<m<2\)，再延拓。若源支撑在轴上，测试时以源的分布定义保留相应配对。
2. 对源的单项 \(w^k\)，\(\widehat F=\Gamma(k+p-1)\Gamma(k-p)/\Gamma(k)^2\)。在 \(p=j\ge k\) 取上述负留数，所得级数恰好满足递推，首项是 \(z^k/[4(l_m-l_k)]\)。也可对每个留数作用 \(l_m-\mathcal L\)，再用
\(-\sum_{j\ge k}\operatorname{Res}_{p=j} c(p)h_p\widehat F=z^k\)。将 \(h_p\) 展开核对任一阶，只需有限个阶乘和，等价于对三角基做回代。一般源在零点的每个系数只涉及有限个单项。远离零点的源只影响齐次项。\(p=m\) 的负留数正是第一步的齐次项。先微分再令 \(m\) 为整数，合并碰撞的极点就得到表中双极点乘源的简单极点。其余解 \(z^{1-m}\) 被远端条件排除。
3. 有限个径向项的推导可先在 \(z\) 充分小时做，再用解析延拓。径向系数按 m 截断时，固定内部观察点的邻域中源光滑。用分割函数将源的轴端分布与此邻域分开，后者在轴端的核及任意有限阶导数随 m 指数下降。前者直接用 \(dV\sim y^2dy\,d\Omega\)，\(yG_m\) 的局部积分为 \(O(m^{-3})\)，\(G_m\) 为 \(O(m^{-2})\)。因此径向截断收敛至原卷积。
4. 对留数次序求和，令 \(q=z/(1+\sqrt{1-z})^2\)。代回微分方程并匹配 \(z^p\) 的系数即得
\[
 h_p=(4q)^p\sum_{k\ge0}
 \frac{(p)_k(1/2)_k}{(p+1/2)_k\,k!}q^{2k}.
\]
在 \(|p-n|=1/8\) 上，\(4^nc(p)=O(\sqrt n)\)，上式级数部分在紧子区间一致有界。源递推给多项式界。具体地，写 \(p=n+s\)，对 H 令 \(T_n=p(H_{p+1}+H_p)\)，则 \(T_n+T_{n-1}=2(2p-1)/\lambda\)。对 J 和 K 改用差分 \(p(X_{p+1}-X_p)\)，其一阶增量分别是 \(2(2p-1)F_p\) 和 \(2(2p-1)H_p\)，故三者最多多项式增长。相同圆周上 \(T_m\) 的绝对和也至多多项式增长，因为 \(l_m-\lambda=(m-p)(m+p-1)\)。由此用几何衰减 \(q^n\) 可交换留数与径向求和。任意 \(0<z<1\) 都有绝对收敛，靠近 1 不作一致指数收敛声明。

## 5. 数值实现

src/abss_series.py 的 Sdata 与 radial 分别存 \(s\widehat S,s\widehat B\) 和 \(s^2\widehat I,s^2\widehat P_*\) 到二次。coeff 逐项生成 q 表。快速算法 miller 利用
\[
 c(p) h_p(z)=2(2p-1)Q_{p-1}(x),\qquad x=2/z-1>1,\qquad
 R_p=\frac{Q_p}{Q_{p-1}}=\frac p{(2p+1)x-(p+1)R_{p+1}}.
\]
Q 是实的第二类勒让德函数。衰减分支由从大阶向下递推选出，以
\((1+s)[P_{1+s}Q_s-P_sQ_{1+s}]=1\) 定标。该常数可由远端首项或三项递推验证。固定角度每个留数只需常数次运算。DLMF [§14.3](https://dlmf.nist.gov/14.3) 与 [§15.8](https://dlmf.nist.gov/15.8) 供核对超几何约定。数值停止规则用额外阶数，未对舍入误差作区间认证。极端靠近 1 时默认快速算法限制为十万项并报错，任意长度的 coeff、miller 和独立有限积分可另行调用。
