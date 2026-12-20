# \(C_F^2 C_A\) 的辐射分解和三条光状线的解析软投影

沿用 [v19 的指数软减除](v19soft.md)、[v20 的角投影](v20ang.md) 和 [纯阿贝尔分支的四维延拓](v20pure.md)。下文处理不含同味交换的 \(q_a\bar q_bggg\) 色系数。已有单独的同味交换项与三、四体匹配。这里先求出可独立核验的五体软块 \(S,D,O\)，没有把它们单独解释成完整的物理色系数。

## 混合辐射的色投影和调节

三胶子有序流的 FFA Gram 元为 \(-d(\sigma,\tau)/2\)，其中 \(d\) 是两排列中相对次序相反的无序对数。[全色树](abel5.md) 的六个相对排列分别给 \(0,-1/2,-1/2,-1,-1,-3/2\)。把逆序数写成无序对指标函数之和。固定一对 \(i,j\)，令 \(A_{ij}\) 为保持 \(i\prec j\) 而第三条 \(\gamma\) 任意插入后的振幅和。相互作用中的 \(\gamma\) 这时等价于光子。对称的测量下，FFA 树为 \(-3\,\mathrm{Re}\sum_{\rm spin} A_{ij}A_{ji}^*/192\)，分母包括 \(3!\)。单共线主部只可能来自 \(a\gamma,b\gamma,ij\) 三对。\(a\parallel i\) 在干涉的单侧有振幅奇异性，平方核没有这一单面的对数留数。两条带色胶子一起并入 \(a\) 或 \(b\) 仍有三共线主部。

各项的无量纲不变量以该项保留的硬系 \(H_I\) 为单位。定义
\[
 H=s_{ab},\qquad \rho_i=\frac{s_{ai}s_{bi}}H,\qquad
 T_{ij}=s_{ij}\sqrt{\rho_i\rho_j},\qquad
 \Phi_\nu=(\rho_\gamma T_{ij})^\nu,\qquad
 g_x=e^{\gamma_E x\nu}\Gamma(1+x\nu),\quad c_*=e^{-\gamma_E}.
\]
它在任意一条辐射变软时给 \(E^{2\nu}\)，在 \(a\gamma,b\gamma,ij\) 三个单面上均给角距平方的 \(\nu\) 次方，在 \(aij,bij\) 三共线上给径向质量平方的 \(2\nu\) 次方。只用 \(s_{ij}^\nu\) 作带色对的调节不够，因为指数软投影会产生未调节的 \(a\parallel i\) 和 \(b\parallel i\) 单面。\(\sqrt{\rho_i\rho_j}\) 在这些角面上提供 \(\nu/2\) 次方。实际转用四维常数项时还须在角投影中对每一项取同一个 \(\Phi_\nu\) 的主部。

下文的辐射子
\[
 B_{uv}(\ell)=\frac{s_{uv}}{s_{u\ell}s_{v\ell}}
 \exp\left[-c_*\frac{s_{u\ell}+s_{v\ell}}{s_{uv}}\right],\qquad
 {\cal B}_{a,i,b}(\ell)=B_{ai}(\ell)+B_{ib}(\ell)-B_{ab}(\ell)
\]
使用 v19 中的单粒子光锥测度；\({\cal L}\) 是保留三体的树级测量，\(G_F,G_A\) 分别是四体两胶树的 \(C_F^2,C_FC_A\) 系数，包含 \(1/2!\)。

## 三条任意光状线上的软粒子积分

在 \(u,v\) 的 Sudakov 坐标 \(t=s_{u\ell}/s_{uv},s=s_{v\ell}/s_{uv}\) 中，
\(s_{w\ell}=|\sqrt{X t}-e^{i\phi}\sqrt{Y s}|^2\)，其中 \(X=s_{vw},Y=s_{uw}\)。用 \(\langle\cdot\rangle_\phi\) 表示归一化方位平均。需要的母积分为
\[
 I_\nu(\alpha,\beta,\gamma;X,Y)=
 \int_0^\infty\frac{dt}t\frac{ds}s\,e^{-c_*(t+s)}t^{\alpha\nu}s^{\beta\nu}
 \big\langle|\sqrt{Xt}-e^{i\phi}\sqrt{Ys}|^{2\gamma\nu}\big\rangle_\phi .
\]
若 \(X>Y\)，同时交换 \(X,Y\) 和 \(\alpha,\beta\)。置 \(r=X/Y\le1,R=\alpha+\beta+\gamma\)，小写 \(a=\alpha\nu,b=\beta\nu,c=\gamma\nu\)。则
\[
\begin{split}
 \nu^2 I=Y^c\Big[&
 T_1\,{}_3F_2(a,-c,-c;1,1-b-c;-r)\\
 &+T_2r^{b+c}{}_3F_2(R\nu,b,b;1+b+c,1+b+c;-r)\Big],\\
 T_1={g_\alpha g_{\beta+\gamma}\over\alpha(\beta+\gamma)},\qquad
 T_2={\gamma g_R g_{-\beta-\gamma}g_\gamma g_\beta\over
 R\beta(\beta+\gamma)g_{\beta+\gamma}g_{-\gamma}g_{-\beta}} .
\end{split}
\]
证明可先让 \(-1<\Re c<0\)。角函数 \(\langle|1-\sqrt u e^{i\phi}|^{2c}\rangle_\phi\) 在 \(0<\Re p<-\Re c\) 的 Mellin 变换即二维欧氏两点积分
\[
 {\Gamma(p)\Gamma(1+c)\Gamma(-p-c)\over
 \Gamma(1-p)\Gamma(-c)\Gamma(1+p+c)}.
\]
其逆变换中代入 \(u=rt/s\)，两条径向线再给 \(\Gamma(a-p)\Gamma(b+c+p)e^{\gamma_E R\nu}\)。向左闭合取 \(p=-n,-b-c-n\) 两列极点，再作参数延拓，即得上式。

到权四为止，去掉两个超几何函数的常数 1 后剩余贡献恰为
\[
 \gamma\nu^3\operatorname{Li}_3(-r)
 +\gamma\nu^4\left[(\alpha+\beta-\gamma)\operatorname{Li}_{3,1}(-r)
 +(\gamma-2\beta)\operatorname{Li}_4(-r)
 +(\gamma\ln Y+\beta\ln r)\operatorname{Li}_3(-r)\right].
\]
这里 \(\operatorname{Li}_{3,1}(x)=\sum_{n\ge1}H_{n-1}x^n/n^3\)。[实现](../src/v20mixsoft.py) 取 \(w=r/(1+r)\le1/2\)，以 \(\operatorname{Li}_1(-r)=\ln(1-w)\)、\(\operatorname{Li}_{1,1}(-r)=\ln^2(1-w)/2\) 为初值，用算子 \(dw/[w(1-w)]\) 逐项积分。这样在 \(X=Y\) 也几何收敛。

## 单软块和双软分解

置 \(A=s_{ai},B=s_{bi},(h,a,b)=(\ln H,\ln A,\ln B)\)。将 \(T_{i\ell}\) 在三对端点上分别代入母积分，得到
\[
\begin{split}
 K(H,A,B)&=\int T_{i\ell}^\nu{\cal B}_{a,i,b}(\ell)\\
 &=\left({\sqrt{AB}\over H}\right)^\nu
 \Big[A^{3\nu/2}I_\nu(1/2,1,1/2;B,H)+B^{3\nu/2}I_\nu(1/2,1,1/2;A,H)
 -H^\nu I_\nu(1/2,1/2,1;B,A)\Big],\\
 \nu^2 K&=1+2(a+b-h)\nu+
 [\zeta_2+2a^2+3ab-3h(a+b)+2b^2+h^2]\nu^2+O(\nu^3).
\end{split}
\]
故
\[
 S=S_\gamma+S_g,\quad
 S_\gamma={2g_1^2\over\nu^2}G_A[(T_{ij}H)^\nu],\quad
 S_g=G_F[\rho_\gamma^\nu K_i+\rho_i^\nu K_\gamma].
\]
对两软独立项，\(D\) 有一个顺序而 \(O\) 有两个顺序。硬腿为 \(\gamma\) 时，扣去连通双软并加回 \(i\) 先辐射、另一条带色腿后辐射的有序项。因此
\[
 O-D={2g_1^2\over\nu^2}{\cal L}[H^\nu K]
 +{\cal L}[(\rho_\gamma H^2)^\nu]\,(O_{\rm corr}-D_{\rm corr}).
\]
以下两常数已把硬系 \(H\) 缩放为 1。

[四体两胶积分](../src/v20mixfour.py) 和 [单软插入](../src/v20mixinsert.py) 用 [纯阿贝尔四体图](v20purefour.md) 的角面与能量分区，按各个超几何分支提取 Mellin 幂。截断的双极和单极可在不做整体四体积分时独立预言，
\[
\begin{split}
 \nu^2 G_A[(T_{ij}H^k)^\nu]
 &= {\cal L}[1+\nu(2\ln\rho_g+kh-11/6)]+O(\nu^2),\\
 \nu^4 S_g
 &= {\cal L}\left[\frac32+\nu\left(\frac72(a+b)-\frac52h-\frac92\right)\right]+O(\nu^2).
\end{split}
\]
第二行的软区分别给 \(2g_1^2{\cal L}[\nu^2 H^\nu K]\) 和 \(\nu^4 O_{\rm corr}{\cal L}[(\rho_\gamma H^2)^\nu]\)。在 \(A\to0\) 端，\(\nu^2K\) 的 \(A^{\nu/2}\) 系数在 \(\nu=0\) 为 \(4/3-4/3=0\)，而 \(A^{2\nu}\) 系数为 \(3/2+1/6-2/3=1\)。因而扣除软区后，每个夸克端的 \(\gamma,i\) 角留数分别给 \(-3/2,-3/4\)。[半角四体](../results/v20mixfour_0.5_24.json) 两行极点与预言差不超过 \(4.1\times10^{-13}\)。[半角插入](../results/v20mixinsert_ordered_0.5_24.json) 的五项是 \(5.457870666,-68.93052991,483.502640,-2446.18647,10466.0506\)。最后一项从 20 到 24 阶变化约 \(0.0008\)，仅作稳定性诊断。

在单个 \(K\) 的数值求值中，可按 \(X,Y\) 的大小直接交换两列留数。乘四体 Mellin 插值权时必须保持同一个分支。两个留数分别有不同的法向幂，如果在每个节点都交换大小，有限的插值阶数下各分支会在 \(X=Y\) 处跳变。早期文件名中含 full 的试算仍受此效应影响。正式结果使用 [V20MIX_ORDERED](../src/v20mixinsert.hpp) 让整图按角面上 \(X,Y\) 的消失阶排序，先考虑有留数的轴。同图两条有极轴的顺序没有冲突，代码有显式断言。普通轴的幂保留正负号。若有限比值越过 1，就在原来的分支上用 \(\operatorname{Li}_3,\operatorname{Li}_4,\operatorname{Li}_{3,1}\) 的反演式，\(\operatorname{Li}_{3,1}\) 的反演和独立核验见 [角反项](v20mixcounter.md)。三个角上 20 到 24 阶的常数变化依次为 \(-0.00159,0.00079,0.01987\)。

## 连通双软常数

沿用 [双软变量](v9soft.md)。两条 Sudakov 轴上的相对分数为 \(x,y\)，令 \(X=x(1-x),Y=y(1-y),R=x+y-2xy,d=R-2\sqrt{XY}\cos\phi\)。总径向积分各给 \(g_2/(2\nu)\)。于是 \(D_{\rm corr}=g_2^2\bar L/(4\nu^2)\)，其中
\[
 \bar L=\int_0^1 dx\,dy\,
 \left\langle (XY)^{\nu/2}d^\nu
 \left[(1-R/2){R/d-1\over XY}+{(x-y)^2\over d^2}-{2\over d}\right]\right\rangle_\phi.
\]
换元 \(x/(1-x)=wt,\ y/(1-y)=t\)，以 \(x\leftrightarrow y\) 将 \(w\) 折入 \((0,1)\)。置 \(a=2\nu,\ h=1-w\)，则
\[
\begin{split}
 M_k &=\int_0^\infty {dt\over t}
 \left[{t\over (1+t)(1+wt)}\right]^{a+k}
 ={\rm B}(a+k,a+k)\,{}_2F_1(a+k,a+k;2a+2k;h),\\
 F_k &={}_2F_1(k-\nu,k-\nu;1;w),\\
 \bar L&=2\int_0^1 w^{\nu/2-1}
 \left[(M_0-(1+w)M_1/2)((1+w)F_1-F_0)
 +w h^2 M_2 F_2-2 w M_1 F_1\right]dw .
\end{split}
\]
\(w=0\) 的常数在方括号内抵消。\(w=1\) 的奇异部分为 \(h^{2\nu-1}T(w,\nu)\)，其中
\[
 T=\left[(1+w)(M_0-(1+w)M_1/2)-2wM_1\right] h^{1-2\nu}F_1+
 w M_2 h^{3-2\nu}F_2.
\]
普通逐阶有限部积分以外还需加 \(T(1,\nu)/\nu\)。令 \(C=\Gamma(1-2\nu)/\Gamma(1-\nu)^2\)，则端点 \(M_k(1)={\rm B}(a+k,a+k)\)，\(h^{1-2\nu}F_1,h^{3-2\nu}F_2\) 的极限依次为 \(C,2(1-2\nu)C/(1-\nu)\)。

实际展开中 \(M_1,M_2\) 可用
\[
 h M_1=M_0+2wM'_0/a,\qquad
 (1+a)h^2 M_2=(1+2a)(1+w)M_1-aM_0
\]
从 \(M_0\) 计算。前者利用 \(t\mapsto1/(wt)\)，后者对 \(t\) 分部积分。所需 \(M_0\) 由级数
\[
 \frac{(a)_n^2}{(2a)_n n!}
 =\frac{a}{2n}\left(1+a^2H_{n-1}^{(2)}-2a^3H_{n-1}^{(3)}+O(a^4)\right)
\]
给出。\(F_1,F_2\) 先作 Euler 变换，再展开 Pochhammer 符号。剩余 HPL 逐项用 [端点规则](../src/v20edgeB2.py) 求值，[实现](../src/v20mixD.py) 给
\[
\begin{split}
 \nu^4 D_{\rm corr}
 &=\frac12-\frac{11}{12}\nu+
 \left(\frac{\pi^2}{12}+\frac{67}{36}\right)\nu^2
 +\left(-\frac{11\pi^2}{24}-\frac{413}{108}+\frac{25\zeta_3}{12}\right)\nu^3\\
 &\quad+\left(-\frac{13\pi^4}{120}+\frac{253\zeta_3}{72}
 +\frac{2527}{324}+\frac{67\pi^2}{72}\right)\nu^4+O(\nu^5).
\end{split}
\]

## 有序双软常数

第一粒子的两 Sudakov 分量为 \(r,s\)，则
\[
 O_{\rm corr}=2\int_0^\infty{dr\over r}{ds\over s}e^{-c_*(r+s)}K(1,r,s).
\]
在 \(B_{ai},B_{ib}\) 两项上，可先对 \(r\) 或 \(s\) 做完整 Gamma 积分，另一变量保留到无穷。\(B_{ab}\) 项以 \(s<r\) 折叠，置 \(s=tr\)。定义
\[
 A_1={4\over3}g_{1/2}g_{3/2},\quad
 A_2={g_2g_{-3/2}g_1g_{1/2}\over 6g_{3/2}g_{-1}g_{-1/2}},\quad
 f_\alpha=\nu\int_0^1 t^{\alpha\nu}(1+t)^{-2\nu}\,{dt\over t}.
\]
母积分的超几何项扣 1 后在零端可积，这里只剩 \(\operatorname{Li}_3\) 的首项。于是
\[
\begin{split}
 \nu^4 O_{\rm corr}
 &=2g_2\left[A_1(2g_{1/2}-f_{1/2})+
 A_2(g_2/2-4f_2)+\nu^4\left(\frac J2+\frac78\zeta_4\right)\right]+O(\nu^5),\\
 J&=\int_0^\infty e^{-c_*t}\operatorname{Li}_3(-t)\,{dt\over t}.
\end{split}
\]
置 \(L_{jk}=\int_0^1\ln^j(1+t)\ln^k t\,dt/t\)。展开 \(f_\alpha\) 只需
\(L_{10}=\zeta_2/2,\ L_{11}=-3\zeta_3/4,\ L_{12}=7\zeta_4/4,\ L_{20}=\zeta_3/4,\ L_{21}=2L_{30}/3-\zeta_4/4\)。最后一个等式可由 \(x=1/(1+t)\) 及 \(x\leftrightarrow1-x\) 反射得到。组合中 \(L_{30}\) 抵消，[结果](../src/v20mixO.py) 为
\[
 \nu^4 O_{\rm corr}=-\frac12+\frac{\pi^2}2\nu^2-\frac{27\zeta_3}4\nu^3
 +\left(J+\frac{731\pi^4}{1440}\right)\nu^4+O(\nu^5).
\]

\(J\) 可化为无积分的快速级数。通过三重对数的反演式，
\[
 \begin{split}
 v_n&=\left[c_*^{-n}\gamma(n,c_*)+c_*^n\Gamma(-n,c_*)\right]/n^3,\\
 J&=-\frac16(\partial_\lambda^3+\pi^2\partial_\lambda)
 [c_*^{-\lambda}\Gamma(\lambda,c_*)]_{\lambda=0}
 -\sum_{k\ge0}2^{-k-1}\sum_{j=0}^k(-1)^j {k\choose j}v_{j+1}.
 \end{split}
\]
\(v_{j+1}\) 是 \([0,1]\) 上正测度的 \(j\) 次矩，因两支不完全 Gamma 函数可分别写为 \(\int_0^1 t^j e^{-c_*t}dt,\int_0^1t^j e^{-c_*/t}dt\)，而 \((j+1)^{-3}\) 也是矩。故内层和在 \([0,v_1]\) 内，取前 \(K\) 项的理论截断误差不超过 \(2^{-K}v_1\)。[144 项](../results/v20mixO.json) 给
\(J=-1.547541485252553867939358231942917700527\)，该截断界为 \(4.76\times10^{-44}\)，不含特殊函数和舍入误差。

## 独立核验

[三线与连通项](../tests/v20mix_check.py) 对三组不同指数和几何参数先做原始方位积分，再对径向比求积，和两列留数的差小于 \(3\times10^{-55}\)。连通项直接在复 \(\nu\) 上计算未展开的 \(M_k,F_k\)，只减 \(w=1\) 首项，按 Cauchy 公式提取五阶系数，[与解析式之差](../results/v20mix_check.json) 不超过 \(1.2\times10^{-13}\)。[有序项](../tests/v20mix_ordered.py) 对未展开的三线母函数作同样的复变量检查，[五项最大差](../results/v20mix_ordered.json) 约 \(2.7\times10^{-11}\)。所有网格变化和复数提系数的差异均为数值诊断。
