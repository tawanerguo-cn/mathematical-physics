# 非单态五体实辐射的一个带测量积分族

这是含 \(q\bar q Q\bar Qg\) 双未分辨分母的标量积分计算。给出有边界的全角超几何表示和 Laurent 样本。它只覆盖一个子族，尚未求真实五体所有分子的 IBP 投影或最小基。

把五条腿分为被测 \(i,j\)，辐射腿 \(k\)，其余 \(l,h\)。四动量都指向未来，\(Q=1\)。记 \(M=q-p_i-p_j,\ m=M^2,\ x=x_i,\ y=x_j\)。核
\[
 W_{ij}\frac{s_{ij}}{s_{ik}s_{jk}s_{lh}},\qquad
 W_{ij}=\tfrac12 xy\delta(z-z_{ij})
\]
含两硬腿间的软流和另一对劈裂的质量极点。相空间按有标号计算，不含颜色、耦合和对称因子。下述 I 定义为上式对 \(d\Phi_5/\Phi_2\) 的积分除以
\[
 \tfrac12\, \left[\frac{(4\pi)^\epsilon}{16\pi^2\Gamma(1-\epsilon)}\right]^2
 \frac{\Phi_2(1)}{2\pi},
 \qquad \Phi_2(1)=\frac{(4\pi)^\epsilon\Gamma(1-\epsilon)}{8\pi\Gamma(2-2\epsilon)} .
\]
直接由两个三体分解得 \(z^{-\epsilon}(1-z)^{-\epsilon}(xy)^{2-2\epsilon}dx\,dy\) 乘
\(m^{1-2\epsilon} r^{1-2\epsilon}(1-r)^{-\epsilon}dr\) 及 \(M\) 静系内 k 的归一化球面测度，\(r=2M\cdot p_k/m\)。其中已经积分掉 \(l,h\) 的内部方向，\(s_{lh}=m(1-r)\)。

设 \(u=1-m,\ t=x/u,\ x=ut,\ y=u(1-t)/(1-zut)\)，Jacobian 为 \(u/(1-zut)\)，\(r,t,u\) 全域均为 (0,1)。在 M 静系
\[
 s_{ik}=r x(1-zy)\lambda_i,\quad s_{jk}=r y(1-zx)\lambda_j,\quad
 \lambda_i=(1-\hat i\cdot\hat k)/2,\quad
 Z=\frac{1-\hat i\cdot\hat j}2=\frac{zm}{1-zu}.
\]
\((1-zx)(1-zy)=1-zu\) 消除了 Z 对 t 的依赖。由 Feynman 合并两个分母，按球面对 \(1/(1-\vec v\cdot\hat k)^2\) 积分，再积合并参数，有
\[
 \left\langle(\lambda_i\lambda_j)^{-1}\right\rangle=
 -\frac{2(1-2\epsilon)}{\epsilon}
 {}_2F_1(1,1;1-\epsilon;1-Z).
\]
例如令 \(\vec v=b\hat i+(1-b)\hat j\)，则 \(\vec v^2=1-4b(1-b)Z\)。角平均给 \(4\,{}_2F_1(1,3/2;3/2-\epsilon;\vec v^2)\)。在 \(1-Z\) 展开并对 b 作 beta 积分，常数项取 \(Z=1\) 的 \(B(-\epsilon,-\epsilon)/B(1-\epsilon,1-\epsilon)\)，逐次系数比为 \((n+1)/(n+1-\epsilon)\)。

记 \(h_0=3-2\epsilon,\ A=2h_0,\ D=1-2\epsilon\)，则解析结果为
\[
 I=z^{1-\epsilon}(1-z)^{-\epsilon} B(h_0,h_0)B(-2\epsilon,-\epsilon)
 \frac{-2(1-2\epsilon)}{\epsilon}
 \left[
 \Gamma(1-\epsilon)\Gamma(1+\epsilon)z^{-1-\epsilon}(1-z)^\epsilon
 B(A,-3\epsilon){}_2F_1(h_0,h_0;A-3\epsilon;z)
 +\frac{\epsilon}{1+\epsilon}{\cal R}
 \right],
\]
\[
 {\cal R}=\sum_{n,k\ge0} z^{n+k}
 \frac{(h_0)_n^2}{n!(A)_n}\frac{k!}{(2+\epsilon)_k}
 \sum_{j=0}^k\frac{(1+\epsilon)_j}{j!}B(A+n+j,D).
\]
推导时先取 \(-1<\epsilon<0\)。消去 t 得 \({}_2F_1(h_0,h_0;A;zu)\)。角函数的连接公式分为 \(Z^{-1-\epsilon}(1-Z)^\epsilon\) 及 \({}_2F_1(1,1;2+\epsilon;Z)\)。第一项的 \(1-zu\) 精确相消，u 积分将第三个上参数 A 消去。第二项除以 \(1-zu\) 后为
\((1+\epsilon)\int_0^1db\,(1-b)^\epsilon/[1-z(u+b(1-u))]\)。
几何级数的每项作 b、u 的 beta 积分即得上式。任意紧的物理 z 子区间有几何压制，可在 \(\epsilon=0\) 邻域逐项微分正则级数。相同推导可将分子 \(s_{ij}\) 改成 \(s_{ij}^{1-b}\)，只需 \(h_0\to h_0-b,\ A\to 2(h_0-b)\) 及额外 \(z^{-b}\)。更高 m 或 \(s_{lh}\) 幂使相应 beta 参数平移，注意新的极点。

这个标量的首项为 \(-B(3,3){}_2F_1(3,3;6;z)/\epsilon^3\)。src/rr_master.py 用 Arb 级数求奇异项，其余只需 \({\cal R}(0)\) 和 \(\partial_\epsilon{\cal R}(0)\)，以 long double 累加。在 \(z=1/2\)，四个系数约为 \((-0.08730677823,-0.81184616477,-3.84371571825,-12.41529548386)\)。tests/test_rr_master.py 在 \(z=1/4\) 对未展开的级数按 \(n+j\) 重排，先用超几何函数求剩余级数，在正负两个步长提取系数。另在五维用 \(\arcsin\sqrt{x}/\sqrt{x(1-x)}\) 直接做两重积分，九点与连接公式的最大相对差 \(2.8\times10^{-14}\)。五维检验不涉及四维极点的相消。
