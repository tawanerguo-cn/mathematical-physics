# 四夸克 F 的六轨道方位积分

[既有标量表](s4v3.md) 采用局部腿序 \((q,\bar Q,Q,\bar q)\)，单向核记为 \(F_0\)。物理投影为八排列和除 \(64\)。在完整测量的相空间积分中，可同时换元外腿和探测对，因而变成局部六对测量之和乘 \(1/8\)。其中同线是 14、23，异线是 12、13、24、34。**本页对六对均已消去整个方位积分，结果仅含代数函数、对数和实二对数。** 剩下三个连续变量。另给出局部 12、34 的下一层可约为权三 GPL 的代数理由，尚未生成这一层的完整数值表。

## 一、把所有变化的自变量都写成仿射式

对局部 12 或 34，直接用 [双夸克角坐标](v20sing_Bqq.md) 的第一节，将测量对放在前面，另一对按升序放置。取 \(X=s_{13}^{\rm new}=\mu+\rho\cos\phi\)，固定 \(h\)。六个不变质量、所有 \(t_i\) 及原表中的 \(h_{14},h_{12},h_{34}\) 关于 \(X\) 都至多一次，两个三角质量固定。程序的四个运动学参数依次是 \(z,t,w,Y\)，\(q=zY(1-Y)/(1-zY)\) 和 \(h=t[q+(1-q)w]\)。返回的角平均已经乘 \((xy)^2\)，其余测度是
\[
 \frac{t(1-q)}{2(1-zY)}dt\,dY\,dw .
\]

对局部 13、14、23、24，用 [混合轨道逆向坐标](v20sing_mix.md)。把第一个测量腿和它在 12 中的伙伴放在前面，再放 34 中的测量腿和同伴。保持 \(v=s_{12},e=s_{34},y\) 不变，令 \(X=x=\mu+\rho\cos\phi\)，其中 \(\mu=B/A,\ \rho^2=\Xi/A^2\)，符号见混合轨道推导。此处用的是 \(dx/\sqrt R\) 的圆周参数。三角质量依旧固定。\(h_{12}=x(1+v-e-x)-v\) 的两个根为 \(t,tq\)。其它分母都是常数或仿射式。程序参数为 \(z,t,q,y\)，结果已乘 \((xy)^2/\sqrt A\)。余下测度是
\[
 \frac12t^2(1-q)\,dt\,dq\,dy,\qquad 1-t<y<1-tq .
\]

[求值器](../src/v20sing_fphi.py) 将 24 种函数展开成有限个常数、对数、两个对数的乘积、\(\operatorname{Li}_2(1-N/D)\)，每项乘一个 \(X\) 的有理函数。\(N,D\) 在 \(X\) 上至多一次。初始三角正矩沿用原表的三条线性恒等式。先以有理数对所有系数长除和部分分式，再作下面的角积分。

## 二、Poisson 平均将角积分保持在权二内

写 \(c=\cos\phi\)，归一化圆周平均用尖括号表示。对任意所需函数 \(f\) 定义
\[
 \mathcal P_s f=\left\langle\frac{1-s^2}{1-2sc+s^2} f(c)\right\rangle,\quad |s|<1 .
\]
设 \(r=(p-\mu)/\rho,\ H=\operatorname{sgn}(r)\sqrt{r^2-1},\ s=1/(r+H)\)。物理区间外的简单极点满足
\[
 \left\langle\frac{f}{X-p}\right\rangle=-\frac{\mathcal P_s f}{\rho H}.
\]
对 \(p\) 作局域 Taylor 展开，\((n-1)\) 次系数就是 \(n\) 阶极点的平均。另一方面，\([s^m]\mathcal P_s f=2\langle f\cos(m\phi)\rangle\) 对 \(m>0\) 成立，常数项是 \(\langle f\rangle\)。展开 \(X^k\) 就得到多项式部分。

正仿射式 \(G(c)\) 记 \(G_\pm=G(\pm1)\)，定义
\[
 L_G(s)=2\log\frac{(1+s)\sqrt{G_+}+(1-s)\sqrt{G_-}}{2},\quad
 a_G=\frac{\sqrt{G_-}-\sqrt{G_+}}{\sqrt{G_-}+\sqrt{G_+}},\quad
 b_G=\frac{a_G-s}{1-sa_G}.
\]
则 \(\mathcal P_s\log G=L_G(s)\)。圆周自同构 \(\xi=(s+\zeta)/(1+s\zeta)\) 将 Poisson 测度变成均匀测度，同时
\(\log G\) 的非常数部分变成 \(\log|1-b_G\zeta|^2-\log|1+s\zeta|^2\)。分别展开正负频率并匹配，得到
\[
 \mathcal P_s(\log G\log U)=L_G L_U+2[
  \operatorname{Li}_2(b_G b_U)-\operatorname{Li}_2(-sb_G)
 -\operatorname{Li}_2(-sb_U)+\operatorname{Li}_2(s^2)].
\]

对于二对数，先令 \(G_\lambda=(1-\lambda)D+\lambda N\)，则
\[
 \mathcal P_s\operatorname{Li}_2(1-N/D)=
 -\int_0^1\frac{d\lambda}{\lambda}(L_{G_\lambda}-L_D).
\]
这是从 \(\lambda=0\) 的零值积分导数。设
\(h_0=\sqrt{D_-/D_+}, h_1=\sqrt{N_-/N_+}, k=(1+s)/(1-s)\)，
\(u^2=(N_--D_-)/(N_+-D_+)\)。
取 \(h=\sqrt{G_{\lambda,-}/G_{\lambda,+}}\)，有
\(d\log\lambda=d\log(h^2-h_0^2)-d\log(h^2-u^2)\)。
物理表里的各质量比满足 \(N-D\) 不变号。于是结果显式为
\[
 \operatorname{Li}_2(1-N_+/D_+)-2\,[J(h_0)+J(-h_0)-J(u)-J(-u)] ,
\]
其中 \(J(h_0)=-\operatorname{Li}_2(1-(h_1+k)/(h_0+k))\)。对 \(b\ne h_0\) 设 \(\ell=\log[(h_1-b)/(h_0-b)]\)，
\[
 J(b)=\frac{\ell^2}{2}+\ell\log\left|\frac{h_0-b}{h_0+k}\right|
 +\Re\operatorname{Li}_2\!\left(-\frac{k+b}{h_1-b}\right)
 -\Re\operatorname{Li}_2\!\left(-\frac{k+b}{h_0-b}\right).
\]
这是 \(\log[(h+k)/(h_0+k)]\,dh/(h-b)\) 的定积分。若 \(N\) 与 \(D\) 成比例，原始二对数直接取常数。这样所有 24 类在求角平均时都没有增加超越权。

## 三、局部 12 和 34 的第二层根式

在第一类坐标中设 \(D_0=(x+y)^2-4v\)，\(h\) 为下一积分变量。若 \(G(X)\) 仿射，记
\(\mathcal N(G)=G(\mu+\rho)G(\mu-\rho)\)。[精确检查](../tests/v20sing_froots.py) 在四元多项式环中验证
\[
  D_0\mathcal N(G)\text{ 为完全平方},\qquad
  G\in\{s_{13},s_{14},s_{23},s_{24},h_{14},h_{23}\}
\]
（这里采用换腿后的编号）。平方根为 \(h\) 的一次式，见 [根式表](../results/v20sing_froots.json)。同表验证只有两个 lsm1 标签包含方位变化的二对数，各自额外的 \(D_0\mathcal N(N-D)\) 在 \(h\) 上至多二次。

说明为什么中途的 \(\rho\) 不增加额外曲线。写 \(G=g_0+g_1\rho c\)，则 \(a_G=-g_1\rho/(g_0+\sqrt{\mathcal N(G)})\)，有理极点对应的 \(s\) 也带一因子 \(\rho\)。对数平均只依赖
\[
 L_G=\log[(g_0+\sqrt{\mathcal N(G)})/2]+2\log(1-a_Gs).
\]
所有乘积式中单独的 \(\rho\) 也成对出现。取多项式矩时点 \(s=0\) 的奇次系数自带 \(\rho\)，与 \(X^m\) 中奇次三角项的 \(\rho\) 相乘。对二对数可从 \(\lambda\) 积分出发，在 \(\sqrt{\mathcal N(G_\lambda)}\) 的二次曲线上由 \(\lambda=0\) 的已知点作直线有理化。端点只用 \(\mathcal N(D),\mathcal N(N)\) 的根，\(\lambda=\infty\) 引入 \(\mathcal N(N-D)\) 的根。另一个对数字母 \(1-a_{G_\lambda}s=0\) 对应 \(G_\lambda(p)=0\)，在 \(\lambda\) 中一次。因而每项在 \(h\) 这层至多再需要一个二次根，不同项无需共同有理化。逐项参数化二次曲线、分部积分和在词首添字母，第二层可写成最高权三 GPL。这里给出的实现只生成第一层和第二层所需的根式证据。

## 四、如何保持物理投影，如何复核

若按单向表分开处理边界，可用可选参数 regulator=L，将所有
\(s_{ij},t_i,h_{ij}\) 的 \([1-(1-d)^L]^2\) 同时相乘。它在全部排列下不变。在每个有限 \(L\) 上仅增加有理分子的次数，前面所有公式不变。先按八排列或等价的六测量求和，再依 [四体重叠面条件](srv3_fan.md) 去掉调节。没有假定每一条未合并标量行本身在边界可积。

    python tests/v20sing_fphi_check.py
    python tests/v20sing_froots.py

[12 个未调节及 6 个有公共调节的条件点](../results/v20sing_fphi.json) 均由原始 MCFM 螺旋度振幅独立检验。两组各取 768 方位。未调节组的最大 \(|\Delta|/(1+|K|)\) 是 \(1.10\times10^{-15}\)，有调节组的最大相对差 \(6.13\times10^{-15}\)。所测的有限部是 F，本页没有将 \(G_P\) 混入。
