# 四体有限干涉的 PP 全角解

这里积完 FFf 中整个四体有限干涉的初级夸克对测量，含虚度趋零的减法。结果是二重 Chebyshev 级数，每项只涉及代数函数、实对数、二对数和有理数。每个固定 \(0<z<1\) 有几何尾界。与[软项和共线项](v20ab_allmass.md)不同，此处的 PP 只有四体的 \(q\bar q\) 对，没有额外胶子。五体的球面余项以及其它探测对仍需另算。

## 1 从 34 项压缩到 8 个函数

沿用[干涉约定](primary_match.md)，取 \(Q^2=1\)，记 \(x=2E_1,\ y=2E_2,\ a=1-y,\ b=1-x,\ S=zxy,\ u=1-x-y+S\)。对未测的次级两体衰变作归一平均，定义 \(h=u\langle\mathcal H\rangle/16\)。所求的极点 \(b_{\rm PP}\) 和有限项 \(h_{\rm PP}\) 满足
\[
 \int_0^1 dx\int_0^{(1-x)/(1-zx)}dy\,
 \frac{(xy)^2}{2}u^{\nu-1}h
 =\frac{b_{\rm PP}}{\nu}+h_{\rm PP}+O(\nu).
\]
\(b_{\rm PP}\) 是 \((2/3)H_0\) 的 PP 分量。v3 的 base 已含局域移位，故拼回时使用 \(h_{\rm PP}\)。同 v2 的 primary_h 表比较时使用 \(h_{\rm PP}-5 b_{\rm PP}/3\)。

[符号程序](../src/v20ab_hsym.py) 从 EERAD3 的 ub12 两种排列出发，保留原 quark form factor 转移。所用矩为
\[
 \langle s_{13}\rangle=(a-u)/2,\quad
 \langle s_{13}^2\rangle=(a-u)^2/3,\quad
 \langle s_{13}s_{23}\rangle=(a-u)(b-u)/3-uS/6
\]
及腿交换。代入三角与两质量盒的标量递推后，
\[
 h=\sum_j c_j(a,b,u)\,f_j,\qquad
 f=(1,\ln a,\ln b,\ln S,\ln u,C,R_a,R_b),
\]
其中 [8 个有理系数](../results/v20ab_hsym.json) 完整保留分子和分母。令
\[
 x=tX,\quad y=tY,\quad Y=\frac{1-X}{1-zX},\quad
 \gamma=zXY,\quad d=1-\gamma,\quad D=1-zX,\quad R=1-\gamma t .
\]
恒有 \(X+Y=1+\gamma\)，故
\[
 S=\gamma t^2,\quad u=(1-t)R,\quad (a+b)^2-4u=t^2d^2,\quad
 |J|=td/D.
\]
物理支上 \(0<t<1\)。三角的两个根变成 \(t,\gamma t\)，直接代入三质量三角实支并反射二对数得到
\[
 C=\frac{2[\operatorname{Li}_2(t)-\operatorname{Li}_2(\gamma t)]+\ln S\ln[(1-t)/R]}{td},
\qquad
 R_j=\operatorname{Li}_2(1-j)-\operatorname{Li}_2(1-u/j)
       +(\ln j-\tfrac12\ln u)\ln S,\quad j=a,b .
\]
这些形式也可对照[零虚度推导](primary_convergence3.md)第 3 节。

交换 \(x,y\) 后两半相等，只保留 \(0<X<q=1/(1+\sqrt{1-z})\)。消去原来的 \(1/2\) 后整体积分为
\[
 \int_0^q dX\int_0^1\frac{dt}{1-t}\,u^\nu\,F,\qquad
 F=\frac{t^5(XY)^2 d}{D R}\,h.
\]

## 2 一次吹起消去重叠面

令 \(A=1-zy,\ B=1-zx,\ e=1-z\)。实际的有理分母满足 \(a-u=tX A,\ b-u=tYB\)。先将三角分母 \(td\) 计入其系数。除去符号和常数，各分母有
\[
 a^\alpha b^\beta t^m(XY)^j A^k B^l d^r
\]
的形式。[精确多项式检查](../src/v20ab_hcompile.py) 将每个整数分子 \(N(a,b,u)\) 换为 \(N(1-y,1-x,1-x-y+zxy)\)，记录各单项式的最低 x 次、最低 y 次及最低总次数。结果为

| 函数 | \(m\) | \(j\) | 最低三次数 |
|---|---:|---:|---|
| 1 | 6 | 2 | 3, 3, 8 |
| \(\ln a,\ln b\) | 4 | 2 | 2, 2, 4 |
| \(\ln S\) | 4 | 0 | 1, 1, 6 |
| \(\ln u\) | 8 | 2 | 2, 2, 8 |
| \(C\) | 5 | 0 | 0, 0, 6 |
| \(R_a,R_b\) | 0 | 0 | 0, 0, 0 |

因此每项可先消去 \(t^m(XY)^j\)，同时保留整个 \((XY)^2\)，且 \(\alpha,\beta\le2\)。[变换后的多项式](../data/v20ab_hpol.json) 按 X、t、z 的次幂存储。潜在的 \(a=0\) 在 \(X=0,t=1\) 相交。取以下三个单位方形，表末列为 \(dX\,|dt|/(1-t)\) 对 \(dp\,dr\) 的比值。

| 区域 | X | t | 比值 |
|---|---|---|---|
| A | \(qp\) | \(r/2\) | \(q/[2(1-t)]\) |
| B | \(qp\) | \(1-pr/2\) | \(q/r\) |
| C | \(qpr\) | \(1-p/2\) | q |

B、C 中分别有
\[
 a=p\,a_*,\qquad
 a_*=\frac r2+\frac{e q t}{D}\quad\text{或}\quad
 a_*=\frac12+\frac{e q r t}{D}.
\]
所以 \(X^2/a^2\) 中的 p 完全约掉。B 中的 \(1/r\) 单极单独作加分布。其余有理因子至此均在闭方形上解析。

写 \(P=\ln p,\ U=\ln r\)。A 中只需从 \(\ln S\) 提出 \(P+2U\)。B、C 对 \(\operatorname{Li}_2(t),\operatorname{Li}_2(y),\operatorname{Li}_2(1-u/b)\) 作二对数反射，B 再反射 \(\operatorname{Li}_2(1-u/a)\)，C 对该项保留原变量。反射中利用 \(1-u/b=YtB/b\) 及 B 的 \(1-u/a=qt A/a_*\)。于是除 \(u^\nu\) 和 B 的 \(1/r\) 外，连同表中 Jacobian 的被积函数 \(G\) 都成为
\[
 G=g_{00}+g_{10}P+g_{20}P^2+g_{01}U+g_{11}PU .
\]
每个 \(g_{ij}\) 都在闭方形的复邻域内解析。B 中 \(U\) 的系数在 \(r=0\) 为零，由[无质量边界的严格恒等式](../src/rv_boundary3.py)可知。也可把此处的 \(\ln u\) 作为独立符号直接代入。注意只在取完合计系数后才用这个消零关系。

## 3 精确对数矩与质量极点

对 B，记 \(G_0(p)=\sum_i g_{i0}(p,0)P^i\)。由于 \(u=prR/2\)，该区贡献
\[
 b_{\rm PP}=\int_0^1G_0\,dp,\qquad
 h^{B}_{\rm PP}=\int_0^1dp\left[\int_0^1\frac{G-G_0}{r}\,dr+
 G_0\ln\frac{p d}{2}\right].
\]
A、C 直接令 \(\nu=0\) 即可。括号中的对数来自 \(u^\nu\) 与 \(1/\nu\) 相乘，不能在改变质量变量时省略。

[求值器](../src/v20ab_hpp.py) 只对解析系数作 Chebyshev 展开。取
\[
 B_k(s)=T_k(1-2s)=\sum_{j=0}^k c_{kj}s^j,\qquad
 c_{kj}=\frac{(-k)_j(k)_j}{(1/2)_j j!}.
\]
对小数值极点，取常数项后逐项积分所需的三组矩全是有理数，
\[
 \begin{split}
 M_{ik}&=\int_0^1B_k(s)\ln^i s\,ds=(-1)^ii!\sum_{j\ge0}\frac{c_{kj}}{(j+1)^{i+1}},\\
 D_{ik}&=\int_0^1\frac{B_k(s)-1}{s}\ln^i s\,ds=(-1)^ii!\sum_{j\ge1}\frac{c_{kj}}{j^{i+1}},\qquad
 E_k=B_k(0)=1 .
 \end{split}
\]
对 B 中含 U 的项也使用 \(D_{ik}\)，从而有限截断不会把端点插值误差除以零。按次数 n 取
\(s_j=[1-\cos((2j+1)\pi/(2n))]/2\)，\(0\le j<n\)。任一矩序列 \(m_k\) 的节点权是
\[
 w_j=\frac1n\left[m_0+2\sum_{k=1}^{n-1}m_k\cos\frac{(2j+1)k\pi}{2n}\right].
\]
两个方向取积即为显式有限和。将次数从 n 换到 \(2n,4n,\ldots\)，相邻有限和相减，便是一个逐项解析求值的收敛级数。任意一阶有限和只使用上述矩和 \(g_{ij}\) 在给定节点的初等函数及二对数值。常数接触项里的 \(\ln(d/2)\) 与相应的 \(g_{i0}\) 一起插值。

靠近背对背端时，可先作有理代换
\[
 p=\xi/d_\xi,\quad r=\eta/d_\eta,\qquad
 d_\xi=k+(1-k)\xi,\quad d_\eta=l+(1-l)\eta,\quad k,l>0.
\]
提出对数时取 \(P=\ln\xi-\ln d_\xi,\ U=\ln\eta-\ln d_\eta\)。B 中的密度变为 \(kl/(d_\xi^2d_\eta)\) 乘 \(d\xi\,d\eta/\eta\)，接触对数换为 \(\ln[p d/(2l)]\)。A、C 的 Jacobian 乘 \(kl/(d_\xi^2d_\eta^2)\)。参数仅影响收敛速度。

## 4 可计算的双变量尾界

[界的程序](../src/v20ab_hbound.py) 在两个 Bernstein 椭圆 \(E_\rho\) 的边界上分别分弧，取
\[
 w(\theta)=\tfrac12-\tfrac14(\rho+\rho^{-1})\cos\theta+
 \tfrac i4(\rho-\rho^{-1})\sin\theta .
\]
每条弧由完整的 Arb 实区间传入正余弦，再用 Acb 复球包住两个弧的笛卡尔积。这里没有用有限个采样值代替整个椭圆。两角同时取共轭可减半。先检查 \(d_\xi,d_\eta,D\)，再检查 \(Y,d,R,A,B,b,a_*\) 和所需的 t 或 \(1-t\) 的实部下界。A 中 \(a_*\) 表示 a。依次对两个变量应用调和函数极小原理，所有分母非零以及每个对数的支选择都延拓到闭双椭圆。若 \(\rho\) 太大或弧太宽无法证实时程序报错。

对每个 \(\operatorname{Li}_2(1-\Delta)\)，通常直接检验 \(\Re\Delta>0\)。由于
\[
 |\operatorname{Li}_2(1-\Delta)|\le
 \frac{|1-\Delta|}{\min(1,\Re\Delta)},
\]
在每个弧块取此比值的最大上界 Q 即可。上述不等式由沿线段积分对数得到。边界估计能延至内部，因为 \(|1-\Delta|-Q\min(1,\Re\Delta)\) 对每个变量分别次调和。若代换后的 B、C 中 \(\Delta=qtA/a_*\) 或 \(R/(2a_*)\) 离开该半平面，则用各因子对数虚部之和验证 \(|\arg\Delta|<0.99\pi\)，分母界替换为 \(0.01\min(1,|\Delta|)\)。这是由线段上 \(|1-w+w\Delta|\ge\cos(0.99\pi/2)\min(1,|\Delta|)\) 得到的。

令 M 界定 \(G\) 以 \(\ln\xi,\ln\eta\) 为形式变量时各系数的绝对值之和，同时覆盖含接触对数的解析系数。程序在变换后的有理多项式上取绝对值，若各基本对数的模与 1 均不超过 L，二对数的模不超过 Q，则每个标量基函数的形式范数不超过 \(8+8Q+100L^2\)。这是把上面的反射关系展开后逐项取界。接触项再乘 \(1+3L\)，有理代换下改乘 \((1+L)^2(1+4L)\) 以覆盖两次对数平移和接触项。

每个双 Chebyshev 系数的对应范数至多 \(4M\rho^{-k-j}\)。离散插值把高次模式混叠为零或次数不更高的正负单一模式。于是只需界定 \(k\ge n\) 或 \(j\ge n\) 的真实矩与混叠矩。普通对数矩有 \(|M_{ik}|\le i!\)，加分布矩用 \(|B_j(s)-1|\le2j^2s\) 得 \(|D_{ij}|\le2j^2 i!\)。置
\[
 r_0=\rho^{-1},\quad V=(1-r_0)^{-1},\quad
 S=\sum_{j\ge0}j^2 r_0^j,\qquad S_n=\sum_{j\ge n}j^2 r_0^j .
\]
则 A、C 的绝对余量各自不超过 \(32M r_0^n V^2\)。B 的极点和常数项均可用
\[
 4M[8(r_0^n V S+V S_n)+32r_0^nV^2]
\]
控制。有限和中的计算误差用 Arb 球另行包住。对每个固定开角，所有剥去端点后的实因子均严格正，故总存在足够接近 1 的 \(\rho>1\) 和足够细的分弧使认证成功。

## 5 独立复核与结果

[九角计算](../src/v20ab_hsuite.py) 的 [输出](../results/v20ab_hpp.json) 给出各角的极点、有限项、带局域移位的结果和尾界。各区内部的 pole 和 fp 只含有限和的舍入球，顶层同名数字另加上了各区尾界。例如 \(z=1/2\)，A、B、C 的截断阶依次为 \(76,124,108\)，
\[
 b_{\rm PP}=-0.5261893981883331306558\ldots,\qquad
 h_{\rm PP}=1.7087870232644218619406\ldots .
\]
第二个数截到所示位的球半径为 \(5.22\times10^{-23}\)。带局域移位为 \(2.58576935357831\ldots\)。与 v2 的原始振幅积分差 \(-9.35\times10^{-7}\)，与此前 L2 的定质量投影后作虚度积分所得有限部差 \(1.03\times10^{-6}\)。

[另一条检查](../tests/v20ab_hpp_check.py) 将未压缩的 34 项和原三质量三角代入 \(y=(1-x)(1-\lambda)/(1-zx)\)，逐 x 用 tilda31 直接作质量减项。对这个积分作双指数换元求积，在 \(z=1/2\) 得 \(1.7087870232647428245\)，差 \(3.21\times10^{-13}\)。另在三个区共选四处，用独立的 MCFM 自旋振幅与 [EERAD3 结果逐点比较](../results/v20ab_hpp_check.json)，包括 \(z=0.99\) 的小虚度点，最大绝对差低于 \(1.4\times10^{-77}\)。这些对照只用于交叉检查，尾界来自第 4 节。整色中的其余项仍沿用各自的误差说明。

复现时将 build/lib 和 src 放入 PYTHONPATH。已有系数表时可直接运行 src/v20ab_hsuite.py 与 tests/v20ab_hpp_check.py。重建系数表依次运行 src/v20ab_hsym.py、src/v20ab_hcompile.py。指定其它开角时可调用 v20ab_hpp.run，按 A、B、C 传入每区的椭圆参数与偶数分弧数，可附带有理代换的两个参数。传入零分弧数只得到给定阶的有限和，结果的 certified 字段会标为 false。
