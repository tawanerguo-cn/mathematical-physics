# 两个相交三体分母的开角系数

这里计算 [四粒子共线展开](v20rfour.md) 中 \(I=(7,13)\) 的全部原生项，即 \(Q_{012}Q_{023}\) 在分母、无 \(Q_{0123}\) 分母的项。保留 \(b=-\epsilon\)，按 \(K\) 计，换成谱要除以 16。\(N=1\) 的 [原生表](../results/v20rfnative_1_native.json) 覆盖 8 种 \(J\)，共 79,923 行。表内每色的 b 已含接触项。来自 \(I=(7,13,15^k),\,k>0\) 的降阶项分别记录在 [direct](../results/v20rfnative_1_direct.json)、[S](../results/v20rfnative_1_S.json)、[J](../results/v20rfnative_1_J.json)，三表均已除各自的公共分母，属于原来的含 15 分组。

原生项的 \(b^{-5}\) 全为零，各色其余系数近似如下。

|颜色|行数|\(b^{-4}\)|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|14,792|0|0.829001|−13.3664|115.594|−726.289|
|FFA|24,117|0|1.39110|−11.2213|20.5559|250.800|
|FAA|35,462|89/120|−9.70040|66.8601|−330.442|1388.45|
|FFf|374|0|0|−0.788598|12.4565|−110.654|
|FAf|4,378|0|1.04636|−18.0200|185.888|−1512.18|
|S|800|0|0|0.00242833|−0.0252058|0.112040|

其中 FAA 的四重极包含接触项 \(31/240\)。颜色 S 与下文 S 降阶是两种不同的标签。

## 任意阶角矩

固定 \(N\)，[系数提取](v20rfour.md) 给出有限个整数次角分子，负次角边只会减少。沿用 [首阶角核](v20jetmix.md) 的 \(t,Y,R,S\) 和
\(D=u^2,E=(u-e)^2,L=w^2,M=(w-\hat u)^2\)。记 \(h=1+b\)，
\(d=(a,l,c,m,k)\) 依次为 02、03、12、13、23 的幂。令
\[
 F=1+DL-\tfrac12(1+D-E)(1+L-M),\quad
 H=\tfrac14[4D-(1+D-E)^2][4L-(1+L-M)^2].
\]
绕 \(\hat u\) 的横向空间维数为 \(2h-1\)。所以 \(D_{13}^m\) 的平均为
\[
 \sum_{j=0}^{\lfloor m/2\rfloor}
 \binom m{2j} F^{m-2j} H^j
 \frac{(1/2)_j}{(h-1/2)_j}.
\]
每个单项式 \(D^iE^jL^rM^s\) 送往第一腿的 \((\nu,c+j)=(-a-l-k-i,c+j)\) 和第二腿的 \((l+r,k+s)\)。第二腿若有 \(M^{-1}\)，用 \(L=-YM/t-Y/S\) 降阶，余项只含以一个点为中心的无尺度幂积分。若有 \(L^{-1}\)，交换 \(t,Y\) 及 \(L,M\) 即可。二者幂均非负时，平移 \(w=Y\hat u+\xi\)，令 \(\mu=tY(1+S)/S\)。同样丢掉无尺度项后 \(\xi^2=-\mu\)，且
\(\langle(\hat u\cdot\xi)^{2j}\rangle=(-\mu)^j(1/2)_j/(h)_j\)。
第二腿因此仍只有原来的 \(P_S,G_{t,S},G_{Y,S}\) 三类解。

第一腿写 \(p=R/Y,\ q=R/t,\ C=(p+q)/(1+q),\ z=q^2/[(p+q)(1+q)]\)。
\(A_\nu=\langle D^{b-\nu}/(D+p+qE)\rangle\) 的高斯函数具有参数 \((\nu-2b,1-\nu+2b;1+b)\)。用关联 Legendre 函数的三项递推得
\[
 (\nu-b)A_{\nu+1}
 =(1+4b-2\nu)\frac{1-2z}{C} A_\nu
 -(\nu-1-3b)C^{-2} A_{\nu-1}.
\]
从 \(A_0,A_1\) 向两侧递推时，所有除数在 \(b=0\) 均非零。若有 \(E^{-1}\)，再用 \(Z_\nu=\langle D^{b-\nu}/E\rangle,\ K_\nu=\langle D^{b-\nu}/[E(D+p+qE)]\rangle\) 及
\[
 \frac{Z_{\nu+1}}{Z_\nu}=\frac{\nu-3b}{\nu-b},\qquad
 pK_\nu=Z_\nu-K_{\nu-1}-qA_\nu.
\]
第一式来自无质量两点积分，\(\nu=0\) 时直接取 \(Z_0=Z_1/3\)。正次 \(E\) 则以 \(-(D+p)/q\) 代换。

[任意阶角矩程序](../src/v20rfnative.py) 因此只改变有理系数。计入 \(\delta=4+|J|-\sum X_i-5\)，能量中 \(1+R+S\) 的幂变为 \(-5+\delta-8b\)。两方向的三层对数系统、边界、归一化与 [首阶](v20jetmix.md) 相同。每层提出 \(1/b\)，两次角积分再提出 \(1/b^2\)，所以到 \(b^5\) 的正规级数足以确定有限项。程序多留一阶用于回归。每个颜色和每组 \(J\) 都检查中点表观极点，右端 \(t=1\) 的调节导数权也逐组保留。

## 零斜率面的穷尽

[法扇审计](../results/v20rfnative_fan.json) 用 \(x_0=1\)，将 \(Q_{0123}\) 的 Schwinger 参数定为 1，保留 \(Q_{012},Q_{023}\) 和全部负角边的参数，外能量因子同时包括 \(S_7,S_{13}\)。所有 j 层的 61,373 条原始行只有 10 种负角边支撑，对取子集封闭。正次角矩相当于对高斯核求导，不改变 \(b\) 的斜率。外能量因子的整数重数也不改变它。共同法扇共 217 条射线，其中 47 条在 \(b\) 上的斜率为零。

除去能量不动的两类方向，只剩一类共同伸缩。第一类是单个 Schwinger 参数趋零。其幂为正，整体质量保证两个高斯行列式在该面非零。第二类是这些参数一起趋于无穷，即总质量参数趋于零，给出 \(1/\Gamma(\rho)\) 所配的普通角积分。其余方向只出现在负角边含 23 时，按 \(x_1,x_2,x_3,\alpha_7,\alpha_{13}\) 及负角边参数排列，赋值均为 \((0,1,0,-1,0,-1,\ldots,-1)\)。这正是下述联合面。

## 任意阶共同伸缩的接触项

取 \(x_0=1,x_1=R,x_2=r,x_3=S\)，\(p_2=v/\lambda,\ p_3=w/\lambda,\ r=\lambda^2\)，并记
\[
 V=v^2,\ U=w^2,\ Z=(w-v)^2,\quad A=R+(1+R)V,\quad T=1+R+S .
\]
与[首阶联合面](v20endFAres.md)一样，只有 \(k=-1\) 时可能留下非零项。约掉 \(Z\) 后的 \(w\) 积分没有尺度。在
\(s=\sum d-X_2-1\ge0\) 时需取 \([\lambda^{2s}]\)。原生表中 \(N=1\) 有 1,410 行需要 \(s=1\)。由 \(Q^{-\rho}\) 的领先幂提出 \(r^\rho[(1+R)SU]^{-\rho}\)，其余因子在 \(\rho=0\) 的 Taylor 核为
\[
\begin{split}
 &V^a U^l(V-2\lambda v\!\cdot e+\lambda^2)^c
 (U-2\lambda w\!\cdot e+\lambda^2)^m
 (A-2\lambda Rv\!\cdot e+\lambda^2 R)^{-1}
 (U+\lambda^2 V/S)^{-1}\\
 &\quad\times
 (1+R+\lambda^2)^{-n_7}(1+S+\lambda^2)^{-n_{13}}
 (T+\lambda^2)^{-5+\delta-8b}.
\end{split}
\]
这里 \(n_i\) 为 \(J\) 中的重数。因 \(2v\cdot w=V+U\pmod Z\)，\(i+j=2a'\) 时
\[
 \langle(v\cdot e)^i(w\cdot e)^j\rangle
 =\frac{(1/2)_{a'}}{(h)_{a'}\binom{2a'}i}
 [z^i]\big[(1+z)(zV+U)\big]^{a'}\pmod Z.
\]

展开所得 \(V^i U^j/A^p\) 的每项满足 \(j\ge l+m-1-s=X_2-a-c+1\)。[原始行审计](../src/v20rfnative_audit.py) 在所有 j 层核对该下界非负，而乘上 \(B_i,Q,Q_L\) 中的单项式不会降低它。因而 \(w\) 泡积分中的 \(1/\Gamma(\rho-j)\) 有一阶零点。它抵消 \(dr/r\) 给出的 \(1/\rho\)，其它解析因子均可取 \(\rho=0\)。含 \(Q^{-\rho}\) 的次领先 Taylor 系数也有相同的下界，且本身正比于 \(\rho\)，因此无贡献。

记 \(n=i+j\)。[接触程序](../src/v20rfnative_contact.py) 将 \(V^i U^j/A^p\) 换为
\[
 \frac{j!}{(1+2b)_j}
 (-1)^n\frac{(-2b-n)_{p-1}}{(p-1)!}
 R^{n+1-p}(1+R)^{-1-n}.
\]
这是[首阶两个泡积分](v20endFAres.md)的整数平移。剩余因子为
\[
 \frac{4e^{-3\gamma_E b}\Gamma(1-b)\Gamma(1-2b)}{(1+b)b^3}
 R^{X_1+2+4b}S^{X_3+2b}(1+R)^{-2b}dR\,dS .
\]
对每色分别按 \(R,S\) 和 \(S,R\) 顺序积分，要求两式严格相等。

## S 后代的真极点

S 降阶后有一支突破上述原生下界。它有 \(s=0,\,j=-1,\,X_3=-1,\,\delta=-1,\,J=\varnothing\)。令 \(n=a+c-1\)，\(a_0=X_1+3+n\)。此支在 \(\rho\) 的极点来自
\[
\begin{split}
 \frac{1}{\rho}
 &\frac{\Gamma(1+\rho-b)\Gamma(b-\rho)\Gamma(b)}
 {\Gamma(1+\rho)\Gamma(2b-\rho)}
 \frac{\Gamma(1+2b+n-\rho)\Gamma(-2b-n+\rho)}{\Gamma(1+b)}
 \\
 &\times {\rm B}(2b-\rho,6+6b-\rho)
 {\rm B}(a_0+4b-\rho,7+n-a_0+4b).
\end{split}
\]
这里省略了与 \(\rho\) 无关的共同角规范和单项式权。第一行是两角积分，第二行先后积 \(S/(1+R)\) 和 \(R\)。[实算程序](../src/v20rfnative_res.py) 对 \(\rho\) 取一阶导数，包括输入的 \(\rho\) 次项和公共分母的导数，得到从 \(r^\rho\) 到 \(Q^{-\rho}\) 的有限差。由于传输用 \(2(1-t)\) 作右端坐标，还需对留数减去 \(\log 2\) 倍的贡献才能得到 \((1-t)^\rho\) 的常数项。这个调整对原生表为零。

[全图传输](../src/v20rfnative_exact.py) 独立比较本支的右端投影和两泡留数。除以公共分母后，与 [另一支 \(I=(7,15)\)](../results/v20rfseven_residue.json) 的留数逐色相消。[独立数值检查](../tests/v20rfnative_rescheck.py) 直接计算两个角泡与两个 Beta 函数的乘积，采用 \(\rho=\pm10^{-20}\) 对称差分，并在 \(|b|=0.02\) 上取 36 点 Cauchy 矩。四个颜色、两类系数、每类从 \(b^{-5}\) 到 \(b^0\) 共 48 个值，最大缩放差为 \(2.21\times10^{-39}\)。

## 核对与复现

[角积分复算](../src/v20rfnative_angles.py) 对第二腿先合并 Feynman 参数、平移 \(w\)，再对完整 \(D_{13}^m\) 作 \(2h\) 维张量平均。第一腿的高斯函数直接求值，\(K_\nu\) 用 \(-\int_q^\infty \partial_p A_\nu(p,g)\,dg\) 计算。原生的 120 种角幂在三个参数点各取 16、40 阶 Gauss–Jacobi 求积，[最大缩放差](../results/v20rfnative_angles.json) 小于 \(1.70\times10^{-12}\)。缩放差为绝对差除以 \(1+|\mathrm{ref}|\)，仅核对角积分。加入 direct、S、J 后代的 28,032、22,493、24,258 条 \(\rho^0\) 行后，[全部 146 种角幂的检查](../results/v20rfnative_angles_full.json) 满足同一误差界。

[回归测试](../tests/v20rfnative_test.py) 以 \(N=0\) 的 41 种角幂和已有接触项为基准，另对 \(N=1\) 的一阶伸缩逐项比较显式 Taylor 公式。原生表共有 47,404 个角积分后的有理项，三层分部积分后剩 6,661 个对数核系数。对含两个外部 \(S_{13}\) 分母的两组，普通角积分部分在这个阶段为零，行数仍计入原生项。

在 eec_nnlo 目录，将 build/lib 和 src 加入 PYTHONPATH，再运行下列命令。输入表由 [角幂程序](../src/v20rfour.py) 及 [含 15 的降阶](../src/v20rfamix_red.py) 产生。通常逐组复用已保存的对数核系数，重建这些系数时给 exact 命令追加 --again。

~~~text
python src/v20rfnative_audit.py
python src/v20rfnative_angles.py
python src/v20rfnative_angles.py --extended
python src/v20rfnative_exact.py 1 native
python src/v20rfnative_exact.py 1 S J direct
python tests/v20rfnative_test.py
python tests/v20rfnative_rescheck.py
~~~
