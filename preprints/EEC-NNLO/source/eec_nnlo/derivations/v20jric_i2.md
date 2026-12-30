# 第 2 号线收缩的 02 测量核验

[计算程序](../src/v20jric_i2r.py) 处理 [FAA 的额外来源](../src/v20jpent_last.py) 和 [FFF 减两倍 FAA 的额外来源](../src/v20jpent_rpole.py)，各取第 2 号线收缩及探测器 02。它先消去参数分子，再进行横向积分。[正式汇总](../src/v20jpent_sumlast.py) 的同一项已经用[未约分的程序](../src/v20jpent_xr.py)计算，此处结果仅作交叉检查。

## 圈参数

沿用[第 1 号线收缩的横向坐标](v20jric_p.md)，交换 0、2 两腿。写
\[
 X=r/x,\quad Y=y/x,\quad S=1+X+Y,\quad
 K=k^2,\quad V=(k-e)^2,\quad A=1+K/Y+V/X.
\]
原标号的 \(f,q,p\) 分别等于 \(1/A,K/(YA),V/(XA)\)。圈的三条内腿为 \(0,1,3\)，取 \(a=\alpha_1/\alpha_0,\ d=\alpha_3/\alpha_0\)。归一前的二次型与硬边为
\[
 {\cal F}=\alpha_3(\alpha_0+f\alpha_1),\qquad
 \Lambda=\alpha_0+(1-x)\alpha_1 .
\]
逐项配对 \(\alpha_0,\alpha_1\) 的有理系数，程序验证后者恰多一个 f。于是圈积分的分子可先与 \({\cal F}\) 约掉一个因子。令 \(D_0=1+(1+a)(X+Y)\)，则 \(\alpha_0\) 分支相对照的两项之和给出
\[
 \Gamma(2-b)\frac{S}{D_0}
 (1+af)^{b-1}\int_0^\infty d^{b-2}(1+a+d)^{1-2b}\,dd
 =\Gamma(2-b)\frac{S}{D_0}
 (1+af)^{b-1}(1+a)^{-b}\mathrm B(b-1,b).
\]
原行含 \(f^n q^l p^m\) 时，A 的整数净幂为 \(J=1-n-l-m\ge0\)。展开 \(A^J=\sum_j\binom Jj(-a)^{J-j}(A+a)^j\)，每项的圈因子为 \(\Gamma(2-b)/\Gamma(1-j-b)\)。

## 先取分子矩

用 \(\ell,\mu\) 依次合并 \( (K/Y)^{l-3b},(V/X)^m\)。记
\[
 U=X(1+\ell)+Y(1+\mu),\quad
 D=(1+a)U+(1+\ell)(1+\mu),\quad n_0=1-j-m-l .
\]
高斯积分给出 \(\Gamma(n_0+b)U^{n_0}D^{-n_0-b}\)。先按 \((-1)^m m![\mu^m]\) 取分子矩，令 \(i\) 为取自 \(U^{n_0}\) 的次数，\(t\) 为取自 \(\{1+(1+a)Y+\ell\}^{m-i}\) 的 \(\ell\) 次数，\(z\) 为取自 \(U|_{\mu=0}^{n_0-i}\) 的 \(\ell\) 次数。设 \(w=1-j-i-t-z,\ L_x=1+(1+a)X,\ L_y=1+(1+a)Y\)。余下的 \(\ell\) 积分是单个 Beta，给
\[
 (-1)^i\binom{n_0}{i}\frac{m!}{(m-i)!}
 \binom{m-i}t\binom{n_0-i}z
 (3b-l)_{t+z}\Gamma(w-2b)\,
 X^zY^i(X+Y)^{n_0-i-z}
 D_0^{-w+2b}L_x^{l-t-z-3b}L_y^{m-i-t}.
\]
未约分路线保留两种参数分支，先积 \(\ell\)，后取 \(\mu\) 系数。两者均用同一组一阶对数微分方程和端点传输。

## 核对与使用范围

记 \(H(s)={}_2F_1(1,4b;1+4b;s)\)。r、v、z 三个分支分别乘 \(H(s)-1\)，其变量为 \(X/S,\ X/(X+Y),\ -X\)。在 \(X\ll Y\ll a\ll1\) 的初值里三者都为零。用 \(X,Y,a\) 的顺序计算，给 Y 的零根保留全部行，分离实际端点投影。

|来源|单位项|r|v|z|
|---|---|---|---|---|
|FAA|[0](../results/v20jric_i20.json) 加 [z0](../results/v20jric_i2z0.json)|[r](../results/v20jric_i2r.json)|[v](../results/v20jric_i2v.json)|[z](../results/v20jric_i2z.json)|
|FFF 减两倍 FAA|[p0](../results/v20jric_i2p0.json)|[pr](../results/v20jric_i2pr.json)|无|无|

[回归检查](../tests/v20jric_last_test.py) 将这六组分别与未约分的 \(X,Y,a\) 和 \(Y,X,a\) 结果比较，\(b^{-6}\) 至 \(b^1\) 共 96 个系数均精确相等。早期条件角路线的 r 分支存在差异，首个差出现在 \(b^{-2}\)，FAA 和 FFF 减两倍 FAA 分别须加 \(1/2,9/4\)。表中的新值已经包含这两项。系统没有证明旧路线错误的唯一原因，旧 r 结果不再参与汇总。

复算请运行

~~~text
python src/v20jric_i2r.py 0 z0 r v z p0 pr
python src/v20jpent_xr.py all
python tests/v20jric_last_test.py
~~~
