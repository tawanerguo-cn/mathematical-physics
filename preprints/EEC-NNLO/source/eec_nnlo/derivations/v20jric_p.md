# FAA 的第 1 号线收缩，探测器 12 和 01

目标是 [last(1,j)](../src/v20jpent_last.py) 中 \(j=0,2\) 的两个额外来源。颜色为 FAA，\(b=-\epsilon\)，归一化取裸 \(A_{3,\mathrm{RV}}\)。下文把这两个投影化为具有同一组线性 Feynman 参数的有理积分。探测器 02 有[单独的条件角积分](v20jric_rpole.md)。

## 在 \(2b\) 维横向空间中消去 Gram

设 \(X=x/r,\ Y=y/r,\ S=1+X+Y=1/r\)。沿用[固定 01 角尺度的积分](v20rvjet.md) 第 2 节。令 \(K=k^2,V=(k-e)^2,\ e^2=1,\ A=1+K/Y+V/X\)。内质量为 \(xy A\)，单位内质量的坐标为
\[
 p=1/A,\qquad q=K/(Y A),\qquad f=V/(X A).
\]
于是
\[
 G=(fx-pr-qy)^2-4prqy=-4 r^2 k_\perp^2/A^2.
\]
\(k_\perp\) 为垂直于 e 的分量。所有输入行恰有一个 \(G^{-1}\)。将 \(k_\perp\) 的径向幂降低两次，连同角球面积得
\[
 \int\frac{d^{2+2b}k}{\pi^{1+b}}\,G^{-1} F(K,V)
 =-\frac{1}{(4b-2)r^2}\int\frac{d^{2b}k}{\pi^b}\,A^2 F(K,V).
\]
取 \(\delta=[j=0],\ \sigma=3\delta-2\)。测量权是 \(yr V^{-3b}\) 或 \(xy\)。测量分部产生的核简化为
\[
 \frac{H_{\sigma}(p/(1-f))}{1-f}
 =\sigma b\,A\int_0^1\frac{(1-c)^{\sigma b-1}}{c+K/Y}\,dc .
\]
这些恒等式按维数与幂次的亚纯延拓理解。这里先由 Euler 表示得到 \(t^{\sigma b-1}/(1+K/Y-t)\)，再设 \(c=1-t\)。初版在换元时误把分子的 \(1-c\) 写成 c，给探测器 12 带来一个假的 \(1/(168b^5)\) 项。现已修正，并将三个正的 \(K/Y\) 值、两种 \(\sigma\) 的六次直接积分加入[检查](../results/v20jric_p_check.json)，与原超几何函数的最大归一差小于 \(4.3\times10^{-74}\)。

## Feynman 参数与终止的 Gauss 级数

所有行的圈分子都是 \(\alpha_0\)。写 \(d=\alpha_0/\alpha_3,\ a=\alpha_2/\alpha_3\)，将 \(\sum\alpha=1\) 的积分拉回正象限。圈部分变为
\[
 \Gamma(2-b)\frac{d^{b-1}(1+a+d)^{1-2b}}{d+ra}\ (1+ap)^{b-2}\,dd\,da.
\]
若原行整数幂为 \(p^n f^m x^i y^z r^w(1-x)^v/(1-y)\)，则由整体质量 \((xyA)^{-2+b}\)、逆 Gram、测量核与圈幂合成的 A 净幂是 \(J=3-n-m\)。这对所有行都是非负整数。先用
\[
 A^J=\sum_{k=0}^J\binom{J}{k}(-a)^{J-k}(A+a)^k
\]
吸收分子，再把 \((A+a)^{b-2+k},(c+K/Y)^{-1},(V/X)^{-\gamma}\) 合并，其中 \(\gamma=3\delta b-m\)，引入两个非负参数 \(h,\ell\)。合并后的二次型为
\[
 C+H K/Y+(1+\ell)V/X,\qquad H=1+h,\quad C=1+a+hc .
\]
写 \(U=HX+Y,\ D=CU+H,\ L=CY+H\)。对 k 向量的高斯积分只依赖 \(U+Y\ell,D+L\ell\)。去除 \(X^bY^b\) 后，余下的 \(\ell\) 积分是
\[
 \frac{\Gamma(B)}{\Gamma(\gamma)}
 \int_0^\infty \ell^{\gamma-1}(U+Y\ell)^{B-b}(D+L\ell)^{-B}\,d\ell,
 \qquad B=3-2b-k+\gamma.
\]

取 \(\ell=(D/L)t/(1-t)\) 后，积分等于
\[
 \Gamma(B) D^{\gamma-B}L^{-\gamma}U^{B-b}
 \frac{\Gamma(b-\gamma)}{\Gamma(b)}
 {}_2F_1\left(b-B,\gamma;b;\frac{XH^2}{U L}\right).
\]
探测器 12 有 \(B-b=3-m-k\) 为非负整数，直接展开 \((U+Y\ell)^{B-b}\)。探测器 01 有 \(\gamma=-m\)，按 \(\ell^{\gamma-1}/\Gamma(\gamma)\) 的端点导数延拓。两者给出同一个有限和，上限分别为 \(N_k=3-m-k,m\)。
\[
 \sum_{s=0}^{N_k}\binom{B-b}{s}Y^s(\gamma)_s\,
 \Gamma(3-2b-k-s) U^{B-b-s}D^{-3+2b+k+s}L^{-\gamma-s}.
\]
原行系数为 \(v_0(b)\) 时，外部公共因子为
\[
 -\frac{\Gamma(1+b)\,\mathrm{norm}(b)\,\sigma b\,v_0(b)}{4b-2}
 \frac{X^{i-\delta+(4-3\delta)b}Y^{z+4b}(1+Y)^v}
 {S^{i+z+w+v+8b}(1+X)}\,
 \frac{d^{b-1}(1+a+d)^{1-2b}(1-c)^{\sigma b-1}}{dS+a}.
\]
每一 k 另乘 \(\binom Jk (-a)^{J-k}\Gamma(2-b)/\Gamma(2-b-k)\) 和上述有限和。norm 含 \(1/\Gamma(1+b)^2\)，因采用横向积分而恢复一个 \(\Gamma(1+b)\)。变量 \(X,Y,a,d,h\) 取正半轴，\(0<c<1\)。

[六参数程序](../src/v20jric_p.py) 对 12、01 两个输入各读取 84 个单项。展开 \((1+Y)^v\) 后分别有 380 和 271 行。[独立检查](../results/v20jric_p_check.json) 在两个有理内点和三个 b 值上比较原 Gauss 表达和终止展开。12 次比较的归一差均小于 \(6\times10^{-74}\)。这一步针对参数化后的解析积分，并未通过拟合生成系数。

## 12 测量的 d 轴与其余边界

改用 \(u=d/(1+a+d)\) 和 \(B_d=(1+a)S/a\)。记 \(g=\tfrac12{}_2F_1(1,b;1+2b;1-B_d)\)，则
\[
 \int_0^\infty\frac{d^{b-1}(1+a+d)^{1-2b}}{dS+a}\,dd
 =\frac{(1+a)^{-b}}{S}\mathrm {B}(b,b)\,[1+(B_d-1)g],
\qquad
 dg=b[(g-1)d\log B_d+(1-2g)d\log(B_d-1)] .
\]
[实际权重](../src/v20jric_d.py) 把 \(B_d-1=[1+(1+a)(X+Y)]/a\) 分出，得到 760 行。首个切向初值中 \(g\) 的非整数支为 \(\Gamma(1+2b)\Gamma(1-b)B_d^{-b}/[2\Gamma(1+b)]\)。在上述六个参数点上，改写后的 d 轴结果与原 \({}_2F_1(1,b;2b;1-B_d)\) 相比最大归一差小于 \(4.8\times10^{-73}\)。

接着按 \(X,Y,h,c,a\) 的次序投影。[初值程序](../src/v20jric_seed.py) 逐轴保留有非零留数的行与外部权中的实际极点。\(X=-1\) 虽然没有扭曲留数，仍必须对两行都保留这个根。列的维数依次是 \(2,7,14,32,65\)。按 \(a\ll c\ll h\ll Y\) 及反次序处理小量时，前三轴的切向系数逐项相等。第一轴的非零根全部趋于 \(-1\)，也可独立求得
\[
 b\mathrm{B}(1+b,5b),\qquad
 \frac{\Gamma(1+2b)\Gamma(1-b)}{2\Gamma(1+b)}\,b\mathrm{B}(1+b,6b).
\]
当 \(h\to0\) 时初值落在该处留数的核中，\(h\to\infty\) 留数可逆。因此 h 轴的积分总导数保留负的左端初值。c 轴的根为
\(0,a,1+a,-1-1/a,-a-a^2,1\)，需同时处理 \(c=a\xi\) 的 \(0,\pm1\) 三根、中央的 \(0,1\) 和 \(1-c=a\xi\) 的 \(0,-1\) 两根。最后一段逆向积分。c 的右端留数可逆，左端只留零特征空间的常数，逐阶检查总导数关系。

## 探测器 12 的结果与核验

[消元程序](../src/v20jric_restore.py) 在 X、Y 两轴暂把 \(1+a,1+h,1+a+hc\) 当作独立多项式变量，进入 h 轴前还原。四次消元分别留下 98015、17536、6048、917 行。纠正 c 的权重后，X、Y、h 三次消元的有理结果整体乘 \(c/(1-c)\)，因为这三次分部积分均不对 c 求导。它们的条件初值也不变，因为新旧因子在各自切向规范的首项都为 1。[缓存转换](../src/v20jric_recache.py) 只复用了这三轴，随后按新矩阵重新求 c 和 a。[逐轴核验](../src/v20jric_verify.py) 在外部各轴取独立有理数，按当前轴每个根直接作 Laurent 展开和分部积分，比较了新表的全部 \(8(7+14+32+65)=944\) 个分量，均严格相同。这个检验只在一组外部参数点上进行。

末轴用 \(t=a/(1+a)\)，取 \(0,1,\tfrac12,-1\) 四个字母。额外根 \(a^2+a+1\) 的留数作用于实际所需的每个内层向量都为零。收缩时有理表的 b 移位至少为 1，因而只需权六。程序逐项检查 \(1/2\) 与 \(-1\) 没有在同一内层字中同时出现，末端收缩后无混合字。[端点检查](../src/v20jric_finaledge.py) 将 a 的有理权按根展开，逐个取两端零特征空间中 \(da/a\) 的系数，高阶极点同时取相应的 Taylor 项。四轴积分后[两端八阶均为零](../results/v20jric_finaledge.json)。这只检验了指定积分次序下的末轴，不能任意给辅助 Feynman 参数加幂后交换极限。

记 \(G_{01111M}\) 为从 0 到 1 依次按 \(dt/(t-i)\) 的迭代积分，M 代表 \(-1\)。[最终表](../results/v20jric_last_det0.json) 的前几项为
\[
 A^{12}_{3,\mathrm{RV},i1}=-\frac{1}{2b^4}
 +\frac1{b^3}\left(\frac{29807}{2880}-\frac{\pi^2}4\right)
 +\frac1{b^2}\left(-\frac{1525409}{14400}+\frac{103\pi^2}{48}+\frac{61\zeta(3)}2\right)+O(b^{-1}).
\]
权六只余 \(404G_{01111M}\) 一个未化为通常常数的项。[数值表](../results/v20jric_last_det0_numeric.json) 将实区间一分为二，分别用 245 与 295 项展开对照，给出 \([b^1]A^{12}_{3,\mathrm{RV},i1}\simeq1044.30882788543147506984\)。该表只含 FAA 额外来源在 12 测量上的第 1 号线收缩。

复算时依次运行下列程序。直接运行 finish 可从头生成所需中间表，已有新格式的表时会自动读取。

~~~text
python src/v20jric_p.py
python src/v20jric_pcheck.py
python src/v20jric_finish.py
python src/v20jric_verify.py
python src/v20jric_finaledge.py
python src/v20jric_numeric.py
python tests/v20jric_last_test.py
~~~
