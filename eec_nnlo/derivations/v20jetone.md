# \(K_{3q;4}\) 中一个三腿质量的四类分母

取 \(h=1+b,\ b=-\epsilon\)。[结果表](../results/v20jetone_answer.json) 覆盖 [v20jet4 的原始分组](../src/v20jet4.py) 中全部 \(I=(7),(7,7),(13),(13,13)\)。每列从 \(-5\) 到 \(+1\) 次。epsilon 和 b 两套符号均已给出。五列依次为 FFF、FFA、FAA、FFf、FAf，已含总因子 \(8e^{-3\gamma_E b}/[h\Gamma(h)^3]\) 和两个方向积分各自的 \(\Gamma(h)/\pi^h\)。这是四类分母的小计，其它 I 尚须另加。

|I|输入行|其余角积分有尺度的行|
|---|---:|---:|
|7|3319|0|
|7、7|260|0|
|13|3312|1813|
|13、13|260|0|

四类合计的 \(\epsilon^{-5}\) 恒零，\(\epsilon^{-4}\) 仅 FAA 为 \(5/2\)。下表取六位小数，逐项精确式在结果文件的 epsilon 字段。

|色| \(\epsilon^{-3}\) | \(\epsilon^{-2}\) | \(\epsilon^{-1}\) | \(\epsilon^0\) | \(\epsilon^1\) |
|---|---:|---:|---:|---:|---:|
|FFF|0.956835|11.650307|58.621386|55.655401|−1413.212376|
|FFA|−6.717626|−101.094466|−769.206827|−3913.754328|−14827.733060|
|FAA|41.890438|373.920422|2414.666765|13090.950623|66121.697836|
|FFf|0|6.666667|97.555556|748.453135|4025.883633|
|FAf|−0.444444|−10.703704|−117.412969|−845.743754|−4719.125847|

## 两个横向方向

固定探测器在 0 和单位向量 e。若 \(I=(7)\) 或 \((7,7)\)，v 不进三腿质量。逐项检查 v 至多只有一个二次距离分母，平移后各张量积皆无尺度。若 I 只含 13，三腿质量包含 0 和两个旁观方向。若 e 只出现在分子，则同时缩放两个旁观方向，各项也无尺度。这包括全部 \((13,13)\)。余下恰有一个距离到 e 的分母且幂为 1。[筛选程序](../src/v20jetone.py) 列出 12 个非空编号 84、85、87、88、89、90、91、92、93、94、99、100。共 32 个组与颜色的组合。

用 u 表示有该分母的旁观方向。令 \(U=|u|^2,\ \hat u=u/\sqrt U,\ v=\sqrt U\, V,\ D=V^2,\ E=|V-\hat u|^2\)。将腿 0、u、v 的动量分数分别写成 \(sx,sy,sr\)，另一探测器的分数为 \(1-s\)，\(x+y+r=1\)。于是
\[
 s_{0uv}=s^2 U F,\qquad
 F=xy+xrD+yrE=\lambda[(V-p\hat u)^2+\mu],
\]
\[
 \lambda=r(1-r),\quad p=\frac{y}{1-r},\quad
 \mu=\frac{xy}{r(1-r)^2},\quad C=p^2+\mu=\frac{y(1-y)}{r(1-r)}.
\]
分子中的 \(|v-e|^2\) 至多出现一次。先对 v 绕 u 旋转，再用 \(2u\cdot e=1+U-|u-e|^2\)。最后一项会消去唯一对外分母，积分为零。故在积分内可换成
\[
 |v-e|^2\longmapsto \frac{1-D+E}{2}+U\,\frac{D+E-1}{2}.
\]
余下的 u 积分仅有 \(l=1,2\) 两种
\[
 L_l=\frac{\Gamma(h)}{\pi^h}\int\frac{U^{b-l}}{|u-e|^2}d^{2h}u
 =\frac{\Gamma(h)\Gamma(l-2b)\Gamma(1+2b-l)\Gamma(b)}
 {\Gamma(l-b)\Gamma(1+3b-l)},\qquad
 \frac{L_2}{L_1}=\frac{1-3b}{1-b}.
\]

V 积分复用 [三粒子角约化](../src/v20kq.py)。用 \(xy=F-xrD-yrE\) 分解双负幂，用 \(yrE=F-xy-xrD\) 降去 E 的正幂。必要时同步交换 x、y 和外部质量因子。对分母 \(D^mF\) 的独立表达式为
\[
 \frac{\Gamma(1+m-h)\Gamma(h-m)}{\lambda}
 C^{h-m-1}{}_2F_1(1+m-h,h-m;h;p^2/C),\qquad m=0,1,2 .
\]
它由单个 Feynman 参数积分得到。三函数基可取为
\[
 B=(xyr)^{2b},\qquad P=B\mu^b,\qquad
 G=BC^b\,{}_2F_1(1-b,b;1+b;p^2/C).
\]
共同角因子为 \(\Gamma(b)\Gamma(1-b)\)，B 另乘 \(2\Gamma(1+b)^2/\Gamma(1+2b)\)。整数移位的有理系数按三粒子程序统一乘 h，最终归一中再除回。

## 动量分数与边界

在非空行中，外分母可以含 \(s,\ s(1-y)\) 及至多两个 \(1-st\)，其中 t 来自 \(1-y,r,x\)。两因子时先部分分式，差值为 x 或 r。设现有 \(k\) 个 \(1-st\)，探测器 1 的表中幂为 \(X_1\)，则 s 的 Beta 参数为
\[
 6b+2+k-X_1,\qquad 2b+3+X_1 .
\]
这是由三分数 Jacobian \(s^2\)、三腿质量 \(s^2UF\)、探测器权和表中的齐次次数直接相加所得。提出 \(\mathrm B(6b,1+2b)\)，对 s 的多项式除以 \(1-st\)，剩余只用
\[
 H(t)={}_2F_1(1,6b;1+8b;t),\quad
 t(1-t)H'=b\{8+(-8+6t)H\}.
\]
例如 \(s^n/(1-st)\) 的归一积分就是 \(t^{-n}[H-\sum_{j<n}t^j (6b)_j/(1+8b)_j]\)。三粒子角函数与 \((1,H)\) 取张量积，所有偏导数由 b 乘常矩阵及六个对数微分生成。先对 r 用根 \(0,1-y,1,-y\)，然后对 y 用 \(0,1,-1\)。[两次分部积分](../src/v20jetone_reduce.py) 将任意整数幂约化成简单极点。根 i 的幂 \(n\ne-1\) 每步只需逆 \((n+1)I+bM\)，M 为该极点留数或所有留数之和。因此在 b 零点逐次 Taylor 展开合法。输出为[有理表](../results/v20jetone_rows.json)。

置 \(r=(1-y)\lambda'\)，在 \(y\to1\) 取 r 投影的边界。当 H 的自变量趋零，H 的首项为一。若 \(t=y\) 或 \(1-x\)，则
\[
 H(t)=4-
 3\frac{\Gamma(1+8b)\Gamma(1-2b)}{\Gamma(1+6b)}
 (1-t)^{2b}+\cdots .
\]
故 y 边界向量有 \(4b,6b\) 两个指数。后一支若 \(t=1-x\)，还需在 \(\lambda'\) 平均中多乘 \((1-\lambda')^{2b}\)。用 \(j=0,2\) 统一记这两个移位。B、P 在 \(\lambda'=0\) 对应的两个留数积分分别为
\[
 b\,\mathrm B(2b,1+(2+j)b),\qquad b\,\mathrm B(b,1+(3+j)b).
\]
第二个参数中的 1 来自测度 \(d\lambda'/\lambda'\)。对 G 由
\[
 d\binom PG=b\left[
 \begin{pmatrix}1&0\\1&0\end{pmatrix}\frac{d\lambda'}{\lambda'}
 +\begin{pmatrix}3+j&0\\-1&2+j\end{pmatrix}
 \frac{d\lambda'}{\lambda'-1}\right]\binom PG
\]
从零端系数 \((1,1)\) 传输。另一端的留数积分由全导数给出。

最后 y 系统记为 \(dY=b\sum A_i\,d\log(y-i)Y\)。定义 \(J_i=b\int Y\,dy/(y-i)\)。y 趋 1 时的独立指数 \(\rho b\) 和振幅 \(C_\rho\) 给 \(J_1\) 的边界项 \(-\sum C_\rho/\rho\)。常规积分从 y 等于 1 的切向基点出发，用字母 \(0,1,-1\) 的有序积分逐阶传输。由 \(A_0 J_0=-A_1 J_1-A_{-1}J_{-1}\) 得 \(J_0\)。[精确传输](../src/v20jetone_exact.py) 通过权 6 的 shuffle、stuffle 与对偶关系约化。最终每个组与颜色均只含有理数、\(\pi^2,\zeta_3,\zeta_5\) 及乘积。装回两次对数测度和共同角因子后，整体乘数为
\[
 \frac{2e^{-3\gamma_E b}}{b^5 h^2}
 \frac{\Gamma(1-2b)\Gamma(1+2b)^2\Gamma(1+6b)}
 {\Gamma(1+3b)\Gamma(1+8b)} .
\]
B 的额外因子仍须保留。故内部有理函数与有序积分只需保留至 \(b^6\)。

## 校验

* [复圆检查](../results/v20jetone_numeric.json) 用两个半区间的 Frobenius 展开与 Mellin 矩递推替代 Euler 常数传输。20 个节点、半径 0.004，32 个组色从 \(b^{-5}\) 至 \(b^1\) 的最大 \(|x-y|/(1+|y|)\) 小于 \(4.25\times10^{-26}\)。这一路与符号式共享分部积分和起始边界。
* [三分数直接积分](../src/v20jetone_check.py) 用未经 b 截断的有理递推在 \(b=41/17\) 求值。参考端独立使用角泡的 Gauss 函数，再对 x、r、s 数值积分，保留原外分母。首次比较发现上述两个 Beta 边界都漏了第二参数的 1。修正后已重算符号式与两种校验。24、48、80 阶的[最大相对差](../results/v20jetone_check.json) 分别小于 \(6.15\times10^{-7},2.39\times10^{-14},2.11\times10^{-14}\)。该实维数只用于角积分亚纯延拓之后的动量分数检验。
* [原始角泡](../src/v20jetone_angles.py) 各取自己的绝对收敛域，在 \(h=1.37,2.37\) 检验 V 的 \(m=1,2\) 两支，在 \(h=1.27\) 检验 u 的 \(l=1\) 支。24 至 128 阶的[最大相对差](../results/v20jetone_angles.json) 小于 \(8.69\times10^{-13}\)。浮点求积的误差没有随阶数单调下降。

在项目根目录将 build/lib、src 放入 PYTHONPATH 并将 OPENBLAS_NUM_THREADS 设为 1。依次执行

~~~text
python src/v20jetone_reduce.py
python src/v20jetone_exact.py
python src/v20jetone_numeric.py
python src/v20jetone_check.py
python src/v20jetone_angles.py
python tests/v20jetone_test.py
~~~
