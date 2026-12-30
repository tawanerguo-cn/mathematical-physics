# 含一条三粒子簇和总质量的四粒子喷注

沿用 [二圈喷注归一](v20k2.md) 和 [完整质量角核](v20jetF.md)。记 \(b=-\epsilon,\ h=1+b\)，颜色顺序及有理行表取自 [四粒子展开](../src/v20jet4.py)。本文结果是裸 \(K_{3q;4}\) 的分量。

## 计算范围和答案

[FFf 表](../results/v20jetF13.json) 给出 \(I=(13,15),(13,15,15)\) 的全部 1324 行。按 \(\epsilon\) 展开，二者合计为
\[
\begin{aligned}
&-\frac{20}{9\epsilon^3}-\frac{674}{27\epsilon^2}
+\frac{1}{\epsilon}\left(-\frac{758}{3}+\frac{85\pi^2}{9}\right)
-\frac{593542}{243}+\frac{4348\zeta_3}{9}+\frac{5825\pi^2}{54}\\
&\quad+\epsilon\left(-\frac{67426345}{2916}+\frac{21433\pi^4}{1080}
 +\frac{153622\zeta_3}{27}+\frac{58139\pi^2}{54}\right)+O(\epsilon^2).
\end{aligned}
\]
一次项约为 \(-3724.33082745609628315\)。当 \(I=(13,15)\) 时，\(J=(5,7)\) 的 50 个分子逐行等于 \(J=(7)\) 分子乘 \(x_1\)，因而取 \(q_5=x_0+x_2\) 后，两项之和的能量分母为 \(q_5\)。表中的 \(J=(7)\) 记此合计。同理 \(J=(14)\) 含 \(J=(12,14)\)，分母为 \(x_2+x_3\)。程序在合并前按全行逐项断言这两个关系。合并后重叠型 606 条，正交型 618 条。

[FAf 部分表](../results/v20jetF13_af.json) 仅覆盖 [分区表](../results/v20jetF13_partition.json) 内 owner=uvmaster 的 2466 条。其中重叠型 1350 条，正交型 1116 条。合计为
\[
[\epsilon]K=-\frac{9547132066063}{77760000}-\frac{1934\pi^2\zeta_3}3
-\frac{22801\pi^4}{1440}+16072\zeta_5
+\frac{10339589\zeta_3}{540}+\frac{466206241\pi^2}{86400}
\simeq -39030.29064273880125362 .
\]
这两个表的 combined 首项为合计，后列两个质量组和各 \(J\) 分量。重叠型和正交型可分别从 overlap 与 orthogonal 读取。三条角边的结果另外存放，不计入这里的 2466 条。

## 额外簇的能量变换

取 \(n=|I|,\ Q=\sum_{i<j}x_i x_j D_{ij}\)， \(Q_C\) 只对簇内边求和。簇 13 包含 \(0,2,3\)，外腿 \(f=1\)。簇 7 包含 \(0,1,2\)，外腿 \(f=3\)。利用
\[
\frac{1}{Q_C Q^{n-1}}=(n-1)\int_1^\infty
 \frac{dw}{[Q+(w-1)Q_C]^n},\qquad
 x_i=\frac{w^{[i=f]}y_i}{L},\quad L=1+(w-1)y_f,
\]
得到 \(dx=wL^{-4}dy,\ Q+(w-1)Q_C=w Q(y)/L^2\)。经上述合并后，本节所选外部分母都不含外腿。每行满足 \(\sum X=2n+|J|-5\)。原始能量权为 \(x_0x_1\prod_i x_i^{2h-1+X_i}\)，故除总质量高斯平均外只需补乘 \(W_m(z)/b\)，其中 \(z=y_f,\ m=2+[f<2]+X_f-n\)。
\[
 W_m=b\int_1^\infty \frac{w^{2b+m}}{L^{8b+5}}\,dw,\qquad
 T_j=b\int_1^\infty \frac{w^{2b-1}}{L^{8b+j}}\,dw,\quad T=T_0.
\]
由于 \(n=2,3\)，径向常数 \((n-1)/\Gamma(n)=1\)。分部积分给
\[
 T_{j+1}=\frac{(6b+j)T_j-b}{(8b+j)(1-z)},\quad
 W_m=\frac{\sum_{i=0}^{m+1}\binom{m+1}i (z-1)^{m+1-i}T_{5-i}}{z^{m+1}},
 \qquad W_{-2}=\frac{(5+8b)zT_6-b}{2b-1}.
\]
上式有限和适用于 \(-1\le m\le3\)。
\[
 dT=b[-2d\log z-6d\log(1-z)]T-b\,d\log\frac z{1-z},
 \quad T(1)=\frac16,\quad
 T(z)=bB(2b,6b)z^{-2b}(1-z)^{-6b}-\frac12+O(z).
\]
最后一式可通过 \(u=zw/(1-z+zw)\) 的不完全 Beta 表达式得到。

## 完整质量的两条角边

[角代数](../src/v20jetF13.py) 使用前述完整质量的高斯协方差。额外平方模的总次数增至三次。记 \(G\) 为双倍单分量协方差，\(O=01\)，用
\[
 \sum_{\sigma\in S_k}h^{\#\mathrm{cycles}(\sigma)}
 \prod_i\bigg[G_{i,\sigma(i)}-t\frac{G_{iO}G_{\sigma(i)O}}{G_{OO}}\bigg],
 \qquad \langle t^l\rangle=\frac{(-e)_l}{(h)_l},\quad e=n-3h-\sum D ,
\]
在探测器边上作径向倾斜。另乘 \(G_{OO}^e(h)_e\)。该式由对探测器边引入 Schwinger 参数，再用高斯矩的 Wick 收缩得到。\(k=3\) 有两种三循环、一种恒等置换和三种对换。下式的统一常数已含来自三重归一积分、两个角极点和 \(W_m\) 的六个 b 因子，
\[
 \frac{8 e^{-3\gamma_E b}\Gamma(1-2b)}{h\Gamma(1+b)b^6}.
\]

[正交型](../src/v20jetF13_orth.py) 取 \(u=y_0+y_1,\ z=y_1,\ t=y_2/(1-u)\)。先做 t 的 Beta 积分。余下有理系数乘
\(z^{4b}(u-z)^{4b}u^{-3b}(1-u)^{2b}(1,T)^t\)。u 从 z 积到 1，极点为 \(0,1,z\)。当 \(z\to1\) 时，三个对数矩的首项为
\[
 (1-z)^{6b} bB(4b,2b)(0,-2/3,1/3)^t\otimes(1,1/6)^t .
\]
z 的系统只含 0 和 1 两个极点，以常规多重 zeta 值展开。

[重叠型](../src/v20jetF13_red.py) 使用前述完整质量的 \(A,B,q\) 变量，乘额外基 \((1,T)\) 后，向量维数依次为 8、32、128。簇 13 对应 \(z=q(1-q)/(B+q),\ 1-z=(B+q^2)/(B+q)\)。簇 7 对应 \(z=(1-q)B/(B+q),\ 1-z=q(1+B)/(B+q)\)。两者均不增添原有字母。\(q\to1\) 时，有限 A 和 \(A\sim1-q\) 两区的指数为 \(6b,5b\)，T 的非解析项再给 \(4b,3b\)。乘子分别补上 \((1+B)^{2b}\) 或 \([(1+B)/B]^{2b}\)。

对簇 13，[边界](../src/v20jetF13_boundary.py) 中 B 无穷远的总留数有核。令各 B 对数矩共享同一个核向量，并在 q 导数下检验该子空间不变。分式约化后，物理系数对任意此类公共向量的收缩逐项为零。可先在无穷远加 \((1+B)^{-\delta b}\)，其简单极点系数只含同一公共渐近项。B 高阶极点的分部积分右端至少按 \(B^{-2}\) 下降，拆分后的简单极点留数之和恒为零。多项式项仅落在总留数可逆的 E 子系统。因此物理量可在商空间取 \(\delta\to0\)。[传输程序](../src/v20jetF13_shared.py) 另检验两端广义零特征空间的投影及总导数关系，并用 Drazin 逆处理非零特征空间。簇 7 的 B 总留数直接可逆。

## 复核

在 Python 3.12 下把 build/lib 与 src 放入 PYTHONPATH，并将 OpenBLAS 和 OMP 线程数设为一。按顺序运行

~~~powershell
python src/v20jetF13_red.py
python src/v20jetF13_shared.py
python src/v20jetF13_orth.py
python src/v20jetF13_partition.py
python src/v20jetF13_af.py
python src/v20jetF13_seven.py
python src/v20jetF13_check.py
python src/v20jetF13_path.py
python tests/v20jetF13_test.py
~~~

- [原边数值检查](../results/v20jetF13_check.json) 从原始六边协方差出发，按两组能量与两个维数值计算 198 种角核，共 792 项的最大缩放差为 \(6.09\times10^{-14}\) 以内。另取 30 个 \(W_m\) 点与直接积分比较，最大缩放差低于 \(7.8\times10^{-14}\)。缩放差为 \(|a-b|/(1+|a|)\)。
- [整条积分路径](../results/v20jetF13_path.json) 以两套坐标计算 \(y_0 y_1 \prod_i y_i^{b+X_i} C_{01}^{-3b}(y_0+y_1)^t W_m(y_1)\)，\(C_{01}=1/y_0+1/y_1\)。六个测试的 42 个展开系数严格相等。
- [簇 7 交叉结果](../results/v20jetF13_seven_shared.json) 的三组 \(p=(0,3),(1,2)\) 共 373 条。经 [测试](../tests/v20jetF13_test.py) 逐阶核对，与独立的 [射线及树消元](../results/v20jetline_7_FFf.json) 严格相同。此处仅作交叉核验，不能重复加到该表。
