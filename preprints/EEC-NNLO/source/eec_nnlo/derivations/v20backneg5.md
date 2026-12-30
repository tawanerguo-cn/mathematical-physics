# 平衡 RV 面在 \(\chi=-1\) 的八个五线余项

本节采用[平衡面约定](v20backneg.md)。\(b=-\epsilon\)，\(q=1+\chi\)。这里只处理五线中不能逐次化成 Beta 函数的八组。[第一张表](../results/v20backneg5_1.json)是 \(Xt\) 的两组和四个方向，[第二张表](../results/v20backneg5_2.json)是 \(XY\) 的六组。[输入筛选](../src/v20backneg5_data.py)使用同一套整数射线与 Taylor 提取，分别得到 61,193 行和 188,094 行。结果行 \([c,p,h,v]\) 表示颜色 c 的 \([b^p q^{-h}]\) 等于 v。已乘整体因子
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}
 {2(1+b)\Gamma(1+b)^2\,b^2}.
\]
尚未乘这些留数在原角度中的外层系数。

## 参数配置

设 \(L=l-b\)，五条线的幂为 \((a,p,r,z,f)=(1+\nu_i)_{i=0}^4\)。本节 z 表示第三号线的整数幂。输入给出
\[
 \Gamma(L)\int_{\beta_i>0}\delta\Big(1-\sum_{i\in S}\beta_i\Big)
 \frac{\prod_i\beta_i^{\nu_i}d\beta_i}{F^L}
 \int_0^1 w^{i-b+qb}(1-w)^{j-Bb+Bqb}dw .
\]
两个积分共享 w，不能独立求值。\(B=2\) 对应 \(Xt\)，\(B=1\) 对应 \(XY\)。为简化记号，用 \(A,P,R,Z,F_4\) 依次代替五个 \(\beta\) 参数。每一行都取 \(u=w\) 和 \(u=1-w\) 两个方向，实际多项式为

| 标签 | 端点 | \(S\) | \(F\) |
|---|---|---|---|
| A | \(XY\) | 234 | \(A+P(u Z+F_4)+R F_4\) |
| B | \(XY\) | 123 | \(A(uR+Z+F_4)+P(Z+F_4)+uR F_4\) |
| C | \(XY\) | 12 | \(A(uR+Z+F_4)+P[(1-u)Z+F_4]+uR F_4\) |
| D | \(Xt\) | 123 | \(A(uR+Z)+(1-w)PZ+[P+(1-u)R]F_4\) |

各式均先在可积域内逐步代换，再延拓传播子幂。分式分解后出现单独发散的项时采用同一解析调节，先在相同的外层幂下合并。

## 三组连续 Euler 积分

[程序](../src/v20backneg5_simple.py)调用[双变量 Euler 递推](../src/v20backneg_euler.py)。下面写的等式尚未乘共同的 w 权重。

**A**。先积 A、P，再令 \(Z=(1-R)x\)，\(F_4=(1-R)(1-x)\)。记 \(m=a+p-L\)，得到
\[
 \Gamma(a)\Gamma(p)\Gamma(-m)\,
 \mathrm B(r+m,z+f+a-L)
 \int_0^1 x^{z-1}(1-x)^{f+m-1}
          [1-(1-u)x]^{-p}dx .
\]

**D**。积分 A、\(F_4\)，记 \(m=a+f-L\)，公共系数为
\[
 \Gamma(a)\Gamma(f)\Gamma(-m)(1-w)^m .
\]
余下的单纯形权为 \(P^{p+m-1}R^{r-1}Z^{z+m-1}\) 乘
\((Z+uR)^{-a}[P+(1-u)R]^{-f}\)。两线性因子的和是 1。按负幂分式分解，只需计算
\[
 \mathrm B(p+m,r+z+m-n)
 \int_0^1 x^{r-1}(1-x)^{z+m-1}[1-(1-u)x]^{-n}dx
\]
及 \(p\leftrightarrow z,\ u\leftrightarrow1-u\) 的项。前者 \(1\le n\le a\)，系数 \(\binom{a+f-n-1}{a-n}\)，后者的系数交换 a 和 f。

**C**。先积 Z 和 \(F_4\)。设 \(U=L-z-f,\ m=a-U,\ x=R,\ t=1-u\)。共同系数为 \(\Gamma(z)\Gamma(f)\Gamma(U)u^{-U}\)，剩余是
\[
 \int_0^1 x^{r-U-1}(1-x)^{p-1}dx
 \int_0^\infty\frac{A^{m-1}dA}
 {[A+t(1-x)]^z[A+1-tx]^f}.
\]
分母两因子相差 u。第一类 n 重分母项给
\[
 (-1)^{z-n}\binom{z+f-n-1}{z-n}u^{n-z-f}
 \mathrm B(m,n-m)t^{m-n}\mathrm B(r-U,p+m-n).
\]
第二类给
\[
 (-1)^z\binom{z+f-n-1}{f-n}u^{n-z-f}
 \mathrm B(m,n-m)
 \int_0^1 x^{r-U-1}(1-x)^{p-1}(1-tx)^{m-n}dx .
\]
这里两式分别取 \(1\le n\le z\) 和 \(1\le n\le f\)。这些积分的 b 斜率只有 \((0,1,0)\)、\((1,0,1)\) 两个选项，已足以使用同一套整数移位。


## 中间三条线上有归一条件的 B 组

这两组共有 52,173 行。先令 \(D_0=P+uR,\ D_4=Z+uR\)。恒等式
\[
 F=(A+D_0)(F_4+D_4)-uR(P+Z+uR)
\]
给出
\[
 \Gamma(L)\int_0^\infty dA\,dF_4\,\frac{A^{a-1}F_4^{f-1}}{F^L}
 =\Gamma(L)\mathrm B(L-a,a)\mathrm B(L-f,f)
 D_0^{a-L}D_4^{f-L}\,
 {}_2F_1(L-a,L-f;L;\theta),
 \quad
 \theta=\frac{uR(P+Z+uR)}{D_0D_4}.
\]
证明时先令 \(A/D_0=(1-v)/v,\ F_4/D_4=(1-w')/w'\)，逐项展开 \((1-\theta v w')^{-L}\) 积两个 Beta 函数。Euler 反射把 Gauss 项换成
\((1-\theta)^{a+f-L}{}_2F_1(a,f;L;\theta)\)。最后一个 Gauss 函数用积分权 \(v^{a-1}(1-v)^{L-a-1}(1-\theta v)^{-f}\) 表示，前面的 Gamma 系数相应缩为 \(\Gamma(f)\Gamma(L-f)\)。

取 \(\lambda=1-u,\ D=1-t\lambda,\ H=u/D,\ P_0=1-tx,\ Q_0=1-t(1-x)\)，变量变换为
\[
 P=Htx,\quad Z=Ht(1-x),\quad R=\frac{1-t}{D}.
\]
雅可比是 \(u^2t/D^3\)，且
\[
  D_0=H Q_0,\quad D_4=H P_0,\quad
  \theta=\frac{1-t}{P_0Q_0},\qquad 1-\theta=\frac{t^2x(1-x)}{P_0Q_0}.
\]
写 \(V=a+p+r+z+f,\ m=a+f-L\)。除原 w 权重和刚才的 Gamma、Gauss 积分外，余下的因子为
\[
 u^{V-r-2L}D^{2L-V}
 t^{p+z+2m-1}(1-t)^{r-1}
 x^{p+m-1}(1-x)^{z+m-1} P_0^{-a}Q_0^{-f}.
\]
约化 Gauss 积分后，含 \(\theta\) 的向量是
\[
 \mathbf Y=(1,K)^T,\quad
 K=-b\theta\int_0^1\frac{(1-v)^{-b}}{1-\theta v}dv .
\]
它满足
\[
 b^{-1}d\mathbf Y=(J\,d\ln\theta +G\,d\ln(1-\theta))\mathbf Y,
 \quad J=\operatorname{diag}(0,1),\quad
 G=\begin{pmatrix}0&0\\1&-1\end{pmatrix}.
\]

### 两个内积分的连接

为处理分解后的有理基函数，引入辅助幂
\[
 \left[\frac{t(1-t)x(1-x)}{P_0Q_0}\right]^{\sigma b},\qquad
 q=(e-1)\sigma .
\]
把上面的向量乘上 x、t 部分所有含 b 的幂。按 \(t,1-t,x,1-x,P_0,Q_0\) 排列，\(d\log\) 的六个矩阵依次为
\[
 (2+\sigma)I+2G,\quad \sigma I+J,\quad
 (1+\sigma)I+G,\quad (1+\sigma)I+G,\quad
 -\sigma I-J-G,\quad -\sigma I-J-G .
\]
\(\lambda\) 部分则在 \(\lambda,1-\lambda,1-t\lambda\) 上取
\((-1+q,1+q,-2)\)。固定 t，两个积分互相独立。x 的四个简单极点在 \(0,1,1/t,1-1/t\)，每个有两个分量。另一个积分有三个简单极点。它们的张量积得到 24 维的 t 连接，只含字母 \(0,1,2\)。[程序](../src/v20backneg5_box.py) 对传入的整数幂先作有理部分分式分解，再用 Euler 分部积分降到简单极点。t 的字母 2 来自两个活动 x 极点之差。

在 \(t\to0\)，两个活动 x 极点与活动 \(\lambda\) 极点移到无穷，初值为零。另两个 x 简单极点的矩阵元互为相反数。以 \(b\,dx/x\) 那一列为例，两个起始幂 \(t^{(2+\sigma)b}\)、\(t^{\sigma b}\) 的系数分别是
\[
 \frac{U(1+\sigma)}{1+\sigma}(1,1)^T,\qquad
 -\frac{U(\sigma)}{\sigma}\Gamma(1+b)\Gamma(1-b)(0,1)^T,\qquad
 U(d)=\frac{\Gamma(1+db)^2}{\Gamma(1+2db)} .
\]
这里 \(b\,\mathrm B(db,1+db)=U(d)/d\)。在初次核对中，若把分母误写成 \(2d\)，B 组整块只有独立三截面结果的一半。上式由 \(K\) 在 \(\theta\to1\) 的两支
\(1-\Gamma(1+b)\Gamma(1-b)[\theta/(1-\theta)]^b\) 得到。令 \(a_0=-1+q,\ c_0=1+q\)，三个 \(\lambda\) 简单极点在起点上的值为
\[
 \frac{\Gamma(1+a_0 b)\Gamma(1+c_0 b)}
 {\Gamma(1+(a_0+c_0)b)}
 (1/a_0,-1/c_0,0)^T .
\]
[最后一层积分](../src/v20backneg5_period.py) 用这两列的张量积作边界，沿 t 传播交错 Euler 和。每层的简单极点矩都带一个 b，最终连同外层的两个留数一起还原。

### 怎样取辅助幂的常数项

这里需要在一般 b 处解析延拓。若 \(t\to0\) 而 \(\theta\to1\)，正则支和奇幂支分别给斜率 \(2+\sigma,\sigma\)。后者在原式中带 \(t^{p+z-1}\)，整数幂严格大于 \(-1\)。同样，x 两端的斜率为 \(1+\sigma,\sigma\)，其中第二支在原式里的最低整数幂是 \(p-1,z-1\)。这三处的纯 \(\sigma\) 极只可能由中间基引入。\(t\to1\) 时，若 x 在内点，解析的 \(\theta=0\) 支带 \((1-t)^{r-1}\)。将 \(1-t\) 与 \(1-\lambda\) 同时取小，额外斜率是 \((-1+q)\)。此时 x 在内点的原支不产生接近零的斜率。如果 x 或 \(1-x\) 也取同阶，x 的 \(1+\sigma\) 与 \(P_0\) 或 \(Q_0\) 的 \(-\sigma\) 相消后只多出 1。合起来唯一的真实共振是 \(q+\sigma\)。从 \((1-\theta)/t=t x(1-x)/(P_0Q_0)\) 也能直接看出辅助幂在两个角点都给 \(1-t\) 多加了 \(\sigma b\)。

因此先写成
\[
 I(q,\sigma)=\frac{A(\sigma)}{q+\sigma}+B(\sigma)+q\,C(\sigma)+O(q^2).
\]
这里 \(A\) 是在移动极点上的留数，正规部分在 \((q,\sigma)=(0,0)\) 解析。取 \(I_e(\sigma)=I((e-1)\sigma,\sigma)\)。两条路径 \(e=\pm5\) 给出
\[
 [q^{-1}]I(q,0)=\tfrac52[\sigma^{-1}]\,(I_5-I_{-5}),\qquad
 [q^0]I(q,0)=\tfrac12[\sigma^0]\,(I_5+I_{-5}).
\]
[第三条路径](../tests/v20backneg5_check.py)用 \(e=3\)，其两个系数均应等于 \((4I_5-I_{-5})/3\) 的对应项。[核验记录](../results/v20backneg5_check.json)给出的 33 个非零项都精确相等。直接从 \(A,F_4\) 的 Gauss 表达与移位结果比较 51 个整数三元组、3 个 \(\theta\) 值，65 位精度下 153 项的最大缩放差小于 \(3.24\times10^{-60}\)。将五线结果与其余各族相加，在两个截面上读出的 \(q^{-1}\) 系数分别等于 \(2E_3,E_3\)，所有颜色、\(b^{-5}\) 至 \(b^{-1}\) 的差为零。


## 额外一阶 \(q\) 与 b 的有限项

在原始 Taylor 系数保留到 \(b^6\) 的输入上，重做 [Xt](../results/v20backneg5_der1.json) 与 [XY](../results/v20backneg5_der2.json) 两张表。每行的 \(h=-1,0,1\) 分别表示 \(q^1,q^0,q^{-1}\)。初始的 \(b^4\) 截断表不参与新表的系数生成。A、C、D 使用[自由轴导数](../src/v20backneg_euler.py)。B 组利用
\[
 [\sigma^1] I_e=\frac{[\sigma^2]A(\sigma)}{e}
 +[\sigma^1]B(\sigma)+(e-1)C(0),
\]
故
\[
 [q^1]I(q,0)=\frac1{16}[\sigma^1]\,(4I_5-I_{-5}-3I_3).
\]
该投影同时消去影响一次项的辅助调节方向。计算中的 t 终点逆矩阵至多有二阶 \(\sigma\) 极，起点向量在 x 积分后至多一个 \(\sigma\) 极。[五列递推](../src/v20backneg5_high.py) 从 \(\sigma^0,\ldots,\sigma^4\) 的有理系数出发，[周期收缩](../src/v20backneg5_highperiod.py) 保留 \(\sigma^{-3},\ldots,\sigma^1\) 和权重至 5 的 Euler 和。逐条路径还须验证 \(\sigma^{-3},\sigma^{-2}\) 的总和均为零。

[深表检验](../results/v20backneg5_deepcheck.json) 中，两面的非零系数分别为 81、78 条，其中 \(q^1\) 分别有 28、26 条。使用三条路径重算 \(e[\sigma^1]I_e\) 的二次多项式并取其最高次项，得到相同的 \(q^1\)。前一版已算的全部负次幂在对应的新表中逐项不变。两面 \(q^{-1}\) 与三面 \(E_3\) 的核对也已延伸至 \(b^0\)。

## 复算

在工程根目录使用同一 Python 环境，PYTHONPATH 含 build/lib 与 src，BLAS 和 OpenMP 各用一个线程。已有输入为平衡面算法生成的 v20backneg_axis 与 v20backneg_deep 系列表。为检查合并后的单留数，还需同一计算的 v20backneg_beta、v20backneg_box、v20backneg_betadeep 与 v20backneg_boxdeep 表。以下脚本只写自己的五线结果。

~~~powershell
python src/v20backneg5_data.py
python src/v20backneg5_simple.py
python -c "from v20backneg5_box import *; install(845); xprepare(); prepare(5); prepare(-5)"
python src/v20backneg5_period.py
python tests/v20backneg5_check.py
python src/v20backneg5_highperiod.py --period
python src/v20backneg5_highperiod.py --deep
python tests/v20backneg5_deepcheck.py
~~~

中间求和按文件续算。若使用不同输入重新求值，应在没有先前 v20backneg5 中间表的独立工程副本中计算。
