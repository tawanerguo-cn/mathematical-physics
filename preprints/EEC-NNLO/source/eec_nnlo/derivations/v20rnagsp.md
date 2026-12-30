# 次领先幂 RV 五边形的收缩 0 和 3

考虑 \(N=(0,1,3,7,15)\) 且 \(7\in E\) 的五线项。采用 \(b=-\epsilon\)，
把 \(z^{3b}\) 提出去，保留 Born 归一的 \(a^3\,dz\) 系数。探测器顺序固定为
\(12,02,01\)，沿用[领先幂五边形](v20jpent.md)的记号
\[
 (p,q,f)=(s_{01},s_{02},s_{12}),\qquad
 (x,y,r)=(x_0,x_1,x_2),\qquad p+q+f=x+y+r=1 .
\]
这里只算收缩 0 和 3，包含从最大切割分部降来的 \(D^{-1}\) 项，\(D=(fx-pr-qy)^2-4pqry\)。
[分子输入](../src/v20rmv_cut.py)已包括外部 Taylor 项、次领先幂测量变化和
\(x_i x_j/s_{ij}\) 的齐次化因子。积分时再保留一次领先幂测量
\((x_i x_j)^{1+3b}s_{ij}^{-3b}\)。[输出表](../results/v20rnagsp_sum.json)
中 `terms` 为两收缩、三条探测边之和，未乘 16。

## 线性分母的整数移位

[约化程序](../src/v20rnagsp_reduce.py) 中每条输入为幂次、三项 \(\nu\)、\(\eta,A\) 及有理系数。
在面上把剩余三个参数按原下标顺序记成 \(\beta_0,\beta_1,\beta_2\)。
提出角变量 \(s^{b-A}\) 后的核为
\[
 \Gamma(A-b)\int_{\Delta_2}\!
 \beta_0^{l-1}\beta_1^{m-1}\beta_2^{n-1}\Lambda^{-k}\,d^2\beta,\qquad
 l=1+\nu_0-A+b,\quad m=1+\nu_1,\quad n=1+\nu_2-A+b,\quad k=1+\eta.
\]
对收缩 0 取 \(s=f,\ \Lambda=(1-x)\beta_0+r\beta_1\)。
令 \(v=1-x,\ w=r/v\)，分离 \(\beta_0+\beta_1\) 的尺度后得到
\[
 \Gamma(A-b)B(l+m-k,n)v^{-k}
 \sum_{a=0}^{m-1}(-1)^a{m-1\choose a}I_{1+\nu_0-A+a,k}(w),\quad
 I_{d,k}=\int_0^1\frac{u^{d+b-1}\,du}{[w+(1-w)u]^k}.
\]
由 \(u^{d+b}/[w+(1-w)u]^{k-1}\) 的全导数给出
\[
 I_{d,k}=\frac{1+(k-1-b-d) I_{d,k-1}}{(k-1)w},\quad k\ge2.
\]
再由 \(wI_{d,1}+(1-w)I_{d+1,1}=1/(b+d)\) 双向移位。
因此负的整数 \(d\) 也落在 \((J,1)\) 上，\(J=bwI_{0,1}\)。
恒等式先在收敛处求，再作亚纯延拓。

对收缩 3 取 \(s=p,\ \Lambda=\beta_0+(1-x)\beta_1+r\beta_2\)。
利用单纯形的 Dirichlet 积分，把核写成
\[
 \frac{\Gamma(A-b)\Gamma(l)\Gamma(m)\Gamma(n)}
 {\Gamma(k)\Gamma(l+m+n-k)}
 \int_0^1\frac{\lambda^{k-1}(1-\lambda)^{l+m+n-k-1}}
 {(1-x\lambda)^m[1-(1-r)\lambda]^n}\,d\lambda .
\]
将 \(\lambda^{k-1}=[1-(1-\lambda)]^{k-1}\) 展开后，
[线性分母递推](../src/v20jreik.py)把整数移位还原到
\(1,Y_{1-r},Y_x\)，其中
\[
 Y_q=-bq\int_0^1\frac{(1-\lambda)^{2b}[1-(1-r)\lambda]^{-b}}
 {1-q\lambda}\,d\lambda .
\]
\(D_4^{-2}\) 项来自在第 3 个二次传播子上消去一次因子的分子。
在 Schwinger 参数中多出的 \(\tau\) 使 \(\eta\) 加一，\(A\) 沿用加一之前的值。
输入已包含 \(\eta!\)，因此不再额外乘阶乘。

## 角与能量

角积分按[七维 Kummer 方程](v20jpent.md)计算。设原角幂为 \(p^a q^c f^d D^{-g}\)。
收缩 0 使用 \(X=(x,r,y)\)、整数移位 \((d-A,a,c)\)，探测器次序重排为
\((2,0,1)\)。收缩 3 使用 \(X=(r,y,x)\)、整数移位 \((a-A,c,d)\)，
探测器次序不变。两者都以 \(X=(1-t,tu,t(1-u))\) 积能量，包含雅可比 \(t\)。
\(u\) 方程的维数分别为 \(7\times2\) 和 \(7\times3\)。
[两次分部](../src/v20rvjet_astage.py)只需留下简单极点的矩，
再以[交错 Euler 和](../src/v20rnagsp_sum.py)求出末端的常数。

公共归一因子为
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}{2(1+b)\Gamma(1+b)^2}.
\]
先抽出所有 Gamma 正则因子，把余下有理式乘 \(b^4\) 后作有理系数 Taylor 展开，
逐项检查无负次数。两个能量矩各带一个 \(b\)。
若末端有理系数为 \(q_n\)，Gamma 正则因子系数为 \(G_\ell\)，
能量矩系数为 \(K_h\)，则每项 \(q_nG_\ell K_h\) 计到 \(b^{n+\ell+h-6}\)。
两个阶段的分部对非简单极点只需逆矩阵 \(((m+1)I+bR)^{-1}\)，其中 \(m\ne-1\)，
不会引入额外负次幂。因此取 \(n+\ell+h\le 6\) 即给出有限项。


第 3 个收缩先按 \((g,a-A,c,d)\) 分组，把线性分母和能量多项式的系数相加，
再乘一次共同角向量。对个别中间项若 \(b^4\) 不足以补偿有理极点，
先合并同一单项式的有理函数再展开。
[角向量程序](../src/v20rnagsp_angular.py)对可能出现的第八分量清除全部分母，
在 \(X_2=1-X_0-X_1\) 上验证 \(\mathbb Q[X_0,X_1,b]\) 中的多项式恒等为零。

## 核对方法

[Wick 检验](../tests/v20rnagsp_wick.py)从高斯生成函数重新计算分子。置 \(U=L^2,\ V_i=2L\cdot p_i\)，
使用形式变量 \(a,h_i\)，有
\[
 \exp(t\partial_L^2/4)\exp(aU+h\cdot V)=
 (1-at)^{-d/2}\exp\!\left[
 \frac{aU+h\cdot V+t\sum_{i<j}s_{ij}h_i h_j}{1-at}\right].
\]
展开右端，先做 \(V_i\) 的所有两两配对，余下的 \(U\) 用升阶乘。
这给出有理点上的独立计算，与输入程序按迹数递推的系数比较。
对 \(D_4^{-2}\) 用 \(-\tau\) 乘原分子。在 \(t=2/5\) 核对各来源，
在 \(t=1\) 把各来源乘以三个探测器的权重后核对直接项，后一项不含从最大切割分部降来的 Gram 项。

[积分检验](../tests/v20rnagsp_check.py)对线性分母用原单纯形积分作 Gauss–Jacobi 求积。
对角积分令 \(h=1+b-g,\ \alpha_i=n_i+A_i b,\ k'=2h+\sum_i\alpha_i\)。
\(k'>0\) 时直接计算未做整数移位的 Kummer 积分。
\(k'=-m\le0\) 时在原 Kummer 核上直接提取无穷远留数，
也就是把去掉 \((xyr)^b\) 后的角积分写成
\[
 d_g\,\Gamma(h)(xyr)^{-g}(-1)^m m!
 \prod_i\!\left[\frac{\Gamma(h+\alpha_i)}{\Gamma(-\alpha_i)}X_i^{-h-\alpha_i}\right]
 [z^m]\prod_i\sum_{j=0}^m
 \frac{(h+\alpha_i)_j(1+\alpha_i)_j}{j!}\left(\frac{z}{X_i}\right)^j .
\]
比较式未使用 Kummer 邻接递推，也不需在 \(1/\Gamma(k')=0\) 附近做浮点相消。


## 分项结果与覆盖范围

收缩 0 的 17,338 条原始单项式约化为 571 条末端矩系数，收缩 3 的 25,215 条约化为
1,554 条。下表只列最深的非零极点，完整结果到 \(b^0\) 见[逐项表](../results/v20rnagsp_sum.json)。
\(b^{-6}\) 各色均为零。

|颜色|收缩 0 的 \(b^{-5}\)|收缩 3 的 \(b^{-5}\)|收缩 0 的 \(b^{-4}\)|收缩 3 的 \(b^{-4}\)|
|---|---:|---:|---:|---:|
|FFF|0|\(-1/3\)|\(11/168\)|\(1741/315\)|
|FFA|0|\(1/12\)|\(-3401/6720\)|\(-3877/3360\)|
|FAA|0|0|\(269/1680\)|\(-253/8064\)|
|FAf|0|0|0|\(-1/72\)|

[高斯分子验证记录](../results/v20rnagsp_wick.json)含 20 个迹数与线性分母来源的有理点计算，
以及按 24 个颜色、收缩、探测器组合合并后的有理点计算，均精确相等。
[积分验证记录](../results/v20rnagsp_check.json)覆盖了全部 65 种线性分母参数组合，
包括收缩 3 的 \(\eta=3\)。在 \(b=2.37,\ (x,y,r)=(0.29,0.34,0.37)\)
与 26 点 Gauss–Jacobi 公式比，最大相对差为 \(1.33\times10^{-15}\) 以内。
在 \(b=0.127,\ X=(0.43,0.31,0.26)\) 的 236 个不同角移位上，
108 项直接 Kummer 积分和 128 项留数的最大
\(|v-v_{\rm ref}|/(1+|v_{\rm ref}|)\) 分别为
\(2.58\times10^{-12}\) 和 \(4.06\times10^{-15}\) 以内。


取收缩 3、探测器 12 的 FAf 分支，在第一步能量分部之前，
逐项相乘和按角幂先分组两种次序从 1,165 条输入生成的 17,938 个 Taylor 系数行完全相同。
换回领先幂 FAf 两族，收缩 0 与旧球面路径的合计比较，收缩 3 按探测边与旧结果比较。
从 \(b^{-6}\) 至 \(b^0\) 共 56 个系数均精确相同。
以上验证覆盖了高斯分子、线性分母、角递推和领先幂回代。
未对整个次领先幂五线图做外部独立的数值积分。

## 复现

在项目根目录、通常的 Python 环境下按次序运行。前两步的分色、分探测边和末端矩检查点放在
`build/v20rnagsp/`，无检查点时自动生成。输入或程序更新后给这两步都加
`--force`。末两步使用前两步的检查点。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
python src/v20rnagsp_reduce.py
python src/v20rnagsp_sum.py
python tests/v20rnagsp_wick.py
python tests/v20rnagsp_check.py
~~~

