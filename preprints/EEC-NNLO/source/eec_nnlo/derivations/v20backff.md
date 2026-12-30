# Fff 背对背展开和双端统一误差界

取 \(a^3C_F(T_F n_f)^2\) 的 Born 归一化开角 \(d z\) 系数，\(\mu=Q\)。
记 \(y=1-z,\ M=\log y,\ L=\log z,\ Z=\zeta_2,\ T=\zeta_3\)。
全角结果可写为

\[
 F(z)=\sum_{j=0}^3 M^j B_j(y),\qquad
 B_j(y)=\sum_{n=-1}^\infty c_{n,j}y^n,\qquad
 c_{n,j}\in{\rm span}_{\mathbb Q}\{1,Z,T,Z^2\}.
\]

每列扣除简单极点后的 Taylor 半径都等于 1。所有半整数幂和四次对数均消失。
[精确表](../results/v20backff.json) 给出 \(n=-1,\dots,320\) 的四列。
[39 项生成式](../results/v20backff_basis.json) 列出 \(y(1-y)^5 F(1-y)\)
的全部多项式前因子。下文给出各基函数和任意阶递推。

将此表同[小角表](../results/v20ffcol.json) 在 \(z=1/2\) 分段使用，
**320 阶有限和在整个 \(0<z<1\) 的绝对截断误差小于 \(3.1\times10^{-84}\)**。
分布接触项单独保留在 [v20closed](../results/v20closed.json)，未进入有限和。

## 首两阶

按 \(M^j\) 的升幂排列，极点和首个正则项为

| \(j\) | \(c_{-1,j}\) | \(c_{0,j}\) |
|---:|---|---|
| 0 | \(-49/27+8\zeta_3/9+28\pi^2/27\) | \(-54751/540+1479\pi^2/100+4619\zeta_3/45-256\pi^4/135\) |
| 1 | \(62/81-4\pi^2/9\) | \(-2678/81-80\pi^2/27+128\zeta_3/3\) |
| 2 | \(22/27\) | \(107/9-8\pi^2/9\) |
| 3 | \(-4/9\) | \(-4/27\) |

极点列从[全角 PP、PS、SS 源式](../src/v20hardff.py) 推出，与
v20closed 中 Fff 的全部六个背对背系数逐项相等，后两项为零。

## 先消去 PS 中的平方根

沿用[小角展开](v20ffcol.md) 的整色组装和有理前因子。
取 \(x=-i\sqrt{z/(1-z)}\)，\(\omega_a=dx/(x-a)\)。换基为

\[
 A=\omega_0=\tfrac12\left(\frac{dz}{z}+\frac{dz}{1-z}\right),\qquad
 B=\tfrac12(\omega_1+\omega_{-1})=\frac{dz}{2(1-z)},\qquad
 C=\tfrac12(\omega_1-\omega_{-1}).
\]

对非零字母 \(a\)，有 \(\omega_a=B+aC\)。同时翻转原字全部符号
不改变系数，故含奇数个 \(C\) 的项消失。对每个新字 \(v\) 和外乘
\(L^j Z^k T^l\)，把所有相容的原字 \(w\) 的系数乘
\(\prod_{i:v_i=C}w_i\) 后求和。统一乘上 \(y(1-y)^5\) 后，
每组只需求和至多 10 次的有理多项式。

[程序](../src/v20backff.py) 的 `_ps()` 对 57 组逐系数检查。
其中含正偶数个 \(C\) 的 22 组全部为零，其余 35 组只含 \(A,B\)。
这是全角函数恒等式，因而在背对背展开的任意阶排除了 PS 半整数幂。

## PP 和 PS 化到同一组普通 HPL

记 \(H_w\) 的字母为 \(dt/t,dt/(1-t)\)，故 \(H_1(t)=-\log(1-t)\)。
把 \(A\) 展成两个普通字母之和的一半，把 \(B\) 展成字母 1 的一半。
PP 中 \({\rm Li}_2(z),{\rm Li}_3(z),S(z)\) 分别为
\(H_{01}(z),H_{001}(z),H_{011}(z)\)。按路径分解

\[
 H_w(1-y)=\sum_{w=uv}(-1)^{|u|}H_{\bar u}(y)\,h_v,\qquad
 \bar u_i=1-u_i,\quad h_v={\rm Reg}_{z=1}H_v(z).
\]

每个输入字均以 1 结尾。设 \(h_\varnothing=1,h_1=0\)，用 shuffle 消去
开头的 1。其余非空字的正则值按字长列为

\[
 h_{01}=Z,\quad h_{001}=h_{011}=T,\quad
 (h_{0001},h_{0011},h_{0101},h_{0111})
   = Z^2 (2/5,1/10,3/10,2/5).
\]

这些低权值可由几何级数、路径反演对偶、
\(h_{0101}=(Z^2-\zeta_4)/2\) 和
\(Z^2=4h_{0011}+2h_{0101}\) 得出。
在 \(y\) 端用 \(H_0(y)=M\) 的 shuffle 关系去掉末尾的 0，
再用 \(L=-H_1(y)\) 的 shuffle 关系合并显式 \(L\)。
[生成式](../results/v20backff_basis.json) 中列表型基函数均为
\(H_v(y)\)，空列表表示 1。归并后所有 \(M^4\) 前因子精确为零。

对 \(a_w(n)=[y^n]H_w(y)\)，设 \(a_\varnothing(n)=\delta_{n0}\)，
非空字常数项为零。\(n\ge1\) 时

\[
 a_{0v}(n)=a_v(n)/n,\qquad a_{1v}(n)=\frac1n\sum_{k=0}^{n-1}a_v(k).
\]

这些递推同时给出 \(|a_w(n)|\le1\)。

## SS 奇部只需两条一阶方程

令 \(s=\sqrt z\)，并记

\[
 U=\operatorname{atanh}s,\quad D={\rm Li}_2(s)-{\rm Li}_2(-s),\quad
 E={\rm Li}_3(s)-{\rm Li}_3(-s)-S(s)+S(-s).
\]

这里 \(S'(t)=\log^2(1-t)/(2t),\ S(0)=0\)。
SS 的奇部含两个组合

\[
 G=\frac{D-LU}{s},\qquad
 V=\frac{L^2U-2LD+4E-2[Z-{\rm Li}_2(z)]U}{s}.
\]

相应前因子为 \(7(3z-1)/(18z^3)\) 和 \((3z-1)/(9z^3)\)。
直接微分得 \(dD/dL=U,\ 2dE/dL=D+MU\)。故

\[
 \partial_y(sG)=\frac{L}{2ys},\qquad
 \partial_y(sV)=\frac{Q+ML}{ys},\qquad
 Q={\rm Li}_2(y)-L^2/2 .
\]

在 \(y=0\) 有 \(sG=3Z/2,\ sV=7T/2\)。
后一常数用到 \(S(1)=T,\ S(-1)=T/8\)。
例如令 \(t=-x/(1-x)\) 可由求导得到
\(S(t)=S(x)-\log^3(1-x)/6\)。
在 \(x=1/2\) 代入
\({\rm Li}_2(1/2)=Z/2-\log^2(2)/2\) 和
\({\rm Li}_3(1/2)=7T/8-Z\log(2)/2+\log^3(2)/6\)
便得该值。后一恒等式也可对
\({\rm Li}_3(x)+{\rm Li}_3(1-x)+{\rm Li}_3(-x/(1-x))\)
求导，用二重对数反射式并从 \(x=0\) 积分验证。

写 \(V=V_0+M V_1\)。由于 \(L,Q\) 的常数项都为零，
\(G,V_0,V_1\) 在 \(y=0\) 全纯。令
\(h_n=[y^n](1-y)^{-1/2},\ v_n=[y^n]V_1,\ 
 u_n=[y^n](V_0-7T/(2s))\)，则
\(h_0=1,\ v_0=u_0=0\)，对 \(n\ge1\)

\[
 \begin{aligned}
 2n h_n&=(2n-1)h_{n-1},\\
 2n v_n&=(2n-1)v_{n-1}-2/n,\\
 2n u_n&=(2n-1)u_{n-1}+2(1/n^2-H_{n-1}/n)-2(v_n-v_{n-1}),\\
 [y^n]G&=v_n/2+3Z h_n/2,\qquad [y^n]V_0=u_n+7T h_n/2 .
 \end{aligned}
\]

最后一行也适用于 \(n=0\)。此式中 \(H_{n-1}\) 为普通调和数。
奇部关于 \(s\) 为奇函数除以 \(s\)，它在 \(y=0\) 的展开只含整数幂和
至多一次 \(M\)。所有项的 \(\log 2\) 均已在上面的组合中消去。

## 精确收敛半径

各基函数在 \(|y|<1\) 全纯，乘 \(1/[y(1-y)^5]\) 后只需去掉原点极点。
要验证半径恰好为 1，可在 \(y\uparrow1\) 时考察
\(P_j=y(1-y)^5 B_j(y)\) 的主项。将生成式的多项式取值在 \(y=1\)，
保留 \(H_1(y)=-L,\ H_{11}(y)=L^2/2\)，得到

\[
 P_3=\tfrac43+o(1),\qquad
 P_2=-\tfrac{356}{45}L+O(1),\qquad
 P_1=\tfrac{554}{45}L^2+O(|L|).
\]

在这里 HPL 至多按对数幂增长。奇部的 \(V_1=2G-3Z/s\)
至多按 \(1/s\) 和对数增长，其前因子含 \(z^2\)，故不影响这些主项。
再用[小角结果](v20ffcol.md) \(F(z)=O(L^2/z)\)
及 \(M=-z+O(z^2)\)，得到
\(P_0=(554/45)zL^2+O(z|L|)\)。
还原 \(B_j=P_j/(yz^5)\) 可见四列在 \(y=1\) 都有不可去奇点。

## 整个开角上的截断保证

上面的递推给 \(|h_n|\le1,\ |v_n|\le2,\ |u_n|\le6\)。
结合 \(Z,T<2\)，可用 4、2、13 分别控制 \(G,V_1,V_0\) 的系数模。
把各个多项式 \(P(y)\) 在 \(y=1\) 展成
\(\sum p_h(1-y)^h\)，先除去共同分母的 \((1-y)^5\)。
若 \(h<5\)，用 \(5-h\) 重几何求和控制相乘后的系数。
若 \(h\ge5\)，用 \(2^{h-5}\) 控制剩余多项式系数的绝对值之和。
这样得到 [精确表](../results/v20backff.json) 的有理数 \(b_{jr}\)，满足

\[
 |c_{n,j}|\le\sum_{r=0}^5 b_{jr}\binom{n+1+r}{r},\qquad n\ge-1.
\]

对 \(|y|=t<1\)，Vandermonde 恒等式给出

\[
 \left|\sum_{n>N} c_{n,j} y^n\right|
 \le t^{N+1}\sum_{r=0}^5 b_{jr}
 \sum_{h=0}^r\binom{N+2+r}{r-h}\frac{t^h}{(1-t)^{h+1}} .
\]

在 \(z\le1/2\) 取[小角尾界](v20ffcol.md)，在 \(z>1/2\) 取上式。
当 \(N\ge6,\ 0<t\le1/2,\ j\le3\) 时，
\(t^{N+1}|\log t|^j\) 单调递增，各尾界中余下的有理因子也单调递增。
在中点用 \(\log 2<7/10\) 即得精确有理上界。
\(N=320\) 时左右两段分别小于 \(8.40\times10^{-95}\) 和
\(3.058\times10^{-84}\)。这里仅计解析截断误差，数值调用另用 Arb 包住舍入。

## 使用和核验

```python
from v20backff import read, coefficients, sum_ball, enclose, open_interval_bound
T = read()                                # T[n] 按 log^0..3(y) 排列
more = coefficients(360)                  # 从源表计算到任意指定阶
back = sum_ball('0.25', table=T)          # 本函数输入 y
value = enclose('0.75')                   # 本函数输入 z，自动选较近端点
left, right = open_interval_bound(320)     # 两段各自的有理截断界
```

[测试脚本](../tests/v20backff_check.py) 核对了 322 行重算前缀、
三次对数整列的独立二项式表达、LP 的六项、22 组半幂来源的消去、
两段统一界及八个全角点。每个点均核对了背对背展开、小角展开和
[独立全角求值](../src/v20hardff.py) 的 Arb 球两两相交。
[实算记录](../results/v20backff_check.json) 一并保留有限和与全角值差。
当全角球较宽时，记录只给出差的区间。复现命令如下。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
python src\v20backff.py
python tests\v20backff_check.py
```
