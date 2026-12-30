# Fff 在开角的三列精确系数和截断误差

取 Born 归一化的 \(d z\) 分布、\(\mu=Q\)，只保留
\(a^3 C_F(T_F n_f)^2\) 的系数。记 \(L=\log z,\ M=\log(1-z)\)，则

\[
 F(z)=\sum_{j=0}^{2}L^j C_j(z),\qquad
 C_j(z)=\sum_{n=-1}^\infty c_{n,j}z^n,\qquad
 c_{n,j}\in {\rm span}_{\mathbb Q}\{1,\zeta_2,\zeta_3,\zeta_2^2\}.
\]

三列扣除 \(z^{-1}\) 项后的 Taylor 半径都恰为 1。对每个 \(0<z<1\)，
三个级数均绝对收敛。此处未加端点的加分布或接触项。

[精确表](../results/v20ffcol.json) 包含 \(n=-1,\ldots,320\) 共 322 行。
[程序](../src/v20ffcol.py) 中的 `coefficients(N)[n]` 和 `read()[n]`
分别计算和读取按 \(j=0,1,2\) 排列的 SymPy 精确式。
`tail_bound('0.9',320)` 给出三个未乘 \(L^j\) 的有理尾界。
`enclose('0.9',320,50,table=read())` 给出含截断误差和算术舍入的 Arb 球。
十进制点建议用字符串传入。浮点数按其精确二进制值读取。

## 从全角公式分离对数

沿用 [全角计算](../src/v20hardff.py) 的三个通道。设 \(d=2/3,\ c=5/3\)，
\(Z=\zeta_2,\ T=\zeta_3\)。合并两条切割贡献后得到

\[
 {\rm PP}=2d^2[Q_2+cQ_1+(c^2/2-Z)Q_0],\qquad
 {\rm PS}=2d^2[U_2-ZU_0],\qquad {\rm SS}=C_{\rm SS}.
\]

\(Q_i\) 来自 [PP 母积分表](../results/ibp_pp.json)，
\(U_i\) 来自 [PS 字表](../results/ps_hpl.json)，
\(C_{\rm SS}\) 来自 [SS 有理系数](../data/nlo_ss_coeffs.json)。
程序直接取 PP 表中的整色条目，测试另从 \(Q_0,Q_1,Q_2\) 检验上式的每个有理系数。

### PP

唯一隐含 \(L\) 的基函数为

\[
 {\rm Li}_3(1-z)=T+ZM+R(z)-LM^2/2,\qquad
 R_n=\frac{H_{n-1}^{(2)}}n+\frac{H_{n-1}}{n^2},\quad n\ge1,\quad R_0=0.
\]

对上式求导并用二重对数的反射恒等式即可核对。
PP 表内 \(LM^2\) 的显系数正好等于 \({\rm Li}_3(1-z)\) 系数的一半，
故 PP 在分列后只贡献 \(C_0\)。其余基函数由 \(M,{\rm Li}_2(z),{\rm Li}_3(z)\)
及其乘积构成。对 \(n\ge1\) 有

\[
 [z^n](M,M^2,M^3,{\rm Li}_2(z) M)=
 \left(-\frac1n,\frac{2H_{n-1}}n,
 -\frac{3(H_{n-1}^2-H_{n-1}^{(2)})}n,
 -\frac{H_{n-1}^{(2)}}n-\frac{2H_{n-1}}{n^2}\right).
\]

### PS

令 \(x=-i\sqrt{z/(1-z)},\ y=x^{-2}=1-1/z\)。所有有理前因子
都是 \(y\) 的有理式。程序逐项检验原表中分母为 \(y^q(y-1)^d\)，
其中 \(q=0,1\)，因此换回 \(z\) 后只能有 \(z=0,1\) 的极点。
每个字 \(w\) 的系数与整体换号的 \(-w\) 完全相同。字母为 \(0,\pm1\)，
非空字末尾均非零，故在原点 \(G_w(x)\) 全纯，且 \(G_w(-x)=G_{-w}(x)\)。
定义

\[
 E_w=\frac{G_w(x)+G_w(-x)}2,\qquad O_w=\frac{G_w(x)-G_w(-x)}{2x},
 \qquad D=z(1-z)\partial_z .
\]

只有 \(E\) 进入最终输出。保留 \(O\) 使微分递推封闭。
由 \(x\partial_x=2D,\ x/(x-a)=z-a(1-z)x\)（\(a=\pm1\)）得到

\[
 \begin{array}{ll}
 2DE_{0w}=E_w,&(2D+1)O_{0w}=O_w,\\
 2DE_{aw}=z(E_w+aO_w),&(2D+1)O_{aw}=zO_w-a(1-z)E_w .
 \end{array}
\]

起点为 \(E_\varnothing=1,\ O_\varnothing=0\)。
非空字的 \(E(0)=0\)，\(O(0)\) 由右侧常数项给出。
若以上两列右侧系数分别记作 \(f_n,g_n\)，则 \(n\ge1\) 时

\[
 E_n=\frac{2(n-1)E_{n-1}+f_n}{2n},\qquad
 O_n=\frac{2(n-1)O_{n-1}+g_n}{2n+1}.
\]

按字长和下标归纳可得 \(|E_n|,|O_n|\le1\)，因为
\(|f_n|\le2,\ |g_n|\le3\)。这直接证明两组级数在 \(|z|<1\)
收敛。原 \(x\) 级数的收敛圆 \(|x|=1\) 经过 \(z=1/2\)，
此处的 \(z\) 系数递推跨过这个点，无须拼接延拓。

### SS

令 \(s=\sqrt z,\ H_m=\sum_{k=1}^m 1/k,\ H_m^{(2)}=\sum_{k=1}^m 1/k^2\)。
全角函数 \(S\) 满足 \(S'(s)=\log^2(1-s)/(2s),\ S(0)=0\)，
故 \([s^k]S(s)=H_{k-1}/k^2\)。所有奇部都除以 \(s\) 后再取系数。
记 \(u=\operatorname{atanh}(s)/s,\ g=({\rm Li}_2(s)-{\rm Li}_2(-s))/s\)，
\(b=({\rm Li}_3(s)-{\rm Li}_3(-s)-S(s)+S(-s))/s\)。令 \(m=2n+1\)，则

\[
 [z^n](u,g,b)=\left(\frac1m,\frac2{m^2},\frac2{m^3}-\frac{2H_{2n}}{m^2}\right).
\]
\[
 [z^n]({\rm Li}_2(z)u)=
 \frac{H_n^{(2)}}m+\frac{2}{m^2}\left(H_n+
 2\sum_{k=0}^{n-1}\frac1{2k+1}\right).
\]

后一式由对 \(1/[k^2(m-2k)]\) 作部分分式得到。
三个通道全部化成有限项 \(P(z)f(z)\) 与 \(r f(z)/(1-z)\)。
\(P\) 是幂次在 \([-5,4]\) 的 Laurent 多项式，\(r\) 是常数。
于是计算到 \(n=N\) 仅需基函数到 \(N+5\) 以及普通前缀和。
程序按每个 \(L^j Z^k T^l\) 精确检验所有 \(n<-1\) 的系数消失。
对固定字表所需的有理运算次数与 \(N\) 线性增长。

## 为什么三列都在 1 处奇异

在正实轴 \(z\uparrow1\) 时，PS 的 GPL 沿虚轴趋向无穷。
字母有界，沿该路径每次积分至多多出一个对数。
故不含 \(1/(1-z)\) 的项乘 \(1-z\) 后都趋于零。对 SS，
同一结论由上述实函数直接得到。只需核对带简单极点的项。

PP 的 \(M^3\) 极点系数是 \(-4/9\)，其余极点至多含二次对数。
PS 带极点的字长至多为二。对 \(j=1,2\)，所有非零极点系数来自 PS，
分别为 \(-68/27-(32/9)E_{(1)}\) 和 \(8/9\)，其中 \(E_{(1)}=-M/2\)。
[测试](../tests/v20ffcol_check.py) 直接核对了这些极点系数。因此

\[
 \begin{aligned}
 (1-z) C_0(z)&=-\tfrac49 M^3+O(M^2),\\
 (1-z) C_1(z)&=\tfrac{16}{9}M-\tfrac{68}{27}+o(1),\\
 (1-z) C_2(z)&=\tfrac89+o(1).
 \end{aligned}
\]

每一列在 \(z=1\) 都有不可去的奇点。结合上述单位圆盘内的收敛性，
扣除 Laurent 主部后每列的 Taylor 半径都恰好是 1。

## 可计算的界

先给一个不依赖截断阶数的 Cauchy 圆周界。
下表是各基函数 Taylor 系数模的统一上界。
对 \(M^3\) 用 \(H_{n-1}^2\le(n-1)\zeta_2<2n\)。
对 \({\rm Li}_2 M,{\rm Li}_2u\) 用卷积及 \(\zeta_2<2\)。

| 基函数 | 上界 |
|---|---:|
| \(1,M,{\rm Li}_2,{\rm Li}_3,S,u,E_w,O_w\) | 1 |
| \(M^2,{\rm Li}_2 M,{\rm Li}_2u,g\) | 2 |
| \(R\) | 3 |
| \(b\) | 4 |
| \(M^3\) | 6 |

将上界乘以 \(2^{k+l}\) 控制 \(Z^kT^l\)，再分别乘 \(\sum_i |P_i|\) 和
\(|r|\)，同列求和给 \(A_j,B_j\)。数值以精确有理数写入表中。
对 \(n\ge0,\ 0<t<1\) 有

\[
 |c_{n,j}|\le A_j+B_j(n+1),\qquad
 \max_{|z|=t}|C_j(z)-c_{-1,j}/z|\le\frac{A_j}{1-t}+\frac{B_j}{(1-t)^2}.
\]
\[
 \left|\sum_{n>N} c_{n,j}z^n\right|
 \le\frac{t^{N+1}}{1-t}
 \left(A_j+B_j\left(N+2+\frac{t}{1-t}\right)\right),\qquad |z|=t.
\]

### 用二阶差分收紧尾界

多项式前因子的各项会显著抵消。为保留这些抵消，先对整列取差分，
再围绕 \(z=1\) 展开差分后的前因子。记
\(\Delta f_n=f_n-f_{n-1}\)。每个基函数的微分式可写为

\[
 (\lambda D+\gamma-\delta z) f
    =\sum_{u\prec f}(\alpha_u+\beta_u z)u,
 \qquad \lambda+\gamma-\delta>0 .
\]

程序的 `_equations()` 给出全部三角递推。除 PS 的式子外，
\(D M=-z,\ D{\rm Li}_2=-(1-z)M,\ D R=z{\rm Li}_2+(1-z)M^2/2\)。
令 \(\mathcal J=2D+1-z\)，则
\(\mathcal J(u,g,Mu,b,{\rm Li}_2 u)=(1,2(1-z)u,M-2zu,(1-z)(g+Mu),{\rm Li}_2-2(1-z)Mu)\)。
这些恒等式独立重现上面的逐项公式。

给定差分阶 \(d\ge1,\ N\ge4+d\)，取 \(m=N+1-4-d\)。
从精确的第 \(m\) 项出发，按三角顺序置
\(K_u=|\alpha_u|+|\beta_u|\)，并计算

\[
 V_f(0)=\max\left(|f_m|,\frac{\sum K_u V_u(0)}{\lambda+\gamma-\delta}\right),\quad
 V_f(h)=\frac{(\lambda h+\gamma-\delta)V_f(h-1)+\sum K_u V_u(h-1)}
                   {\lambda(m+h)+\gamma}.
\]

第一式利用
\((\lambda n+\gamma)f_n=(\lambda(n-1)+\delta)f_{n-1}
+\sum(\alpha_u u_n+\beta_u u_{n-1})\)
归纳得 \(\sup_{n\ge m}|f_n|\le V_f(0)\)。
把微分式乘 \((1-z)^{h-1}\)，对 \((1-z)^{h-1}f\)
求导后移项，即得 \(\sup_{n\ge m+h}|\Delta^h f_n|\le V_f(h)\)。

把 \(z^5(1-z)^d[P(z)+r/(1-z)]\) 展成
\(\sum_{h=0}^{9+d}p_h(1-z)^h\)。同一基函数先合并再取模。
因 \(n>N\) 时 \(n+5\ge m+9+d\)，故 \(\sum_h |p_h|V_f(h)\)
控制这个基函数对 \(\Delta^d c_{n,j}\) 的贡献。
所有项求和并计入常数后得到 \(U_{j,d}\)。
对 \(0\le h<d\) 直接在 \(N\) 处精确求出差分，再取有理上界
\(U_{j,h}\ge|\Delta^h c_{N,j}|\)。所有上界均向上取整成二进制有理数。
迭代几何求和给出

\[
 \left|\sum_{n>N}c_{n,j}z^n\right|
 \le\frac{t^{N+1}}{1-t}\sum_{h=0}^{d}\frac{U_{j,h}}{(1-t)^h}.
\]

例如 \(d=2\) 时，
\(|c_{N+k,j}|\le U_{j,0}+kU_{j,1}+k(k+1)U_{j,2}/2\)。
默认取 \(d=2\) 与前述统一界中较小者。给实际分布估计尾项时，
将三列分别乘 \(1,|L|,|L|^2\) 后相加。

## 验证和复现

[检查记录](../results/v20ffcol_check.json) 保留 9 个全角球与截断和的比较。
在 \(N=320\) 时部分点的结果如下，表内尾界向上取整。

| \(z\) | 截断和与全角值差的绝对值 | 总尾界 |
|---:|---:|---:|
| 0.75 | \(5.328\,10^{-38}\) | \(5.46\,10^{-38}\) |
| 0.90 | \(3.4533\,10^{-12}\) | \(3.56\,10^{-12}\) |
| 0.95 | \(2.3973\,10^{-4}\) | \(2.50\,10^{-4}\) |
| 0.99 | \(724.09\) | \(1024\) |

在 \(z=0.99\) 附近，320 阶截断仍有明显误差。
较小 \(z\) 处的差若低于全角球的计算精度，记录只说明区间相交。
全部 322 个 \(j=2\) 系数均与 [旧投影](../src/v20nineflseries.py)
逐项精确相等。另核对了两行端点结果、从 \(N=328\) 重算的共同前缀、
98 个微分方程给出的基函数系数，以及以 \(24,320\) 为起点的二阶差分界。

在项目根目录运行

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
python src\v20ffcol.py
python tests\v20ffcol_check.py
```

命令行传入其他非负整数 \(N\) 时，程序把新表单独写入
`results/v20ffcol_nN.json`，保留 320 阶归档。
