# 双胶子探测的有限 GPL 表示

沿用 [si3cut.md](si3cut.md) 的 \(S_{gg}(z)\) 及 \(p,q,r,m,k\)。这里给出与对数矩级数不同的解析形式。结果采用递归字表表示，所有字权至多五。以下仅对 \(0<z<1\) 取物理解。约定
\[
 G(a,W;r)=\int_0^r\frac{ds}{s-a}G(W;s),\qquad G(\varnothing;r)=1.
\]
全零字为对数幂除以阶乘。碰到端点时用相同变量的常数切向正则化。不同部分分式单项的发散必须合起来抵消。

## 第一次积分

径向字母按编号从 0 起依次为
\[
 c=(0,1,1/m,1/p,1/q,1/(zp),1/(zq)).
\]
记 \(g_i=G(c_i;r)\)。所有有限角度函数均可直接写成这个字母表的字与四个对数 \(\ln p,\ln q,\ln m,\ln(1-z)\) 的乘积。常用的转换为
\[
 \ln t=g_4,\quad \ln u=g_3,\quad \ln s=\ln m+2g_0,\quad \ln v=g_1+g_2,
\]
\[
 D_1=g_5+g_6-\ln(1-z),\quad
 D_2=\ln p+g_6-g_4-\tfrac12\ln m,\quad D_3=\ln q+g_5-g_3-\tfrac12\ln m .
\]
三角形中的 \(G_A=\ln r\ln(1-Ar)+\operatorname{Li}_2(Ar)\) 恰为 \(G(1/A,0;r)\)。抽去三角形和其割中共同的 \(1/[r(1-m)]\) 交给有理权处理。对每个 \(-L(X)=-\operatorname{Li}_2(1-X)\)，利用 \(X(0)=1\) 及 \(d[-L(X)]=\ln X\,d\ln(1-X)\) 在 \(\ln X\) 各字前添字母即可。具体的 \(d\ln(1-X)\) 展开如下。表中 \(i\) 代表 \(dr/(r-c_i)\)。

| \(X\) | 核的有符号和 |
|---|---|
| \(v/t\) | \(0+6-4\) |
| \(v/u\) | \(0+5-3\) |
| \(1/t\) | \(0-4\) |
| \(1/u\) | \(0-3\) |
| \(v/(tu)\) | \(2\cdot 0-4-3\) |

si3radial.py 先对各项作 shuffle。含 \(r^5(pq)^2(1-m)/(1-zp)\) 的有理系数只含多项式、\(c_1,c_2,c_5,c_6\) 的单极点，以及 \(c_5,c_6\) 的二重极点。全程在 \(\mathbb Q(p,z)\) 上作部分分式，设
\(J_n(W)=\int_0^1 dr\,r^nG(W;r)\)。
对于 \(n\ge0\)
\[
 (n+1)J_n(a,W)=(1-a^{n+1})G(a,W;1)-\sum_{j=0}^n a^{n-j}J_j(W).
\]
单极点直接在字首添字母，二重极点则有
\[
 \int_0^1\frac{G(a,W;r)}{(r-c)^2}dr=
 -\frac{G(a,W;1)}{1-c}+
 \frac{G(c,W;1)-G(a,W;1)}{c-a}.
\]
若 \(a=c\)，第二项改为降一权的同一二重极点积分。空字直接给 \(-1/(1-c)-1/c\)。最后用 shuffle 去掉端点字的首 1 与尾 0。

结果保存在 si3radial.json 的 words 中，共 683 项，各权 \(0,1,2,3,4\) 的项数为 1、9、46、234、393。每项 \([W,L,[A,B]]\) 表示
\[
 \frac{A(p,z)}{B(p,z)}G(c_W;1)\prod_{\ell\in L}\log\ell .
\]
其中多项式中的 \([a,b,i,j]\) 表示 \((a/b)p^iz^j\)，字符串 L 的 c 表示 \(1-z\)。每个系数都已含完整测量、Jacobian 和折叠因子。用这个字表直接取值时应避开个别系数的可去奇点。

## 第二次积分的有限递推

令 \(F_i(p)\) 为上述字和对数的乘积，补齐微分后出现的低权项。用 [si3small.md](si3small.md) 的端点字微分关系，\(z\) 固定时得到
\[
 dF_i=\sum_{j<i,b}D_{ijb}F_j\,d\ln f_b,\qquad
 f=(p,p-1,zp-1,zp^2-2zp+1,zp^2-2p+1,
 zp^2-(1+z)p+z,z^2p^2-(1+z)p+1).
\]
这些多项式涵盖 \(c_i-c_j\) 和所有径向有理系数的分母。si3connect.py 从原字生成 si3connect.json，给出 739 个基元及 3634 个非零有理数。connection 第 \(i\) 行的四元组 \([j,b,n,d]\) 给 \(D_{ijb}=n/d\)，basis 与径向字采用同一记法，coeff_order_poles 的第一列为径向系数所乘的基元编号，其余列为七种因子在分母中的幂次。机器可读 factor 字符串中 x 指 \(p\)。

在 \(0\le p\le k\)，出现的奇点只有 \(0,k\) 和
\[
 h=\frac{2z}{1+z+\sqrt{(1-z)(1+3z)}}.
\]
\(h\) 对应 \(c_6=c_3\)，\(k\) 对应 \(c_5=c_6\)。它们是径向部分分式造成的表观奇点，原被积函数在两点光滑。将外区间切成 \([0,h]\) 与 \([h,k]\)。在每段 \([a,b]\) 内取 \(P=(a+b)/2\)，边界 \(F_i(P)\) 由上节的有限径向字直接给出。外层 GPL 的基点改取 \(P\)，记 \({\cal G}_P(\rho,W;p)\) 的核为 \(dp/(p-\rho)\)，空字为 1，其它字在 \(P\) 为零。对每个 \(F_i\)，定义
\[
 E_i=\{(\varnothing,F_i(P))\}
 \ +\!\!\sum_{j,b,\rho:f_b(\rho)=0}\! D_{ijb}\,(\rho\star E_j).
\]
这里 \(\rho\star\) 在每个字前加一个字母，相同字的系数相加。微分严格降低权重，故递推终止。将字表 \(E_i\) 按 \({\cal G}_P\) 取值就得到 \(F_i(p)\)。

记 683 项中的有理系数按基元并入 \(R_i\)，其它初值为零。按 \(i\) 降序作 Hermite 约化
\[
 R_i=B_i'+\sum_b A_{ib}/f_b,\qquad \deg A_{ib}<\deg f_b,\qquad
 R_j\leftarrow R_j-B_i\sum_bD_{ijb}f_b'/f_b\quad(j<i).
\]
对于 \(g/f^m\) 的 \(m>1\)，取
\(\beta=-g(f')^{-1}/(m-1)\bmod f\)，
把 \(\beta/f^{m-1}\) 放入 \(B_i\)，减去其导数使极点阶数至少降一次。多项式部分按普通原函数积分。此算法只使用有理运算，对任意固定内部 \(z\) 可在系数域 \(\mathbb Q(z)\) 上定义。si3hermite.py 对输入有理 \(z\) 使用精确有理多项式，并逐行检查导数恒等式。

因此每段的贡献是下列有限原函数在两端的常数项之差
\[
 \boxed{\displaystyle
 {\cal S}(p)=\sum_i B_i(p)F_i(p)+
 \sum_{i,b,\rho:f_b(\rho)=0}
 \frac{A_{ib}(\rho)}{f'_b(\rho)}
 \,{\cal G}_P(\rho\star E_i;p).}
\]
\({\cal G}_P\) 对字的线性组合线性延拓。若 \(B_i\) 在端点有 \(n\) 阶极点，常数项要保留 \(F_i\) 展开至 \(n\) 阶。外层最多新添一个字，故含边界系数的总权至多五。共轭根按对取值，实区间沿段内实路径，不穿越任何极点。最终答案是两段之和。该式与 683 项字表、739 行连接一起定义有限 GPL 结果，不需要新的积分常数。这里未将所有字组合平铺打印。

## 复算与数值路径

si3radialcheck.py 用路径分拆和 Taylor 递推评价径向 GPL。若中间点为 \(d\)，路径前半段从 0 到 \(d\)，后半段反向从 1 到 \(d\)，对应反序字、字母 \(1-c_i\)、符号 \((-1)^{|W|}\)。选择末段长度不超过非零奇点距离的一半，分片 Taylor 收敛。六个点 148 阶与使用原矩阵、原三角形的 120 阶 Gauss 积分最大绝对差 \(1.40\times10^{-14}\)。

si3gpl.py 直接按同一个 739 行系统和原 \(R_i\) 计算上述原函数的端点差，避免数值上单独求 Hermite 系数的相消。它使用幂级数及 Frobenius 递推，和 si3hermite.py 的精确代数检查分开。取局部变量 \(p=e+dT\)，\(T=1\) 处由径向字或上一个 Taylor 片给出，\(T=0\) 为端点。已知低权行后若 \(T\,dF_i/dT\) 的 \(T^n\ln^\ell T\) 系数为 \(a_{\ell n}\)，则
\[
 y_{\ell+1,0}=a_{\ell 0}/(\ell+1),\qquad
 y_{\ell n}=(a_{\ell n}-(\ell+1)y_{\ell+1,n})/n\quad(n>0).
\]
\(y_{00}\) 由匹配给出。把 \(R_i F_i\) 的 Laurent 展开乘 Jacobian 后，逐个 \(T^j\ln^\ell T\) 取端点原函数差 \((-1)^\ell\ell!/(j+1)^{\ell+1}\)，\(j=-1\) 取常数项零。这里日志的 Arb 半径不含有限级数截断误差。接近端点时需增大截断和工作精度。


三处有理点 1/100、1/2、99/100 逐行 Hermite 重构均通过，各余 683 个边界有理函数和 1409 个简单分式系数。si3hermitecheck.py 直接把约化后的简单分式代入递推，另算所有边界项在两端的常数项。1/2 处 114 阶得 0.00953974759835389553073053537357987，与三区对数矩级数差约 1.29e-32。1/100 处将约化后的简单分式取至 152 阶、工作精度增至 96 位，得 0.06154835858320195056075942683276，与三区级数差 1.49e-28。

九点 si3gplcheck.json 使用未做 Hermite 的原有理系数，78 位工作精度，分别截断至 76、114 阶。114 阶相对三区对数矩级数的最大绝对差为 2.32e-13，出现在 0.01。其余八点绝对差均小于 6e-19。0.01 在 76 阶时误差仍有 0.019，主要困难是径向表系数中同时有 p 和 z 的高阶负幂。禁止将低阶截断或 Arb 的取整半径视为实际精度。各数值比较共享同一输入矩阵，独立树乘盒及旧 Sobol 的检查另见 si3cut.md。

从已生成的 si3matrix.json 和 si3series.json 开始复算，依赖和环境变量与 si3cut.md 一致。九点连接的 76、114 阶合计用时约 188 秒，单线程。

~~~sh
python src/si3radial.py
python src/si3radialcheck.py
python src/si3connect.py
python src/si3gplcheck.py 76 114
python src/si3hermite.py 1/2 1/100 99/100
python src/si3hermitecheck.py
python tests/si3test.py
~~~

例如对其它有理参数，可由精确分式递推再计算 GPL，数值截断应自行加阶检查。

~~~python
from si3hermite import reduce, rat
from si3gpl import solve
coeff = reduce(rat("37/100"))
print(solve("0.37", 120, 82, hermite=coeff))
~~~
