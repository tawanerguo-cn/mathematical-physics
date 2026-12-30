# 共用两条腿的两个三体分母，四粒子夸克树

取 [喷注输入](../results/v20jet4_rows.jsonl.gz) 的 \(I=(7,13)\)，即内部传播子 \(012,023\)。两探测器为 \(0,1\)。\(J=\varnothing,(7),(13),(7,13)\) 依次含 1740、1309、1309、548 项。[精确结果](../results/v20jetmix.json) 按 \(b=-\epsilon,\ h=1+b\) 展开至一次项。已含 [喷注归一化](v20k2.md) 的 \(8e^{-3\gamma_E b}/[h\Gamma(h)^3]\) 和两个角测度，不含其它 \(I\)。

|颜色|\(b^{-4}\)|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|\(b^1\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|0|0.125499|−0.845921|0.597492|24.301908|−198.938046|
|FFA|0|2.304557|−32.702235|243.271102|−1284.245665|5533.599311|
|FAA|1/2|−8.454487|77.501713|−532.576147|3199.605073|−18306.511695|
|FFf|0|0|0|0|0|0|
|FAf|0|8/9|−15.666667|159.957878|−1257.949853|8613.550307|

五极为零。三极从上到下分别为
\[
 \frac{238}9-\frac{8\pi^2}3,\quad
 -\frac{151}3+\frac{16\pi^2}3,\quad
 \frac{1625}{144}-2\pi^2,\quad 0,\quad\frac89.
\]

## 一、先积靠外的一条腿

设 \(q=x_0+x_2,\ t=x_0/q,\ Y=1-t,\ R=x_1/q,\ S=x_3/q,\ T=1+R+S\)。因而 \(q=1/T\)。取 \(p_0=0,p_1=e,p_2=u,p_3=v,\ e^2=1\)，并记 \(D=u^2,\ E=(u-e)^2\)。第二个积分点用 \(v=\sqrt D\,w,\ L=w^2,\ M=(w-\hat u)^2\)。去掉共同 \(q^2\) 后两个角分母为
\[
 F_7=tY(D+p+k E),\qquad
 F_{13}=D[tY+S(tL+Y M)],\qquad p=R/Y,\quad k=R/t .
\]
原分子的 \((v-e)^2\) 最多一次，绕 \(\hat u\) 旋转平均后代成
\(1+DL-(1+D-E)(1+L-M)/2\)。
因此 \(w\) 的积分就是 [独立三体角核](v20jetind.md) 的第二腿，提出 \(\Gamma(b)\Gamma(1-b)\) 后只需 \(P_S,G_{Y,S},G_{t,S}\)。测度 \(D^h\) 连同 \(F_{13}^{-1}\) 还给 \(D^b\)，这个非整数幂必须带入 \(u\) 积分。

## 二、带非整数幂的角积分只有四个分量

[有限分子程序](../src/v20jetmix.py) 记 \(\langle f\rangle=\int d^{2h}u\, f\,\Gamma(h)/[\pi^h\Gamma(2b)\Gamma(1-2b)]\)。定义
\[
 A_m=\left\langle\frac{D^{b-m}}{D+p+kE}\right\rangle,\quad
 K_m=\left\langle\frac{D^{b-m}}{E(D+p+kE)}\right\rangle .
\]
用
\[
 Z=\langle D^{b-1}/E\rangle,\quad U=(1+k)A_0,\quad
 V=(p+k)A_1,\quad L_*=(1+p)K_0-U .
\]
\(Z=3\Gamma(1+b)^2/[\Gamma(1-b)\Gamma(1+3b)]\)。解析积分得
\[
 A_m=(-1)^{m+1}\frac{[(p+k)/(1+k)]^{2b-m}}{1+k}
 \,{}_2F_1(m-2b,1-m+2b;1+b;z),\qquad
 z=\frac{k^2}{(1+k)(p+k)}=\frac{YR}{t+R}.
\]
用一条 Feynman 参数合并 \(D\) 和角分母即可，非正幂从收敛域延拓。这个公式连同以下关系覆盖表内所有指标
\[
 \begin{aligned}
 (1-b) A_2&=\frac{1+k}{(p+k)^2}
 \left[(4b-1)(1-2z)V+3b U\right],\\
 p K_1&= Z-k A_1-K_0,\qquad
 \left\langle\frac{D^{b-m} E}{D+p+kE}\right\rangle
 =-\frac{A_{m-1}+pA_m}{k}\quad(m=1,2).
 \end{aligned}
\]
第一行从相邻的 Gauss 函数或动量分部积分得到。第二行直接消去分母，丢弃无尺度项。

置 \(C=(p+k)/(1+k)\)。将 \(A_0,A_1\) 写成 \({}_2F_1(-2b,2b;1+b;z)\) 和它的导数给出
\[
 \frac{d}{b}\binom UV=
 \left[
  2I\,d\log C+
  \frac12\begin{pmatrix}1&1\\-3&-3\end{pmatrix}d\log z+
  \frac12\begin{pmatrix}3&-1\\3&-1\end{pmatrix}d\log(1-z)
 \right]\binom UV.
\]
由 \(\partial_k K_0=\partial_p A_0\)，再对 \(u-e\) 作分部积分，
\[
 (1+p)\partial_p K_0=(3b-1)K_0+b(A_1-K_1)+(1+k)\partial_p A_0.
\]
因此最后一个分量也有纯对数方程
\[
 \frac{dL_*}{b}=(L_*+U)d\log[p(1+p)^2]+(V-Z)d\log p
   +U\,d\log[(1+k)^4/k]-V\,d\log k.
\]
这一步把原来共用一条角边的两个三体分母化为四维系统与二维系统的张量积。

## 三、能量积分

[有理递推](../src/v20jetmix_reduce.py) 的初始列为
\[
 H=(tYR)^{2b}T^{-8b}(Z,U,V,L_*)^T\otimes(P_S,G_{A,S})^T ,
 \qquad A=Y\text{ 或 }t .
\]
角权与外部因子的乘积为
\[
 \frac{4 e^{-3\gamma_E b}\Gamma(1+2b)\Gamma(1-2b)\Gamma(1-b)}
 {(1-b^2)b^2\Gamma(1+b)^2}.
\]
这里把 \(A_2\) 的 \(1/(1-b)\) 提到所有项外面。程序相应给其它项乘 \(1-b\)。有理部分归并成 3012 项，含 \(T^{-5}\)。沿用 [三层对数递推](v20jetind.md)，每层用到的根为
\[
 \begin{array}{c|c}
 R&0,-1,-t,t-1,-1-S\\
 S&0,-1,-t,t-1\\
 t&0,1,1/2 .
 \end{array}
\]
两次正半轴积分后各得到一个 160 维系统。保留有理系数到 \(b^6\) 足够确定最终的 \(b^1\)。[中间表](../results/v20jetmix_rows.json) 包含普通的三个核和下文的端点导数核。

### 左端的边界

[边界程序](../src/v20jetmix_boundary.py) 在 \(t\to0\) 对 \(R,S\) 分别取固定尺度或 \(O(t)\)。固定 \(R\) 时，第一腿的两个解支为
\[
 \begin{aligned}
 R^{2b}(Z,U,V,L_*)^T
 \sim{}&\frac Z3 R^{2b}(3,1,3,-1)^T\\
 &+H_b t^b[R(1+R)]^b(0,-1,-1,2)^T,\\
 H_b={}&\frac{2\Gamma(1+b)\Gamma(1-b)}
              {\Gamma(1+2b)\Gamma(1-2b)}.
 \end{aligned}
\]
它们由 Gauss 连接及 \(u\to e\) 的局部积分得到。\(R=t w\) 时 \(p\to0,k\to w\)，故 \(L_*=Z-U-V\)。令 \(\xi=w/(1+w)\)，把 \(w^{2b}\) 吸入 \(U,V\) 后，两个留数为
\[
 4I+\tfrac12\begin{pmatrix}1&1\\-3&-3\end{pmatrix},\qquad
 -2I+\tfrac12\begin{pmatrix}3&-1\\3&-1\end{pmatrix}.
\]
初值为 \(\xi^{4b}(-1,1)^T\)。需要的两个核为 \(dw/w,dw/(1+w)\)，由零端相减和导数关系求出。常数 \(Z\) 这一列直接作 Beta 积分。

固定 \(S\) 或 \(S=t w'\) 的展开见 [独立三体边界](v20jetind.md)。当两者同时软化，\(T\) 的首项为 1，取两列外积。只软化一个时，另一个正半轴得到一个 Beta 函数。两者都固定时，把 \(R,S\) 分别换为 \(u/(1-u),v/(1-v)\)。共同因子为 \(u^{cb}v^{db}(1-u)^{6b}(1-v)^{6b}(1-uv)^{-8b}\)，\(c,d\) 各取 1 或 2。先积 \(u\) 的 \(du/u\) 与 \(du/(1-u)\) 两个核，再用 \(v\) 的两留数
\[
 \begin{pmatrix}-c&6\\c&-6\end{pmatrix}+dI,\qquad
 \begin{pmatrix}0&0\\-c&-2\end{pmatrix}+6I,
\]
及零端常数 \(B(cb,6b)(6,c)^T/(6+c)\)。程序逐个核验所有 \(t^{\rho b}\) 首项都是零端留数的特征向量。


### 右端常数和表观极点

[精确程序](../src/v20jetmix_exact.py) 令 \(Y=1-t\)，中点按两半区间传输，逐 \(J\) 逐色验证 \(t=1/2\) 的加权留数为零。右端和独立角分母有一处实质差别。记右端留数为 \(M\)，\(M\) 有半单零特征值。\(A=Y\) 时，\(Y\to0\) 的第一腿含
\[
 (Z,U,V,L_*)\sim [R/(Y(1+R))]^{2b}(0,-1,1,2)+\cdots,
\]
第二腿 \(G_{Y,S}\) 则含 \(S^{2b} bB(b,b)\)。外部 \(Y^{2b}\) 与第一腿相消，留下常数。将这个向量代入初始表，七组可能的 \(Y^{-1}\) 系数在有理函数层面均消失，但分拆后的单个简单极积分仍须保留其延拓。

对整组先乘 \(Y^{b\delta}\)。它只改变最后一层留数 \(M\mapsto M+\delta I\)。令 \(U_0,D_0\) 分别是 \(M\) 的右零空间列基和左零空间行基，以
\[
 \Pi=U_0(D_0U_0)^{-1}D_0,\qquad
 (M+\delta I)^{-1}=\delta^{-1}\Pi+(M+\Pi)^{-1}-\Pi+O(\delta)
\]
分开极点和常数。设 \(V\) 是以 \(2Y\) 写出的右端初值。右端核 \(b\,dt/(t-1)\) 提供 \(-\Pi V/\delta\)。在权 \(w(0)\) 下逐组核验 \(w(0)\Pi V=0\)，因而初值的共同因子 \(2^{-b\delta}\) 不产生有限项。分部积分的权本身也依赖 \(\delta\)，须加上 \(-w'(0)\Pi V\)。在中间表中，编号 480 以上的 952 个系数是这项的导数权。另一个方向 \(A=t\) 的右端投影本身为零。程序还逐阶核验了未调节时总导数的边界差为 \(\Pi V\)。

## 四、两种独立复算

[角积分验证](../src/v20jetmix_angles.py) 直接用 Gauss 函数算 \(A_m\)。另一积分从 Feynman 参数恒等式
\[
 K_m=-\int_k^\infty \partial_p A_m(p,g)\,dg
\]
求出。右端相当于先对 \(g\) 积分 \((D+p+gE)^{-2}\)。换 \(g=[k+p/(1+p)]/s-p/(1+p)\)，对 \(s=0\) 作 Gauss 连接，先拆开两个非整数解支再积分。另一角的标量、矢量和二阶矩分别用 Feynman 合并后的移位积分。按原 4906 条分子逐项比较。[三组参数](../results/v20jetmix_angles.json) 的 16、40 阶最大缩放差均小于 \(3.23\times10^{-12}\)。径向幂使用维数延拓。

[能量验证](../src/v20jetmix_check.py) 直接回到四个分数，不使用正半轴 IBP、传输边界或交错多重 zeta 化简。按四个分数大小分 24 区。对 \(x_0,x_1,x_2\) 自身的六个排序，以中值除最大值、最小值除中值为 \(a,d\)，四维角方程的字母为 \(a,d,1+a,1+d,1+ad,1+a+ad\)。在 \(a=0\) 先沿 \(d\) 积，再固定 \(d\) 沿 \(a\) 积，用 \(d/(1+d),a/(1+a)\) 展开的自变量均不超过 \(1/2\)。角初值在各排序角点只需两个解支，分别是

|最小分数|常数支|非整数幂支|
|---|---|---|
|\(x_1\)|\(Z(1,0,0,1)\)|\(d^{2b}(0,-1,1,0)\)|
|\(x_0\)|\(Z(1,1/3,1,-1/3)\)|\(H_b d^b(0,-1,-1,2)\)|
|\(x_2\)|\(Z(1,0,0,1/3)\)|\(d^{-2b}(0,-1,1,2)\)|

这些值由 \(A_m\) 的 Gauss 公式及 \(K_0\) 的参数积分在大小排序角点取首项得到。第二腿按不完全 Beta 的近端或远端连接拆成解析支。把所有非整数幂单独提到测度中，剩余光滑部分按移位 Legendre 求积。遇到 \(z^{\alpha-1}\) 的 \(\alpha=0\) 表观极点，使用第 \(j\) 个多项式 Mellin 矩的常数项 \(-2(-1)^j H_j\)，其中 \(H_j\) 是调和数。逐点有理消极保证不会更改有限部。

以 \(|b|=.032\) 的 24 点复圆对每一组每个颜色独立提取 \(b^{-5}\) 至 \(b^1\)，[11、17、23 阶结果](../results/v20jetmix_check.json) 的最大缩放差依次小于 \(3.81\times10^{-3},1.06\times10^{-5},3.38\times10^{-8}\)。缩放差用 \(|\Delta|/(1+|\mathrm{ref}|)\)，用于交叉复核。

将 build/lib 和 src 放到 PYTHONPATH 后，依次运行 python src/v20jetmix_reduce.py、python src/v20jetmix_exact.py、python src/v20jetmix_angles.py、python src/v20jetmix_check.py 和 python tests/v20jetmix_test.py 可重建。最后一个[回归](../tests/v20jetmix_test.py) 包含右端首项的独立有理消极断言。

