# 同味交换单泡的解析小角极限

本页计算 [exch.md](exch.md) 中剥掉 \(C_F(C_A-2C_F) T_F n_f\) 的物理交换插泡项，取 \(\mu=Q\)。不涉及参考程序的补边核。定义 \(b=\lim_{z\to0}z B_{\rm X}(z)\)。解析结果为
\[
 \boxed{zC_{\rm X}(z)=\frac43 b\ln z+c+o(1)},\quad
 b=\frac{8011}{1728}-\frac{43}{72}\pi^2+\zeta_3,
\]
\[
 \boxed{c=-\frac{1342643}{31104}-\frac{59}{540}\pi^4
          +\frac{1159}{432}\pi^2+\frac{415}{18}\zeta_3}
 =0.383865081210107036588284745739\ldots .
\]
一般尺度时 \(c\to c-4bL/3\)。该项的两种色系数增量分别为 \(-2 C_{\rm X}, C_{\rm X}\)。整套 NNLO 在这两种颜色下还有其他项。

## 1. Mellin 极点来自三共线

设 \(\tau=s_{234}\)，所有不变量均用 \(Q^2\) 归一化，令
\[
 (s_{12},s_{13},s_{14})=(1-\tau)(A,B,C),\qquad
 (s_{23},s_{24},s_{34})=\tau(D,E,J),\qquad
 A+B+C=D+E+J=1 .
\]
则 \(x_1=1-\tau\) 且
\[
 (x_2,x_3,x_4)=(1-\tau)(A,B,C)+\tau(1-J,1-E,1-D).
\]
四体相空间分解成 \(1+(234)\) 和 \((234)\to 2+3+4\)，由两体反冲和三体 Dalitz 测度给出
\[
 (16\pi^2)^2\frac{d\Phi_4}{\Phi_2}=(1-\tau)\tau d\tau\,
 dD\,dJ\,\frac{d\Omega}{4\pi}
 =(1-\tau)\tau d\tau\,
 \frac{dA\,dC\,dD\,dJ}{\pi\sqrt{4AJCD-(AJ+CD-BE)^2}}.
\]
这里全部分量非负且根号下为正。第二个表示可由在 \((234)\) 静系固定三体构型、对腿 1 的方向投影得到。它在 \((A,C)\leftrightarrow(J,D)\) 下对称，所以也能固定 \(A,C\)，用另一个均匀球面参数化 \(D,J\)。定义
\[
 u=1-C,\quad v=1-A,\quad w=1-B,\quad Z=\frac{B}{uv},\quad
 k=\frac{1+B^2}{2uv},\quad X=\frac Bv,\quad Y=\frac Bu .
\]
直接对有理天线取极限得
\[
 H=\lim_{\tau\to0}\tau^2 C_4^0
 =-2-\frac DJ-\frac JD+\frac{X+kv}J+\frac{Y+ku}D-\frac{kB}{DJ}.
\]
[exch_small.py](../src/exch_small.py) 符号检验该等式和两种方向参数化的 Gram 行列式。

取小角投影 \(\int_0^1 dz\,z^\nu(1-z)C_{\rm X}(z)\)。因 \(1-z_{1i}=O(\tau)\) 对固定能量分数成立，含腿 1 的硬对不产生 \(\nu=0\) 处极点。其余对的 \(z_{ij}=\tau d_{ij}/(x_i x_j)\)，取 \((y_2,y_3,y_4)=(A,B,C)\) 与 \((d_{23},d_{24},d_{34})=(D,E,J)\)。单共线区域无共同的劈裂传播子，干涉的单共线幂至多为逆平方根。单软夸克及不同配对的双软区域在此加权测量下同样可积，具体见 [有限性讨论](exch.md)。在三共线内部若进一步逼近单共线方向，分子亦约去表观的简单极点，乘对数仍可积。因此 \(\nu=0\) 处的奇异项可从 \(d\tau/\tau\) 的首项提取。为保留单极点，测量因子 \((d_{ij}/(y_i y_j))^\nu\) 必须展开至一次。记括号为在 \(A,C\) 单纯形上积分并在条件球面上平均，定义
\[
 W=AB+AC+BC,\qquad p=\langle WH\rangle,\qquad
 j=\left\langle H\sum_{2\le i<j\le 4} y_i y_j
 \left[\ln(DJ)+2\ln\frac{y_i y_j}{d_{ij}}\right]\right\rangle.
\]
利用 \(\ln(s_{23}s_{34})=2\ln\tau+\ln(DJ)\)，得到
\[
 \int_0^1 dz\,z^\nu(1-z) C_{\rm X}(z)
 =-\frac13\left[-\frac{2p}{\nu^2}+\frac{j-10p/3}{\nu}\right]+O(1).
\]
故 \(b=-p/2\)，\(c=-(j-10p/3)/3\)。

## 2. 解析平均两个角

固定 \(A,C\)，第一种方向取
\[
 D=ut,\qquad J=v\left[Z+(1-2Z)t+2\sqrt{t(1-t)Z(1-Z)}\cos\phi\right],
\]
测度为 \(dt\,d\phi/(2\pi)\)。先对 \(\phi\) 积分，因 \(\langle1/J\rangle_\phi=1/(v|t-Z|)\) 前的分子有 \(t-Z\) 因子，用 \(\sigma=\operatorname{sgn}(t-Z)\) 写成
\[
 \langle H\rangle_\phi=-2+(2Z-1)\frac vu-\sigma\frac uv+(1+\sigma)\frac kt .
\]
因此条件平均 \(H_0=\langle H\rangle_\Omega\)，\(H_D=\langle H\ln D\rangle_\Omega\) 分别为
\[
 H_0=-2+(2Z-1)(u/v+v/u)-2k\ln Z,
\]
\[
 H_D=(\ln u-1)H_0+(2uZ/v-2k)\ln Z-k\ln^2 Z .
\]
交换 \(A,C\) 即给 \(H_J\)。

为求 \(H_E\)，令 \(R=D+J=1-E\)，把核写成
\[
 H=-\frac{(R-X)(R-kv)}{JR}-\frac{(R-Y)(R-ku)}{DR}.
\]
第二种方向取 \(E=wt\)，\(J\) 与第一种方向的表达式相同但 \(Z\to C/(wv)\)。于是
\[
 \langle H\rangle_\phi=w\left[
 \left(\frac1v-\frac{k}{1-wt}\right)\operatorname{sgn}\left(t-\frac C{wv}\right)
 +\left(\frac1u-\frac{k}{1-wt}\right)\operatorname{sgn}\left(t-\frac A{wu}\right)\right].
\]
在两处跳跃点分段，乘 \(\ln(wt)\) 后积分，用二重对数的反射恒等式化简，得到 \(H_E=F(v)+F(u)\)，其中
\[
 F(v)=\frac{w(\ln w-1)+2(1-X)(1-\ln(1-X))}{v}
 +k\big[-\zeta_2-\operatorname{Li}_2(B)+2\operatorname{Li}_2(X)\big].
\]
在 \(F(u)\) 中把 \(X\) 换为 \(Y\)。再用 \(2\leftrightarrow4\) 对称化，得到
\[
 p=\int dA\,dC\, WH_0,\qquad
 j=\int dA\,dC\,
 \left[2(2Av\ln A+Bw\ln B)H_0+2(W-2AB)H_D-4AC F(v)\right].
\]

## 3. 两个剩余变量的 GPL 约化

先抽出 \(-4AC[w\ln w/v-k\operatorname{Li}_2(B)]\)，固定 \(B\) 后 \(B<v<1\)，于是
\[
 \int_B^1\!\frac{AC}v dv=\frac{1-B^2}2+B\ln B,\qquad
 \int_B^1\!ACk\,dv=\frac{1+B^2}2\left(1-B+\frac{2B\ln B}{1+B}\right).
\]
对 \(B\) 的积分只需要 \(0,1,-1\) 字母，结果为 \(17237/864-235\pi^2/108+\pi^4/60\)。

余下用 \(x=v,r=C/v\) 把单纯形化为单位方形，Jacobian 为 \(x\)。此时 \(A=1-x,B=x(1-r),C=xr,u=1-xr\)。程序采用 \(G(a;z)=\int_0^z dt/(t-a)\) 的约定，\(G(0;z)=\ln z\)。把
\[
 \ln u=G(1/r;x),\quad \ln Z=G(1;r)-G(1/r;x),\quad
 \operatorname{Li}_2(X)=\zeta_2-G(1,0;r)
\]
代回。先按 shuffle 展开乘积，\(x\) 变量有理因子只有 \(0,1,1/r\) 处的极点。使用 [abmom_exact.py](../src/abmom_exact.py) 的 pole 和 family，分别对高次极点分部积分，并用移动字母的全微分将 \(G(\ldots,1/r,\ldots;1)\) 化为 \(r\) 的 \(0,1\) 字母 GPL。每步统一取端点常数项，含移动字母的正权函数在 \(r\to0\) 时为零。最后用 [moments_ggg_weight.py](../src/moments_ggg_weight.py) 和 [moments_euler.py](../src/moments_euler.py) 约化权重不超过四的常数。得
\[
 p=-\frac{8011}{864}-2\zeta_3+\frac{43}{36}\pi^2,
 \qquad j=-\frac{455}{6}\zeta_3-\frac{1757}{432}\pi^2+
 \frac{59}{180}\pi^4+\frac{1022203}{10368}.
\]

## 4. 交叉检查

- \(b\) 与 [nlo.py](../src/nlo.py) 中 \(2B_{qq_{\rm int}}\) 的 \(1/z\) 系数完全一致。
- 三个固定 \((A,C)\) 点对两种极轴作原始方位角积分，并在极角跳跃处分段积分。44 位工作精度下，与解析角平均的最大绝对差小于 \(1.3\times10^{-41}\)。
- 在未拆出 \(B\) 单积分的二重公式上作 Gauss–Legendre 求积，端点按四次幂加密。每半区 96 点的结果 \(c=0.3838650812101183\)，与精确结果的绝对差小于 \(1.2\times10^{-14}\)。
- 独立使用 [exch.cpp](../src/exch.cpp) 的完整四体核，取 \(n=60,p=6\) 的网格。对 \(z=10^{-3},10^{-4},10^{-5},10^{-6}\)，\(zC_{\rm X}-(4b/3)\ln z\) 依次为 \(0.38769616,0.38439929,0.38393579,0.38387401\)。最后一点仍含网格误差和次领先幂。较疏网格在小角侧的误差明显，完整数据见 [exch_small.json](../results/exch_small.json)。

```bash
python src/exch_small.py
python tests/test_exch.py -v
```
