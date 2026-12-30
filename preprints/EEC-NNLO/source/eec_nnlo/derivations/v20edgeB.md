# 126 项边界中的裸标量 \(B\)

以题设测度定义
\[
 B=\int_0^\infty\frac{dr}{(1+r)^4}\int_0^1dt\,t(1-t)
 \int_0^1dw\int_0^1\frac{dv}{v}(1+rtv)
 \left[\frac{L^2}2-2\log v\,L\right],\qquad
 L=3\log(1+rtv)+\log(1-wv).
\]
本节仅算该积分，未乘任何外部常数。结果为
\[
 \boxed{\displaystyle
 B=-\frac{3593}{10368}-\frac{\zeta(2)}{32}+\frac{3\zeta(3)}8
 =0.05282008119460621298390426870787089147254\ldots}.
\]

## 降为一维积分

换序所需的绝对收敛可以分别控制。对 \(A=\log(1+rtv)\)，有
\(A\le rtv,\ A^2\le rtv\log(1+r)\)。对
\(C=-\log(1-wv)\)，在 \(v<1/2\) 时 \(C\le2v\)，其余区域用
\(C\le-\log(1-w)\)。混合项用 \(2AC\le A^2+C^2\) 控制，所得上界乘原测度仍可积。

记 \(\ell=\log(1-v),\ D=\log v\)。先积 \(w\)，直接求得
\[
 M_1=\int_0^1\log(1-wv)\,dw=-1-\frac{1-v}{v}\ell,\qquad
 M_2=\int_0^1\log^2(1-wv)\,dw=2+\frac{1-v}{v}(2\ell-\ell^2).
\]
令 \(F=M_1-2D,\ H=M_2/2-2DM_1\)，则方括号的平均值为
\(9A^2/2+3AF+H\)。

取 \(z=tv,\ a=1-z,\ X=\log z,\ Y=\log(1-z),\ P=\operatorname{Li}_2(1-z)\)。
由 \(x=(1+rz)^{-1}\) 代换及二项式展开，
\[
 \begin{aligned}
 R_k&=\int_0^\infty \frac{(1+rz)\log^k(1+rz)}{(1+r)^4}\,dr
 =z^3\int_0^1\frac{x(-\log x)^k}{(1-ax)^4}dx\\
 &=\frac{k!\,z^3}{6a^2}\sum_{m\ge1}(m^{2-k}-m^{-k})a^m.
 \end{aligned}
\]
因此
\[
 R_0=\frac{2+z}{6},\quad R_1=\frac{z^3}{6a^2}\left(\frac{a}{z^2}+X\right),
 \quad R_2=\frac{z^3}{3a^2}\left(\frac{a}{z}-P\right).
\]
由 \(dt\,t(1-t)\,dv/v=dz\,dv\,z(v-z)/v^4\)，定义
\[
 J_f=z\int_z^1\frac{v-z}{v^4}f(v)dv,\qquad
 B=\int_0^1\left(\frac92 R_2J_1+3R_1J_F+R_0J_H\right)dz.
\]

对 \(A_n(p,q)=\int_z^1 v^{-n}D^p\ell^q\,dv\)，\(n\ge2\) 时使用在 \(v=1\)
消失的原函数 \((1-v^{1-n})/(n-1)\) 分部积分，
\[
 (n-1)A_n(p,q)=(z^{1-n}-1)X^pY^q+
 p[A_n(p-1,q)-A_1(p-1,q)]-q\sum_{j=1}^{n-1}A_j(p,q-1).
\]
零系数项直接省去。递推只需
\(A_1(0,0)=-X,\ A_1(1,0)=-X^2/2,\ A_1(0,1)=-P-XY\)。

## 端点合并与常数

将上式代回，每个 \(X^iY^jP^k\) 的系数对 \(z\) 作多项式除法。
所有余式加在一起恰好是
\[
 \begin{aligned}
 E(z)={}&\frac{5X^2}{24(1-z)}-\frac{X^2}{8(1-z)^2}
 -\frac{X}{4(1-z)}-\frac{XY}{12z}
 +\frac{Y^2}{48z}-\frac{Y^2}{72z^2}-\frac{19Y}{144z}\\
 &+\frac{X(Y+z)}{18z^2}+\frac{13(Y+z)}{216z^2}.
 \end{aligned}
\]
最后两项中的 \(Y+z=-\sum_{n\ge2}z^n/n\) 保留为整体。
直接展开级数得到
\(\int_0^1(Y+z)/z^2\,dz=-1\)，
\(\int_0^1 X(Y+z)/z^2\,dz=\sum_{n\ge2}1/[n(n-1)^2]=\zeta(2)-1\)。
其余七个核按上式顺序去掉有理系数后，积分依次是
\(2\zeta(3),2\zeta(2),-\zeta(2),\zeta(3),2\zeta(3),2\zeta(2),-\zeta(2)\)。
这给出
\[
 \int_0^1E(z)\,dz=-\frac{25}{216}+\frac{23\pi^2}{864}+\frac{3\zeta(3)}8.
\]
多项式部分用 \(k\ge1\) 的矩逐项积分。记
\(H_k^{(p)}=\sum_{j=1}^k j^{-p},\ H_k=H_k^{(1)}\)，由 Beta 函数求导以及
\(P'=X/(1-z)\) 得
\[
 \int_0^1 z^{k-1}(1,X,Y,X^2,Y^2,XY,P)\,dz
 =\frac1k\left(1,-\frac1k,-H_k,\frac2{k^2},H_k^2+H_k^{(2)},
 \frac{H_k}k+H_k^{(2)}-\zeta(2),\zeta(2)-H_k^{(2)}\right).
\]
这部分之和为 \(-2393/10368-55\pi^2/1728\)，两部分相加得到框内结果。
代码由递推生成被积函数，用恒等式求解九个端点系数，无需为发散积分单独取有限部。

## 独立数值核验

改取 \(u=rt\) 并先积 \(t\)，得到
\[
 G(u)=\int_0^1\frac{t^4(1-t)}{(t+u)^4}dt
 =\frac{{}_2F_1(4,2;7;1/(1+u))}{30(1+u)^4}.
\]
保留 \(u,v\) 的二重积分，权重为 \(G(u)(1+uv)\,du\,dv/v\)，
方括号用 \(A=\log(1+uv)\) 及前述 \(w\) 平均。
独立检查只复用 \(w\) 的初等积分，不用 \(z=tv\) 路线中的 \(R_k,J_f\) 及矩表。
取 \(u=e^{\pi\sinh x},\ v=(1+e^{-\pi\sinh y})^{-1}\) 作双指数求积。
两种步长的误差见 [数值记录](../results/v20edgeB.json)，为实际差值，并非严格误差界。

在项目目录运行 `python src/v20edgeB.py` 可重建结果。已设置项目的 Python 搜索路径时，
`from v20edgeB import value` 后调用 `value()` 返回精确 SymPy 表达式。
