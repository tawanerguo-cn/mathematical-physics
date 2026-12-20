# \(I_*\) 在 \(s=0\) 面的三次对数项与两种权修正

沿用[上一阶边界](v20edgeB.md)的裸归一化，原变量 \(t\) 在这里记为 \(g\)。定义
\[
 \langle h\rangle=\int_0^1 g(1-g)dg\int_0^\infty\frac{dr}{(1+r)^4}
 \int_0^1dw\int_0^1\frac{dv}{v}(1+rgv)h,
 \quad L=3\ln(1+rgv)+\ln(1-wv),\quad D=\ln v,
\]
\[
 f_1=\tfrac12L^2-2DL,\quad f_2=-\tfrac16L^3+DL^2-2D^2L,\quad
 W=\ln r+4\ln g-3\ln(1+r)+6\ln(1-g),\quad C_*=\ln(1+r)-\ln(1-g).
\]
三项分别为
\[
 \begin{aligned}
 \langle f_2\rangle&=-\frac{36745}{124416}+\frac{125\pi^2}{6912}
 +\frac{425\zeta(3)}{288}-\frac{13\pi^4}{720},\\
 \langle Wf_1\rangle&=\frac{401681}{31104}-\frac{2393\pi^2}{3456}
 -\frac{851\zeta(3)}{144}+\frac{\pi^4}{288},\\
 \langle C_*f_1\rangle&=-\frac{117487}{124416}-\frac{47\pi^2}{3456}
 -\frac{\zeta(3)}{12}+\frac{\pi^4}{72}.
 \end{aligned}
\]
这三行分别是 [JSON 表](../results/v20edgeB2.json) 中 `values` 下的
`cubic`、`slope`、`cutoff`。表中还分列了四种单对数权的值。选用哪一种 \(s\) 截止由总积分决定。

## 先积 \(w\)，再分离 \(r\) 与 \(v\)

把上一阶的绝对收敛上界乘以有限次对数仍然可积。在 \(v<1/2\) 有
\(|\ln(1-wv)|\le 2v\)，且
\(\ln^k(1+rgv)\le rgv\ln^{k-1}(1+r)\) 对 \(k\ge1\) 成立。因此可以换序。
令 \(\ell=\ln(1-v)\)，\(M_i=\int_0^1\ln^i(1-wv)\,dw\)。
由初等积分
\[
 M_1=-1-\frac{1-v}{v}\ell,\qquad M_2=2+\frac{1-v}{v}(2\ell-\ell^2),
 \quad M_3=-6+\frac{1-v}{v}(-6\ell+3\ell^2-\ell^3).
\]
用 \(z=gv,\ a=1-z,\ X=\ln z,\ Y=\ln a,\ P=\operatorname{Li}_2(a),\
 Q=\operatorname{Li}_3(a),\ U=\operatorname{Li}_3(z)\)，并记
\[
 R_k[h]=\int_0^\infty \frac{(1+rz)\ln^k(1+rz)}{(1+r)^4}h(r)\,dr,\quad
 J_i[q]=z\int_z^1\frac{v-z}{v^4}F_i(v)q(z/v)\,dv ,
\]
\[
 (F_0,F_1,F_2,F_3)=
 (1,M_1-2D,M_2/2-2DM_1,-M_3/6+DM_2-2D^2M_1).
\]
无权时省略方括号。令 \(A=3\ln(1+rz)\)，先逐次收集 \(A\) 的系数，有
\[
 \int_0^1 f_1\,dw=A^2/2+A F_1+F_2,\qquad
 \int_0^1 f_2\,dw=-A^3/6-A^2 F_1/2-A(F_2+2D^2)+F_3 .
\]
这里 \(-2D^2L\) 对 \(A\) 一次项与常数项各有贡献。定义
\(J_{D^2}=z\int_z^1 (v-z)D^2\,dv/v^4\)，则
\[
 \begin{aligned}
 \langle f_2\rangle&=\int_0^1[-9(R_3J_0+R_2J_1)/2-3R_1(J_2+2J_{D^2})+R_0J_3]\,dz,\\
 \langle h(r)q(g) f_1\rangle&=\int_0^1[9 R_2[h]J_0[q]/2+
 3R_1[h]J_1[q]+R_0[h]J_2[q]]\,dz .
 \end{aligned}
\]

早期版本仅保留了 \(-2D^2L\) 的常数项，换序数值式也复用了该错误。
修正时将遗漏的 \(-2D^2A\) 单独送入下文的矩递推，得到
\[
 -6\int_0^1R_1J_{D^2}\,dz
 =\frac{16\zeta(3)}9-\frac{289}{1944}-\frac{\pi^4}{45}.
\]
该修正只改变纯三次项，两种附加权均乘 \(f_1\)，故原值不变。

## \(r\) 的对数矩

取 \(x=(1+rz)^{-1}\)。令 \(D_p=\operatorname{Li}_p(a)\)，
\(H_{p,j}=\sum_{m\ge1}a^m H_m^{(j)}/m^p\)，以及
\(\Delta T_p=T_{p-2}-T_p,\ c_k=k!z^3/(6a^2)\)。
对 \(x/(1-ax)^4\) 展开，求 \(x\) 的 Mellin 矩后得到
\[
 \begin{aligned}
 R_k&=c_k\Delta D_k,\\
 R_k[\ln r]&=R_{k+1}-XR_k+c_k\left[-\Delta H_{k,1}
 +\sum_{j=2}^{k+1}(\zeta(j)\Delta D_{k+1-j}-\Delta H_{k+1-j,j})\right],\\
 R_k[\ln(1+r)]&=R_{k+1}-XR_k+
 c_k\left[H_3^{(1)}\Delta D_k-\Delta H_{k,1}-D_{k-1}+D_k\right].
 \end{aligned}
\]
第二行用 \(\ln r=\ln(1-x)-X-\ln x\)，并利用
\[
 \sum_{n\ge1}\frac1{n(n+m)^{k+1}}
 =\frac{H_m}{m^{k+1}}-
 \sum_{j=2}^{k+1}\frac{\zeta(j)-H_m^{(j)}}{m^{k+2-j}}.
\]
第三行的 \(\ln(1-ax)\) 由二项式展式对指数求导，系数为
\(H_3-H_{m+1}\)。定义
\[
 S=\operatorname{Li}_{2,1}(a)=\zeta(3)+\zeta(2)X-XP-\tfrac12 X^2Y-U .
\]
把调和和按末指标是否相等拆开，并使用迭代积分的洗牌恒等式，可得
\[
 H_{0,j}=D_j/z,\quad H_{1,1}=P+X^2/2,\quad
 H_{2,1}=Q+S,\quad H_{1,2}=Q-XP-2S .
\]
负 \(p\) 通过 \(a\,d/da\) 逐级得到。这里 \(dQ/dz=-P/a\)，因此
\(\ln r\) 的二阶矩用到的 \(H_{-2,3}\) 也有来自 \(P\) 的贡献。

## \(v\) 的矩和 \(\ln(1-g)\) 的处理

记 \(A_n(p,q)=\int_z^1v^{-n}D^p\ell^q\,dv\)。[上一阶递推](v20edgeB.md)
继续适用，求三次对数矩时只需补充三个初值
\[
 A_1(2,0)=-X^3/3,\quad A_1(1,1)=X(\zeta(2)-P-XY)+\zeta(3)-U,\quad
 A_1(0,2)=-XY^2-2YP+2Q.
\]
\(\ln g=X-D\) 直接移幂。对于 \(\ln(1-g)\)，记 \(G=\ln(1-z/v)\) 并定义
\[
 B_n(p,q)=\int_z^1v^{-n}D^p\ell^qG\,dv,\qquad
 C(p,q)=\underset{\delta\to0}{\mathrm{FP}}
 \int_z^{1-\delta}\frac{D^p\ell^q G}{1-v}\,dv .
\]
FP 表示取同一截断下的常数项。对 \(B_n\) 用在 \(v=z\) 处消失的原函数
\((z^{1-n}-v^{1-n})/(n-1)\) 分部。上端发散的对数只在拆开后的辅助项中出现。
\[
 \begin{aligned}
 (n-1)B_n(p,q)={}&(z^{1-n}-1)\delta_{p0}\delta_{q0}Y\\
 &+p[B_n(p-1,q)-z^{1-n}B_1(p-1,q)]\\
 &+q\left[(z^{1-n}-1)C(p,q-1)-\sum_{j=1}^{n-1}B_j(p,q-1)\right]\\
 &-\sum_{j=2}^{n}z^{j-n}A_j(p,q).
 \end{aligned}
\]
对 \(C\) 取 \(t=(1-v)/a\)，此时 \(G=Y+\ln(1-t)-\ln(1-at)\)，
下限为 \(\delta/a\)。逐项展开给出
\[
 C(0,0)=Y^2-\zeta(2)+P,\quad
 C(0,1)=Y^3/2-Y(\zeta(2)-P)+\zeta(3)-Q,\quad C(1,0)=-YP+Q-S.
\]
由 \(z\partial_z G=-v\partial_vG\)，在相同上端截断下分部，得到
\(z B'_1(0,0)=-Y,\ z B'_1(1,0)=B_1(0,0),\
 z B'_1(0,1)=-C(0,0)\)。结合三者在 \(z=1\) 处为零，得到
\[
 B_1(0,0)=-P-XY,\quad B_1(1,0)=U-\zeta(3)-\zeta(2)X,\quad
 B_1(0,1)=A_1(0,2)+\zeta(2)X-XP-2S .
\]

## 最后的 MZV 约化

全部系数都是 \(z\) 的有理函数，极点只在 0 和 1。将 \(X,Y,P,Q,U\) 写成
\(H_w(z)\)，约定字母 \(0,1\) 的积分核分别是 \(dz/z,dz/(1-z)\)，
故 \(X=H_0,\ Y=-H_1\)。反射 \(H_{iw}(1-z)\) 的常数项为
\(\operatorname{Reg}H_{iw}(1)\)，其导数为 \(-f_{1-i}(z)H_w(1-z)\)。
按此规则递推展开反射并用洗牌乘法处理乘积。

通分后对有理系数作部分分式分解。含 \((1-z)^n\) 的项用反射，剩下的矩
\(I_{n,w}=\mathrm{FP}\int_0^1 z^nH_w(z)\,dz\) 在 \(n=-1\) 时是
\(\operatorname{Reg}H_{0w}(1)\)。其余情况取 \(m=n+1\)，分部给出
\[
 mI_{n,w}=\operatorname{Reg}H_w(1)-[z^{-m}\ln^0z]H_w(z)
 -\mathrm{FP}\int_0^1z^m H'_w(z)\,dz .
\]
第二项对原点的高阶极点不可省略。末项的字长减少一，故递推终止。
所有拆分在相同截断 \([\delta,1-\delta]\) 下逐项取常数，原式绝对可积，
常数之和等于原积分。去除首 1 与末 0 的洗牌正则化后，最高权为 4；
除单 zeta 及其对偶外仅需
\(\zeta(3,1)=\zeta(4)/4,\ \zeta(2,2)=3\zeta(4)/4\)。

## 另一路数值核验

先直接对原始四维测度作双精度双指数求积。各轴独立取
\(r=\exp(\pi\sinh x)\) 或 \(g,w,v=(1+\exp(-\pi\sinh x))^{-1}\)，
用原式 \(L=3\ln(1+rgv)+\ln(1-wv)\) 直接计算
\(-L^3/6+DL^2-2D^2L\)，不使用任何 \(w\) 矩或多项式系数。
步长 0.15 和 0.12 分别给出 \(-0.10175961914954901\) 与
\(-0.10175961915049399\)，同解析值的绝对差分别约为
\(9.66\times10^{-13}\) 和 \(2.13\times10^{-14}\)。

改取 \(u=rg\)，固定 \(u\) 后 \(g\) 与 \(v\) 分离。\(g\) 核为
\(g^4(1-g)/(u+g)^4\)，两种权分别为
\[
 W=\ln u+6\ln[g(1-g)]-3\ln(u+g),\qquad C_*=\ln(u+g)-\ln[g(1-g)].
\]
首次用双指数求积分别积 \(g,v\)，再求 \(u\)。第二次把 \(g\) 核按
\((u+g)^j,\ -4\le j\le1\) 拆开。除
\[
 \int_0^1\frac{\ln[g(1-g)]}{u+g}\,dg
 =\operatorname{Li}_2(-1/u)-\operatorname{Li}_2(1/(1+u))
\]
外，全部矩都可用分部积分和有限差商写为初等函数。对余下的 \(u,v\) 用 75 位
双指数求积，三项实测绝对差为 \(5.65\times10^{-38},2.06\times10^{-37},
8.48\times10^{-38}\)，只作为数值交叉核验。这两条 \(u=rg\) 路径均复用
\(w\) 的初等积分，独立于上面的原式四维求积。

运行 `python src/v20edgeB2.py` 可重建表格；
`python tests/v20edgeB2_test.py` 检查 26 个中间矩、上一阶边界、\(-2D^2A\)
修正项、未展开的原式四维积分及三项结果。
