# 同味交换项在 C 参数中的积分

记 \(X=6\int_0^1 z(1-z) B_{qq}(z)\,dz\)。这里 \(B_{qq}\) 是 [nlo.identical](../src/nlo.py) 返回的 \(a^2 C_F(C_A-2C_F)\) 系数，\(a=\alpha_s/(2\pi)\)。从项目已有的开角 NLO 函数得到

\[
\begin{aligned}
X={}&-\frac{22109}{420}-\frac{41\pi^2}{18}
+\frac{61\pi^4}{120}+\frac{2377}{70}\zeta_3\\
&+2\pi^2\ln^22-2\ln^42-48\operatorname{Li}_4(1/2)\\
={}&-0.603438641591514754\ldots .
\end{aligned}
\]

[有理与超越部分的精确代码](../src/v20cmna_exchange.py) 使用原来的有理系数表和 Mellin 矩，增加了下述角函数及对数的解析处理。[数值对照](../results/v20cmna_dalitz.json) 中的 X_numeric 直接积分开角公式，采用两档 48、96 节点。

## 两个额外角函数

置 \(z=\sin^2u,\ x=\tan u,\ b=(1+ix)/2,\ k=\ln x,\ l=\ln|b|\)，角函数的名称沿用 nlo.py。可得
\[
 \frac{dg_{25}}{du}=-2k,\qquad
 \frac{dg_{39}}{du}=-24g_{25},\qquad
 g_{25}(0)=0,\quad g_{39}(0)=33\zeta_3.
\]
第一式由 \(g_{25}=2\Im\operatorname{Li}_2(ix)-2uk\) 直接得到。对第二式，令 \(r=1-b/\bar b\)。利用
\[
 \Re \operatorname{Li}_2(r)=u^2,\quad
 2\Re\operatorname{Li}_2(b)=\zeta_2-l^2-u^2,\quad
 \Im[\operatorname{Li}_2(r)-\operatorname{Li}_2(b)]
 =ul-2\Im\operatorname{Li}_2(ix).
\]
前两式分别来自二对数的分式变换及反射公式，第三式两端微分均为 \(d(ul)-2u\,dk\)，初值为零。代回 \(dg_{39}\) 后，\(dk,dl\) 的项分别相消，余式只含 \(du\)。初值使用 \(\operatorname{Li}_3(1/2)=7\zeta_3/8-\pi^2\ln2/12+\ln^32/6\)。

以 \(L=\ln z\)，所有可能发散的单项取同一个下限 \(z=\epsilon\) 的 \(\epsilon^0\ln^0\epsilon\) 系数。乘上 C 权和原表中的 2，\(g_{39}\) 的系数有原函数
\[
 Q=-4z^{-3}+\tfrac{33}4 z^{-2}-6z^{-1}-\tfrac12 L .
\]
分部积分后一并加入 \(g_{25}\) 的项，得
\[
 [Q g_{39}]_0^1+
 \int_0^1\frac{g_{25}}{\sqrt{z(1-z)}}
      (240z^{-3}-393z^{-2}+177z^{-1}-45-6L)\,dz .
\]
在 \(z=0\) 逐阶使用上述两个导数可给出边界所需的所有系数。三个有负整数次幂的矩用
\[
 \int\frac{z^{-j} dz}{\sqrt{z(1-z)}}=
 -2\sum_{i=0}^{j-1}\binom{j-1}i \frac{(\cot u)^{2i+1}}{2i+1}
\]
分部积分，余下仅为单对数的 Mellin 矩。

在 \(0<u<\pi/2\)，
\(g_{25}(u)=2\sum_{n>0,\ {\rm odd}}\sin(2nu)/n^2\)。
所以常数权的矩为 \(7\zeta_3/2\)，且 \(g_{39}(1)=-9\zeta_3\)，此处自变量回到 z。利用正弦为奇阶时的反射对称性，
\[
 \int_0^{\pi/2}\sin(2nu)\ln\sin^2u\,du
 =-\frac2n\sum_{j<n,\ j\ {\rm odd}}\frac1j-\frac1{n^2}.
\]
此式可由 \(\ln(\sin u\cos u)\) 的 Fourier 展开对每个余弦积分再用部分分式求和。于是
\[
 \int_0^1 \frac{L g_{25}\,dz}{\sqrt{z(1-z)}}
 =-8t(3,1)-\tfrac{15}4\zeta_4,\qquad
 t(3,1)=\sum_{n>j>0,\ n,j\ {\rm odd}}\frac1{n^3 j}.
\]
使用[已有奇数投影推导](exch.md)中的
\(t(3,1)=23\zeta_4/64+\zeta_2\ln^22/4-\ln^42/24-\operatorname{Li}_4(1/2)\)。
作为独立核验，令 \(a=m+1/2\)，则 \(t(3,1)=\sum_{m\ge0}[\psi(a)-\psi(1/2)]/(16a^3)\)。代码对前 32 项直接求和，余下用 digamma 的 Bernoulli 展开及 Hurwitz zeta 的导数。首个略去项给解析截断界 \(5.4\times10^{-37}\)，未计浮点误差。

## 其余项

令 \(y=1-z\)，\(h=\ln y\)。原有有理系数将 \(g_{36}\) 与 \(g_{37}\) 合并为
\[
 F=g_{36}-2g_{37}=h^3+2h[\operatorname{Li}_2(y)-\zeta_2],\qquad
 G=y\,dF/dy=3h^2+2[\operatorname{Li}_2(y)-\zeta_2]-2Lh.
\]
记 \(M_n(F)=\mathrm{FP}\int_0^1 z^{n-1}F\,dz\)。
由级数或分部积分得到 \(M_0(F)=-5\zeta_4/2,\ M_0(G)=0\)。
对 \(n<0\)，用 \((z^n-1)/n\) 作原函数，可使上端乘积消失。于是
\[
 nM_n(F)=-[z^{-n}L^0]F+\sum_{j=n+1}^0 M_j(G).
\]
再以 \(y\,dG/dy=6h-4L+2yh/z\) 重复一次即可化为单对数矩。剩下的基函数均可直接用 [moments.project](../src/moments.py)。合并各项后，未代入奇数投影的形式为
\[
 X=48t(3,1)-\frac{22109}{420}-\frac{41\pi^2}{18}
    +\frac{19\pi^4}{60}+\frac{2377}{70}\zeta_3 .
\]
