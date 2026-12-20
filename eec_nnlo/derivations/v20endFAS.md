# 三色 \(s^{-1}\) 角极点的 Gram 归约

本节推广 [FAf 的 126 条交叠极点](v20jetdbl_over.md)。第 60 组中含 \(U^{-1}\) 或 \(Z^{-1}\) 且 \(m_3=X_3-D_{03}-D_{13}-D_{23}=-1\) 的原行，在 \(C_F^3,C_F^2C_A,C_FC_A^2\) 三色中分别有 378、720、942 条。以下 \(b=-\epsilon\)。\(s\) 是腿 3 的能量，\(E,U,R,F,Z\) 及 \(H,A,T,W,G\) 定义同 [第 61 组](v20endFAJ7.md)。

乘掉 \(sH\) 得到分子 \(N_i\)。这时 \(N_i\) 不显含 \(s\)，最高拓扑的切口由 \(s=H=A=T=W=0\) 给出。定义 \(u=rE/y,\ J=x+y+r\)。按角极点 \(i=U,Z\) 记
\[
 \left.N_i\right|_{\rm cut}=xyJ(\beta_{i,-1}/u+\beta_{i,0}+\beta_{i,1}u).
\]
[原始切口求值](../src/v20jetdbl_over_color.py) 和 [分母清除后的完整多项式计算](../src/v20endFASred.py) 分别给出、验证这个展开。新出现的 \(R^{-1}\) 没有额外主项。将 \(E_*=(A-xy)/(xr)\)，对 \(Q(E)/R\) 用 \(E-E_*=-yR/x\)，得到
\[
 \frac{Q(E_*)}R-\frac yx\frac{Q(E)-Q(E_*)}{E-E_*}.
\]
含 \(R^{-1}\) 的余项不再含 \(E\)，且在最高切口上为零。

角 Gram 分部积分的分子取
\[
 J_{-j}=-j E^{-j-1}G+bE^{-j}\partial_EG,\qquad j=1,2.
\]
对 \(Z\) 分支，另取 \(J_0=\partial_EG\)，这是 \(G^{1-b}\partial_E(G^b)/b\)。在求余前就能消去全局 \(b\)，因而不需要把 \(Z\) 的低拓扑多算一阶。在切口上
\[
 G_U=-E^2x^2(Er+y)J/y^2,\qquad G_Z=E^2xrJ/y.
\]
于是 \(Z\) 的三个 Laurent 单项式可全部消去，\(U\) 只保留一个常数。定义
\[
 B=(1-b)(1-2b)(1-3b),\qquad
 \alpha_c=B\left[\beta_{U,0}-\frac{3b-2}{2b-2}\beta_{U,-1}
                          -\frac{2b-1}{3b-1}\beta_{U,1}\right].
\]
三色的标量系数是
\[
\frac{\alpha_c}{B}=
\left(
 \frac{2(b+1)(b^3-b^2+8b-2)}{3b-1},\
 -\frac{(b+1)(b^3+4b^2+8b-1)}{3b-1},\
 -\frac{b(b+1)(7b^2-2b+3)}{2(b-1)(3b-1)}
\right).
\]
程序对 \(B N_i-\sum d_{i,m}J_m-\delta_{i,U}\alpha_c xy\Sigma\) 的每个单项式检查，保证 \(s,H,A,T,W\) 至少约掉一个。这里 \(\Sigma=J+s\)。\(s,H\) 幂次发生变化时，可能仍然保留全部三个质量。

将保留三个质量的积分和记为 \(P_c\)，其余低拓扑记为 \(L_c\)。按这一约定，未除 \(B\) 的表分别由 [三质量程序](../src/v20endFAShigh.py) 和 [低拓扑计算](../results/v20jetdbl_gram_low.json) 给出。最终贡献为
\[
 K_{m_3=-1,c}=\frac{P_c+L_c+\alpha_c\,{\cal M}}B,\qquad
 {\cal M}=\int d\mu\,\frac{xy\Sigma}{s^2 U A T W}.
\]
\({\cal M}\) 的 \(b^1\) 系数在三个颜色中的权重依次为 \(4,-1,0\)。[五变量有理积分](v20endFAstar.md) 已给出 [完整标量表](../results/v20endFAstar.json)，[装配程序](../src/v20endFAcollect.py) 逐项核对与 [先前标量表](../results/v20edgemaster.json) 的重叠范围，再代入一次项。

[有理复算测试](../tests/v20endFAS.py) 把同一归约应用于 FAf，逐条比对 1887 条独立记录。还在两组有理点用四点差分精确求三次 Gram 多项式的导数，直接从原始分子检验四个颜色的完整等式。
