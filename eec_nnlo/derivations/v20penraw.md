# 不收缩五边形的独立积分

[五边形降阶](v20jpent.md)中有七种外分母需要订正。这里以同一算符分子为输入，保留原来的五条圈线，独立积分。两条路线从圈的角向张量分解后分开，因而可以查明降阶、变元和分支上的错误。它们共享原始迹和 [RV 共线展开](v20rvjet_primary.md)。

## 两个能量的拆分

取圈线掩码 \(0,1,3,7,15\)。以 \(b=-\epsilon,h=1+b\)，三体有向能量为 \(x,y,r\)，和为 1。写
\(p=xyD_{01},q=xrD_{02},f=yrD_{12}\)。
每一项固定被测边 \(D_{ij}=1\)，另一点的横向坐标为 \(u\)。这里 det 按 01、02、12 顺序从 0 编号。[张量展开](../src/v20rvjet_scalar.py) 的 lower 给出指数 \(m=(m_p,m_q,m_f)\)、\(W_i\)、\(d_i\)、\(d,\nu,\eta\) 与含 \(\eta!\) 的多项式系数。对这里的全部 18 族，不另含 \(1/(p+q+f)\)。每项的 \(A_{3,\rm RV}=K_{3q;3}/16\) 使用测度
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}{2h\,\Gamma(h)}
 (xyr)^{1+2b}x_i x_j\,dx\,dr\,\frac{d^{2h}u}{\pi^h}
 \prod_a x_a^{W_a}(1-x_a)^{-d_a}p^{m_p}q^{m_q}f^{m_f}
 \Gamma(d-b)\int_{\Delta_3} d^3\alpha\,
 \alpha^\nu \Lambda^{-1-\eta}\mathcal F^{b-d}.
\]
在原单纯形上有
\[
 \Lambda=\alpha_0+\alpha_1(y+r)+\alpha_2r,\qquad
 \mathcal F=\alpha_0\alpha_2 p+\alpha_0\alpha_3(p+q+f)+\alpha_1\alpha_3 f.
\]
令 \(\alpha=(v,1-v,\ell(1-a),\ell a)/(1+\ell)\)，Jacobian 为 \(\ell/(1+\ell)^4\)。再取
\[
 (X,U)=(vx,(1-v)x),\quad Y=y,\quad(R,V)=(ar,(1-a)r),
\quad S=X+U+Y+R+V=1,\quad T=X+Y+R .
\]
能量单纯形测度多出 \(1/(xr)\)。现在
\[
 (1+\ell)\Lambda=T+(1+\ell)V,\quad
 (1+\ell)^2\mathcal F=\ell(XYD_{01}+XR D_{02}+YR D_{12}).
\]
所以只需要一个角向二次式。余幂为
\[
 x^{2b}r^{2b}Y^{1+2b}
 \ell^{1-d+\nu_2+\nu_3+b}(1+\ell)^{2d-3-|\nu|+\eta-2b}
 [T+(1+\ell)V]^{-1-\eta}
 (X/x)^{\nu_0}(U/x)^{\nu_1}(V/r)^{\nu_2}(R/r)^{\nu_3}
\]
乘以原有的测量、外分母和不变量。射影化时将 \(1-x_i\) 替换为 \(S-x_i\)，整体再乘 \(S^{-3+\eta+\sum(d_i-W_i)-8b}\)。这里 \(S\) 的整数幂按外分子的实际齐次次数设置，以便也能检验先在 \(S=1\) 合并的最高切项。

## 消去剩余横向量

记被测两端、旁观点的拆分能量为 \(A,B,C\)，两条未测角边上的分母幂为 \(g,p'\)。给它们的 Schwinger 比值取为 \(t AC,u' BC\)，各带 \(t^{g-1}(AC)^g/\Gamma(g)\) 和 \(u'^{p'-1}(BC)^{p'}/\Gamma(p')\)。若该分母不存在，将相应变量置零并去掉测度。令
\[
 P=AB,\quad D=(1+t)AC,\quad F=(1+u')BC,\quad
 J=D+F,\quad H=PJ+DF,\quad n=d+g+p'.
\]
二次式等于 \(J|u-Fe/J|^2+H/J\)。将分子以平移后的向量 \(\xi\) 展开，奇数角矩为零，对 \(|\xi|^{2m}\cos^{2a}\theta\) 有
\[
 J^{n-2-3b}H^{1-n+2b}
 \left(\frac H{J^2}\right)^m
 \Gamma(n-1-m-2b)\,(h)_m\,\frac{(1/2)_a}{(h)_a}.
\]
这已包含前面的 \(\Gamma(d-b)\)。[程序](../src/v20penraw.py) 将 \(b(1+2b)/\Gamma(1-2b)\) 提入有理多项式，再以[正射线递推](v20jetray.md)积掉 \(\ell\)、可选的 Schwinger 参数、四个独立的能量比。若单项式数量过多，先把射影规范腿的能量设为一，在其余变量上指定共同分母，再合并分子同类项。所有测试组均无未处理的零斜率面。

## 两组恒等式

[逐组结果](../results/v20penraw_check.json)的 8 行覆盖[修正表](../results/v20jpent_delta11.json)的全部 18 个颜色和外掩码组合。每个颜色下，将 \(E=(3,11),(3,9,11),(3,10,11)\) 合并，将 \(E=(5,13),(5,9,13),(5,12,13)\) 中存在的项合并。另两行是 \(E=(3,3,11)\) 的 FFA 和 FAA。每行都有
\[
 \text{未收缩积分} - \text{保留五条线的余项} -
 \text{修正后的低拓扑之和}=0,\qquad b^{-6},\ldots,b^1 .
\]
每个差额的八个系数均为符号零。第一组 FFF 还单独做了三次，与合并的原始计算相等。上式检验了八个和，并不保证和内每一项分别正确。

[另一程序](../src/v20pentail.py)在合并最高切余项后用三个单独的线性分子重算。以 \(\mathcal T_c(d)\) 记测量 d 上这三项之和，\(\sum_d\mathcal T_{FAA}(d)\) 和 \(\mathcal T_{FFF}(1)-2\mathcal T_{FAA}(1)\) 分别与 last 和 rpole 表相等，仍逐阶精确比较。以上结果只作独立复核，不能加到主积分表中。

运行 `python tests/v20penraw_check.py` 直接比对存档。加 `--recompute` 会计算缺失的原积分并重做最高切辅助检验。若要从头做，用副本中空的 v20penraw_* 输出路径，保留原始分子和五边形降阶表。
