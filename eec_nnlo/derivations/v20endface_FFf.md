# \(C_F^2 T_F n_f\) 的三圈正向接触

[整色表](../results/v20endface_FFf.json)给出完整解析结果。在 \(\mu=Q\)、Born 分母下，以 \(a=\alpha_s/(2\pi)\) 计，三阶每单位 \(z=(1-\cos\chi)/2\) 的分布中
\[
 \boxed{\left[V_{0,3}\right]_{C_F^2 T_F n_f}
 =-\frac{77218751029}{466560000}
 +\frac{3760597\pi^2}{518400}+\frac{337877}{3600}\zeta_3
 +\frac{152\pi^4}{225}-20\zeta_5-\frac{16}{3}\pi^2\zeta_3}
 =0.70155244500710828011\ldots
\]
这是乘 \(a^3 C_F^2T_Fn_f\,\delta(z)\) 的去色系数。相应喷注常数按 \(h=\alpha_s/(4\pi)\) 计，
\[
 [J_{3q}(0)]_{C_F^2 T_F n_f}
 =-\frac{6349052941}{729000}+\frac{31400866\pi^2}{91125}
 +\frac{7207397}{2025}\zeta_3+\frac{15161\pi^4}{1215}
 -\frac{1216}9\zeta_5-\frac{1792}{27}\pi^2\zeta_3 .
\]

## 1　切口合并

按[移位极点分解](v20endface.md)取 \(X=[\epsilon](K_{3q;3}+K_{3q;4})\)，\(b=-\epsilon\)。[三体一圈全表](../results/v20rvjet_exact_FFf.json)含次级线虚图。四体树由下文的初级实图和[次级实图](v20endface_ss.md)组成。初次级线的交叉项在次级线交换下为奇，同味交换的四体树没有额外味和。色迹和相空间约定见[初级振幅](abrr.md)。

新算的初级四体树为
\[
\begin{aligned}
 K_{3q;4}^{\rm primary}={}&
 \frac{551}{36\epsilon^2}+\frac{16977}{80\epsilon}+
 \frac{87488953}{43200}-\frac{6167\pi^2}{144}-\frac{104}5\zeta_3\\
 &+\epsilon\left(\frac{126261125939}{7776000}-\frac{5566523\pi^2}{8640}
 +\frac{968923}{900}\zeta_3-\frac{6386\pi^4}{225}\right)+O(\epsilon^2).
\end{aligned}
\]
加上次级实图和三体一圈，得到
\[
 X=\frac{4158218493269}{38880000}-\frac{9360454729\pi^2}{1944000}
 -\frac{15826627}{540}\zeta_3-\frac{607246\pi^4}{2025}
 +\frac{15616}3\zeta_5+\frac{6688}9\pi^2\zeta_3.
\]
代入 \(V_{0,3}=V_{\rm before\;X}-X/48\)，\(J_{3q}=J_{\rm before\;X}-X/3\) 即得结果。[合并代码](../src/v20endface_FFf.py)也改用去掉次级虚图的三体一圈表加次级实虚之和，逐项验证相同。所有 \(\epsilon^{-4},\ldots,\epsilon^0\) 项与[重整化要求](../results/v20end_match.json)严格一致。以上合并已经包含整份四体树，不可再加同一四体树按传播子分组得到的子和。

## 2　五体迹与角平均

小角共线末态为初级夸克 \(q\)、实胶子 \(g\)、次级夸克 \(3\) 和反夸克 \(4\)。另一初级腿 \(2\) 作反冲。记 \(K=p_3+p_4\)，\(x,y,t\) 为 \(q,g,K\) 的轻锥分数，\(x+y+t=1\)，\(r=x_3/t\)。以下把 \(s_{ij\cdots}\) 用作该组动量之和的平方，定义
\[
 U=s_{qg},\quad V=s_{q34},\quad W=s_{34},\quad S=s_{qg34},\quad
 R=s_{q3},\quad T=s_{g3},\qquad H=1-\epsilon,\quad d=3\epsilon .
\]
\(d\) 在本页只表示测量指数。用[原始 CDR 张量](../results/abrr_tensor.json)及 \(n=(p_3-p_4)/\sqrt W\)，将迹内的 \(n\cdot p_{q,2,g}\) 换成
\[
 \frac1{2\sqrt W}\left(2R-V+W,\quad t(2r-1),\quad 2T-S+U+V\right).
\]
保留 \(U,V,W,S,R,T\) 一起缩放时次数 \(-3\) 的平方振幅，提出 2，得到[33 个标量项](../results/v20endface_primary33.json)。第 \((a,b,c,k,i,j)\) 项为 \(f(x,y,r,\epsilon)\, U^a V^b W^c S^{-k} R^i T^j\)。[程序](../src/v20endface_primary.py)直接约分原始整数多项式。

在 \(S=1\) 的形状球面上取归一化平均。对每个测量对 \(m,n\) 在迹上乘
\[
 \frac{e^{3\gamma_E\epsilon}}{H\Gamma(3H)}
 \int dx\,dy\,dr\ t\big[xy\,t^2r(1-r)\big]^{-\epsilon}
 x_m x_n\left(\frac{s_{mn}}{x_m x_n}\right)^d .
\]
Born 自旋迹 \(4H\) 与前述 2 以及有序对的 2 合成 \(1/H\)。分数积分域为 \(x,y,t>0,\ 0<r<1\)。探测对分为 PP 即 \(qg\)，SS 即 \(34\)，PS 即 \(q3+q4\)，GS 即 \(g3+g4\)。末两项可固定测量 3 后乘 2。

## 3　PP 与 SS 的单变量公式

在 \(K\) 静系取空间维数 \(M=2H+1\)。令 \(G\) 为初级发射张量的空间迹，\(G_b\) 为沿反冲腿轴的分量。PP 在次级方向上积分给 \(B(H,H)(M-1)G/M\)。SS 取 \(h_*=H+1-d\)，\(c_*=1/(2h_*+1)\)，\(d_*=(1-c_*)/(2H)\)，方向积分给
\(B(h_*,h_*)[(1-d_*)G+(d_*-c_*)G_b]\)。这是 \(r\) 的二阶矩和未测方位角的平均。测量中余下的分数权依次为 \((xy)^{1-d}\) 与 \(t^{2(1-d)}\)。

设 \(A=a+d,B=b,C=c\) 用于 PP，\(A=a,B=b,C=c+d\) 用于 SS。令 \(Z=yt/[(x+y)(x+t)]\)。形状平均是
\[
 \langle U^A V^B W^C\rangle =
 (x+y)^A(x+t)^B t^C
 \frac{(H)_A(H)_C(2H+C)_B}{(3H)_{A+B+C}}
 {}_2F_1(-A,-B;2H+C;Z).
\]
用三组 \(2H\) 维高斯矢量代替球面，除去径向矩。\(U/(x+y)\) 和 \(W/t\) 是两个互相正交的秩一二次型。\(V/(x+t)\) 是 \(W/t\) 与第三个秩一二次型之和，后者与 \(U/(x+y)\) 的方向余弦平方为 \(Z\)。只需对 \(V\) 用一次 Schwinger 参数 \(\lambda\)，再令 \(v=\lambda/(1+\lambda)\)，剩下的被积函数含 \((1-Zv)^A\)。分母中的 \(\Gamma(3H+A+B+C)=\Gamma(k)\)。这两种测量在 \(k=0\) 时没有补偿极点，相应项为零。

设余下的能量权为 \(x^{L-1}y^{P-1}t^{Q-1}(x+y)^A(x+t)^B\,\Phi(Z)\)。取 \(u=y/(x+y),v=t/(x+t)\)，则 \(Z=uv\)。定义 \(R_*=L+Q+B,\ T_*=L+P+A,\ D_*=L+Q+A\)。在固定 \(Z\) 积掉 \(u\)，得到
\[
 B(R_*,T_*)\int_0^1 dZ\,
 Z^{Q-1}(1-Z)^{L-1}\Phi(Z)\,
 {}_2F_1(D_*,R_*;R_*+T_*;1-Z).
\]
\(P,Q\) 的整数部分至少一个为正。若另一项为零，逐项展开取双端有限部后，还须加上 \(B(Q-P,T_*)/P\) 或 \(B(P-Q,R_*)/Q\)。两种测量各自的补项相消。用[相邻递推](../src/v20endface_phi.py)把 Gauss 函数化为 \(0,1\) 两字母的一阶微分系统，[积分程序](../src/v20endface_pp.py)由边界求出两个 Laurent 级数。[数值程序](../src/v20endface_pp_check.py)在 \(Z=1/2\) 分段，以未展开 Gauss 函数的连接公式逐项积幂，最后在复 \(\epsilon\) 圆上取系数。两路[结果](../results/v20endface_pp_check.json)在所存双精度比较中一致。

## 4　混合测量与调用

另页[混合测量的三个迭代积分](v20endface_ps.md)给出 PS、GS 的变量变换、\(k=0\) 项的单独处理和对数微分系统。各级数见 [PP/SS 表](../results/v20endface_pp.json)与 [PS/GS 表](../results/v20endface_psexact.json)。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20endface_primary.py
python src/v20endface_pp.py
python src/v20endface_pp_check.py
python src/v20endface_psreduce.py
python src/v20endface_psexact.py
python src/v20endface_radial.py
python src/v20endface_pscheck.py
python src/v20endface_FFf.py
python tests/v20endface_FFf_test.py -v
~~~

~~~python
from v20endface_FFf import closed, endpoints
print(closed())
print(endpoints()["v0"])
print(endpoints(normalized_total=True)["v0"])
~~~

本页给出整色端点。开区间的普通函数另见[有限角积分](v20ab_finite.md)。
