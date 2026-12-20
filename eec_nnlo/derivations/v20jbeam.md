# \(K_{3q;4}\) 的 \(FAf\) 项中含 \(S_{012},Q,D_{02},D_{12}\) 的七组

[汇总表](../results/v20jbeam_total.json) 取 [四体树投影](../src/v20jet4.py) 的颜色 4，\(I=(7,15^k)\)，\(k=1,2\)。按 \(02,03,12,13,23\) 的零起下标，负幂位置只取 \((0,2)\) 及 \((0,2,3)\)，其余分母 \(J\) 不限。两类各 141、104 条，前者涉及源组 68、69、71、79，后者涉及 68、71、79。同一组号还有别的角图，合并时需同时匹配角边。沿用 [两圈横向测度](v20k2.md)，\(b=-\epsilon,\ h=1+b\)，已含 \(8e^{-3\gamma_E b}/[h\Gamma(h)^3]\)。仅这 245 条的和为
\[
\begin{aligned}
 K={}&\frac1{\epsilon^2}\left(\frac{4\pi^2}{3}-\frac{71393}{5400}\right)
 +\frac1\epsilon\left(-\frac{1740737}{6480}+\frac{583\pi^2}{54}+\frac{404\zeta_3}3\right)\\
 &-\frac{35907996677}{9720000}+\frac{8710333\pi^2}{64800}
 +\frac{9778\zeta_3}9+\frac{1478\pi^4}{135}\\
 &+\epsilon\left(-\frac{24858953391263}{583200000}+\frac{163451359\pi^2}{97200}
 +\frac{2345966\zeta_3}{225}+\frac{70921\pi^4}{810}
 -\frac{6307\pi^2\zeta_3}9+12870\zeta_5\right)+O(\epsilon^2).
\end{aligned}
\]
未用完整颜色或重整化条件反推。以下形式在各自的收敛域内使用，幂次冲突时先加独立解析幂再延拓。

## 两类共有的角积分

取原能量 \((Tx,Ty,Tr,s)\)，\(T=1-s,\ x+y+r=1\)。两个探测方向为 \(p_0=0,\ p_1=e,\ e^2=1\)，\(p=p_2,\ D=p^2,\ E=(p-e)^2\)，并写
\[
 S=xy+xrD+yrE,\quad V=ye+rp,\quad S_{012}=T^2 S,\quad Q=T[S+s|p_3-V|^2].
\]
每行 \(Q^{-k}\) 之外还带 \(S_{012}^{-1}D^{-1}E^{-1}\)。源表 X 为能量幂，记 \(a=X_3\)，\(j_m\) 为掩码 m 在 J 的重数，本组只出现 \(5,7\)。在两组角积分前，提完所有 T，能量权为
\[
 T^{2+k-a+6b}s^{1+a+2b}\,
 x^{2+X_0+2b}y^{2+X_1+2b}r^{1+X_2+2b}(1-y)^{-j_5}.
\]

[两角边程序](../src/v20jbeam.py) 先绕 V 做 \(p_3\) 的各向同性平均。奇次矩为零；两项的内积投影为 \(\langle (q\cdot A)(q\cdot B)\rangle=q^2 A\cdot B/(2h)\)。半径 \(|p_3-V|^{2n}\) 产生
\[
 \frac{\Gamma(h+n)\Gamma(k-h-n)}{\Gamma(k)}
 s^{-h-n} S^{h+n-k}.
\]
s 积分给 \(\mathrm B(3+k-a+6b,1+a-n+b)\)。将 \(|V-p_i|^2=\sum_{j=0}^2x_jD_{ij}-S\) 展开后，只需计算 \(D^dE^l S^{b-m}\) 的 p 积分。

提取 \(\mathcal C=\Gamma(h)\Gamma(1-2b)/(b\Gamma(1-b))\)，把剩余角积分记为 \(J_{dl,m}\)，其中第一、二下标是 D、E 的实际幂。记 \(q=x+y,\ \mu^2=xy/(rq^2),\ U=yr/[q(x+r)]\)。四个基函数暂时不含 \((xyr)^{2b}\)，定义为
\[
 P=(rq)^b(\mu^2)^{2b},\qquad G_D=[y(x+r)^3/r^2]^b\, b\mathrm B_U(b,2b),\qquad
 G_E=G_D(y,x,r),\qquad B=J_{-1,-1,0}.
\]
一参数合并 \(D\) 与 \(S\) 得 \(J_{-1,0,1}=G_D/[y(x+r)]\)。其余积分由
\[
\begin{aligned}
 J_{0,0,1}&=-\frac P{2rq},&
 J_{0,0,2}&=\frac{bP}{(1-b)rxy},&
 J_{0,0,3}&=\frac{b(1-2b)qP}{(1-b)(2-b)r x^2 y^2},\\
 y(x+r)J_{-1,0,m}&=rq\,J_{0,0,m}+
 \frac{m-1-3b}{m-1-b}J_{-1,0,m-1} \qquad(m=2,3)
\end{aligned}
\]
及 \(x\leftrightarrow y,\ D\leftrightarrow E\) 得出。第二行由对 p 分部积分得到。注意 \((rq)^2\mu^2=rxy\)，分部积分将 \(S/(rq)\) 换回 S 时单点项要乘 \(rq\)。用 \(1=S/(xy)-rD/y-rE/x\) 逐次减少同时含 D、E 两个分母时的 m，再用 S 定义消掉正幂。最后的单个 D 分子在平移后等于 \(S/(rq)-\mu^2+y^2/q^2\) 的积分。

给四个基函数都乘 \((xyr)^{2b}\)，仍用同一字母。以下等式唯一确定余式矩阵。
\[
\begin{aligned}
 dP/b &= P\,d\log(x^4y^4r/q^3),\\
 dG_D/b &=G_D\,d\log[x^2y^3(x+r)^3]+P\,d\log(yr/x),\\
 dG_E/b &=G_E\,d\log[y^2x^3(y+r)^3]+P\,d\log(xr/y),\\
 dB/b &=B\,d\log(x^3y^3r^2)+G_D\,d\log[(x+r)/x]+G_E\,d\log[(y+r)/y].
\end{aligned}
\]
最后一行可在未归一化的 \(x,y,r\) 上直接微分 \(S^b\)，再限制到单形。对 r 的极点 \(0,1-y,1,-y\) 逐次做 [两圈的有理分部积分](v20k2.md)。得到 16 维列 \(A(y)\)，各分量已经乘 b。y 字母为 \(0,1,-1\)。在 \(y\to1\) 置 \(r=(1-y)z\)，四基函数同带 \((1-y)^{5b}\)。z 在 0 的两个首项为
\[
 z^b(1,1,1,0)^t+
 z^{2b}\frac{2\Gamma(1+b)^2\Gamma(1-b)^2}{\Gamma(1+2b)\Gamma(1-2b)}
 (0,0,0,1)^t .
\]
系数来自无质量泡。z 的两个对数矩阵就是上式 r 与 x 的余式。沿 \(0\to1\) 展开求出 \(b\int dz/z\) 的边界列，另一列由总导数得到，后两列为零。代码检查该列属于 y 的 1 端特征值 5。对没有第三个负角幂的部分直接做 y 积分，结果见 [两角边表](../results/v20jbeam.json)。

## 第三个角分母与能量移位

[三角边程序](../src/v20jbeam3.py) 将 \(D_{13}^{-1}\) 的 Feynman 权记为 u。平均中心变为 \((1-u)V+ue\)，设 \(w=su,\ f=|V-e|^2=x+rE-S,\ m=k-n\)。每个半径的 n 阶平方矩给
\[
 \frac{\Gamma(h+n)\Gamma(m-b)}{\Gamma(k)}
 s^{-b-n}(1-u)^{b+n-1}\frac{(S+w f)^{b-m}}{S}\,du .
\]
再用
\[
 \frac{(S+wf)^{b-m}}S=(m-b)w^{b-m}\int_0^w
 t^{m-b-1}(S+tf)^{b-m-1}\,dt .
\]
此式由对 \([t/(S+tf)]^{m-b}\) 求导得到。合并 Gamma 因子后为 \(\Gamma(m+1-b)\)，包括 \(m=-1\) 的解析延拓。关键换元为
\[
 X=(1-t)x,\qquad Y=(1-t)y+t,\qquad R=(1-t)r.
\]
这里 X、Y、R 是新分数，原记录的四个指数仍以下标 \(X_i\) 表示。于是
\(S'=XY+XR D+YR E=(1-t)(S+t f)\)，\(V'=Ye+Rp\)。所有 p 的角分母都回到上一节形式。新平均中心 \(e+c(V'-e)\)，\(c=(1-u)/(1-t)\)。写 \(f_i'=|V'-p_i|^2\)，中心到 \(p_i\) 的距离平方为
\(D_{1i}+c(f_i'-f_1'-D_{1i})+c^2 f_1'\)。
三项以内的距离平方乘积只需单次两向量内积收缩，四次向量内积不存在。

对 \(c^l\) 一项，除 \(X^{2+X_0}R^{1+X_2}(1-Y)^{-j_5}\)、角分子以及上述四基函数外，剩余积分为
\[
\begin{aligned}
 Y^{-2b}\int_0^Y &dt\,t^{m-1-b}(1-t)^{a-k-n-l-3-j_7-7b}
 (Y-t)^{2+X_1+2b}\\
 &\times\int_t^1dw\,w^{b-m}\int_w^1ds\,
 s^{1+a-2n-l}(s-w)^{b+n+l-1}(1-s)^{2+k-a+6b}.
\end{aligned}
\]
该次序只留下一个与角积分共享的变量 Y。各次积分都把 b 乘进对数周期。

令 \(S_0=b\int_w^1 (s-w)^{b-1}(1-s)^{6b}ds\)，\(S_1=b\int_w^1(s-w)^b(1-s)^{6b}ds/s\)。对任意移位用 \(d_s[s^j(s-w)^{b+1}(1-s)^{6b+1}]\) 递推，余下
\(dS_0/b=7S_0 d\log(1-w)\)，\(dS_1/b=(S_1-S_0)d\log w\)。
再记 \(W_i=b\int_t^1w^{b-1}S_i(w)\,dw\)，额外整数幂由 \(d_w[w^{b+j}(1-w)S_i]\) 消掉。令
\[
 U=\frac{t^{-b}(1-t)^{-7b}}{C_s}
 (t^b S_0,t^b S_1,W_0,W_1)^t,\qquad
 C_s=\frac{\Gamma(1+b)\Gamma(1+6b)}{\Gamma(1+7b)}.
\]
则 \(U(1)=(1,0,0,0)^t,\ dU/b=(P_0\,d\log t+P_1\,d\log(1-t))U\)，其中
\[
 P_0=\begin{pmatrix}0&0&0&0\\-1&1&0&0\\-1&0&-1&0\\0&-1&0&-1\end{pmatrix},
 \qquad P_1=\operatorname{diag}(0,-7,-7,-7).
\]
最后定义 \(T_j=bY^{-2b}\int_0^Y (Y-t)^{2b}U(t)\,dt/(t-j)\)，\(j=0,1,Y\)。约化有理幂时需在 t 的零端乘 \(t^{\delta b}\)。\(P_0\) 零特征值的首项为 \(v=(1,1,-1,-1)^t\)，故 \(T_0=v/\delta+O(1)\)。分部积分的有理系数保留对 \(\delta\) 的一次导数，取常数项时要计入此导数乘 v。再由 \((P_0+\delta I)T_0+P_1T_1+2T_Y=0\) 消掉零特征空间以外的 \(T_0\)。在本组中剩余的零特征分量系数逐项合并为零。最后只需
\[
 \frac1b\,d\binom{T_1}{T_Y}=
 \left[
 \begin{pmatrix}-2I&0\\P_1&P_0\end{pmatrix}d\log Y+
 \begin{pmatrix}2I&-2I\\-P_1&P_1\end{pmatrix}d\log(1-Y)
 \right]\binom{T_1}{T_Y}.
\]

## 128 维系统和核验

在 \(Y\to1\)，两个周期均有常数项
\(-b\int_0^1(1-t)^{2b}U(t)\,dt/(1-t)\)，由上述 t 方程从 1 端展开。\(T_1\) 另有
\((1-Y)^{2b}\Gamma(1+2b)\Gamma(1-2b)U(1)/2\)，来自 \(1-t\) 与 \(1-Y\) 同阶的区域。与 \(A(Y)\) 做张量积即为 128 维系统，1 端只激活特征值 5 和 7。对 0 端，八维部分实际解至多 \(Y^{-b}\) 乘对数，16 维部分最小特征值 2。乘积对充分小正 b 趋零。零端矩阵 \(M\) 仍有八个零方向，不能直接求逆。以 P 表示其零特征投影，\((M+P)^{-1}-P\) 只恢复总导数方程中的非零部分，P 分量保留正规化迭代积分。程序逐阶检查投影方程和完整总导数。

[最终程序](../src/v20jbeam3_exact.py) 按 \(1\to0\) 的路径有序积分计算字母 \(0,1,-1\) 的正规化 GPL，使用 [Euler 和化简](../src/moments_euler.py)。提取五次对数积分的 \(b^{-5}\) 和角积分共同的 \(b^{-2}\) 后，约化权至少带 \(b^2\)，故保留到总权六足够。两条路线的共同 Gamma 因子为
\[
 8 e^{-3\gamma_E b}\frac{\Gamma(1-2b)\Gamma(1+6b)}{\Gamma(1+7b)} .
\]
\(1/h\) 及所有整数移位留在有理权中。三角边的 [341 个余式系数](../results/v20jbeam3_rows.json) 给出 [三组结果](../results/v20jbeam3.json)。每组中的交错常数自行消去。

[交叉检验](../results/v20jbeam_cross.json) 给不含 \(D_{13}^{-1}\) 的 141 条再乘 \(D_{13}/D_{13}\)，故同一输入分别走完全各向同性和移位后的两条路线。四组在 \(b^{-5}\) 至 \(b^1\) 的七个系数全部相同。两条路线共享 p 的四基系统。另用同一移位程序计算 \(FFf\) 的组 68、负边只为 13 的四条，与 [独立的射线算法](../results/v20jetline_7_FFf.json) 的七个系数全部相同。该组只做对照，不计入本节汇总。

[数值检查](../results/v20jbeam_num.json) 在三个正分数点以 Gauss 超几何函数直接求单点和单角分母核，十八项最大相对差低于 \(1.2\times10^{-15}\)。对 s、w、t 整数移位，在两组内点对微分方程解和独立求积做比较，最大绝对差低于 \(1.4\times10^{-11}\)。这些检查分别发现过单点 \(1/r\) 以及递推中 \(rq\) 的尺度遗漏，均已修正并重新生成全部结果。交叉检查没有另用独立全积分器重算目标的 104 条三角边记录。

~~~bash
python src/v20jbeam.py
python src/v20jbeam3_exact.py
python src/v20jbeam_cross.py
python src/v20jbeam_num.py
python src/v20jbeam_total.py
python tests/v20jbeam_test.py
~~~
