# 两个探测器三体传播子与总质量同时出现的四粒子喷注树

[输入表](../results/v20jet4_rows.jsonl.gz) 中 \(I=(7,11,15^k)\) 共有三组。\(k=1\) 的 \(J=\varnothing,(7)\) 各有 4167、3053 条，\(k=2\) 的 \(J=\varnothing\) 有 5559 条。它们共同给出 \(K_{3q;4}\) 的一个子和。[全色精确式](../results/v20jetdbl_all.json) 已计入 [喷注归一化](v20k2.md) 和全部分子。`values` 用 \(b=-\epsilon\)，`epsilon` 用 \(\epsilon\)，次序都从 \(-3\) 到 \(1\)。更高极点逐色为零。`before_terminal` 保留代入平行标量之前的表达式，便于复核。

|颜色|行数|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|\(b^1\)|
|---|---:|---:|---:|---:|---:|---:|
|FFF|2749|−1.222222|14.286777|−88.266737|380.760595|−1297.578638|
|FFA|3833|1.326139|−15.022352|86.184486|−303.655911|505.650106|
|FAA|5126|−1.251958|16.608777|−124.963722|731.379920|−3855.927570|
|FAf|1071|0.066667|−1.532222|12.416694|−61.255679|214.457180|

本组没有 FFf 输入。最高极点的四个系数依次为
\[
 -\frac{11}{9},\qquad -\frac{71}{6}+\frac{4\pi^2}3,\qquad
 \frac{959}{180}-\frac{2\pi^2}3,\qquad\frac1{15}.
\]
FAf 的 1071 条在第一步全部求出。其余三色另外有 3164 条含两个负角幂，需要分别处理同一探测器和不同探测器处的角极点。以下给出两种情况的推导和验证。

## 1. 至多一个角极点

记 \(x,y,r,s=x_0,x_1,x_2,x_3\)，\(T_e=x+y+r+s\)，\(h=1+b\)。取 \(p_0=0,p_1=e,p_2=u,p_3=v\)，其中 \(e^2=1\)，记 \(d_{ij}=(p_i-p_j)^2\)。三体和四体分母依次为
\[
 A=xy+xr d_{02}+yr d_{12},\quad
 B=xy+xs d_{03}+ys d_{13},\quad
 H=A+B-xy+rs d_{23}.
\]
被积函数的共同测度为
\[
 \frac{8e^{-3\gamma_E b}}{h\Gamma(h)^3}
 \,\delta(1-T_e)\,xy\,(xyrs)^{1+2b}\,dx\,dy\,dr\,ds\,
 d\mu(u)\,d\mu(v),\qquad
 d\mu(u)=\Gamma(h)\pi^{-h}d^{2h}u.
\]
每条输入另乘 \(b^j\) 和有理系数、能量与角幂、\(1/(ABH^k)\) 及 \(J\) 中指定的外部分母。取
\(t=x/(x+y), Y=1-t, p=t/Y, R=r/(x+y), S=s/(x+y)\)。除去 \((x+y)^2\) 后用小写 \(A',B',H'\) 表示上述三分母。利用探测器和未观测腿交换，再把外部分母一同交换，令唯一可能的负角幂为 \(d_{13}^{-1}\)。

[角积分程序](../src/v20jetdbl.py) 对 \(A',H'^k\) 用 Feynman 参数 \(\alpha\in[0,1]\) 合并。置
\[
 \sigma=S/(1+S),\quad w=\sigma\alpha,\quad Z=1+R(1-w),
 \quad v=Ye+\sqrt{tY}\,z,\quad u=Ye+\sqrt{tY}\,(\ell+wz).
\]
则 \(Q=z^2\)，并有
\[
 (1-\alpha)A'+\frac{\alpha H'}{1+S}
 =tY\,[R\ell^2+Z(1+wQ)],\qquad
 B'=(1+S)tY(1+\sigma Q).
\]
合并的权为 \(k\alpha^{k-1}d\alpha/(1+S)^k\)。按旋转对称性，\(2m\) 个单位方向向量的平均为所有成对收缩之和除以 \(2^m(h)_m\)。把 \(\ell\) 各项化为 \((\ell^2)^d\) 后，径向积分连同系数 \(k\) 给
\[
 k B(h+d,k+1-h-d) R^{-h-d}
 [Z(1+wQ)]^{b+d-k}.
\]
对超出绝对收敛带的整数幂作亚纯延拓。把 \(\sqrt p\, z\cdot e=(Q+p-d_{13}/(tY))/2\) 代回有角极点的项，其余 \(z\) 方向幂也直接收缩。

对剩余 \(p\) 积分，把 \(p\) 看成新向量 \(\omega\) 的平方。定义
\[
 J_{ij}=\int d\mu(\omega)
 \frac{(\omega^2)^{i+3b}(1+\omega^2)^{-j-8b}}{|\omega-z|^2},\quad
 (C_0,C_1,C_2)=b\,(B(4b,4b), J_{00}, QJ_{-1,0}).
\]
无角极点时只有普通 Beta 函数。沿 \(\omega-z\) 的分部积分给
\[
 (j+8b)(1+Q)J_{0,j+1}
 =(j+3b)J_{0,j}+3bQJ_{-1,j}+bB(4b,j+4b).
\]
配合 \(J_{-1,j+1}=J_{-1,j}-J_{0,j+1}\) 以及
\(J_{ij}=J_{i-1,j-1}-J_{i-1,j}\)，所有输入只需三个分量。令 \(V=C_0+3C_1+3C_2\)，对 \(Q\) 缩放后
\[
 Q\,\partial_Q C_1=b[-4 C_1+V/(1+Q)],\qquad
 Q\,\partial_Q C_2=b[4 C_2-Q V/(1+Q)] .
\]
\(Q\to0\) 的两支分别为
\[
 (B_*,B_*,0),\quad Q^{4b} H_*(0,3/5,1),\qquad
 B_*=\frac{\Gamma(1+4b)^2}{2\Gamma(1+8b)},\quad
 H_*=\frac{5\Gamma(1+b)^2\Gamma(1-4b)\Gamma(1+4b)}
 {4\Gamma(1-3b)\Gamma(1+5b)} .
\]
第一支直接令 \(Q=0\)，第二支令 \(\omega=\sqrt Q\,\omega'\) 后作无质量卷积。

取 \(W=\alpha/(1-\alpha)\)。四个正半轴的非整数幂为
\[
 \left[\frac{R S^2 Q\,Z_1 Z_2}
 {(1+S)^2(1+W)^2(1+R+S)^8}\right]^b,
\quad Z_1=(1+S)(1+W)+R(1+S+W),\quad Z_2=(1+S)(1+W)+SWQ.
\]
[逐轴连接](../src/v20jetdbl_stage.py) 与 [前向分部积分](../src/v20jetdbl_fast.py) 先算 \(Q,R\)，再分别按 \(W,S\) 与 \(S,W\) 两种次序计算。每轴在基中提出一个 \(b^{-1}\)，两次 Beta 归一化另外提出 \(b^{-2}\)。[合成公式](../src/v20jetdbl_exact.py) 乘回
\(8e^{-3\gamma_E b}\Gamma(1-b)/(b^6 h\Gamma(1+b)^2)\)。两序的 9615 条原始行按三个分母组和四种颜色分别逐系数严格相同。有限位置高阶极点 \(a_i\) 的左端项必须用 \((0-a_i)^{n+1}\)，这一符号可以由上述交换顺序复核。

## 2. 两个角极点的精确拆分

设 \(E=d_{12}\)。同向情形 \(F=d_{13}\)，交叉情形 \(F=d_{03}\)。[代数降阶](../src/v20jetdbl_cut.py) 依次使用
\[
 xr\,d_{02}=A-xy-yrE,\qquad rs\,d_{23}=H-A-B+xy
\]
及第二腿对应的恒等式。在任何分母抵消时停止该项的拆分。3164 条原始行变成 5203 条非零行。抵消 \(E\) 或 \(F\) 后用第一节，只剩 \(A,B\) 时使用 [两个独立三体积分](v20jetind.md)，只剩一个三体分母时使用 [高斯叶节点积分](../src/v20star.py)。后者中 \(I=(11,15), (E,F)=(d_{12},d_{13})\) 需单独处理最后一轴的 \(0,\pm1\) 三个字母。[计算](../src/v20jetdbl_signed.py) 在 1 处分段，右半轴取倒数，在两侧匹配正则解。固定两种不同的齐次坐标所得值相同。

全部五个分母都保留时，\(H^{-2}\) 项和外部分母 \(J=(7)\) 在合并中消掉。同向情形再对 \(r,s\) 对称化，顶层只剩下
\[
 (1,-3/2,1/2)(1+b)(b^3-3b^2+4b+4)\,\mathcal S
 +(1,-2,1)(1+b)^3\,\mathcal X.
\]
两个标量分别将
\[
 \frac{x^2 T_e}{rs\,ABHEF},\qquad
 \frac{xy T_e}{rs\,ABHEF}
\]
乘入第一节公共测度，取同向和交叉的 \(F\)。[代数测试](../tests/v20jetdbl_extra.py) 在两组独立有理点检查拆分前后相同，同时用多项式恒等式核对上述两种顶层系数。

## 3. 交叉标量的 Gram 行列式

取 \(\Delta=\det\operatorname{Gram}(e,u,v)\)。在五个不变量 \(A,B,H,E,F\) 上，角测度正比于 \(\Delta^{b-1}\)。\(A=B=E=F=H=0\) 时交叉标量满足
\[
 \Delta=0,\qquad 4r^2s^2\left.\partial_H\Delta\right|_0=-(y+r)(x+s).
\]
例如代入 \(u^2=(A-xy-yrE)/(xr),\ v^2=F,\ (v-e)^2=(B-xy-xsF)/(ys)\) 即可验证。在 Gram 区间两个端点先取 \(\Re b>0\)，对 \(\partial_H(\Delta^b/H)\) 分部积分，再延拓。设
\[
 W=4r^2s^2(\Delta-bH\partial_H\Delta)+(1-b)H(y+r)(x+s).
\]
\(W\) 已无单独的 \(H^1\) 项。[拆分程序](../src/v20jetdbl_cross.py) 还乘了 \(x^2y^2\) 清分母。利用 \(T_e/[(y+r)(x+s)]=(y+r)^{-1}+(x+s)^{-1}\) 和同时交换 \(x,y\) 及 \(r,s\) 的对称性，\(\mathcal X\) 的被积函数可替为
\[
 \frac{2xy W}{(1-b)\,rs(y+r)\,ABH^2EF}.
\]
展开 \(W\) 后每一项都能约去至少一个分母。

第一节的 Cauchy 系统此时多出 \(y+r\) 的外部因子。将剩余角极点统一到 \(d_{13}\) 后，该因子在 \(p\) 内引入 \(1/(p+m)\)，其中 \(m=R/(1+R)\) 或 \(m=(1+S)/S\)。[五分量连接](../src/v20jetdbl_shift.py) 在原三分量之外取
\[
 L=b\int_0^\infty\frac{p^{4b}dp}{(1+p)^{8b}(p+m)},\qquad
 F_m=b(m+Q)\int d\mu(\omega)\frac{(\omega^2)^{3b}}
 {(1+\omega^2)^{8b}|\omega-z|^2(\omega^2+m)} .
\]
对 \(\omega\) 和 \(p\) 作缩放和分部积分，得到
\[
 \frac{dL}{b}=(4L-4C_0)d\log m+(4C_0-8L)d\log|m-1|,
\]
\[
 \begin{aligned}
 \frac{d F_m}{b}={}&(3F_m-3C_2-C_0+L)d\log m
 +(V-8F_m)d\log|m-1|+2F_m d\log(m+Q)\\
 &+(C_0+3C_2-L-F_m)d\log Q-Vd\log(1+Q).
 \end{aligned}
\]
按先 \(Q\to0\)、后 \(R,S\to0\) 的次序取正则化常数，\(F_m=C_1-L\)。
若 \(m\to0\) 则 \(L=C_0-\Gamma(1+4b)\Gamma(1-4b)/4\)。若 \(m\to\infty\) 则 \(L=\Gamma(1+4b)\Gamma(1-4b)/4\)。两种 \(m\) 的连接在有理点满足平坦条件，将最后两轴交换也得到[相同的精确式](../results/v20jetdbl_shifted_check.json)。最终
\[
 \begin{aligned}
 \mathcal X={}&\frac{4}{27b^2}+\frac{52/81-8\pi^2/27}{b}
 -\frac{2060}{81}+16\zeta(3)+\frac{197\pi^2}{81}\\
 &+b\left(\frac{235003}{729}-\frac{2303\pi^2}{81}
 -\frac{2452\zeta(3)}{27}-\frac{22\pi^4}{81}\right)+O(b^2).
 \end{aligned}
\]

## 4. 同向标量的六条正半轴

同向时五个分母同时取零给出 \(4r^2s^2\Delta=-xy(rs+yT_e)\)。这里直接保留标量 \(\mathcal S\)。先对 \(A',B',H'\) 引入投影 Schwinger 参数 \(u_0,v_0,1\)，并设
\[
 P=\frac{v_0}{1+u_0},\qquad Q=\frac{u_0}{1+v_0},\qquad \eta=PQ<1,\qquad
 R=\frac{a(1+P)}{\lambda-1},\quad S=\frac{(1-a)(1+Q)}{\lambda-1}.
\]
本节的 \(Q\) 是新的正参数。\(0<a<1,\lambda>1\)，且
\(du_0\,dv_0=(1+P)(1+Q)(1-\eta)^{-3}dP\,dQ\)。令
\(\xi=(u-Ye)/\sqrt{tY},\ \chi=(v-Ye)/\sqrt{tY}\)。去掉 \(tY\) 后，\(u_0 A'+v_0 B'+H'\) 的常数项与二次型矩阵分别为
\[
 T_0=\frac{(1+P)(1+Q)\lambda}{(1-\eta)(\lambda-1)},\qquad
 M=\begin{pmatrix}R(1+u_0+S)&-RS\\-RS&S(1+v_0+R)\end{pmatrix}.
\]
写 \(T_0 M^{-1}=\left(\begin{smallmatrix}D&C\\C&D'\end{smallmatrix}\right)\)，则
\[
 C=\frac{(1-\eta)\lambda}{\lambda-\eta},\qquad
 D-C=\frac{\lambda(\lambda-1)}{a(\lambda-\eta)},\qquad
 D'-C=\frac{\lambda(\lambda-1)}{(1-a)(\lambda-\eta)}.
\]
两个剩余二体分母同为到 \(\sqrt p\,e\) 的距离平方。把相应 Schwinger 参数按 \(T_0\) 归一化后记为 \(\rho,\rho'\)。两次高斯积分依赖
\[
 U_0=(1+D\rho)(1+D'\rho')-C^2\rho\rho',\quad
 F_0=(1+(D+p)\rho)(1+(D'+p)\rho')-(C+p)^2\rho\rho'.
\]
它们的幂为 \(2-3b,-3+2b\)。取
\(\rho(D-C)=\alpha/(1-\alpha),\ \rho'(D'-C)=\beta/(1-\beta)\)，使两个多项式共享同一个组合 \(G=a\alpha+(1-a)\beta\)。具体地，
\[
 (1-\alpha)(1-\beta)U_0=\frac{U_g}{\lambda-1},
 \quad
 (1-\alpha)(1-\beta)F_0=\frac{\lambda U_g+p(\lambda-\eta)G}{\lambda(\lambda-1)},
 \quad U_g=\lambda-1+(1-\eta)G .
\]

将 \(a\alpha,(1-a)\beta,a(1-\alpha),(1-a)(1-\beta)\) 记为 \(g,G-g,(1-G)z,(1-G)(1-z)\)。此时 \(a=g+(1-G)z\)，\(0<g<G,\ 0<G,z<1\)。乘上 Jacobian，\(\mathcal S\) 成为
\[
 \begin{aligned}
 &\frac{8e^{-3\gamma_E b}\Gamma(3-2b)}{h\Gamma(h)}
 \int dP\,dQ\,d\lambda\,dp\,dG\,dg\,dz\
 \frac{p^{1+4b}(1-G)^{2b-1}[z(1-z)]^{b-1}}{(1+p)^{2+8b}}\\
 &\ \cdot
 \frac{[(1+P)(1+Q)]^{-1+2b}(\lambda-1)^{4+6b}
 (\lambda-\eta)^{1-b}U_g^{2-3b}}
 {[\lambda U_g+p(\lambda-\eta)G]^{3-2b}
 [\lambda+Q+(P-Q)(g+(1-G)z)]^{4+8b}} .
 \end{aligned}
\]
这里 \(p>0,\ P,Q>0,\ PQ<1\)。这个表达式保持所有物理因子为正，也是独立数值积分的出发点。

先积掉 \(g\)。所得两个端点经 \((P,Q,z)\leftrightarrow(Q,P,1-z)\) 互换，在 \(P=Q\) 使用对称主值，等于取 \(g=G\) 一项并乘 \(2/[(3+8b)(Q-P)]\)，同时将末项幂 \(4+8b\) 降到 \(3+8b\)。主值可由 \(Q\) 从上半平面靠近正实轴、最后取实部实现。六个正半轴变量取为 \(p\) 以及
\[
 X=\lambda-1,\quad Y_0=\eta/(1-\eta),\quad q=Q,\quad
 R_0=G/(1-G),\quad w=z/(1-z).
\]
置
\[
 K=1+X(1+Y_0),\quad U=X(1+Y_0)(1+R_0)+R_0,\quad
 F=(1+X)U+p K R_0,
\]
\[
 A_0=(1+X)q(1+Y_0)+Y_0,\quad
 A_1=(1+X+q)q(1+Y_0),\quad
 T=A_1+[R_0+w(1+R_0)]A_0 .
\]
除公共因子 \(16e^{-3\gamma_E b}\Gamma(3-2b)/(h\Gamma(h)(3+8b))\) 外，[实算输入](../src/v20jetdbl_walk.py) 正是
\[
 \frac{X^{4+6b}(1+Y_0)^{3+8b}q^{4+6b}(1+R_0)^{3+7b}
 p^{1+4b}w^{b-1}(1+w)^{3+6b}K^{1-b}U^{2-3b}}
 {(1+p)^{2+8b}F^{3-2b}T^{3+8b}(1+q)^{1-2b}
 [q(1+Y_0)+Y_0]^{1-2b}[q^2(1+Y_0)-Y_0]} .
\]

## 5. 三个表观二次字母的精确消失

按 \(p,w,R_0,X,Y_0,q\) 的次序做对数连接推送，每次把一个 \(b\) 吸入原函数。前三轴的秩依次为 2、4、16。到 \(X\) 时有 2102 项，[通分程序](../src/v20jetdbl_poly.py) 逐分量提取所有线性分母，再在每个极点处做有限阶 Taylor 展开并分部积分。输出是 90 分量的向量。[第五轴](../src/v20jetdbl_y.py) 保留全部端点分量，输出秩为 720。对任意一轴，在简单极点 \(r_i\) 上积分 \(b\,du/(u-r_i)\)，比它高的幂由
\[
 d[(u-r_i)^m Z(u)]=(u-r_i)^{m-1}(m+bM_i)Z\,du
 +b\sum_{j\ne i} M_j \frac{(u-r_i)^m Z}{u-r_j}\,du
\]
按 \(|m|\) 递减规约，这里 \(dZ=b\sum M_j d\log(u-r_j) Z\)。两端保留正则化常数项，包括幂级数对有理高次极点的贡献。

第五轴需要带符号的边界条件。\(q\to0^+\) 时 \(Y_0\) 的六个非零极点分为三簇
\[
 \left\{\frac{q^2}{1+q},\frac{q^2}{1-q^2},\frac{q^2}{1+q-q^2}\right\},
 \qquad \left\{\frac q{1-q},-\frac q{1+q}\right\},\qquad \{-1\}.
\]
取 \(q+i0\)，所有能进入正积分轴的根都从上半平面靠近。每簇除以相应的 \(q^2,q,1\) 后只需 \(0,\pm1\) 的连接。此前更小尺度的根并到 0，更大尺度的根不贡献此层的微分。把层内路径在 1 处分段，右半段取倒数。[切向基点程序](../src/v20jetdbl_sboundary.py) 过正根时从下方绕过，所以 \(d\log(t-1)\) 的跳跃是 \(+i\pi\)，矩阵为 \(\exp(i\pi b M_+)\)。最后一轴本身经过正根时从上方绕过，跳跃为 \(-i\pi\)。最终只保留定向积分的实部。

最后一轴的矩阵连接是 \(dZ=b\sum_i M_i d\log f_i(q)\,Z\)，其七个多项式按顺序为
\[
 q,\quad q-1,\quad q+1,\quad 2q+1,\quad q^2+1,\quad q^2-q-1,\quad q^2+q+1.
\]
有理外权的公分母是 \(q^5(q-1)(q+1)^2\)，分子次数不超过 9。将其 \(b^k\) 的十个系数排成行块 \(A_k\)，将起点 \(b^j\) 的常数按交错 Euler 和的有理基分列为 \(V_j\)。每个迭代积分字 \(i_1\cdots i_n\) 的系数直接计算
\[
 A_k M_{i_1}\cdots M_{i_n}V_j,\qquad k+j+n\le 6.
\]
前五轴已提出 \(b^{-5}\)。由正参数积分，最后一轴在 0 端至多有对数及 \(O(b)\) 幂，在无穷端至少按 \(q^{-3+O(b)}\) 衰减。具体可在 \(Q\to0\) 将 \(P\) 分为 \(P<2Q\) 的主值区和 \(2Q<P<1/Q\)，后者由 \(1/(P-Q)\) 至多产生对数，近主值的部分将光滑分子减去 \(P=Q\) 取值即可。在 \(Q\to\infty\) 用 \(0<P<1/Q\)，主值因子和 \((1+Q)^{-1+2b}\) 同时衰减。程序还逐阶检验全部不可积端点项为零，因而此处可先展开再做末轴积分。

[逐词收缩](../src/v20jetdbl_contract.py) 将矩阵分母清除，再从字的两端分别相乘。定长整数乘法前按绝对值范数检查上界，可能越界的最后乘法改用任意精度整数。非零结果只有 [446 个字与常数基组合](../results/v20jetdbl_words.json.gz)，其中仅有前三个字母。这个消去在积分之前已经成立，没有用数值拟合。末轴的有理项用
\(\int R' G_w=[R G_w]-\int R G_w'\) 化简，取零点和无穷点的常数项。取倒数时
\(d\log(q-a)=d\log(t-a)-d\log t\) 对 \(a=\pm1\) 成立，故只需同一组交错 Euler 和。[末轴计算](../src/v20jetdbl_terminal.py) 得
\[
 \begin{aligned}
 \mathcal S={}&\frac{2\pi^2/9-2}{b^2}
 +\frac{865/27-52\pi^2/27-40\zeta(3)/3}{b}\\
 &-\frac{16693}{54}+\frac{\pi^4}{30}+80\zeta(3)+\frac{3829\pi^2}{162}\\
 &+b\left(\frac{2248921}{972}-\frac{254665\pi^2}{972}
 -\frac{21076\zeta(3)}{27}-\frac{1472\zeta(5)}3
 +\frac{3961\pi^4}{810}+\frac{848\pi^2\zeta(3)}9\right)+O(b^2).
 \end{aligned}
\]

## 6. 独立验证与复现

两个标量的双极点可以直接令 \(E=F=0\)。交叉情形是
\[
 8\int_{\Delta_3}\frac{x^2y^2}{(x+s)^2(y+r)^2}=\frac4{27}.
\]
同向情形是
\[
 8\int_{\Delta_3}\frac{xy^2}{(y+r)(y+s)(1-x)}
 =\frac83\int_0^1\frac{-z^2\log z}{1+z}\,dz
 =\frac{2\pi^2}{9}-2.
\]
单极点另需一个角积分的有限部。令 \(\ell=u-e\)，另一腿固定在相应的角极点，用参数 \(\alpha\) 合并 \(A,H\)。同向时设 \(x'=x,y'=y+\alpha s\)，交叉时设 \(x'=x+\alpha s,y'=y\)。取 \(L=x'(y'+r), D=r(x'+y'), K=(x'r)^2/L\)，则
\[
 \operatorname{FP}_{b=0}\int
 \frac{d\mu(\ell)}{\ell^2[L+2x'r\,e\cdot\ell+D\ell^2]^2}
 =\frac{\log[L/(D-K)]-1+K/(D-K)}{L^2}.
\]
这是先降成一次分母、再对 \(L\) 求负导数的结果。加上能量幂和前因子的导数，直接积掉 \(\alpha\) 后只剩能量上的有理函数和对数。[独立留数计算](../src/v20jetdbl_residue.py) 用两种积分顺序核实两个标量的 \(b^{-2},b^{-1}\) 均和全式相同。

同向标量的另一条数值路径保留第四节 \(g\) 的两个端点，直接用 Gauss 超几何函数积掉 \(p,z\)。将 \(1-G\) 的零阶值减去后按 \(b\) 展开四个系数。[四维积分](../src/v20jetdbl_quad.py) 使用 [C++ Taylor 多项式](../src/v20jetdbl_quad.cpp)，各轴最高 68 点。[收敛表](../results/v20jetdbl_parallel_numeric.json) 的末项与闭式四个系数依次相差 \(1.7\cdot10^{-15}, 2.7\cdot10^{-14},1.0\cdot10^{-10},5.3\cdot10^{-9}\)。这些差值用于数值核对，不作为严格误差上界。另有 [Beta 与 3F2 的多重和](../src/v20jetdbl_series.py)，只作为正参数表示的辅助核对。

[其他检查](../results/v20jetdbl_checks.json) 覆盖 81 个角分子在两个几何点的球面积分、15 对 Cauchy 参数在两个径向点的独立积分，以及分子恰好消掉 \(AB\) 的完整归一化算例。该算例取 \(x^{-1}H^{-2}\)，直接作高斯和 Dirichlet 积分给
\[
 \frac{8e^{-3\gamma_E b}\Gamma(1+b)\Gamma(-2b)}{1+b}
 B(2+4b,3+4b)\frac{\Gamma(4+5b)}{\Gamma(6+7b)}.
\]
[改换齐次坐标](../results/v20jetdbl_signed_check.json) 后，分段处理的两个低阶子表也逐项相同。

在项目目录执行 `python src/v20jetdbl_reproduce.py` 可从保存的有理字表复核末轴、两个标量的独立留数以及全色合成。加 `--full` 从原始喷注表重建全部分析步骤，加 `--checks` 运行额外积分顺序、角检查和四维数值核对。后者需要本机 `g++`。完整重算生成的 `build/v20jetdbl_*` 是可重建的中间数据。精确系数存于 [全色结果](../results/v20jetdbl_all.json)，物理结论只对应本节指定的三组树图。

