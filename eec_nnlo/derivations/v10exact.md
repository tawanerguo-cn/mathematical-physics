# 三共线全分子积分的解析解

采用 [CDR 测度](cdr_phase.md)，Born，\(a=\alpha_s/(2\pi)\)，\(Q=\mu=1\)。沿用 [v9 三共线定义](v9triple.md) 的共同质量上界 \(\eta=1\)。记 \(b=-\epsilon,~h=1+b\)。本节的 z 专指第三个光锥分数，外部 EEC 角变量记为 \(z_E\)。本计算对该延拓的每个 Laurent 系数到常数项给出闭式，未由表格拟合。

## 1. 不经端点截断的二维 IBP

令 \(x=1-y-z,~X=1-x,~Y=1-y,~Z=1-z,~W=(xyz)^b\)，在正单纯形积分 \(dy\,dz\)。v9shape.json 的 full 来自横向球面精确积分。其前三个分量由置换联系，逐个交叉相乘检查后，只需把共同腿为 x 的一项乘三。设
\[
 R=yz/(YZ),\qquad G=(1-R){}_2F_1(1,1;1+b;R).
\]
因 \(1-R=x/(YZ)\)，将高斯函数的系数乘 \(YZ/x\) 就是 G 的系数。对每个核所求的二维积分为
\[
 J=\int W\left(G\frac{P}{D_G}+\frac{Q}{D_R}\right)\frac{dy\,dz}{b(1+b)},\quad
 D_G=xyzYZ,\qquad D_R=xyz(XYZ)^4 .
\]
分子 P、Q 为分数总次数至多 6、15 的多项式，前者对 y、z 交换对称，后者全对称。[代码](../src/v10ibp.py) 从六核的全维系数直接生成。

高斯级数的相邻项满足 \((n+b)f_n=n f_{n-1}\)。由此
\[
 R\partial_R G=b-bG/(1-R),\qquad
 \partial_y(WG)=-2b WG/x+bW/(yY).
\]
第二式将高斯权的导数降成自身和普通 Dirichlet 权。对次数至多 4 的单项 U 作 \(\partial_y[WG U/(zZ)]\)，映射到上述两个分母给出
\[
 \left(yY(x\partial_y U-2bU),~b x (XYZ)^4 U/(YZ)\right).
\]
对次数至多 11 的 V 作 \(\partial_y[W V/(X^3 Y^3 Z^4)]\)，第二列产生
\[
 z\{xyXY\partial_y V+[b(x-y)XY+3xy(X-Y)]V\}.
\]
先在 b 充分大时边界消失，再按参数亚纯延拓。按各自对称群平均后，第一列约化的非齐次项移入第二列。用 \(b=7/13\) 仅选择独立行列，随后在 \(\mathbb Q[b]\) 上无分母求解并逐项乘回全部单项验证，未借助有限点插值。两个有附加候选列的空间分别有 16、27 行独立约束。解出后只用以下四个积分，未要求它们构成最小基。
\[
 I_0=\int W,\quad I_c=\int W/(YZ),\quad I_g=\int WG/(YZ),\quad I_m=\int WG/(xyz).
\]
[约化表](../results/v10ibp.json) 中依次名为 base、cross、Gcross、Gmain，条目是有理函数的分子与分母。实际组合只出现 \(I_m-I_g\)，故六核共同只需三个独立的输入组合。

## 2. 三个常规积分

直接有 \(I_0=\Gamma(1+b)^3/\Gamma(3+3b)\)。对 \(I_c\) 先令 \(y=t(1-z)\)，展开 \(1/(1-y)\)，得
\[
 I_c=\sum_{k\ge1}B(k+b,1+b)B(k+2b,1+b)
 =\zeta_2-7b\zeta_3+\tfrac{45}2b^2\zeta_4+O(b^3).
\]
其余两项用 \(t=y/(1-z),u=z/(1-y)\) 将域化为单位正方形。此时 \(R=tu,~x=(1-t)(1-u)/(1-tu)\)，Jacobian 为 \((1-t)(1-u)/(1-tu)^3\)。Euler 变换给
\[
 G=(1-R)^b H(R),\qquad
 H={}_2F_1(b,b;1+b;R)=1+\sum_{n\ge1}\frac{b(b)_n}{n!(n+b)}R^n .
\]
\(I_g\) 的被积式为
\((tu)^b[(1-t)(1-u)]^{2b}(1-tu)^{-1-2b} H(tu)\)。置 \(H=1\) 时常规部分为
\[
 \sum_{k\ge1}\frac{(1+2b)_{k-1}}{(k-1)!} B(k+b,1+2b)^2 .
\]
另加 \(b^2\int_0^1\int_0^1 \mathrm{Li}_2(tu)/(1-tu)\,dtdu=b^2\zeta(2,2)\)。故
\[
 I_g=\zeta_2-8b\zeta_3+\tfrac{123}4b^2\zeta_4+O(b^3).
\]
例如令 \(H_j=\sum_{l<k}l^{-j}\)，提出 \(1/k^2\) 后，前两种级数项的对数一次系数分别为 \(-2H_1-5/k,-2H_1-6/k\)，二次分别为 \(-3\zeta_2+4H_2+13/(2k^2),-4\zeta_2+6H_2+9/k^2\)。指数还原后用下节的调和和即可。

## 3. 有极点的主积分

正方形中 \(I_m\) 被积式为
\[
 (tu)^{b-1}[(1-t)(1-u)]^{2b-1}(1-tu)^{-2b}H(tu).
\]
先加减 \(C=H(1)=\Gamma(1+b)\Gamma(1-b)\)，设 \(B_*=B(b,2b),~D_j=(b)_j/(3b)_j,~h_n=b(b)_n/[n!(n+b)]\)。两个 Euler 积分给出严格恒等式
\[
 I_m/B_*^2=C L+J_1,\quad L=\sum_{m\ge0}\frac{(2b)_m}{m!}D_m^2,\quad
 J_1=\sum_{n\ge1}h_n\sum_{m\ge0}\frac{(2b)_m}{m!}(D_{m+n}^2-D_m^2).
\]
不能直接在 L 的无穷尾把 b 设零。写 \(L=1+(2b/9)\sum_{n\ge1}P_n/n\)，其中 \(P_1=1\) 且
\[
 P_{n+1}/P_n=\frac{(1+2v)(1+v)^2}{(1+3v)^2}
 =1-2v+8v^2-28v^3+96v^4+O(v^5),\qquad v=b/n.
\]
对正 b 先望远镜求和 \(\sum(P_n-P_{n+1})=1\)。于是
\[
 \sum P_n/n=1/(2b)+4b\sum P_n/n^2-14b^2\sum P_n/n^3+48b^3\sum P_n/n^4+O(b^4).
\]
用 \(P_n=1-2bH_1+b^2(6H_2+2H_1^2)+\cdots\)，此处调和和上限 n−1。全部只需 \(\zeta(2,1)=\zeta_3,~\zeta(2,2)=3\zeta_4/4,~\zeta(3,1)=\zeta_4/4,~\zeta(2,1,1)=\zeta_4\)，分别由迭代积分反序对偶、乘积关系和权四求和式得。结果为
\[
 L=(10+8b^2\zeta_2-44b^3\zeta_3+190b^4\zeta_4)/9+O(b^5).
\]

对 \(J_1\) 先分 \(m=0\)。此时
\[
 h_n=\frac{b^2}{n^2}\left[1+b(H_1-1/n)+b^2((H_1^2-H_2)/2-H_1/n+1/n^2)+\cdots\right],
\quad D_n^2=(1-4bH_1+8b^2(H_2+H_1^2)+\cdots)/9.
\]
得 \((-8b^2\zeta_2-4b^3\zeta_3+4b^4\zeta_4)/9\)。其余 m 正项首次贡献为
\[
 -\frac{8b^4}9\sum_{n,m\ge1}\frac1{mn^2}\sum_{j=0}^{n-1}\frac1{m+j}
 =-\frac{34b^4}9\zeta_4 .
\]
这里先对 m 求和给 \(\zeta_2+(H_1^2+H_2)/2\)。差分确保展开合法。具体地，在 \(|b|<\delta\) 小圆周，\(|h_n|\lesssim |b|^2 n^{-2+\delta}\)，m 正时模长分别有界于 \(O(|b|m^{-1+2\delta})\) 和 \(O(|b|(m+n)^{4\delta}\log(1+n/m))\)。按 m 大于 n 与否分开即可得可和上界。L 经望远镜处理后同样有局部一致收敛。最终
\[
 \boxed{ I_m=\frac5{2b^2}-\frac{15}2\zeta_2+18b\zeta_3-\frac{45}8 b^2\zeta_4+O(b^3) } .
\]

## 4. 还原系数和独立验证

将约化表乘上述积分，再乘 \(e^{-2\gamma_E b}/[2b\Gamma(2+2b)]\)，即六个母腿延拓系数。若上界为 \(\eta\)，再乘 \(\eta^{2b}\)。[符号程序](../src/v10exact.py) 与 [精确表](../results/v10exact.json) 用 Z2、Z3、Z4 表示 Riemann zeta 值，按 \(\epsilon^{-4}\) 至 \(\epsilon^0\) 排列。例如 FFF 的夸克母腿为
\[
 \frac2{\epsilon^4}+\frac3{\epsilon^3}+\frac{75/8-10\zeta_2}{\epsilon^2}
 +\frac{391/16-27\zeta_2/2-61\zeta_3/3}{\epsilon}
 +\frac{1925}{32}-\frac{351}8\zeta_2-\frac{43}2\zeta_3+\frac{89}4\zeta_4.
\]
六核与上一轮两维直接投影的 30 个系数最大绝对差 \(7.11\,10^{-14}\) 以内。另在 \(b=3.375,4.25\) 不展开，直接计算有序域与非有序主积分，最大差除两值绝对值之和小于 \(1.63\,10^{-13}\)，见 [独立积分](../results/v10validate.json)。这两维数检验的是延拓核的 IBP，并不代表物理维数结果。乘剥色三体全维 LO 并取 \(2Q+G\) 即得任意开角该延拓的解析投影。它与其它反项有重叠，见 [减除](v10forest.md)。
