# 小角四体夸克树中只有二粒子内部传播子的全部项

从 [四体树表](../results/v20jet4_rows.jsonl.gz) 取 \(I=\varnothing\)。[程序](../src/v20jetpair.py) 读入 25 个 \(J\) 分组共 1152 项，处理完两重角积分后，剩下 7 组。经 [对数微分系统](../src/v20jetpair_exact.py) 积完能量，得到 [逐色精确结果](../results/v20jetpair.json)。这一页只给 \(K_{3q;4}\) 的这个子和。令 \(b=-\epsilon,\ h=1+b\)。文件中的系数按 \(b^{-5},\dots,b^1\) 排列，改为 \(\epsilon\) 时奇次幂换号。两个最高次极逐色为零。

|颜色|\(b^{-3}\)|\(b^{-2}\)|\(b^{-1}\)|\(b^0\)|\(b^1\)|
|---|---:|---:|---:|---:|---:|
|FFF|0.763390|−13.309508|122.069021|−795.125281|4181.327991|
|FFA|1.854916|−20.992573|108.130185|−256.957442|−436.450468|
|FAA|2.881695|−62.093003|717.578822|−6066.164819|43115.649701|

三极的精确向量为
\[
 \left(-\frac{230}9+\frac{8\pi^2}3,\quad
 \frac{124}3-4\pi^2,\quad-\frac{185}{18}+\frac{4\pi^2}3\right).
\]

## 两重角积分

记 \(D_{ij}=|p_i-p_j|^2\)，\(p_0=0,\ p_1=e,\ p_2=u,\ p_3=v,\ |e|=1\)。每项含有的总因子为

\[
 \frac{8e^{-3\gamma_E b}}{h\Gamma(h)^3}
 \int_{\Delta_3}\prod_{i=0}^3 x_i^{\lambda_i-1}
 \prod_{m\in J}\frac1{X_m}
 \left(\frac{\Gamma(h)}{\pi^h}\right)^2
 \int d^{2h}u\,d^{2h}v\,\prod_{ij}D_{ij}^{d_{ij}},
 \quad X_m=\sum_{i\in m}x_i,\quad
 \lambda_i=2h+\mathbf1_{i<2}+X_i^{\rm row}.
\]

这里 \(\mathbf1_{i<2}\) 已包含测量 \(x_0x_1\)。当一个积分点只见到至多一个有负幂的角边时，平移后剩余的张量积分无尺度。这条规则覆盖全部 923 个零项，包含分母幂为 2 的情形。对其余各项用

\[
 B_h(a,c)=\int\frac{d^{2h}u}{\pi^h}
 (u^2)^{-a}[(u-e)^2]^{-c}
 =\frac{\Gamma(h-a)\Gamma(h-c)\Gamma(a+c-h)}
 {\Gamma(a)\Gamma(c)\Gamma(2h-a-c)}.
\]

- 串联 \(D_{02}D_{23}D_{13}\) 作分母，共 175 项。角积分为 \(B_h(1,1)B_h(1,2-h)\)。121 项无额外角因子，其余 54 项有 \(D_{12}\) 或 \(D_{03}\) 分子。后者把第二个泡改成 \(B_h(1,1-h)\)，比值恒为 \(1/3\)。
- 两个独立泡 \(D_{02}D_{03}D_{12}D_{13}\) 作分母，共 54 项。角积分为 \(B_h(1,1)^2\)。其中 27 项有 \(D_{23}\) 分子。展开 \(u^2+v^2-2u\cdot v\)，前两项无尺度，泡的一阶矩为 \(e/2\) 乘标量泡，故比值为 \(-1/2\)。

令 \(g_j=\Gamma(1+jb)\)。含上式的全局因子后，两类标量角权按顺序为
\[
 \frac{8e^{-3\gamma_E b}}{h b^2}
 \left(3\frac{g_1^2g_{-2}}{g_3},\quad
       4\frac{g_1^3g_{-1}^2}{g_2^2}\right).
\]
无同时收敛域的分子项先用独立解析指数，最后取亚纯延拓。无尺度规则与泡的分拆均采用维数正则化。

## 把能量积分化为两个字母

写
\[
 F_{p,q}(y)=\int_0^1\frac{t^{p-1}(1-t)^{q-1}}{1-yt}\,dt
 =B(p,q)\,{}_2F_1(1,p;p+q;y).
\]

1. 若 \(J=(5,13)\)，子集嵌套。设 \(\lambda=(a,d,c,f)\)，依次分组 \((0,2), (0,2,3)\)，积分为
\(B(a,c) B(a+c-1,f) B(a+c+f-2,d)\)。
2. 其余两掩码记为 \(L,R\)。以 \(a,d,c,f\) 表示 \(L\setminus R,R\setminus L,L\cap R,\overline{L\cup R}\) 的指数和。每组内部先积 Dirichlet 权，得到各组的 \(\prod\Gamma(\lambda_i)/\Gamma(\sum\lambda_i)\)。若补集非空再乘 \(B(a+d+c-2,f)\)。组内归一后取 \(t=x_{R\setminus L}+x_{L\cap R}\)，\(y=x_{R\setminus L}/t\)。两个分母为 \(1-ty,t\)，余下
\[
 \int_0^1 y^{d-1}(1-y)^{c-1}F_{d+c-1,a}(y)\,dy .
\]
3. 唯一三掩码组为 \(J=(5,12,14)\)。取 \(x_0=1-s,\ x_2=s(1-y),\ x_1=syt,\ x_3=sy(1-t)\)，三个分母依次为 \(1-sy,\ s(1-yt),\ s\)。此组恰好是两个 Gauss 函数的乘积
\[
 \int_0^1 y^{\lambda_1+\lambda_3-1}(1-y)^{\lambda_2-1}
 F_{\lambda_1+\lambda_2+\lambda_3-2,\lambda_0}(y)
 F_{\lambda_1,\lambda_3}(y)\,dy .
\]

表内所有 \(F\) 的参数都能写成 \(p=Pb+i,\ q=Qb+j,\ i\ge0,j\ge1\)。按 \((1-t)^{j-1}\) 展开并使用 \(F_{p+1,q}=(F_{p,q}-B(p,q))/y\)，只需常数与 \(G=F_{Pb,1+Qb}/B(Pb,1+Qb)\)。记 \(v=(1,G)^T\)，其方程为

\[
 v'=b\left(\frac A y+\frac B{y-1}\right)v,\quad
 A=\begin{pmatrix}0&0\\P+Q&-P-Q\end{pmatrix},\qquad
 B=\begin{pmatrix}0&0\\-P-Q&Q\end{pmatrix},\quad v(0)=\mathbf1 .
\]

两个函数共用自变量时，取两个矩阵的 Kronecker 和。提出整数次幂后，将 \(y^{Tb}(1-y)^{Sb}\) 吸收进解 \(U\)，留数改为 \(M=A+TI,\ N=B+SI\)。设 \(I_j=\int_0^1 y^j U(y)dy\)，则

\[
 [(j+1)I+b(M+N)] I_j=(jI+bM)I_{j-1}.
\]

由 \(y^j(1-y)U\) 分部积分即得，必要时先改变独立指数。由 \(I_{-1}\) 向正负两侧递推，每次所逆矩阵的常数项都非零。对基积分，\(M\mathbf1=T\mathbf1\)，先减去 \(y^{Tb}\mathbf1\)，再逐项积分，得
\[
 I_{-1}=\frac{\mathbf1}{Tb}+
 \sum_{k\ge0}b^k\sum_{w\in\{0,1\}^k}
 G(0,w;1)\,M_w\mathbf1,\qquad M_0=M,\ M_1=N .
\]
这里 \(G(0,w;1)\) 采用 \(dy/(y-a)\) 的迭代积分，纯零字的正则值为零。每个能量平均至多三极，每个角权至多二极。求到 \(b^1\) 只需权重六。程序以 shuffle、stuffle、对偶及 \(G(0^{n-1},1;1)=-\zeta(n)\) 精确消元，逐权检查满秩。所得常数只涉及 \(\pi^2,\zeta(3),\zeta(5)\) 和乘积。

## 一个全维数简式

取 \(C_A/C_F=2\)，并除去 \(C_F^3\)。在三种相对角权已经合并后，逐 \(J\)、逐能量幂检查，只有 \(J=(5,13)\) 的八项留下。用上述三个 Beta 函数直接求和，得到这个子表的全维数答案

\[
 K_{FFF}+2K_{FFA}+4K_{FAA}=
 \frac{3(1+b)(216b^3+294b^2+123b+16)}
 {b^3(1+3b)(1+4b)^2(1+6b)(1+8b)(3+8b)}
 e^{-3\gamma_E b}\frac{g_1^2g_{-2}g_2^4}{g_3g_8}.
\]

前两项为 \(16/b^3-911/(3b^2)\)。[闭式程序](../src/v20jetpair_exact.py) 已将此式展开并与逐色计算逐次精确比较。

## 独立检验

[程序](../src/v20jetpair_check.py) 与 [结果](../results/v20jetpair_check.json) 提供三层核验。

- 两类角积分用 Schwinger 高斯矩复算。全部传播子先取幂 \(a=1.42,\ h=1.57\)，带分子时也绝对收敛。串联图把三个逆 Schwinger 时间除以其和，分数服从 Dirichlet\((h-a,h-a,h-a)\)。若第一分数为 \(r\)，额外角边平均为 \((1-r)^2+hr(1-r)/(3a-2h-1)\)。两独立泡用 \(\omega\sim{\rm Beta}(h-a,h-a)\)，得到 \(2E[\omega^2+h\omega(1-\omega)/(2a-h-1)]-1/2\)。普通收敛点的最大相对差小于 \(5.29\times10^{-14}\)。取 \(a=1,h=1.173\) 作径向 Gamma 延拓，最大相对差小于 \(9.11\times10^{-14}\)。
- 40 组能量幂和掩码在 \(b=0.173\) 直接按四个能量大小排序，24 区分别用三个连续比值作方程外的 Jacobi 求积。8、13、20 阶最大相对差依次小于 \(1.49\times10^{-5},8.86\times10^{-10},5.64\times10^{-14}\)。
- 直接对未移幂的 Gauss 方程和乘积方程按半区间积分，再在复 \(b\) 圆周提取 Laurent 系数。这一检查独立于对数基的移幂、端点正则化和多重 zeta 消元。逐 \(J\) 逐色与闭式按 \( |\Delta|/(1+|\mathrm{ref}|) \) 比较，20 点、32 点最大差依次为 \(1.36\times10^{-18},2.69\times10^{-36}\) 以内。圆周误差为复算差。

将 build/lib 和 src 放入 PYTHONPATH 后，依次执行 python src/v20jetpair_exact.py、python src/v20jetpair_check.py、python tests/v20jetpair_test.py 可重建并回归。

