# 背对背 RV 的 X 单面标量三角核

这一页给出 \(U=M\beta_0\beta_2\) 的圈三角核、微分方程和外部两变量原点切向初值。[实现](../src/v20backr1single_x.py) 与 [检验](../tests/v20backr1single_x_test.py) 可独立运行。此处尚未乘各色有理函数并执行外部两轴积分，不能将本页当作 \(X\) 单面完整留数。[已独立闭合的 \(t\) 单面](v20backr1single.md) 不受这个缺口影响。

设 \(u=1-Y,\ h=1-t,\ C=1-Yh,\ D=1-Yt\)，六个外部字母按
\(\boldsymbol f=(u,Y,t,h,C,D)\) 排列。掩码 \(2,4,8\) 分别对应 \(u,Yh,Yt\)。令三条射影分母为
\(p_0=d,\ p_1=d+a,\ p_2=d+a+c\)。有序链用从小到大的掩码 \(G_0,G_1,G_2\) 表示，最低位 1 对应零，其它位相加。\(a,c\) 是任选两个不同的单独分数，\(d\) 为零或剩下的分数，合计十二种有序链。定义
\[
 I=\int_{\Delta_2}
 \frac{\beta_0^{b-1}\beta_2^{b-1}}{p_0\beta_0+p_1\beta_1+p_2\beta_2}\,d^2\beta,\qquad
 I=\frac{\mathrm B(b,b)}{2b p_1}\mathcal J.
\]
对应题设三角项须在 \(I\) 外乘 \(\Gamma(1-b)M^{b-1}\)，其中 \(M=S[G_0\mathbin{\mathrm{xor}}G_2]\) 取 [面图字典](../src/v20backm1rv_face.py) 的单项式。后文先在 \(0<b<1\) 推导，再延拓至 \(b=0\) 附近。

## 零起点

取 \(r=\beta_1+\beta_2,\ w=\beta_2/r\)，径向积分为 Beta 函数。于是
\[
 \mathcal J=2K,\qquad
 K=b\int_0^1\frac{w^{b-1}}{1+cw/a}dw
 ={}_2F_1(1,b;1+b;-c/a).
\]
常数与 \(K\) 构成二分量列向量，满足
\[
 dK=b\{d\log(c/(a+c))+K\,d\log(a/c)\}.
\]

## 正起点

此时 \(p_2=1\)。直接把 \(1/(p_1-a\beta_0+c\beta_2)\) 作几何展开，用 Dirichlet 矩得到
\(\mathcal J=F_1(1;b,b;1+2b;a/p_1,-c/p_1)\)，先在收敛圆盘成立，随后沿实正分母延拓。Euler 积分取补变量 \(r\)，写成
\[
 s_1=a/d,\quad s_2=-c,\quad
 f(r)=\left[\frac{r^2(1+s_1)(1+s_2)}
                    {(1+s_1 r)(1+s_2r)}\right]^b,\quad
 \mathcal J=2b\int_0^1 f(r)\frac{dr}{r}.
\]
令 \(L_i=s_i r/(1+s_i r), B_i=b\int f L_i\,dr/r\)，对 \(f\) 取全导数可得 \(\mathcal J=1+B_1+B_2\)。置
\(R_i=d\log|s_i|,\ T_i=d\log(1+s_i),\ E=d\log(s_1-s_2)\)，当 \(i\ne j\) 时
\[
 dB_i=b\left\{T_i+(T_i+T_j-E-R_i)B_i+(E-R_j)B_j\right\}.
\]
交叉导数使用 \(L_iL_j=(s_i L_j-s_j L_i)/(s_i-s_j)\)，对角导数再由 \(\mathcal J\) 的微分求出。这里 \(s_1-s_2=(a+c)p_1/d\)。因此三分量列向量 \(V=(1,B_1,B_2)^T\) 和零起点向量都满足
\(dV=b\sum_k A_k\,d\log f_k\,V\)，矩阵 \(A_k\) 为常整数阵。接口 system(G) 给出这些矩阵。weighted(G,chi) 在每个矩阵的对角线加相应标量，吸收 \(M^b(Yu^2th)^{\chi b}\)。

## 双原点的正规值

在 \(Y,t\to0\) 时，三个分数依次满足 \(u\gg Yh\gg Yt\)。两个坐标的留数矩阵对易。以各首单项式系数为 1 的切向归一去掉
\(Y^{bA_Y}t^{bA_t}\)，令
\[
 g=\Gamma(1+b)\Gamma(1-b),\qquad
 F=\frac{\Gamma(1+2b)\Gamma(1-b)}{\Gamma(1+b)}.
\]
零起点的 \(K\) 正规值在 \(c\ll a\) 时为 1，在 \(c\gg a\) 时为 \(g\)。正起点得到

|条件| \(B_1\) | \(B_2\) |
|---|---:|---:|
|\(c\to0,\ a\ll d\)|0|0|
|\(c\to0,\ a\gg d\)|\(1-F\)|0|
|\(c=u,\ a\ll d\)|0|\(F-1\)|
|\(c=u,\ a\gg d\)|\(g-F\)|\(g-1\)|

表中 \(a\gg d\) 时要计入 \(r\sim d/a\) 的小区。把首项在正半轴延拓后，两项 \(\mathcal J,B_1\) 的小区系数均为 \(2b\,\mathrm B(2b,-b)=-F\)。固定 \(r\) 的大区在 \(c\to0\) 时分别给 \(2,1\)，在 \(c=u\) 时分别给 \(2g,g\)。若 \(a\ll d\)，固定 \(r\) 的贡献已给出首项。\(c=u\) 时 \(\mathcal J,B_1\) 两个积分的另一端层 \(1-r\sim 1-c\) 仅给整数阶受抑项，\(B_2\) 则始终从和式求出，避免漏掉常数。

## 核验和剩余步骤

在项目根目录沿用 build/lib 和 src 的 PYTHONPATH，执行 python tests/v20backr1single_x_test.py。测试逐个检查十二条链和源字典的字母映射、微分联络曲率严格为零。在 \(b=1/2,Y=0.43,t=0.39\) 另取 \(\beta_0=r^2\cos^2\phi,\beta_2=r^2\sin^2\phi\)，先积方位角后改用 \(x=\sqrt{1-r^2}\)，直接得到
\[
 I=2\pi\int_0^1\frac{x\,dx}{\sqrt{d+a x^2}\sqrt{d+a+c(1-x^2)}}.
\]
它与 Euler 路径的最大绝对差为 \(3.8\times10^{-37}\)。两方向中心差分与微分方程的最大差为 \(9.1\times10^{-25}\)，在 \(Y=t=10^{-9}\) 代入切向首项与完整向量的差至多 \(2.1\times10^{-9}\)。这三项为数值检验，曲率检验使用有理函数恒等式。

本页没有遍历最终各色系数表。后续需要将外部有理权乘入，先对 \(t\) 以 \(0,1,-u/Y,1/Y\) 为极点做有理分部积分，再处理 \(Y\) 上 \(0,1,2\) 的连接和端面留数。只有在加入全局归一及 \(1/[b(\chi+1)]\) 并与其它面组合后，才能报告相应的整色 Laurent 系数。
