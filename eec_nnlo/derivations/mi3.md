# 五体 RR 中带三胶子顶点的 PG、PP、PS 图簇

## 1. 约定、范围、振幅

第 1 至 6 节先计算 PG 的 36 个图对，第 7 节再投影到 PP、PS 的 34 个图对，第 8 节给出三组最高极点的初等函数。

沿用[总约定](conventions.md)与[五体振幅的颜色分解](abrr.md)。取 \(Q^2=1,\ D=4-2\epsilon,\ b=1-\epsilon,\ f=T_F n_f\)，\(\mu=Q\)。下述公式给出 \(0<z<1\) 上一个**有标号的裸图簇**的全角度解析解，包含非阿贝尔自干涉及与两种费米子线发射的干涉。它有非零极点且依赖规范，必须逐个补齐图对。不能把它单独当成物理色分量，也不能与已经包含相同图对的初级或次级计算重复相加。

|量|本节使用的约定|
|---|---|
|角分布|每 \(dz\)，相对每 \(d\cos\chi\) 有绝对 Jacobian 2，\(z=(1-\cos\chi)/2\)|
|测量|仅 \(i=1,\ j=5\)，含两个有序对的合并权 \(x_i x_j/2\)，不含 \(25\)|
|末态|\(i=q_1,\ k=\bar q_2,\ l=Q_3,\ h=\bar Q_4,\ j=g_5\)，次级味做直接和，含同味直接项，无交换及 singlet|
|归一化|除以 \(\sigma_0\)，按 \(a^3=(\alpha_s/(2\pi))^3\) 取系数，换成 \((\alpha_s/(4\pi))^3\) 乘 8，不作总截面归一化或 UV、IR 减除|
|极化|\(\mathrm{tr}\,\mathbf1=4\)，胶子与电流均用 \(-g\)，内线 Feynman 规范，保留 \(D\) 维迹|

动量 \(K=p_l+p_h,\ M=p_k+K,\ L=p_j+K\)。从 abrr.md 的 \(P_L\) 留第 2、3 项 \(A_2,A_3\)，从 \(P_R\) 留第 3 项 \(B_3\)。从 \(S_L,S_R,T\) 只留
\[
 J_{\bar q}^{\mu}=\bar u_i H\frac{\gamma\cdot(-p_k-L)}{(p_k+L)^2}\gamma^\mu v_k
\]
这一侧的电流，仍记 \(S_L,S_R,T_1,T_2,T_3\)，三个 \(T\) 的顺序与 abrr.md 相同。记
\(R=s_{ij},\ m=M^2,\ s=K^2,\ \sigma=(p_k+L)^2=1-x_i,\ t=L^2\)。
八项分母按上述顺序是
\[
 Rms,\qquad \sigma ms,\qquad \sigma s_{jk}s,\qquad
 \sigma s_{jl}t,\qquad \sigma s_{jh}t,\qquad
 \sigma st,\quad\sigma st,\quad\sigma st .
\]
相应的带符号 Dirac 串在 [mi3_trace.py](../src/mi3_trace.py) 的 DIA 表，字母 Q 表示 \(\sigma\)。有 36 个独立实图对。沿两条费米子线分别取迹，两次单位迹的 16 正好抵消四个点积换到四个 \(s_{uv}\) 的 \(2^{-4}\)。所有虚指标边闭合每圈给 \(D\)。展开后有 8160 个非零单项，[整数表](../results/mi3_trace.json)未含分母及非对角重数。

取 \(P'=A_2+A_3+B_3,\ S'=S_L+S_R,\ W'=(A_2+A_3-B_3-S_L+S_R)/2+\sum T_n\)。测量保留 \(l\leftrightarrow h\)，反向次级线使 \(P'S'^*\) 的实部为奇。以下 P、S、CA 三列分别对应
\[
 |P'|^2,\qquad |S'|^2,\qquad |W'|^2-(|P'|^2+|S'|^2)/4 .
\]
前两列乘 \(C_F^2 f\)，第三列乘 \(C_F C_A f\)。图对表不含非对角的 2，三列合并表已含。剩余各图仍须在**相同极化约定**下加入，特别是含 \(s_{ilh}\) 或 \(1-x_k\) 的 \(P\) 图、\(S,T\) 的另一半电流及所有缺失干涉。这里没有对一个不守恒的子电流强行使用 Ward 恒等式。

## 2. 测量、相空间与张量角平均

取 \(x=x_i,\ y=x_j\)。从 \(\delta(z-z_{ij})=xy\delta(zxy-s_{ij})\) 积掉实角，标量角密度为 \([z(1-z)]^{b-1}/B(b,b)\)。正能条件给 \(0<x<1,\ 0<y<(1-x)/(1-zx)\)。置
\[
 y=\frac{\sigma v}{1-zx},\quad m=\sigma(1-v),\quad
 I=x-R,\quad J=y-R=\sigma v,\quad R=zxy .
\]
在 \(M\) 静止系衰变到 \(k,K\)，设 \(\rho=2M\cdot p_k/m,\ \lambda=(1-\cos\theta_{jk}^*)/2\)，
\[
 u=\rho\lambda,\quad \beta=\frac{1-\rho}{1-u},\quad
 \tau=\frac{s_{jl}}{J(1-u)} .
\]
\(\tau\) 是 \(K\) 静止系的 \(j,l\) 半角正弦平方。代码中 u 写作 a，与耦合无关。由 \(|\partial(\rho,\lambda)/\partial(u,\beta)|=(1-u)/\rho\)，原始的
\(\rho^{2b-1}(1-\rho)^{b-1}[\lambda(1-\lambda)]^{b-1}d\rho\,d\lambda\)
变成 \(u^{b-1}(1-u)^{2b-1}[\beta(1-\beta)]^{b-1}du\,d\beta\)。
利用 abrr.md 第 4 节的两体相空间、Born 迹 \(2(D-2)\) 和三次耦合，任一图对自旋和 \(H\) 的切割为
\[
 \frac{\mathcal N_D[z(1-z)]^{-\epsilon}}{2 B(b,b)^3}
 \int_{[0,1]^5}dx\,dv\,du\,d\beta\,d\tau\,
 (xy)^{2b}\frac{\sigma m^{2b-1}}{1-zx}
 u^{b-1}(1-u)^{2b-1}
 [\tau(1-\tau)\beta(1-\beta)]^{b-1}\langle H\rangle,
\quad
 \mathcal N_D=\frac{[e^{\gamma_E\epsilon}\Gamma(b)/\Gamma(2b)]^3}{32 b}.
\]
三个 \(B(b,b)^{-1}\) 分别来自 \(z,\lambda,\tau\)。\(1/2\) 来自测量。先在足够大实维度如 \(D=8\) 运算，再作亚纯延拓。

令 \(N=M-(m/J)p_j,\ N^2=0\)，将 \(p_r\) 按 \(N,p_j\) 和横向分解，其中 \(r=k,l,h\)。定义
\[
 X_r=s_{jr}/J,\quad Y_r=2N\cdot p_r/m,\quad T_{rs}=s_{rs}/m,\quad T_{rr}=0 .
\]
\(X=(u,(1-u)\tau,(1-u)(1-\tau))\)，\(Y_r=\sum_{s\ne r}T_{rs}-X_r\)。在 \(K\) 静止系用 \(j\) 定轴，将 \(k,l\) 的横向相对方位余弦记为 \(-c\)。直接作点积得
\[
 \omega=c\sqrt{u\tau(1-\tau)\beta(1-\beta)},\qquad
 T_{kl}=\tau(1-\beta)+(1-\tau)u\beta+2\omega,\qquad
 T_{kh}=(1-\tau)(1-\beta)+\tau u\beta-2\omega,\qquad T_{lh}=(1-u)\beta .
\]
因此 \(t=\sigma(1-u)[1-(1-v)(1-\beta)]\)。横向 \(2b\) 维旋转给
\(\langle c^{2n}\rangle=(1/2)_n/(b)_n\)，奇次全消。另有整体绕 \(j\) 的自由旋转。定义
\[
 E=mR/J,\qquad C=I-E=\frac{x(1-z)}{1-zx},\qquad
 s_{ir}=CX_r+EY_r+\xi_r,\quad \xi_r=2p_{i\perp}\cdot p_{r\perp}.
\]
在给定内部点积下先对整体方向积分。由
\(p_{i\perp}^2=-CR/J,\ 2p_{r\perp}\cdot p_{s\perp}=m(T_{rs}-X_rY_s-X_sY_r)\)
得
\[
 \langle\xi_r\rangle=0,\qquad
 \langle\xi_r\xi_s\rangle=\frac{CE}{b}(X_rY_s+X_sY_r-T_{rs}).
\]
逐个穷尽所有迹单项，除 \(R\) 外最多有两个含 \(i\) 的点积。故保留这一个协方差即足够，无四维投影误差。

## 3. 参数 IBP 与常数主积分

[mi3_project.py](../src/mi3_project.py) 将所有角矩化到 [25359 个项](../results/mi3_project.json)。为说明索引，对一项先记
\(R^{r'} C^c E^d J^\ell m^\mu\sigma^{-n_\sigma-p}\beta^{s_1}(1-\beta)^{s_2}\)，
\(p\) 是 \(t\) 分母次数。另有 \(u,1-u,\tau,1-\tau\) 的附加幂 \(u_1,u_2,t_1,t_2\)。取
\[
 r=r'+d,\quad i=r'+c+d,\quad j=r'+d+\ell+\mu-n_\sigma-p,\quad v_1=r'+\ell .
\]
改用 \(V=v,\ Y=(1-v)\beta,\ W=(1-v)(1-\beta)\)，满足 \(V+Y+W=1\)，Jacobian 为 \(1-v\)。附加 \((1-v)^{g}\) 中 \(g=d+\mu-s_1-s_2\)。若非负，展开 \((Y+W)^g\)，将两变量指数加到 \(s_1,s_2\) 得 \(y_1,w_1\)。若负，保留 \(q=-g\) 个逆幂，指数不变。每项的积分为
\[
 kD^h b^{-\nu}\frac{(1/2)_n}{(b)_n}z^r(1-z)^c
 I_x(3-2\epsilon+i,5-4\epsilon+j)
 B(b+u_1,2b+u_2)B(b+t_1,b+t_2)
 I(3-2\epsilon+v_1,b+y_1,b+w_1;p,q).
\]
这里 \(k\) 是整数，\(\nu\) 表示有无协方差，\(2n\) 为 \(c\) 方向余弦幂，程序中相应列按 rank,ncos,Dpower,zpower,1-zpower,xA,xB,aA,aB,tauA,tauB,v,y,w,Lden,neg 排列，最后一列为 \(-q\)。上式中幂 \(c\) 与余弦仅记号复用。定义
\[
 I(A,B,C;p,q)=\int_{V,W>0,\ V+W<1}
 \frac{V^{A-1}(1-V-W)^{B-1}W^{C-1}}{(1-W)^p(1-V)^q}\,dV\,dW .
\]
若 \(q=0\) 得 \(B(A,B)B(C,A+B-p)\)，若 \(p=0\) 得 \(B(B,C)B(A,B+C-q)\)。在端点消失的收敛域内对 \(d[u^A(1-u)^B]\) 作 IBP，再用 \(u+(1-u)=1\)，给出 \(B(A+1,B)=A B(A,B)/(A+B)\) 及交换式，足以把所有整数移位约为有理因子。

剩下的两非零幂只有 \(p=q=1\)。写 \(J_{ABC}=I(A,B,C;1,1)\)，用 \(V=1-(1-V)\) 等逐项消去幂，得
\[
 J_{A+1,B,C}=J_{ABC}-I(A,B,C;1,0),\qquad
 J_{A,B,C+1}=J_{ABC}-I(A,B,C;0,1),\qquad
 J_{A,B+1,C}=I(A,B,C;1,0)+I(A,B,C;0,1)-J_{ABC}.
\]
[mi3_reduce.py](../src/mi3_reduce.py) 在 \(\mathbb Q(\epsilon)\) 上执行递推。保留两个常数
\[
 G=\Gamma(2b)\Gamma(b)^2/\Gamma(4b),\qquad
 J_*=J_{2b-1,b,b}=B(2b-1,2b-1)B(b,b)\,
 {}_3F_2(1,2b-1,b;4b-2,2b;1).
\]
后一式直接由展开 \(1/(1-W)\) 后逐项积分得到。更具体地，
\[
 J_*=\frac{\Gamma(1-\epsilon)^2\Gamma(1-2\epsilon)}{\Gamma(1-4\epsilon)}
 \sum_{k\ge1}\frac{\prod_{j=1}^{k-1}(1-\epsilon/j)/(1-4\epsilon/j)}
 {k^2(1-2\epsilon/k)(1-4\epsilon/k)} .
\]
对数展开或逐项相乘，和式的前四项为
\[
 \zeta_2,\quad 6\zeta_3+3\zeta_{2,1},\quad
 28\zeta_4+18\zeta_{3,1}+12\zeta_{2,2}+9\zeta_{2,1,1},\quad
 120\zeta_5+84\zeta_{4,1}+72\zeta_{3,2}+54\zeta_{3,1,1}
 +48\zeta_{2,3}+36\zeta_{2,2,1}+36\zeta_{2,1,2}+27\zeta_{2,1,1,1}.
\]
严格降序定义的多重 zeta 用迭代积分对偶 \((311,221,212)\to(41,32,23)\) 和 shuffle、stuffle 化简。
具体地 \(\zeta_{2,1}=\zeta_3,\ \zeta_{3,1}=\zeta_4/4,\ \zeta_{2,2}=3\zeta_4/4\)，
\(\zeta_{4,1}=2\zeta_5-\zeta_2\zeta_3,\ \zeta_{3,2}=3\zeta_2\zeta_3-11\zeta_5/2,\ \zeta_{2,3}=9\zeta_5/2-2\zeta_2\zeta_3\)。
连同 Gamma 因子得到
\[
 J_*=\zeta_2+9\epsilon\zeta_3+38\epsilon^2\zeta_4+
 \epsilon^3(207\zeta_5-45\zeta_2\zeta_3)+O(\epsilon^4).
\]

## 4. 微分方程、边界和物理解

剩下的所有角依赖由
\[
 I_x(A,B)=\int_0^1 \frac{x^{A-1}(1-x)^{B-1}}{(1-zx)^A}dx
 =B(A,B)\,{}_2F_1(A,A;A+B;z)
\]
生成。记被积函数为 \(w\)，\(\theta=z\partial_z\)。直接微分得
\[
 [\theta(\theta+A+B-1)-z(\theta+A)^2]w
 =-Az\,\partial_x\!\left[\frac{x(1-x)}{1-zx}w\right].
\]
边界在收敛域消失，所以 \(U=(I_x,\theta I_x)^T\) 满足
\[
 \theta U=M_{A,B}U,\quad
 M_{A,B}=\begin{pmatrix}0&1\\ A^2z/(1-z)&(2Az-A-B+1)/(1-z)\end{pmatrix},\quad
 U(0)=(B(A,B),0)^T
\]
且在 \(z=0\) 取正则 Taylor 分支。标量解的局部指数在 \(0,1,\infty\) 分别为 \((0,1-A-B),(0,B-A),(A,A)\)。闭区间外不需要额外延拓，\(0<z<1\) 的实 Euler 积分固定所有对数的实支。参数积分奇点为 \(0,1,1/z,\infty\)，此处的角变量约化后只有有理核，未发现需椭圆周期的部分。这不判断其余族的最大割。

取 \(A_0=2-2\epsilon,\ B_0=5-4\epsilon\)。移位由 Taylor 系数比较给出
\[
 I_x(A+1,B-1)=\frac{(A+\theta)^2}{A(B-1)} I_x(A,B),\qquad
 I_x(A,B-1)=\frac{A+B-1+\theta}{B-1} I_x(A,B).
\]
用 DE 消去二阶导，设第一行为 \(u\)，则第二行为 \(\theta u+uM_{A,B}\)。
[六个变换矩阵](../results/mi3_de.json)使 \(U(3-2\epsilon+i,5-4\epsilon+j)=T_{ij}U(A_0,B_0)\)，经符号检验
\(M_{\rm out}T-\theta T-TM_{\rm in}=0\)。

还可直接写成迭代积分。取
\[
 F=\frac{\operatorname{diag}(1,1/\epsilon)\,U(-2\epsilon,1-4\epsilon)}
 {B(-2\epsilon,1-4\epsilon)},\qquad
 dF=\epsilon[R_0\,d\log z+R_1\,d\log(1-z)]F,\quad
 R_0=\begin{pmatrix}0&1\\0&6\end{pmatrix},\qquad
 R_1=\begin{pmatrix}0&0\\-4&-2\end{pmatrix}.
\]
起点 \(F^{(0)}=(1,0)^T\)，对 \(n\ge1\)
\[
 F^{(n)}(z)=\int_0^z(R_0/t-R_1/(1-t))F^{(n-1)}(t)\,dt .
\]
由于 \(R_0 F^{(0)}=0\)，下限没有发散。先把 \(B\) 升 6 次，再把 \((A,B)\) 移位 \((+1,-1)\) 两次即回到 \((A_0,B_0)\)，[八个因子](../results/mi3_canonical.json)从右向左依次施加，均逐项验证了微分恒等式。该基变换在 \(\epsilon=0\) 允许表观极点，展开时可用原始 \(I_x\) 避免额外阶数。

## 5. 全角度闭式与极点

[有理系数表](../results/mi3_reduced.json)含 36 个图对的 118 项和三组合计的 18 项。每行是 \([(r,c,i,j,s),P,Q]\)，两个整数数组按 \(\epsilon\) 幂升序。对任一条目逐行求和的解析式是
\[
 \boxed{\displaystyle
 \frac{e^{3\gamma_E\epsilon}\Gamma(2b)\Gamma(b)^2}
 {64b\,\Gamma(3b)\Gamma(4b)}[z(1-z)]^{-\epsilon}
 \sum z^r(1-z)^c\left(\frac{J_*}{G}\right)^s
 I_x(3-2\epsilon+i,5-4\epsilon+j)\frac{P(\epsilon)}{Q(\epsilon)} .}
\]
公因子来自第 2 节的前因子再乘 \(B(b,2b)B(b,b)G\)。三列出现的有理系数最高分别为二、二、三阶极点。所有角函数在 \(\epsilon=0\) 都正则，所以不存在四阶极点。取盒式 \(\epsilon^k\) 系数即为各阶函数，含有限项无需更高于三次的超几何参数展开。

以 \(z=1/2\) 为例，[九点表](../results/mi3_values.json)的中心值如下。数值已除去颜色及耦合。

|组合|\(\epsilon^{-3}\)|\(\epsilon^{-2}\)|\(\epsilon^{-1}\)|有限项|
|---|---:|---:|---:|---:|
|P|0|−0.02061106082|0.5116034229|9.004327215|
|S|0|−0.02082880282|−0.2351895396|−1.460818965|
|CA|−0.08305210636|−1.021423382|−6.486266766|−27.93156707|

[mi3_eval.py](../src/mi3_eval.py) 用 Arb 级数直接展开 \(I_x\) 的 Taylor 项，逐项采用相邻项比 \(z(A+n)^2/[(A+B+n)(n+1)]\)。54 位、37 位两次计算同时改变截断阶数，九点所有系数的最大绝对变化 \(1.77\times10^{-21}\) 以下。该精度测试不是严格尾项界，表中所列末位也不全是可靠位。对接近 1 的 \(z\)，可直接用 mpmath 的全 \(\epsilon\) 公式或在 \(1-z\) 的 Frobenius 基延拓。

## 6. 独立验证与复算

* [Clifford 核验](../results/mi3_physical_test.json)对 11 个相点共 396 个图对值，在四维外动量嵌入 \(D=4,6,8\) 下用显式 Dirac 矩阵，按每条费米子迹除去额外自旋简并度。最大差 \(1.44\times10^{-13}\)，分母为两对角元的绝对值几何平均加矩阵最大绝对元素的 1%。此测试检验迹与符号，额外方向上的外动量未在此步独立抽样。
* 同一文件的 D8 项采用独立的 \(M\to kK,\ K\to lh\) 静止系随机方向和显式 Lorentz boost，直接代入原始迹和传播子，未使用 \(u,\beta,\tau\) 投影及任何主积分。三角 \(z=1/4,1/2,3/4\)，每点 12 组独立 scrambling 的 \(2^{14}\) 个 Sobol 点，共九次比较的最大差为 2.33 个样本均值标准误。不同角和颜色共用样本，误差相关。
* [确定性核验](../results/mi3_direct.json)在 \(D=8\) 重建 Lorentz 矢量，代入原始迹，不调用张量投影或主积分约化。使用相同的 \(u,\beta,\tau\) 变量，在 \((v,\beta)\) 上将正方形分成两个 Duffy 三角，分别用 \(16^2\) 节点。其他方向以 Jacobi 节点或精确二阶旋转矩积分，\(x\) 的三点 Gaussian 权由直接积分的六个矩生成。三个角 \(0.01,0.5,0.99\) 的 108 个图对值与全维数公式最大缩放差 \(3.40\times10^{-14}\)，缩放分母为每个参考值绝对值和该角最大值的 \(10^{-5}\) 中较大者。独立留点 \(z=0.375\) 的最大绝对差除以该点最大绝对参考值为 \(3.49\times10^{-16}\)。
* 三套测试分别排查迹、相空间投影与主积分。共同使用第 2 节的绝对归一化。它们无法独立验证该因子，也不能推广为四维物理结果的数值参照。
* 首次运行把分母索引误写为 3，后改为 4，见 data/mi3_index_failure.log。初版随机积分将未测粒子 \(\rho\) 多乘一次能量，见 data/mi3_jac_failure.log。改为 \(\rho^{2b-1}\) 后与确定性积分相符。留点测试最初 \(n=10\) 得 \(1.08\times10^{-10}\) 未达阈值，见 data/mi3_deterministic_failure.log，提升到 \(n=14\) 后通过。

在 eec_nnlo 目录运行以下步骤。用项目中原有 python-flint、mpmath、SymPy、SciPy、NumPy。最后一条是快速回归。完整 DE 检查的高精度 \({}_3F_2(1)\) 外推比测试耗时更长。

```bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
for stage in trace project reduce eval de canonical validate direct extra extra_check residues moments
do
  python src/mi3_${stage}.py || exit 1
done
python tests/mi3_test.py
```

[独立实施的展开检验](../results/mi3_laurent_check.json)在 \(z=1/2\) 对 \(\epsilon=\pm 2k\times10^{-6},\ k=1,\ldots,5\) 直接计算全维数解，用 80 位运算插值 \(\epsilon^3\) 乘三列各自的结果及正则的 \(J_*\)。前四项与级数法绝对差最大 \(2.38\times10^{-35}\)。这是同一解析公式的第二种求值，并未独立重建物理振幅。

## 7. 重排至有标号的 PP、PS 对

保持图对原始标号，另用置换把测量两腿送到第 2 节的 \(i,j\)。逐个核对分母是否落在 \(\{R,m,s,\sigma,s_{jk},s_{jl},s_{jh},t\}\) 内。下表中 \((i,k,l,h,j)\) 给出积分变量对应的原始外腿编号。每行只取所列项的全部自乘与互乘。不同表行之间**不取**交叉项。所有 \(S,T\) 均仍取原始末态上第 1 节指定的一侧电流。

|编号|测量|\((i,k,l,h,j)\)|保留的原始振幅项|图对数|
|---|---|---|---|---:|
|PPa|12|15342|\(A_3,B_3,T_1,T_2,T_3\)|15|
|PPb|12|14352|\(S_L\)|1|
|PPc|12|13452|\(S_R\)|1|
|PSa|13|12453|\(S_L,S_R,T_1,T_2,T_3\)|15|
|PSb|13|14253|\(B_3\)|1|
|PSc|13|15243|\(A_3\)|1|

例如 PPa 中 \(A_3,B_3,T_n\) 的分母变成 \(\sigma ts,\sigma s_{jk}s,\sigma sm\)。PSa 的 \(S_L,S_R,T_n\) 分母依次变成 \(\sigma s_{jh}t,\sigma st,\sigma s_{jl}t\)。这两族的 \(I_x\) 只需 \((i,j)=(1,-3),(1,-2)\) 两个移位。这里移位指标与外腿编号应按场景区别。投影后另外 12998 项约至 68 行有理系数，六列合并表共 14 行，见 [PP、PS 系数](../results/mi3_extra.json)。符号和耦合与第 5 节一致。

有标号 13 的单个积分不允许使用 \(l\leftrightarrow h\) 删掉一般 \(PS^*\) 干涉。上表 PSa、PSb、PSc 里没有一个含 \(P\) 与 \(S\) 的交叉项，不依赖这个删项。若后续补齐缺图，只能在求和测量 13 与 14 后再利用该奇性。这里表示的仍为**单一** 12 或 13 对，没有乘镜像图、影像探测器或全部对的重数。

[九点展开](../results/mi3_extra_values.json)包括极点至有限项，两个工作精度最大变化 \(9.11\times10^{-23}\)。[逐个图对的原始相空间核验](../results/mi3_extra_check.json)同时覆盖上述 34 个和前面 36 个图对，\(D=8\) 九点共 630 个数值。按原始图标号回排所有不变量后求分母，独立于表中的分母变换。三个探测器分别沿用第 6 节的缩放规则，最大缩放差 \(3.38\times10^{-14}\)，最大绝对差 \(1.34\times10^{-29}\)。两条积分路径对 \(z\) 分别使用浮点输入与十进制精确输入。

## 8. 最高极点的初等函数形式

各组合的最高极点不含 \(J_*\)。令 \(L_z=\log(1-z)\)，对整数 \(A,B>0\) 用 \(r=1-zx\) 积分，
\[
 I_x(A,B)\big|_{\epsilon=0}=z^{1-A-B}\sum_{d=0}^{A-1}\sum_{g=0}^{B-1}
 (-1)^d{A-1\choose d}{B-1\choose g}(z-1)^{B-1-g}
 \begin{cases}
 \dfrac{1-(1-z)^n}{n},& n=d+g-A+1\ne0,\\
 -L_z,& n=0 .
 \end{cases}
\]
乘有理系数最高极点及公共因子 \(1/768\)，得到[全部九列的极点函数](../results/mi3_residues.json)。例如
\[
 [\epsilon^{-3}]\mathrm{PG}_{CA}=
 \frac{5[(6z^3-42z^2+78z-42)L_z-17z^3+57z^2-42z]}{144z^5(1-z)} .
\]
定义 \(H=[(15z^3-117z^2+216z-114)L_z-47z^3+159z^2-114z]/[z^5(z-1)]\)，则
\[
 [\epsilon^{-2}]\mathrm{PG}_{S}=H/27,\qquad
 [\epsilon^{-2}]\mathrm{PP}_{S}=[\epsilon^{-3}]\mathrm{PS}_{S}=-H/36,\qquad
 [\epsilon^{-3}]\mathrm{PS}_{CA}=H/72 .
\]
这些关系仅属于上表截取的图对。三个额外角 \(0.17,0.50,0.91\) 与原始超几何展开比较，最大绝对差 \(1.23\times10^{-48}\)。靠近小角时初等表达有大相消，应使用原始正则 Taylor 级数。复算第 7、8 节时应在第 6 节完成基础表后、快速回归前运行以下命令。

```bash
python src/mi3_extra.py
python src/mi3_extra_check.py
python src/mi3_residues.py
python src/mi3_moments.py
python tests/mi3_test.py
```

## 9. 双端消失权重的精确矩

再取第 8 节各列最高极点函数 \(R(z)\)，乘 \(z(1-z)\) 并积分。设
\[
 z(1-z)R(z)=\sum_{m=0}^3(P_m+Q_m\log(1-z))z^{-1-m}.
\]
先乘 \(z^\alpha\)，在 \(\mathrm{Re}\,\alpha>3\) 逐项积分再延拓。对数的 Mellin 积分等于 \([-\gamma_E-\psi(1+\alpha-m)]/(\alpha-m)\)。所有列符号检验 \(P_0-\sum_{m=1}^3 Q_m/m=0\)，且原函数在乘权后于 \(z=0\) 没有负幂，这也可直接从未展开的 Gauss 表达式看出。得到
\[
 \int_0^1 z(1-z)R(z)\,dz=-Q_0\zeta_2+\sum_{m=1}^3
 \frac{-P_m+Q_m(H_{m-1}-1/m)}{m}.
\]
独立求值时改在 Gauss 参数表达中做 \(z\) 积分，最高极点对应的每个 \(z^r(1-z)^c I_x(A,B)\) 项给出
\[
 B(A,B)B(r+2,c+2)\,{}_3F_2(A,A,r+2;A+B,r+c+4;1).
\]
两式 40 位计算差不超过 \(7.2\times10^{-43}\)。例如 PG、PP、PS 的 CA 三阶极点加权矩依次为
\[
 \frac{275}{864}-\frac{5\pi^2}{144},\qquad
 -\frac{53}{108}+\frac{7\pi^2}{144},\qquad
 -\frac{37}{108}+\frac{5\pi^2}{144}.
\]
[九个精确矩](../results/mi3_moments.json)均不含接触项，不能用于推断物理总截面的能量和规则。程序为 [mi3_moments.py](../src/mi3_moments.py)。
