# 固定测量角直接消解五体外层，以及一个交叉项的完整 Laurent 检验

沿用[能量坐标](v7energy.md)与[归一化](cdr_phase.md)。Born、CDR、\(a_s=\alpha_s/(2\pi)\)，无序对权 \(x_ix_j/2\)，\(h=1-\epsilon,\delta=h-1\)。第一节给出同一有限套图覆盖任意内角的**裸 RR**，适用于四个来源的所有原始分母。第二节对一条真实交叉分母中的特定分子项越过外边界，积分至有限阶。前者尚未完成全部求积，后者有单独的红外极点，均不可直接加到既有有限天线结果。

## 1. 直接逐角图册

### 1.1 不冻结横向 Gram 行列式

固定 \(z=\sin^2(\chi/2)\in(0,1)\)。仍用 \(K=q-p_i-p_j,\ S=K^2,\ L=1-S,\ H_0=1-zL,\ H=H_0+zLv\)。在 K 静系探测角为 \(\alpha\)，
\[
 T=\sin^2(\alpha/2),\quad S=\frac{(1-z)T}{z(1-T)},\quad
 0<\alpha<\chi,\qquad
 \frac{dS}{d\alpha}=\frac{(1-z)\sin\alpha}{2z(1-T)^2}.
\]
量 \(a=Lv,\ b=LH_0(1-v)/H,\ c=zL^2v(1-v)/H\) 是两条测量腿与 K 及彼此的不变量。三条旁观腿临时标为 1、2、3。令 3 作回冲，任选两条独立方向 \(n_1,n_2\in S^{2h}\)，\(U=(1-n_1\cdot n_2)/2\)。K 静系能量分数为
\[
 e_1=w,\quad e_2=\frac{1-w}{D},\quad D=1-wU,\quad e_3=2-e_1-e_2.
\]
由 \(p_3^2=0\) 唯一得到该正根和 Jacobian \(1/D\)。剥去 S 后，三条质量为
\[
 h_{12}=w e_2U,\qquad h_{13}=\frac{w(1-U)}D,\qquad h_{23}=1-w .
\]
对探测器方向 \(N_i,N_j\) 有 \(r_k=e_k(1-N_i\cdot n_k)/2,\ q_k=e_k(1-N_j\cdot n_k)/2\)，第三条通过和为一计算。

以 \(d\omega\) 表示归一化球面测度。两自由壳分别给 \(e^{2h-1}de\,d\omega\)，代入质量约束可得
\[
 \mathrm B(2h,h)d\langle\cdot\rangle_K
 =[w(1-w)]^{2h-1}D^{-2h}\,dw\,d\omega_1d\omega_2 .
\]
角向 \(U\sim\mathrm{Beta}(h,h)\)，从而 \(\langle D^{-2h}\rangle=(1-w)^{-h}\)，正好归一。用这条测度乘
\[
 \frac{[z(1-z)]^{h-1} L^{1+4h}S^{2h-1}}{2\mathrm B(h,h)}
 \frac{[v(1-v)]^{2h}}{H^{2h+1}}\,dS\,dv
\]
及原始矩阵元。还需一次 \(\mathcal N_5\)。固定标号时先逐测量对，若用完全对称的矩阵元则另按既有重数。

### 1.2 回冲方向的解析分配

对混合质量 \(s_I\) 设 B 是其旁观子集，\(h_B\) 为内部边和。定义
\[
 s_I=[i]a r_B+[j]b q_B+[ij]c+S h_B,\qquad
 \bar s_I=[i]a+[j]b+[ij]c+S h_B .
\]
其中括号表示相应腿是否全部在 I 中。只在 B 和测量子集均非空时取 \(d_I=s_I/\bar s_I\)，其余规定 \(\bar s_I=s_I,\ d_I=1\)。每行原始逆质量多重集 E 至多六个，重复项须计入。定义
\[
 W_k=\prod_{I\in E:k\in I}d_I,\qquad W=\sum_{k=1}^3 W_k.
\]
在 K 静系，因 \(\sum\vec p_k=0\)，
\(\sum_k\sqrt{r_kq_k}\ge\sqrt{1-T}\)。一个证明用 [v7 的横向三角不等式](v7energy.md)，另一证明是把三腿作为正能零矢量分解两个参考轴，其横向分量长度为 \(\sqrt{r_kq_k/T}\)，合向量模为 \(\sqrt{(1-T)/T}\)。故至少一个 k 有 \(r_k q_k\ge (1-z)/9\)。此时任意含 k 的混合质量比都不小于这个界，且每个比值不大于一。因此
\[
 W\ge ((1-z)/9)^6,\qquad
 \boxed{\frac1{\prod_{I\in E}s_I}=\sum_{k=1}^3
 \frac1{W\prod_{I\in E:k\in I}\bar s_I\prod_{I\in E:k\notin I}s_I}} .
\]
每个加项各自以 k 为回冲腿，分子和标签同时重排。这样 \(r_k,q_k\) 的差式只出现在有界分子中，没有硬切。固定 z 的这个下界在 \(z\to1\) 退化。

### 1.3 全部距离同时正化

将 \(n_l=(\cos\theta_l\cos\phi_l,\cos\theta_l\sin\phi_l,\sin\theta_l\,m_l)\) 分到探测平面及正交补，\(0<\theta_l<\pi/2\)。取 \(\phi_i=0,\phi_j=\alpha\)。单腿测度为
\[
 (2h-1)\cos\theta_l\sin^{2h-2}\theta_l\,d\theta_l\,d\phi_l/(2\pi)
\]
乘正交补的单位球平均，\(u=(1-m_1\cdot m_2)/2\sim\mathrm{Beta}(h-1,h-1)\)。这在 \(h>1\) 为普通密度，延拓前不得删去归一化因子。写 \(A=\sin^2((\theta_1-\theta_2)/2)\)，则
\[
\begin{aligned}
 U&=A+\cos\theta_1\cos\theta_2\sin^2((\phi_1-\phi_2)/2)+\sin\theta_1\sin\theta_2\,u,\\
 1-U&=A+\cos\theta_1\cos\theta_2\cos^2((\phi_1-\phi_2)/2)+\sin\theta_1\sin\theta_2(1-u).
\end{aligned}
\]
测量方向的距离取其中一条 \(\theta=0\)。将两 \(\phi\) 模 \(\pi\) 排列，并和 \(\alpha\) 一起排序，记录两个半周标志。对于有序差 \(0\le b\le\pi\)，两个三角平方分别是 \(b^2,(\pi-b)^2\) 乘严格正实解析函数。不同半周只交换二者。两 \(\theta\) 也排序。各有序区间用相邻间隙的顺序分割，如两点写成 \(x,x+(1-x)y\)。\(\alpha=\chi a_0\)，\(S\sim a_0^2,\ L\sim1-a_0\)，此处波浪线表示商为正解析单位。对八坐标各分成左右半段，获得 \(6\cdot4\cdot2\cdot2^8=12288\) 张主图。具体映射与 Jacobian 见[代码](../src/v9ellchart.py)。

按 \(D=(1-w)+w(1-U)\) 清除公共分母，所有需要除的质量都是正单项式之和，系数为正解析单位。W 中若余下 \(r_3,q_3\)，先把相应 \(\bar s_I\) 单项化。所得分式在开立方上有界，分子在每个坐标面的 Taylor 次数必不小于分母抽出的幂，故商解析延拓，继而用 W 的下界。Gram 零点、软角点与测量共线面在同一组图中处理，无需假设 \(r_iq_j-r_jq_i\) 远离零。

### 1.4 验证与维数延拓

[正支撑生成及独立核验](../src/v9ellfan.py)用[双重描述](../src/v4fan.cpp)在对数坐标上细分。每个单纯锥上每个支撑至少有一项在全部八条射线上同时最小。平方中的混合项可省略作比较，因为两个纯平方都出现。对每组模板另验 \(\sum_R|\det R|/\prod_j\|R_j\|_1=1\) 的精确有理等式。初版逐对插射线时第 20 组的中间坐标超过一千万，已舍弃。最终[证书摘要](../results/v9ellfan.json)为 1135 组支撑、376745 个模板、按图展开 938332 个单纯锥，最大行列式绝对值 8，最大射线一范数 21。未额外乘图的三种回冲选择。可由命令重新生成全部整数射线。[实际边界测试](../results/v9ellchart.json)在 160 个组合射线取 \(10^{-10}\)、\(10^{-20}\) 两尺度，逐一提取预测幂次后最大相对变化 \(2.21\times10^{-6}\) 以内。

每条射线以 \([f]\) 表示 f 的消失阶。记 \(p\) 为第一极角分数，\(J_\phi\) 为有序方位间隙的 Jacobian，R 为原始八维射线。相对于 \(d\log x\)，裸测度的幂为 \(A-B\epsilon\)，其中
\[
\begin{aligned}
 A={}&\|R\|_1+3[a_0]+5[L]+[J_\phi]+[1-p]+2[v(1-v)]\\
   &+[w(1-w)]-2[D]-[u(1-u)]+\sum[\cos\theta_l],\\
 B={}&4[a_0]+4[L]+2[v(1-v)]+2[w(1-w)]-2[D]
       +[u(1-u)]+2\sum[\sin\theta_l].
\end{aligned}
\]
程序对全部主图射线验得 \(A\ge0,\ 0\le B\le32\)，每个需要除的质量阶不大于 B；\(B=0\) 时 \(A>0\)。故 \(\Re\epsilon<-6\) 足以逐分子展开。每行把质量阶之和从 A 减去，逐坐标扣 Taylor 并解析加回 \((A_{\rm row}+j-B\epsilon)^{-1}\)，可延拓到零邻域。固定内角时上述正解析单位在闭立方的某复邻域内无零点，故扣除后也可按张量 Chebyshev 展开，几何余量乘有限个导数带来的多项式。这里只验证了**几何消解和存在公共收敛域**，没有在九十多万锥上做完全部 Laurent 求和。与[第四轮](v4global.md)的角矩消解不同，这里从一开始就固定物理 z，无角窗与反演。

## 2. 交叉传播子的真实分子项至有限阶

[提取程序](../src/v9ellpole.py)在 RRg 上取原始掩码多重集 \((5,10,20,24,29,30)\)，测固定代码腿 0、1。用一基标签写，\(F^2N\) 列中选中的是
\[
 -\frac h2\frac{s_{12}^3s_{34}}{s_{13}s_{24}s_{35}s_{45}s_{1345}s_{2345}}.
\]
\(FN^2\) 列为该项的 \(-1/2\)。这些系数直接来自合并原始 CDR 迹。这只是一个分子单项，不是完整图对，不单独规范不变；这里只按一个无序测量对，不额外乘 10。以下包含 \(\mathcal N_5\)。

### 2.1 球面链的两端扣除

回到临时标签，所需旁观平均为 \(I_h(T)=\langle h_{12}/(r_1q_2 h_{13}h_{23})\rangle_K\)。由第 1 节，写 \(A=(1-N_i\cdot n_1)/2,\ B=(1-N_j\cdot n_2)/2,\ X=1-U\)。
\[
 \frac{h_{12}}{r_1q_2 h_{13}h_{23}}=\frac{UD}{AB w(1-w)X}.
\]
取 \(m=2h-1\)，w 是标准 Euler 积分。把 \(n_2,N_j\) 同时反向，令 \(d=1-T\) 为两固定轴的距离，此处 d 不表示维数。定义球面径向核
\[
 C(X)=\frac{1-X}{X}\mathrm B(m,m)\,{}_2F_1(m,m;2m;1-X),
 \qquad K(P)=\frac{2m}{\delta}{}_2F_1(1,1;h;1-P).
\]
卷积 \(1/A*1/B=K\) 由[球面倾斜矩](v7ward.md)的 Beta 乘积表示直接取负一次矩得到。球面卷积交换且结合，例如可先在收敛维数展开球谐，径向卷积在各角动量上为标量乘法。因此
\[
 \mathrm B(2h,h) I_h(T)=K(d)\bar C+C(d)(\bar K-K(d))+
 \left\langle (C(X)-C(d))(K(P)-K(d))\right\rangle.
\]
这里 \(X\sim\mathrm{Beta}(h,h)\)，
\(P=d+(1-2d)X+2g\sqrt{d(1-d)X(1-X)}\)，
g 权正比于 \((1-g^2)^{h-3/2}\)。横线为单核球面平均，\(\bar K=m^2/\delta^2\)。两中心相隔 \(d\ge1-z\)，余项中任一核奇异时另一差值至少以距离平方根消失，使其乘 \(\delta\) 后在零邻域一致可积。固定 z 时覆盖 \(T\to0\)。

### 2.2 有限阶所需的导数

令 \(F(X)=\mathrm B(m,m){}_2F_1(m,m;2m;1-X)\)。零平衡 Gauss 函数在零端给
\(F=-\ln X+k+O(X(1+|\ln X|)),\ k=2\psi(1)-2\psi(m)\)。
扣掉此项得到
\[
 \mathrm B(h,h)\bar C=\delta^{-2}+k/\delta+
 \int_0^1 X^{\delta-1}[(1-X)^h F(X)+\ln X-k]\,dX
 =\delta^{-2}-4\zeta_2+15\zeta_3\delta+O(\delta^2).
\]
最后一个积分常数项为零。由 Euler 级数
\((1-X)F=-\ln X-4\delta\operatorname{Li}_2(1-X)+O(\delta^2)\)，一阶积分为
\(\int_0^1[4\operatorname{Li}_2(X)+3\ln X\ln(1-X)]dX/X=7\zeta_3\)。
另 \(k/\delta\) 的一次项给 \(8\zeta_3\)。

对固定 d 处的 K、C，按 \(T\le z<1\) 的 Gauss 级数求导。用 \(H_n^{(p)}=\sum_{j=1}^n j^{-p}\)，
\[
 \delta K(d)=2m\sum_{n=0}^\infty T^n\prod_{j=1}^n (1+\delta/j)^{-1},
\quad
 C(d)=\sum_{n\ge1}\frac{T^n}{nd}\left[1-\frac{4\delta}n+
 \delta^2\left(4 H_{n-1}^{(2)}-4\zeta_2+\frac{16}{n^2}\right)\right]+O(\delta^3).
\]
定义 \(C_0(X)=-\ln X/X,\ C_1(X)=-4\operatorname{Li}_2(1-X)/X\)，\(A_i=C_i(X)-C_i(d)\)。设 \(R=|X-d|,\ k_*=\max(d(1-X),(1-d)X),\ q=1/R-1/d\)。交叉余项乘 \(\delta\) 后的前两阶为
\[
 \Xi_0=2\!\int_0^1 A_0 q\,dX,\quad
 \Xi_1=2\!\int_0^1\left[A_1q+A_0\left((4+\ln[X(1-X)d])q+
 \frac{4\ln R-3\ln k_*-\ln d}{R}\right)\right]dX .
\]
证明用 \(g=\cos\theta,\ P=k_*(1+2\rho\cos\theta+\rho^2)\)，其中 \(k_*(1-\rho^2)=R\)。反正弦平均下 \(\langle\cos(n\theta)/P\rangle=(-\rho)^n/R\)。展开 \(\ln P\) 和方向权导数 \(2\ln(2\sin\theta)\)，得到两者之和除以 P 的平均为 \((4\ln R-3\ln k_*)/R\)。减项使 \(X=d\) 的表观奇点至多对数。以上给出 \(\delta^3I_h(T)\) 至三阶所需全部项。前两项特别简单，
\[
 I_h(T)=\frac4{d\delta^3}\left[1+\delta(13/2+\tfrac12\ln d)+O(\delta^2)\right].
\]

### 2.3 逐角外能量与数值检查

回到 \(x=x_i,y=x_j,\ S=1-x-y+zxy,\ H_0=1-z+zS\)。定义 \(\Omega=\{0<x<1,\ 0<y<Y=(1-x)/(1-zx)\}\)。测量 delta 计入后完整单项为
\[
 -\frac{h\mathcal N_5 z^3[z(1-z)]^\delta}{4\mathrm B(h,h)}
 \int_\Omega\frac{(xy)^4(xyS)^{2\delta}}{H_0(1-x)(1-y)} I_h(T)\,dx\,dy .
\]
能量边界可逐阶展开，因 \(Y\le(1-x)/(1-z)\)，对称端亦然。用 \(\delta=-\epsilon\)，三阶极点为
\[
 \frac{z^3}{1-z}\left[\zeta_2-H_4^{(2)}-\operatorname{Li}_2(-\lambda)
 +\sum_{k=1}^4\left((-1)^k{4\choose k}L_k(\lambda)-
 \frac{\mathrm B(5,k)}k{}_2F_1(k,5;5+k;z)\right)\right],
\]
其中 \(\lambda=z/(1-z)\)，
\(L_k(s)=\ln(1+s)/k-s\,{}_2F_1(1,k+1;k+2;-s)/[k(k+1)]\)。
直接先积 \(y^4/(1-y)\) 即得。二阶极点将上述原始三阶积分的被积函数再乘
\(-5/2-\ln[z(1-z)]-2\ln(xyS)-\tfrac12\ln d\)；
常数含 \(\mathcal N_5\) 的贡献。可用生成函数
\[
 \int_\Omega\frac{x^{4+p}y^{4+q}S^r d^s}{(1-x)(1-y)}dxdy
 =(1-z)^s\sum_{n\ge0}\Big[\sum_{j=0}^n z^j(s)_j/j!\Big]
 \mathrm B(5+q+n,1+r)\mathrm B(5+p,5+q+n+r)
 {}_2F_1(5+q+n+s,5+p;10+p+q+n+r;z)
\]
取导，来自 \(y=Yu\) 后展开两项 \(1-Yu,1-zYu\)。

[表](../results/v9ellfinite.json)为[直接 Taylor](../src/v9ellfinite.py)的九角数值结果，未拟合维数。在 \(z=1/2\)，按 \(\epsilon^{-3},\ldots,\epsilon^0\) 为
\((0.00084038488,0.00692665704,0.02282143,0.02434288)\)。
X 在 d 处分开并作两端平方映射，S、v 用双指数网格。两组网格的九角最大缩放差 \(3.42\times10^{-9}\)，仅为离散差异。前两个系数亦按 x,y 路径独立求积，[相对差](../results/v9ellpole.json)小于 \(1.18\times10^{-12}\)。[未展开卷积](../src/v9ellcross.py)在三个 T 对直接球面和旧 Gram 图作[收敛维数交叉检验](../results/v9ellcross.json)。在 \(\delta=.02,.01\)，未展开值减 Laurent 至有限项后的残差缩小约一半，符合余项阶数。

~~~bash
python src/v9ellfan.py
python src/v9ellchart.py
python src/v9ellpole.py
python src/v9ellcross.py
python src/v9ellfinite.py
python tests/v9ell_test.py
~~~

下一步将两自由方向的分子改写为球面张量，先对同分母全部分子做联合卷积。对其它混合质量不能直接套用本节的径向交换律，应使用第一节的回冲分配与单项化。
