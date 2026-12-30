# 共同角矩、Laurent 系数与内角光滑性

本页给出对所有四、五体分母都适用的通法。[整色延拓](v4global.md) 使用下文的相空间和光滑性证明，将全部图的极点位置限制在显式有限集合，避免逐单项式分别分区。这里还给出一条可以独立执行的角矩算法。

## 一、两参考腿静系的投影测度

沿用 [归一化](cdr_phase.md)，\(r=n-2,\ h=(D-2)/2\)。正能，\(Q^2=1\)。以任意两条有标号的腿 1、2 为参考，在它们的静系先令 \(\widehat s_{12}=1\)，令 1 在正轴。其余每腿以
\(p_l^+=v_l,\ p_l^-=v_l|y_l|^2,\ p_{l\perp}=v_l y_l\) 表示，\(v_l>0,\ y_l\in\mathbb R^{2h}\)。
\[
 \widehat s_{1l}=v_l|y_l|^2,\qquad
 \widehat s_{2l}=v_l,\qquad
 \widehat s_{kl}=v_kv_l|y_k-y_l|^2.
\]
令 \(\Sigma=\sum_{a<b}\widehat s_{ab},\ X_i=\sum_{b\ne i}\widehat s_{ib}\)，则
\[
 s_{ij}=\widehat s_{ij}/\Sigma,\quad x_i=X_i/\Sigma,\quad
 t_{ij}=z_{ij}=\Sigma\widehat s_{ij}/(X_iX_j).
\]
对标量函数，已除掉整体取向，确切测度是
\[
 d\Pi_n=\left(\frac{\Gamma(2h)}{\pi^h\Gamma(h)}\right)^r
 \Sigma^{-nh}\prod_l v_l^{2h-1}dv_l\,d^{2h}y_l .
\]
证明可对正能零质量 Gram 矩阵用不变量测度。约束总质量前，非对角元的 Lebesgue 测度乘 \(|\det G|^{(D-n-1)/2}\)，在质量平方的共同缩放下齐次次数为 \(n(n-1)/2+n(D-n-1)/2=nh\)。该测度由依次取各腿在已有张成空间的平行和正交分量所得，正交径向积分给 Gram Schur 补的幂，先取 \(D>n\)。换定标截面由 \(\sum s=1\) 到 \(\hat s_{12}=1\)，给 \(\Sigma^{-nh}\)。固定参考腿后其余自由壳测度为 \(v^{2h-1}dv\,d^{2h}y/[2(2\pi)^{2h+1}]\)。

以下还独立定出常数。设 \(V=\sum v_i,\ A=(1+V)\operatorname{diag}(v)-vv^t\)。则 \(\Sigma=1+V+\operatorname{tr}(y^t A y)\)，且 \(\det A=(1+V)^{r-1}\prod v_i\)。用 Gamma 参数积掉全部 y 后，剩余 v 密度正比于 \(\prod v_i^{h-1}(1+V)^{-(n-1)h}\)。代入上式常数所得体积
\[
 \frac{\Gamma(2h)^{n-1}\Gamma(h)}{\Gamma(nh)\Gamma((n-1)h)}
 =\prod_{i=1}^{n-2} B(2h,ih)
\]
与逐腿取出的相空间完全相同。给定 v，y 是多元 Student 分布。独立标准高斯 \(Z_i,Z_0\) 和独立 \(U\sim\chi^2_{4h}\) 给 \(y_i=(Z_i/\sqrt{v_i}+Z_0)/\sqrt U\)。[实现](../src/v4sample.py) 使用独立 Gamma 比生成 v，无需处理总动量的四个 delta。

## 二、正多项式与消解

逐个旋转到下三角坐标，非零列数 \(r\)，对角元 \(y_{jj}>0\)，从 \(j=0\) 编号。除去取向所得
\[
 C_n(h)=\left[\Gamma(2h)/\Gamma(h)\right]^r
        \pi^{-r(r-1)/4}\prod_{j=0}^{r-1}\frac{2}{\Gamma(h-j/2)},
 \qquad \prod_{j=0}^{r-1}y_{jj}^{2h-1-j}.
\]
余下坐标第一列为实变量，后面各列同理且对角为正。每列连同 0 排序，用相邻正差作坐标，Jacobian 为 1。每个平方差成为一段正差之和的平方。四体有三种排序，五体有 36 种。\(h=1\) 时五体的 \(1/\Gamma(h-1)\) 不能事先设为零。

对 \(k\ge1\) 的角矩，无序对测量为
\[
 W_{ij,k}=\tfrac12\Sigma^{k-2}\widehat s_{ij}^k(X_i X_j)^{1-k}.
\]
其绝对值不超过 \(1/2\)。RV 先执行 [回路 Laplacian](v4loop.md)。在最大单纯形坐标为 j 的区块置 \(\alpha_i=t_i/W,\ t_j=1,\ W=\sum t_i\)，其余 \(t_i\in[0,1]\)，测度为 \(W^{-N}\prod_{i\ne j}dt_i\)。于是
\[
 {\cal F}=\frac{\sum_{a<b}t_at_b\widehat s_{Q_b-Q_a}}{\Sigma W^2}.
\]
位移后的 \(T^2\) 分子为 \(\sum_{i<j} L_iL_j\widehat s_{ij}\)，其中 \(L_i=\sum_{a: i\in Q_a}t_a\)，分母 \(\Sigma W^2\)。同理 \(-2T\cdot p_i=-\sum_{j\ne i}L_j\widehat s_{ij}/(\Sigma W)\)。负号由幂次放在系数中。这样只需处理正系数多项式的仿射维数幂。

[逐项算法](../src/v4toric.py) 在对数坐标上分区。对无界正坐标先拆成两半，分别用 \(x\) 或 \(1/x\) 归到 \([0,1]\)。把每个支撑集分成有一个单项在全部射线上同时最小的单纯锥。比较两个候选指数，遇到异号射线就在两者之间插入差值为零的本原整射线。固定一次比较在子问题中严格减少异号方向总数，解决后可删除一个候选。此前成立的不等式在细分后保持。大表用另一种双重描述算法，详见 [全局检验](v4global.md)。

对行射线矩阵 R，代入 \(x_j=\prod_i u_i^{R_{ij}}\)，测度取 \(d\log u_i\)。单个区块为
\[
 |\det R|\prod_i u_i^{a_i+b_i\epsilon}
    \prod_\nu P_\nu(u)^{c_\nu+d_\nu\epsilon},\qquad
 P_\nu(0)>0,\quad P_\nu(0)\le P_\nu(u)\le P_\nu(\mathbf1).
\]
有大 h 绝对收敛域，所以若 \(b_i=0\) 必有 \(a_i>0\)。

## 三、直接抽取 Laurent 系数

令 \(Z_\nu=1-P_\nu/P_\nu(\mathbf1)\)，以一个参数 \(\lambda\) 展开
\(f=\prod_\nu(1-\lambda Z_\nu)^{c_\nu+d_\nu\epsilon}\)。用
\[
 Q=\prod(1-\lambda Z_\nu),\qquad
 Q\,\partial_\lambda f=-f\sum_\nu(c_\nu+d_\nu\epsilon) Z_\nu Q/(1-\lambda Z_\nu).
\]
每一阶的多项式单项 \(u^k\) 送到 \(\prod_i(a_i+b_i\epsilon+k_i)^{-1}\)。乘回 \(\prod_\nu P_\nu(\mathbf1)^{c_\nu+d_\nu\epsilon}\)、角常数、行权和圈因子，再对 \(\lambda\) 的整阶区块求和到 1。实现见 [有理递推](../src/v4series.py) 和 [全通道生成器](../src/v4moments.py)。

这一步不会把 IR 极点当作普通可积积分。取 \(1<\rho<1/\max\|Z_\nu\|_\infty\)。在 \(|\lambda|=\rho\) 上，f 及任一固定阶 u 导数在小的维数紧集内一致有界。对每个面用有限 Taylor 多项式扣除不积项，剩余可积，扣下的幂用上述 Mellin 分母精确加回。乘上有限个消极点因子后，所得线性泛函由某个有限阶的 \(C^k\) 范数控制。故逐 Laurent 系数的第 j 块为 \(O(\rho^{-j})\)。只保证按整块取和，块内展开后的带符号项不必绝对收敛。最慢的区块可能令 \(\rho\) 非常接近 1。

## 四、为什么角矩能确定每个内角

需要证明的强于分布的弱恢复。上述共同消解后，所有成对质量、能量与 \(\Sigma\) 均为单项乘严格正的实解析函数。每个 \(t_{ij}\) 有界，因而无剩余负单项幂，在闭立方上光滑。插入任意光滑测试函数的 Laurent 系数定义有限阶分布。

现在使用 [可逆夹角变换](angle_flow.md)。在 \(t=t_{ij}\) 的任意内角紧集，令 \(s=\log[z(1-t)/(t(1-z))]\)，令 \(L\) 沿和方向伸缩 \(e^{-s/4}\)，差方向伸缩 \(e^{s/4}\)。记 \(d_i=|L\mathbf n_i|,\ N_0=\sum E_k d_k\)。在 \(D=2h+2\) 下，固定 s 的 Jacobian 是
\[
 J=N_0^{2h+1-2hn}\prod_{\ell\ne i,j}d_\ell^{-1}.
\]
两个径向体积给 \(d_i^{4h}\)，相对角密度及导数给 \(d_i^{-4h}\)，精确抵消。其余向量线性变换行列式为 1。消掉空间动量并按总能量齐次化后给 \(N_0\) 的幂。对非整数维也可在测量平面分解其余向量，正交 Gram 矩阵不随 L 变化，此证明对连续的 h 成立。

取任意归一化光滑紧支撑函数 \(\psi(t)\)，先把固定 s 的变量替换用于求目标角分布，再以 \(\rho_z(s)=t(1-t)\psi(t)\) 对 s 平均。因 \(|dt/ds|=t(1-t)\)，原事件上只需乘 \(\rho_z(s)/[z(1-z)]\)、J 和移动后事件的全部核与测量权。这里 \(\rho_z\) 对每个固定目标 z 都归一。新的质量与原质量逐项可比，来自单位球面上条件数有界的线性投影。其比值写成角点积的有理式与正平方根，分母可能为 \(s_{kl}\) 或能量。因分母已单项化且比值有界，解析分子的各面 Taylor 展开都可约掉相应幂。变换后的 \(\mathcal F\) 是这些质量的正线性组合，亦如此。故同一套消解适用于所有目标内角，且对 z 的任意有限阶导数均成立。由此得到内角的光滑密度，乃至局部实解析性。这一步也把下页的极点界从任意矩推广到固定内角。

若 \(M_k\) 是某一 Laurent 系数的矩，则 \(b=\lfloor Nz\rfloor\) 时
\[
 E(z)=\lim_{N\to\infty}(N+1){N\choose b}
   \sum_{j=0}^{N-b}(-1)^j{N-b\choose j}M_{b+j}.
\]
这是 Beta 核。任一内角邻域外，其任意固定阶导数指数趋零，故端点分布不贡献。也可对 \(z(1-z)E\) 用平滑截断的余弦展开。令 \(z=(1+\cos\theta)/2\)，余弦矩即 \(T_n(2z-1)\) 的加权矩，反演再除 \(\pi[z(1-z)]^{3/2}\)。平滑截断为 1 的中心频带和离开该角度后的分部求和给出内角紧集上快于任意幂的收敛。浮点恢复需额外保护位数。

## 五、实际检查

- [解析对照](../results/v4series_n3.json) 的三体 eikonal 项为 \(\int d\Pi_3\,s_{12}/(2s_{13}s_{23})\)，独立答案 \(\Gamma(2h)\Gamma(h+1)\Gamma(h-1)^2/[2\Gamma(h)^2\Gamma(3h-1)]\)。五个锥，128 阶对四个 Laurent 系数的最大绝对差约 \(1.1\times10^{-21}\)。初版对照式少除了一次 \(\Gamma(h)\)，已更正。
- [几何核验](../results/v4audit.json) 覆盖所有 8 种来源的块和一个 Fff 张量单项的全部 5264 个小锥。逐张图册检查指数变换，使用 \(\prod\min(x,1/x)\) 的对数体积核验覆盖。该项单取 \(\ell^2\) 的移位部分，未与其 Laplacian 相加。
- 另取同一行的 \(2\epsilon(\epsilon-1)s_{12}s_{34}^2(2\ell\cdot p_3)\)，外分母 \(s_{34}^3 s_{134}^2\)。泡积分后四维内角有效权重是 \(s_{12}/(1-x_2)^2\)。PP 角密度为 \(z\,{}_2F_1(4,4;7;z)/480\)。单项在背端不可直接按普通函数取第一矩，故 [直接四体和五体抽样](../results/v4sample.json) 使用 \(z^k(1-z)\)，五体另取 \(s_{12}s_{34},D=6\)。16 个独立 scramble 各 \(2^{16}\) 点，最大差为 1.15 个统计标准误。原始未压背端的警告保留在 data/v4sample_endpoint_warning.log。
- [角恢复](../src/v4recover.py) 利用欧拉变换把前述 \(z(1-z)E\) 的泰勒系数化成 \(3(n+1)(n+2)/[8(n+3)(n+4)(n+5)(n+6)]\)，乘 \(z^{n+2}\)。逐矩部分分式只剩有理数和 \(\zeta_2\)，以有理对存储，避免高次反演丢失精度。[九点结果](../results/v4recover.json) 在 512 阶时最大绝对差 \(8.2\times10^{-8}\)，出现在 0.99。它检验角恢复本身，不代表全色求和精度。
