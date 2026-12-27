# 19b　用一张正电导网络完成内部切口求和

下面给出 (19.9) 的另一条证明。它只用有限图上的 Gaussian 消元、正参数换元和 Mellin 留数。这条路线还适用于有圈的**标量软核**。有圈时，外端动量不能生成全部圈动量，最后将单独说明分子范围。

## 19b.1　对象

取连通图，边集为 \(E\)，叶端集为 \(T\)，内部顶点集为 \(I\)。每个叶端的度为 1，内部度数 \(d_i\ge2\)。允许平行边，内部子图连通。端点数至少为三。假定把全部叶端并成一个根以后，所得图的圈拟阵连通。等价地，生成树补边的指标向量之差张成坐标和为零的超平面。对树，这个条件自动满足。一般图中，若有不经任何两端路径的一整块无标度圈，须先另作处理。

沿用[第 19 节](19_tree_mellin.md)的 \(V_s,E_s\) 和留数记号，改取
\[
 r=|E|-|I|,\quad
 p=rH-\sum_{a\in E}\nu_a,\quad
 \sigma_i=\sum_{a\ni i}\nu_a,\quad
 \lambda_i=(d_i-2)H-\sigma_i\quad (i\in I).
\]
每个单色分量仍须接触至少一个叶端。设 \(\ell_C\) 为分量的未切边数减去其内部点数，因而 \(\sum_C\ell_C=r-|E_s|\)。高斯相位取
\[
 \Phi_s=\prod_{a\in V_s}[-is_a e^{i\pi s_a\nu_a}]
          \prod_C(i s_Ce^{-i\pi b s_C})^{\ell_C},
 \qquad b=H-2 .
 \tag{19b.1}
\]
\(s_a\) 取未切边的共同侧别。下面以 (19.1) 至 (19.3) 的正核为定义，\(\mathcal U=(\prod_{V_s}\alpha_a)\det L_{0,II}\)，\(L_0\) 只含未切边。这相当于把未切边的动量先作 Gaussian 积分，再对所有跨侧动量按正能谱作 (19.1)。每个单色分量有一个叶端就足以使其内部 Dirichlet 块可逆，无须分量本身是树。

**结论。** 对上述图，若 \(B\) 是唯一在其硬方向上的叶端，另有至少两个不同的硬方向，则相位 (19b.1) 与核 (19.2) 满足 (19.5)、(19.6) 和 (19.9)。在 (19.5) 和 (19.6) 中，先使叶端两两分离。对不变量作任意次微分、再按 (19.9) 投影到重合方向的形式 Taylor 系数，零和仍成立。全部等式是独立边幂下的联合亚纯恒等式。

## 19b.2　把跨边的正参数还原成电阻

令 \(A\) 是跨边的有向关联矩阵，每列在正侧为 \(+1\)，负侧为 \(-1\)。置 \(G=L_{0,II}^{-1}\)，\(\mathsf H\) 为未切图从叶端到全体顶点的调和延拓，\(C_0\) 为未切图的边界 Schur 补。跨边的二次型初值是
\[
             G'=A_I^T G A_I .
\]
在同一个单色分量内所有入射跨边的符号相同，故 \(G'\) 逐元非负。给每条跨边取 (19.1) 中的 \(R_a\)，记
\[
 P=\operatorname{diag}(R)-G',\quad
 \beta_a=\begin{cases}
   \alpha_a,&a\in V_s,\\
   R_a,&a\in E_s .
 \end{cases}
\]
依次对 \(P\) 作标量 Schur 消元，主元就是各步的 \(x_a\)。这给出从 \(x_a>0\) 到 \(P>0\) 的双射，普通体积 Jacobian 为 1，\(\det P=\prod_{E_s}x_a\)。此处 \(P>0\) 指正定。\(P^{-1}\) 逐元非负，可由同一组正主元回代看出。

现在给边 \(ij\) 赋予带号电导 \(s_i s_j/\beta_{ij}\)，其 Laplacian 为
\[
 L_\beta=L_0-A\operatorname{diag}(R)^{-1}A^T .
\]
对以 \(L_{0,II}\) 和 \(\operatorname{diag}(R)\) 为对角块、以 \(A_I\) 和转置为非对角块的矩阵按两种顺序消元可知
\[
 \begin{split}
 L_{\beta,II}>0&\ \Longleftrightarrow\ P>0 ,\\
 U_\beta:=(\prod_{E}\beta_a)\det L_{\beta,II}
   &=\mathcal U\det P,\\
 C_\beta&=C_0-\mathsf H^T A P^{-1}A^T \mathsf H .
 \tag{19b.2}
 \end{split}
\]
最后一行是对全部内部点消元后得到的边界矩阵。由 (19.1) 逐个消元，或直接对 \(P\) 完成平方，得到
\(c_{ij}=-s_i s_j(C_\beta)_{ij}\) 对一切 \(i\ne j\) 成立。同时
\[
 W_s\,\prod_{E}d\log x_a
       =U_\beta^{-H}\prod_{E}
            \frac{\beta_a^{\nu_a}\,d\log\beta_a}{\Gamma(\nu_a)} .
 \tag{19b.3}
\]
这里真实壳幂 \(x_a^{-h}\) 连同 \(d\log x_a\) 给出 \(x_a^{-H}dx_a\)，代入 \(R_a^{\nu_a-1}\) 才得到右端。若遗漏对角更新便没有这个等式。

## 19b.3　全部切口是同一正象限的不同部分

令 \(q\) 在 \(L_\beta\) 上调和，边界为 \(q_i=s_i,\ i\in T\)。未切图上相同的边界延拓到每个分量是常数 \(s_i\)，故
\[
 q_I=s_I+2G A_I P^{-1}\mathbf1,\qquad s_i q_i\ge1 .
\]
这里 \(s_I\) 是所有内部点的侧别向量。置
\[
             l_{ij}=\frac{\beta_{ij}}{|q_i q_j|},
      \qquad u_i=1/q_i .
 \tag{19b.4}
\]
以 \(1/l_{ij}\) 为正电导，所得网络记为 \(L_l\)。它在内部块上恰是 \(L_\beta\) 由 \(\operatorname{diag}q\) 作的合同变换。非对角元显然如此，对角元用 \(q\) 的调和方程得到。因而 \(u\) 是 \(L_l\) 上边界为 \(s_T\) 的调和函数，边界 Schur 补的非对角元满足
\[
               -(C_l)_{ij}=c_{ij}.
 \tag{19b.5}
\]

反之，先取任意正 \(l\)，求 \(u\)。在 \(u_i\ne0\) 的区域，每个内部点的侧别由 \(\operatorname{sign}u_i\) 唯一确定。极大值原理表明每个同号分量必与一片同号叶端相连。反向取 \(\beta_{ij}=l_{ij}/|u_i u_j|\)，内部块合同于正定矩阵，所以 \(P>0\)。对每个内部点，\(u_i\) 为正电导的有理函数，且不恒为零，沿通往某一叶端的简单路径把电导取得足够大即可。因此去掉的等值面是零测集。固定外端侧别后，所有内部切口恰把同一正象限分开。

**对数 Jacobian。** 更一般地，设 \(D\) 为任取定向的全图关联矩阵，\(J=|D|\)，\(g_a=1/l_a\)，\(B=L_{l,II}\)，\(U_d=\operatorname{diag}u_I\)。在固定非零边界、内部 \(u_i\ne0\) 的开集上，
\[
 B\,du_I=D_I\operatorname{diag}(g_a(D^Tu)_a)\,d\log l .
\]
因而由 \(\det(1-AB)=\det(1-BA)\)，
\[
 \det\frac{\partial\log\beta}{\partial\log l}
 =\frac{\det\!\left(BU_d-
       D_I\operatorname{diag}(g_a(D^Tu)_a)J_I^T\right)}
        {\det(BU_d)}=1 .
\]
分子矩阵的非对角元等于 \(U_dB\) 的非对角元，对角差为零，恰用内点调和方程。共同伸缩保持不变，故项目化测度也有相同的 Jacobian。

由 \(U_l=(\prod l_a)\det L_{l,II}\) 和合同关系，\(U_\beta=U_l\prod_{I}|u_i|^{2-d_i}\)，其中叶端模长为 1。于是 (19b.3) 化为
\[
 W_s\,\prod_a d\log x_a
       =W_+(l)\prod_{i\in I}|u_i|^{\lambda_i}\prod_a d\log l_a ,
 \qquad
 W_+(l)=U_l^{-H}\prod_a\frac{l_a^{\nu_a}}{\Gamma(\nu_a)} .
 \tag{19b.6}
\]

**相位。** 利用
\(\sum_C s_C\ell_C=\sum_{V_s}s_a-\sum_I s_i\)
及
\(\sum_{V_s}s_a\nu_a=\sum_{i\in I\cup T}s_i\sigma_i/2\)，
逐项整理 (19b.1)，得到
\[
 \left(\prod_I s_i\right)\Phi_s
 =(-i)^{|I|}
   \exp\!\left(\frac{i\pi}{2}\sum_{i\in T}s_i(\sigma_i-H)\right)
   \prod_{i\in I}\exp(-i\pi s_i\lambda_i/2).
 \tag{19b.7}
\]
叶端 \(\sigma_i\) 就是其唯一入射边的幂。内部点相位与 (19b.6) 的绝对值正好拼成 \((0^+-iu_i)^{\lambda_i}\)。

## 19b.4　反转唯一叶端

先令全部 \(S_{ij}>0\)，固定其它时间。记
\[
  \sum_{i<j}[-(C_l)_{ij}]t_it_jS_{ij}=X(l)+vY(l),
  \qquad v=t_B .
\]
对任意 \(\Re\eta_i>0\)，记 \(u_i(\eta)\) 为正网络的调和延拓。考虑
\[
 \mathcal I(\eta)=\Gamma(e)\Gamma(p-e)
   \int_* W_+(l) X(l)^{e-p}Y(l)^{-e}
                   \prod_I u_i(\eta)^{\lambda_i}.
 \tag{19b.8}
\]
幂使用右半平面的对数。调和延拓是边界值的凸组合，故在任一紧集上此因子和其倒数有统一界。

这里确有绝对收敛的开集。\(U_l\) 是并根图的生成树补多项式，次数为 \(r\)。取其 Newton 多面体内部相对于次数超平面的一个点 \(a\)，令 \(\nu=Ha-pb_*\)，其中 \(b_*\) 为任一坐标和为 1 的固定向量，\(p>0\)，\(0<e<p\)。对数单位方向模去共同伸缩后，\(a\) 与极小支撑面的距离有严格正下界。\(X,Y\) 的最低次在此紧集上有界。取 \(H\) 充分大，(19b.8) 在所有项目化方向上都有严格余量。推导仅用正参数积分，不要求这个起点同时满足谱表示的 \(0<\nu_a<1\)。

当 \(\eta_i>0\) 为实数时，在整张正图上作同一个换元
\(\beta_{ij}=l_{ij}/(u_i(\eta)u_j(\eta))\)。
此时 \(C_\beta\) 的非对角元是 \(\eta_i\eta_j(C_l)_{ij}\)，(19b.6) 的右侧还须乘
\(\prod_T\eta_i^{H-\sigma_i}\) 才等于新长度测度。因此
\[
 \mathcal I(\eta)
 =\left(\prod_T\eta_i^{\sigma_i-H}\right)\eta_B^e
   \mathcal I(\mathbf1;\ t_i/\eta_i\ (i\ne B)).
 \tag{19b.9}
\]
右边第二个参数表示更改其余叶端时间。特别地，令
\[
                   \xi=e+\sigma_B-H .
\]
则 \(\eta_B^{-\xi}\mathcal I(\eta)\) 与 \(\eta_B\) 无关。只延拓这条**独立性**，不在复时间上使用右端的正积分。由 (19b.8) 的全纯性，这一性质延伸至全部 \(\Re\eta_i>0\)。

对每个固定的其余叶端侧别，分别取 \(\eta_i=\varepsilon-is_i\)，\(\varepsilon>0\)。用 \(s_B=+1,-1\) 对独立性取差。若能把常数项逐个限制到 (19b.6) 的各区域，(19b.7) 恰好产生 (19.5) 的全部乘子，外加一个与 \(s_B\) 无关的共同相位。对树可直接选边幂固定、\(H\) 充分大，使 \(\Re\lambda_i>0\) 且相异光线的原始积分收敛，再结合第 19.2 节的半轴方法。以下给出统一的 Mellin 证明，不要求所有 \(\Re\lambda_i\) 为正。

## 19b.5　排除隐藏的常数项

在 (19b.8) 固定 \(s_T\) 的每个符号区内，按 (19b.4) 回到 \(x\)。有
\[
 \begin{split}
 Q_i&=|q_i|=1+2(G|A_I|P^{-1}\mathbf1)_i,\qquad i\in I,\\
 u_i(\varepsilon-is_T)&=Q_i^{-1}(\varepsilon Q_i-is_i).
 \end{split}
\]
\(Q_i\) 是正系数有理函数。对称消元给 \(P^{-1}\) 的每个非零元同样的表示。由 (19b.6)，每个区域在 (19b.8) 内的贡献变成
\[
 \Gamma(e)\Gamma(p-e)\int_* W_s X^{e-p}Y^{-e}
             \prod_I(\varepsilon Q_i-is_i)^{\lambda_i} .
 \tag{19b.10}
\]
这里 \(X,Y\) 由 (19b.5) 转成切口变量。在 \(0<\varepsilon<1\) 乘 \(\varepsilon^w\,d\log\varepsilon\)。取 \(\Re w\) 充分大，(19b.8) 的起始域保证绝对收敛，因为 \(|u_i(\varepsilon-is_T)|\) 介于 \(\varepsilon\) 和 2 之间。因子的实部与虚部正交，其绝对值与 \(1+\varepsilon Q_i\) 双边可比。共同法扇中提出最低幂后，余下的复函数在闭方体无零点，并有固定对数支。因此仍可按轴作 Taylor 减除。

考虑一条 \(\varepsilon\) 为正阶的轴，置
\[
 \omega=\operatorname{ord}\varepsilon>0,\quad
 B_i=-\operatorname{ord}Q_i\ge0,\quad
 b_i=\min(B_i,\omega),\quad B_i=b_i=0\ (i\in T).
\]
在项目化代表上令 \(\operatorname{ord}X=0\)。若一项可能在泛 \(e,H,\nu\) 下在 \(w=0\) 处有极点，则其 \(e\) 系数要求 \(\operatorname{ord}Y=0\)。这保证所有不同叶端间的 \(-(C_l)_{ij}\) 有界，因为全部端点先取两两分离，\(X,Y\) 是正和。

独立的 \(\nu_a\) 系数还要求，对每条边 \(a=ij\)，
\[
 0=\operatorname{ord}\beta_a
     -\min(0,\omega-B_i)-\min(0,\omega-B_j),
 \qquad
 \operatorname{ord}l_{ij}=b_i+b_j .
 \tag{19b.11}
\]
第一式中，未切边用 \(\beta_a=\alpha_a\)，切边用 \(\beta_a=R_a\)。第二式用 (19b.4)。现在用正电导图的 Dirichlet 能量
\[
 \sum_{ij\in E}\frac{(u_i-u_j)^2}{l_{ij}}
  =\sum_{i<j\in T}[-(C_l)_{ij}](s_i-s_j)^2=O(1),
 \qquad u_i=s_i/Q_i .
 \tag{19b.12}
\]
若有一个 \(B_i>0\)，连通性和边界 \(B=0\) 保证有一条边从 \(B_i>0\) 连到 \(B_j=0\)。该边的电阻按 (19b.11) 趋零，电势差却保持非零，矛盾。因此全部 \(B_i=0\)，全部 \(\beta_a\) 零阶。最后按 (19.8) 的 \(H\) 系数，正主元 \(x_a\) 的阶非负且总和为零。项目化 \(x\) 不动，唯一剩下的轴就是纯 \(\varepsilon\) 轴。

故求 \(w=0\) 的留数时，只须在 (19b.10) 逐项代 \(\varepsilon=0\)。这条纯轴本身给简单极点。更明确地说，在其星形邻域向项目化 \(x\) 空间投影，所得各锥铺满该空间，留数为 \(\varepsilon^0\) 项在这些锥上的亚纯积分。其它 \(\varepsilon\) 正阶轴不贡献，也就没有需要同时取有限部分的相交极点。对 \(\varepsilon\) 为零阶的轴，起始绝对收敛域保证其若与参数无关则常数阶严格为正。在 \(\eta_B^{-\xi}\) 额外的因子中同样只保留常数项 \(\exp(i\pi s_B\xi/2)\)。

由此得到固定 \(B\) 以外叶端侧别时的 (19.5)。证明从未在实边界处预设各内部符号区可积。再将同向对分开成 \(\delta S^*_{ij}\)，先对 \(\delta\) 的两半轴分别加入足够的幂，重复上面的常数项论证，或按第 19.2 节的锥内辅助幂完成延拓。得到 (19.6) 至 (19.9)。为看清同时对 \(\delta\) 积分的情形，可先限制 \(\delta\) 在紧区间上。撤去端点截断时，若轴的 \(\delta\) 阶非零，它带独立的 \(j\) 系数，不能在泛 \(j\) 处贡献 \(w=0\) 留数。若该阶为零，(19b.12) 仍可用。最后才取 \(j=-n\)。

## 19b.6　适用范围和复核

这条证明直接在 (19.2) 上进行，不使用非整数维空间的因果次序。树的任意边动量可由叶动量生成，故全部张量插入由第 19.4 节处理。有圈图则只直接控制标量及叶动量多项式。尤其不能把一个独立圈动量当成叶动量之和。对数值验证，见[有理数复核程序](../src/harmonic_test.py)和[结果](../results/harmonic_test.json)。这些有限图检验用于核对换元、相位和行列式，任意图证明由上文的矩阵和留数论证给出。

这里得到的是相同解析幂处的一组齐次积分的恒等式。即使它适用于有圈的参数核，要用于物理谱，仍须证明相应的硬系数匹配、调节器限制和重合极点处理。上述图条件本身也不要求一张实际 QCD 图恰好产生这一组端点和切口。
