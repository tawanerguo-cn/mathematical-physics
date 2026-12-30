# 分数量子霍尔接触模型的零温残余熵与热激活

**摘要**　在有限排斥强度下，温度趋零时，严格正能态仍可能对部分填充朗道能级的熵有贡献。我们考察随磁通量子数 $L$ 增大而局部趋于平面的闭曲面。在 Read–Rezayi 和 Haffnian 接触模型的致密填充处，平均能量为 $o(L)$ 的任意混态都有 $o(L)$ 的熵。证明对相互重叠的轨道子空间按局部允许的多项式次数计数，无需谱隙假设。对粒子对零点阶数为 $m\ge2$ 的 Laughlin 模型，在实空间圆盘内取样全纯函数，得到每个固定填充 $0<\nu<1/m$ 下的排斥统计熵。以零为下端点的任意次广延能窗和任意降温速率下的正则系综都给出同一极限。对球面费米 Laughlin $V_1$ 模型及球面、大平坦环面上的费米 Moore–Read 模型，若存在零模且填充率有正下界，局部降能估计与稀疏激发构造给出正能态数的双边界。在 $E_*\le E\le e_*L$ 内，$(0,E]$ 中的态数与零模数之比的对数与 $E\log(L/E)$ 同阶。扣除零模熵后，每磁通量子的熵随逆温度指数衰减，上下界对体系尺寸一致。

<a name="sec-1"></a>

## 1. 引言

在有限维的最低朗道能级中，正接触哈密顿量的零能态由波函数在粒子重合时的零点条件决定。固定粒子数 $N$，若有 $d_N>0$ 个线性无关的零能态，降温至零时正则熵便趋于 $\log d_N$。当磁通量子数 $L$ 同时增大时，正能谱的贡献还取决于能级的简并度。即使第一激发能固定，只要该能级的简并度与 $d_N$ 之比随 $L$ 指数增长，它也可能改变每磁通量子的零温熵。

因此，求残余熵需要考察整个能量区间 $[0,E_L]$，其中 $E_L=o(L)$。我们直接估计平均能量为 $o(L)$ 的任意量子态的冯诺依曼熵。对能窗内的等权混态，这个熵就是相应谱投影的秩的对数。若基态能量也是次广延量，同一估计还适用于沿任意序列 $T_L\to0$ 降温的正则系综。这两种用法考察的都是固定粒子数扇区内全系统的熵。

我们先在局部几何和磁场趋于均匀磁场平面的闭曲面上考察 Read–Rezayi 与 Haffnian 相互作用。在碰撞条件允许的致密填充 $\nu_0$ 处，每磁通量子的熵趋于零。其原因是，接触能密度小时，对任意固定大小的 Taylor 轨道窗口，绝大多数中心处的约化态都接近由局部零点条件决定的子空间。对允许的多项式按次数计数可以估计窗口熵，再利用重叠轨道子空间的覆盖不等式控制全局熵。这个论证无需谱隙。大平坦环面上的 Haffnian 模型正好说明，大量正能态趋近零能时，熵密度仍然可以趋零。

低于 $\nu_0$ 时，按次数计数得到的上界允许熵随面积增长。对 $\nu_0=1/m$ 的 Laughlin 模型，单靠零模就能达到硬核极限下已知的排斥统计熵。为了估计有限强度下正能态的额外贡献，我们在大圆盘内对典型位置构型上的波函数取样。每对粒子相遇时强制出现的 $m$ 阶零点中，利用其中 $m-1$ 阶可以降低取样格点的密度，保留的一阶零点使每个格点至多用一次。由此得到的二项式计数给出了精确的熵上界。熵函数的严格凹性还限制了达到上界的态所能有的密度涨落。

知道熵的首项后，还需确定低温下有多少严格正能态在零模之外参与热平衡。对球面费米 Laughlin $V_1$ 模型和球面、最短周期趋于无穷的平坦环面上的费米 Moore–Read 模型，我们用降能映射比较不同粒子数扇区，得到配分函数上界。同时，在相互分离的位置作局部轨道旋转，在原粒子数扇区内构造足够多的正能态。两种估计都保留完整的零模简并因子 $d_N$。该因子在亚临界填充时本身就可能随面积指数增长。这样得到的热修正界也适用于填充率随尺寸趋近致密值的情形。

<a name="sec-2"></a>

## 2. 局部碰撞约束与熵密度上界

三种计数都受到同一局部条件的限制。每磁通能量趋零时，对任意固定阶数以内的局部 Taylor 系数，受罚的碰撞关系在平均意义下的误差都趋零。要估计熵，关键是确定这些关系给系数留下多少个独立方向。我们先给出只依赖填充率和模型参数的上界。

### 2.1 接触哈密顿量与熵界

在[体压缩能定理](../11-Gaps-and-compression/paper.zh-CN.md#sec-4)的几何和单粒子空间假设下，取磁通量子数 $L\to\infty$ 的闭曲面序列 $X$。以磁长为单位，每个固定半径的邻域都趋于带均匀磁场的平面，收敛对中心一致。光滑性条件见[局部全纯核引理](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md)。典型例子有圆球面和最短周期趋于无穷的平坦环面，允许任意平坦酉扭转。记 $d\mu=d{\rm Area}/\pi$，用 $b$ 表示上述单位下的磁场，则 $b\to1$，$L=\int b\,d\mu$，$V=\mu(X)\sim L$。最低朗道能级由全纯截面组成，内积可带随尺寸变化的可测权重 $0<a\le w\le A<\infty$。记单粒子维数为 $D$。由无权全纯投影核的对角极限知 $D/L\to1$，改变内积不改变维数。

接触哈密顿量 $H$ 是若干局部湮灭算符的模方之和沿共同位置的积分。表中 $(s,T)$ 表示对 $s$ 粒子波函数的局部全纯部分按相对变量展开，惩罚总次数 $<T$ 的全部系数，积分测度为 $d\mu$。这里 $T$ 是次数阈值，在热力学公式中才用 $T$ 表示温度。每个受罚系数给出湮灭算符的一行，作用于前 $s$ 个粒子时带有归一化因子 $\sqrt{N!/(N-s)!}$。各行强度有固定正下界。模型的整数参数均固定。表中 $\gamma$ 与 $c$ 分别用于最低次数估计和迹估计。

| 系列 | 统计符号 | 受罚组 $(s,T)$ | 致密填充 $\nu_0$ | $\gamma$ | $c$ |
|---|---|---|---|---|---|
| Read–Rezayi，$k\ge1,M\ge0$ | $(-1)^M$ | $(2,M)$ 和 $(k+1,M\binom{k+1}2+1)$ | $k/(kM+2)$ | $M/2+1$ | $3k/(k+2)$ |
| Haffnian，$R\ge2$ | $(-1)^R$ | $(2,R-2)$ 和 $(3,3R-2)$ | $1/R$ | $R/2+1$ | $2$ |

$k=1$ 对应粒子对零点阶数为 $M+2$ 的 Laughlin 模型，$k=2$ 对应 Moore–Read 系列。下述熵上界允许向哈密顿量添加任意正项，也允许改用[相应的固定体数投影之和](../../supplementary/Contact-interaction-compression/复核/赝势通道与局部全纯行.md)。这是因为固定粒子数下单位强度的接触算符范数有统一上界，投影之和因而控制接触能。对 Read–Rezayi 系列，还可保留全部二体受罚行，而只对[一个指定的成团方向](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md)施加成团惩罚。证明局部态的集中性时将单独处理这种情形。

**定理 2.1。** 设 $\rho$ 为任意归一化的 $N$ 粒子密度矩阵，满足
$$
 N/L\longrightarrow \nu,\qquad
 L^{-1}{\rm Tr}\,\rho H\longrightarrow0 .
$$
必有 $\nu\le\nu_0$，且以自然对数计熵时，
$$
 \boxed{\displaystyle
 \limsup_{L\to\infty}\frac{S(\rho)}{L}
 \le \pi\sqrt{\frac{c}{3}\nu\left(1-\frac{\nu}{\nu_0}\right)} .} \tag{2.1}
$$
特别地，$\nu=\nu_0$ 时有 $S(\rho)=o(L)$。无需假设每个尺寸下给定的粒子数与磁通都容许精确零模，也无需假设 $\rho$ 平移不变。

若 $E_L\ge0$ 且 $E_L/L\to0$，将定理用于能窗 $[0,E_L]$ 内的等权混态，在致密填充处得到
$$
 \log\!\left(1+\operatorname{rank}\mathbf1_{[0,E_L]}(H)\right)=o(L). \tag{2.2}
$$
空能窗自动满足式 (2.2)。更一般地，若一组正交归一向量的平均能量为 $o(L)$，其个数至多为 $\exp(o(L))$。

Taylor 轨道在正交归一化前具有简单的碰撞关系。因此，我们先在原坐标中对齐次多项式计数，再利用三角换基将计数结果转到正交归一轨道上。所考虑的态可以有正能量，还需另证局部态的集中性。在这些步骤中，始终固定窗口维数 $r$，先取 $L\to\infty$。将各窗口的熵合并之后，才令 $r\to\infty$。

### 2.2 轨道窗口内的多项式次数

以 $x$ 为中心，写湮灭场的全纯部分为 $\mathfrak a_x(z)=\sum_{i\ge0}a_i z^i/\sqrt{i!}$。按从低到高的顺序正交化这些轨道泛函，得规范湮灭算符 $d_i$，单粒子前 $r$ 维投影为 $Q_r(x)$。所有固定阶的变换 $d_i=\sum_{j\le i}u_{ij}a_j$ 及逆变换都是一致有界的下三角矩阵，见[体压缩能引理 4.2](../11-Gaps-and-compression/paper.zh-CN.md#sec-4)。记窗口约化态为 $\rho_x$，并记
$$
 n=\sum_{i<r}d_i^*d_i,\qquad J=\sum_{i<r}i\,d_i^*d_i,\qquad
 Y_r=rn-J=d\Gamma\!\left(\sum_{j=1}^r Q_j(x)\right). \tag{2.3}
$$
$d\Gamma$ 表示对各粒子的单粒子算符求和。$n$ 也表示局部粒子数的一个具体取值。

记 $\mathcal V_{n,j}$ 为 $n$ 个变量、总次数为 $j$、具有指定交换对称性且满足全部碰撞条件的齐次多项式空间，$h_n(j)=\dim\mathcal V_{n,j}$。由[分次维数定理](../../supplementary/Quantum-Hall-area-laws/复核/分次数的多项式维数.md)，该空间非零的最低次数满足
$$
 d_n\ge n^2/(2\nu_0)-\gamma n.
$$
取整数 $n_0>2\nu_0(r-1+\gamma)$，故 $d_n>(r-1)n$ 对一切 $n\ge n_0$ 成立。

当 $n<n_0$ 时，将 $\bigoplus_{j=0}^{(r-1)n}\mathcal V_{n,j}$ 映到 $r$ 个轨道上的 $n$ 粒子空间。将多项式写成基底 $z_1^{i_1}\cdots z_n^{i_n}/\sqrt{\prod i_\ell!}$ 下的系数阵列，对每个指标作上述三角变换，只取所有输出指标均 $<r$ 的部分，按交换对称性合成占据数基下的振幅。若输出指标的重数为 $m_i$，将对应的有序系数除以 $\sqrt{\prod m_i!}$。这一因子正好将湮灭算符乘积的矩阵元还原为占据数基下的振幅，整体常数不影响像空间。

记像为 $W_{x,n}$，对 $n\ge n_0$ 置 $W_{x,n}=0$，令 $P_x$ 为投影到 $\bigoplus_n W_{x,n}$ 的算符。所有这些投影都可测，局部可用矩阵 $C$ 的像投影 $\lim_{t\downarrow0}C(C^*C+tI)^{-1}C^*$。三角性说明，总下标不超过 $j$ 的输出只取决于总次数不超过 $j$ 的输入。因此
$$
 {\rm rank}\,\big(\mathbf1_{\{J\le j\}}|_{W_{x,n}}\big)
 \le\sum_{l\le j}h_n(l). \tag{2.4}
$$
特别地，把 $J$ 正交压缩到 $W_{x,n}$，其不超过整数 $j$ 的本征值也至多有右侧这么多个。更精确地，把全部允许的次数按 $h_n(l)$ 次重复并递增排列为 $b_1,b_2,\ldots$，则压缩后的第 $i$ 个本征值至少为 $b_i$。因为 $W_{x,n}$ 中任意 $i$ 维子空间都有非零向量与 $J<b_i$ 的全部坐标正交。这里用的是极小极大原理，未假设 $P_x$ 与 $J$ 对易。

对任意实数 $\xi$ 引入
$$
 G=J+\gamma n-\xi n/\nu_0+\xi^2/(2\nu_0),\qquad G_W=P_xGP_x|_{{\rm ran}\,P_x}.
$$
以上次数下界保证 $G_W\succeq0$。对所有 $\lambda>0$，
$$
 \begin{aligned}
 {\rm Tr}_{W}\exp(-\lambda G_W)
 &\le\sum_{n,j} h_n(j)\exp\!\left[-\lambda
   \left(j+\gamma n-\xi n/\nu_0+\xi^2/(2\nu_0)\right)\right]\\
 &\le \exp\!\left(\frac{\pi^2 c}{6\lambda}\right).
 \end{aligned} \tag{2.5}
$$
最后一步对第一行模型用[仿射特征标迹界](../../supplementary/Quantum-Hall-area-laws/复核/仿射特征标与熵的上界.md)，对第二行用[球面面积律第 2.4 节](../15-Entanglement-area-laws/paper.zh-CN.md#sec-2)中对任意电荷中心的分拆与高斯求和。式 (2.5) 的证明也可全部使用初等的分拆估计，此时第一行改取 $c=k$。

### 2.3 低能量密度下局部态的集中性

记 $\overline f=V^{-1}\int_X f(x)d\mu(x)$。我们证明，在定理 2.1 的假设下，对每个固定 $r$，
$$
 \overline{\varepsilon_x}\longrightarrow0,\qquad
 \varepsilon_x={\rm Tr}\,(I-P_x)\rho_x,\qquad
 \overline{{\rm Tr}\,n^2\rho_x}=O_r(1). \tag{2.6}
$$

先证全通道的情形。对纯态 $\psi$ 记局部能量为 $e_\psi(y)$，$u_\psi(x)=\int_{B(x,5)}e_\psi(y)d\mu(y)$。下述估计对混态逐个纯分量取平均，记相应的平均为 $u_\rho$。由固定半径球的体积界，$\overline{u_\rho}=o(1)$。

**先限制较大窗口中的粒子数。** 取 $K\ge\max(r,1+(r-1)n_0)$，$\Pi_B=\mathbf1_{\{n_{[K]}\le B\}}$，其中 $n_{[K]}$ 是前 $K$ 个模式的总占据。费米子取 $B=K$。玻色子由[体压缩能引理 4.4](../11-Gaps-and-compression/paper.zh-CN.md#sec-4)有
$$
 \langle n_{[K]}^2\rangle_\psi\le C_K(1+u_\psi(x)).
$$
这里只需惩罚固定数目粒子的同点湮灭。对玻色 Haffnian 模型，$R=2$ 时取三个粒子同点，$R\ge4$ 时取两个粒子同点即可。于是两种统计都满足式 (2.6) 中的二阶矩界，且
$\|(I-\Pi_B)\psi\|^2\le C_K(1+u_\psi(x))/B^2$。

**恢复全纯系数的线性关系。** 对 $n\le n_0$，将
$$
 \prod_{a=1}^n\mathfrak a_x(z_a)\,\Pi_B\psi
$$
按总次数截断至 $(r-1)n$，得到以其余粒子的 Hilbert 空间为值域的多项式 $F$。固定因子的次序即可统一费米符号约定。对每组受罚粒子，将相对变量的受罚系数继续按该组的共同中心和旁观粒子坐标展开。从 $F$ 得到的每个这类系数都满足
$$
 \left\|\big(\text{旁观者的 Taylor 湮灭乘积}\big)
        B_{s,\alpha,t}(x)\Pi_B\psi\right\|
 \le C_{r,K,B}\sqrt{u_\psi(x)} . \tag{2.7}
$$

这里 $B_{s,\alpha,t}$ 提取共同中心 $t$ 阶和相对变量 $\alpha$ 阶。按[体压缩能引理 4.3 和式 (4.12)](../11-Gaps-and-compression/paper.zh-CN.md#sec-4)，该行作用在原态上的范数平方由 $C_Ku_\psi(x)$ 控制。它只用前 $K$ 个模式，正好让 $n_{[K]}$ 减去 $s$，故在输入端加 $\Pi_B$ 不增大结果。余下每个旁观算符的范数至多为 $C_K\sqrt B$，得到式 (2.7)。

上述系数构成的阵列可由一个固定的有限矩阵作用于 $F$ 的系数阵列得到。矩阵的核恰为 $\bigoplus_{j\le(r-1)n}\mathcal V_{n,j}$。这是因为换为相对变量、共同中心和旁观粒子坐标的变换是线性的，因而可逐次检验各齐次分量的碰撞条件。由最小非零奇异值，按有限系数阵列的欧氏范数衡量，$F$ 到该核的距离至多为 $C_{r,K,B}\sqrt{u_\psi(x)}$。若矩阵没有受罚行，距离即为零。与任意维数的其余粒子空间作张量积不改变此估计。

**由系数恢复窗口振幅。** 施行定义 $d_i$ 时的有界三角变换。对 $n<n_0$，将每个输出振幅再投影到前 $r$ 个模式的真空，恰好选出 $\Pi_B\psi$ 中窗口粒子数为 $n$ 的分量，余下的向量属于窗口外的 Fock 空间。这里在 Fock 次序中把窗口排在最前，按固定顺序消去其中的粒子。对所有余下向量施行的是同一投影，故这些分量到 $W_{x,n}$ 与窗口外空间的张量积的距离仍至多为 $C_{r,K,B}\sqrt{u_\psi(x)}$。

对 $n=n_0$，核为零，这次不再投真空。把所有 $n_0$ 个窗口湮灭算符的有序乘积作用在 $\Pi_B\psi$ 上，所得范数平方之和就是 $n(n-1)\cdots(n-n_0+1)$ 在该向量上的期望。前述估计控制了这一期望，因而也控制 $n\ge n_0$ 的全部概率。合并以上估计，并用三角不等式去掉 $\Pi_B$，得到
$$
 \varepsilon_x\le C_{r,K,B}\,u_\rho(x)
                 +C_K(1+u_\rho(x))/B^2.
$$
先取曲面极限再让 $B\to\infty$，得式 (2.6)。

**仅保留一个成团方向。** 对 $M\ge2$ 的玻色子，将 $\Pi_B$ 换成[单一成团通道估计](../../supplementary/Contact-interaction-compression/复核/单一成团通道.md)中的局部数算符 $\Lambda_x$ 在区间 $(-\infty,B]$ 上的谱投影。在该投影的像内，前 $K$ 个模式仍至多有 $B$ 个粒子。利用该估计中的行分解与截断界可恢复式 (2.7)。投影外的概率上界改为 $C_K(1+u_\rho)/B$，仍可任意小。对费米子，旁观粒子的湮灭算符本身有界，可直接使用行分解和局部全纯估计，无需截断。$M=0,1$ 或 $k=1$ 的情形由交换对称性或二体条件直接处理。

### 2.4 每个窗口的熵和辅助能量

固定 $r,\xi$ 和 $\lambda>0$。在窗口内，只去掉 $P_x$ 与 $I-P_x$ 两块之间的非对角项。记 $P=P_x,\ Q=I-P$，二元熵为 $h_2$。结合式 (2.5) 对第一块使用 Gibbs 界。对第二块取辅助算符 $n$ 和逆温度一，$r$ 个玻色模式的配分函数为 $(1-e^{-1})^{-r}$，也是费米模式配分函数的上界。由于去掉块间的非对角项不会减小熵，
$$
 \begin{aligned}
 S(\rho_x)\le{}&h_2(\varepsilon_x)+
 \lambda{\rm Tr}\,G P\rho_x P+
 (1-\varepsilon_x)\frac{\pi^2 c}{6\lambda}\\
 &+{\rm Tr}\, nQ\rho_x Q-\varepsilon_x r\log(1-e^{-1}).
 \end{aligned} \tag{2.8}
$$
零权重的项按零计。由 Cauchy–Schwarz 不等式和式 (2.6)，末行的平均值趋零。又有 $|G|\le C_{r,\xi}(1+n)$，而 $P$ 与 $n$ 对易且仅支撑在粒子数 $<n_0$ 的扇区。因此
$$
 \left|{\rm Tr}\,G(\rho_x-P\rho_xP)\right|
 \le C_{r,\xi}\left(\varepsilon_x+{\rm Tr}\,n Q\rho_xQ
                              +2\sqrt{\varepsilon_x}\right).
$$
这里两块间的交叉项用了 $\|GP\|\le C_{r,\xi}$。取平均后，式 (2.6) 及二元熵的凹性给出
$$
 \overline{S(\rho_x)}\le
 \lambda\,\overline{{\rm Tr}\,G\rho_x}+\frac{\pi^2 c}{6\lambda}+o(1),
 \qquad \overline{{\rm Tr}\,G\rho_x}\ge-o(1). \tag{2.9}
$$
第二条来自 $G_W\succeq0$。

取 $\xi=\nu r$，由[加权圆盘投影的平均](../../supplementary/Contact-interaction-compression/复核/加权圆盘投影的平均.md)
$$
 \limsup_{L\to\infty}
 \left\|j^{-1}\int_X Q_j(x)d\mu(x)-I\right\|\le C/\sqrt j. \tag{2.10}
$$
作用在迹为 $N$ 的单粒子密度矩阵上，并用式 (2.3)，在先取 $L\to\infty$ 的意义下，
$$
 \begin{aligned}
 \overline{\langle n\rangle}&=\nu r+O(\sqrt r)+o_r(1),\\
 \overline{\langle Y_r\rangle}&=\nu r(r+1)/2+O(r^{3/2})+o_r(1),\\
 \overline{\langle G\rangle}
 &=\tfrac12\nu(1-\nu/\nu_0)r^2+O(r^{3/2})+o_r(1).
 \end{aligned} \tag{2.11}
$$
这里 $O$ 常数不随 $r$ 增大，$o_r(1)$ 在每个固定 $r$ 下趋零。末行用了 $G=(r+\gamma-\xi/\nu_0)n-Y_r+\xi^2/(2\nu_0)$。由式 (2.9) 的非负性令 $r\to\infty$ 就得到 $\nu\le\nu_0$。

### 2.5 从局部熵回到全局熵

各个窗口相互重叠，相应的单粒子投影也未必对易。为估计全局熵，我们将这些投影的加权积分补成单位算符。取 $\eta=C'/\sqrt r$，其中 $C'$ 大于式 (2.10) 中的常数。先取 $r$ 充分大，再令 $L$ 充分大，则
$$
 0\preceq D_0=I-\int_X Q_r(x)\frac{d\mu(x)}{r(1+\eta)}
 \preceq 2\eta I .
$$
将 $D_0$ 按单位本征向量 $v_j$ 分解，权重为 $\theta_j$。于是这些一维投影和窗口投影的加权和恰为单位阵。

由[重叠窗口的熵不等式](../../supplementary/Quantum-Hall-residual-entropy/复核/重叠轨道窗口的熵不等式.md)，
$$
 S(\rho)\le\frac{V}{r(1+\eta)}\overline{S(\rho_x)}
               +\sum_j\theta_j S(\rho_{v_j}). \tag{2.12}
$$
单个模式的平均占据数为 $a_j$ 时，其熵不超过几何分布的熵 $g(a_j)=(1+a_j)\log(1+a_j)-a_j\log a_j$，$g(0)=0$，这直接由相对熵非负得到。由凹性，第二项至多为 $2\eta D g(N/D)$，除以 $L$ 后为 $O(\eta)$。

在式 (2.9) 中令 $\lambda=t/r$，$t>0$ 固定。结合式 (2.11)、(2.12)，先取系统极限，再令 $r\to\infty$，有
$$
 \limsup \frac{S(\rho)}L\le
 \frac{t}{2}\nu(1-\nu/\nu_0)+\frac{\pi^2c}{6t}.
$$
对 $t$ 取下确界即得定理 2.1。$\square$

### 2.6 致密填充处的 Gibbs 熵

令 $\nu=\nu_0$，另假设最低能量 $E_0=o(L)$。这包括沿有零模的磁通和粒子数序列，特别是标准球面和环面上的相容尺寸。取任意 $T_L>0$ 趋零，$\rho_T=e^{-H/T_L}/Z$，$F=-T_L\log Z$。则
$$
 \boxed{\displaystyle
 \frac{S(\rho_T)}{L}\to0,\qquad
 \frac{E_0-F}{T_LL}\to0,\qquad
 \frac{{\rm Tr}\,H\rho_T-E_0}{T_LL}\to0.} \tag{2.13}
$$

由于 $N$ 粒子扇区的维数不超过 $\binom{D+N-1}{N}$，有 $S(\rho_T)=O(L)$。又有
$$
 0\le {\rm Tr}\,H\rho_T-E_0\le T_L S(\rho_T),\quad
 0\le E_0-F\le T_L S(\rho_T)
$$
其中用到了 $F\le E_0$ 和能量下界。于是 Gibbs 态的能量密度趋零。由定理 2.1 得到第一条极限，再代回上述不等式即得另两条。若先取尺寸上极限再取零温极限，式 (2.13) 的三项也都趋零，否则可取对角序列导出矛盾。

无隙的 Haffnian 母哈密顿量及其[多体变形](../../supplementary/Haffnian-low-energy-spectrum/README.md)说明，熵密度的极限与趋近该极限的速率需要分别估计。取均匀磁场下最短周期趋于无穷的平坦环面，令 $L=RN$，不加额外权重，受罚行的耦合矩阵固定且正定。将[严格正能态计数下界](../../supplementary/Haffnian-thermodynamics/README.md)与式 (2.2)、(2.13) 结合，在 $C/N\le T\to0$ 时得到
$$
 c_1T\le S(\rho_T)/N=o(1),\qquad
 c_2T^2\le -F/N=o(T).
$$
固定总能量上限 $E>0$ 时，严格正能态数的对数至少为 $c\sqrt{NE}$，包括零模在内的总态数的对数仍为 $o(N)$。这些估计尚不能确定温度的精确幂次。

<a name="sec-3"></a>

## 3. 有限强度下的 Laughlin 熵曲线

轨道窗口给出的上界在致密填充处为零。低于致密填充时，该上界随填充率缺额的平方根变化，与已知的零模熵之间仍有差距。对 Laughlin 模型，可以利用粒子对的零点条件直接限制波函数在圆盘上的独立取值数。这一限制比总次数估计更精确，恰好能将熵上界降到零模熵。

### 3.1 零模计数、微正则系综与正则系综的熵密度

沿用[上文的几何与单粒子内积](#sec-2)，包括任意平坦酉扭转和可测权重的上下界。在 Read–Rezayi 系列中取 $k=1$、$M=m-2$，其中 $m\ge2$ 为整数，偶数对应玻色统计，奇数对应费米统计。$H$ 在每个共同位置惩罚相对次数 $<m$ 的全部二体通道，强度有统一正下界。还可取相应的正交投影之和，或取与这两种形式之一有相同零空间、且由该形式的两个正常数倍从上下控制的哈密顿量。比较常数与粒子数和体系尺寸无关。

在 $0\le v\le1/m$ 定义
$$
 \begin{aligned}
 d(v)&=1-(m-1)v,\qquad l(v)=1-mv,\\
 s_m(v)&=d(v)\log d(v)-v\log v-l(v)\log l(v).
 \end{aligned} \tag{3.1}
$$
取自然对数，约定 $0\log0=0$。

**定理 3.1。** 设 $N/L\to\nu\in[0,1/m]$。对任意 $N$ 粒子混态 $\rho$，
$$
 \boxed{\displaystyle
 {\rm Tr}\,\rho H=o(L)
 \quad\Longrightarrow\quad
 \limsup_{L\to\infty}S(\rho)/L\le s_m(\nu).} \tag{3.2}
$$
若 $0<\nu<1/m$，任给 $E_L\ge0$、$E_L/L\to0$ 和 $T_L>0$、$T_L\to0$，都有
$$
 \boxed{\begin{aligned}
 \lim L^{-1}\log\dim\ker H
 &=\lim L^{-1}\log {\rm rank}\,\mathbf1_{[0,E_L]}(H)\\
 &=\lim S(\rho_{T_L})/L
 =\lim\frac{-F(T_L)}{T_LL}=s_m(\nu).
 \end{aligned}} \tag{3.3}
$$
这里 $\rho_T$ 是正则 Gibbs 态，$F(T)=-T\log{\rm Tr}\,e^{-H/T}$，所有迹均在固定粒子数 $N$ 的扇区内取。另有 $\operatorname{Tr}\rho_{T_L}H=o(T_L L)$。若序列中每个尺寸均存在零模，式 (3.3) 在两个端点也成立。对正则系综的各量，若先取体系尺寸的上、下极限，再令温度趋零，结果相同。

Tevosyan 与 MacDonald 已在[原文第 III 节](https://arxiv.org/pdf/cond-mat/9701178#page=3)中通过无限硬核极限得到这种排斥统计熵。在有限强度下，零模仍给出熵的下界，式 (3.2) 则把所有正能态的贡献纳入上界。

### 3.2 全纯零模给出的下界

设曲面亏格为 $g$，磁线丛为 $\mathcal L$。由局部曲率趋零和 Gauss–Bonnet 公式，$g=o(L)$。取任意次数 $N+g-1$ 的全纯线丛 $\mathcal A$。由 Riemann–Roch，它有至少 $N$ 个独立截面，取其非零 Slater 行列式 $D_{\mathcal A}$。令 $\mathcal B=\mathcal L\otimes\mathcal A^{-m}$，则
$$
 d_B=\dim H^0(X,\mathcal B)
 \ge L-m(N+g-1)+1-g=(1-m\nu)L+o(L).
$$
在区间内部，上述下界趋于无穷。取 $\mathcal B$ 上任意 $N$ 粒子对称截面，乘上 $D_{\mathcal A}^m$。所得截面属于所需的磁线丛，具有指定的交换对称性，并在每条粒子对角线上至少有 $m$ 阶零点。乘法是单射，因为可以在行列式非零的开集上相除，再作解析延拓。因此
$$
 \dim\ker H\ge\binom{d_B+N-1}{N},\qquad
 \liminf L^{-1}\log\dim\ker H\ge s_m(\nu). \tag{3.4}
$$
末步用 Stirling 公式。这里既不用固定曲面形状，也不用选定拓扑扇区。

一旦证明式 (3.2)，将它用于 $[0,E_L]$ 内的等权混态，再结合式 (3.4)，即可得到区间内部的微正则结论。令 $Z={\rm Tr}\,e^{-H/T}$，单粒子维数为 $D\sim L$。由于全空间维数至多为 $\binom{D+N-1}{N}$，有
$$
 \log\dim\ker H\le\log Z
 =S(\rho_T)-\operatorname{Tr}(\rho_T H)/T
 \le S(\rho_T)\le O(L).
$$
故 $\operatorname{Tr}(\rho_{T_L}H)=o(L)$。由式 (3.2)、(3.4)，$\log Z$ 和 $S(\rho_{T_L})$ 均为 $L s_m(\nu)+o(L)$，两者之差给出能量估计。对两个端点，轨道窗口估计已蕴含式 (3.2)。以下先对 $0<\nu<1/m$ 证明更精细的局部估计，再将它推广到端点，以刻画达到熵上界的态的密度分布。

### 3.3 实空间圆盘中的典型位置构型

为证明式 (3.2)，先取达到 $S(\rho)/L$ 上极限的子列。现在改在实空间限制量子态，$r$ 表示平面单位下的坐标圆盘面积，$R$ 表示半径。依测度 $d\mu$ 均匀选择中心，再在该点均匀选择切向。在相应的全纯坐标图中取坐标半径 $R\ge2$ 的圆盘 $D_R$，令 $r=R^2$。用 $x$ 合指中心和方向，横线表示对二者取平均。记圆盘约化态为 $\rho_x$，局部粒子数为 $n$ 的块为 $\rho_{x,n}$，其迹就是测得该粒子数的概率。由[实空间圆盘覆盖估计](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md)，
$$
 \frac{S(\rho)}L\le
 \frac{V}{L(r-o_R(1))}\overline{S(\rho_x)} . \tag{3.5}
$$
这里 $o_R(1)$ 在每个固定的 $R$ 下随 $L\to\infty$ 而消失。先在每个固定盘上取系统极限，随后才让 $R$ 增大。

按[随机中心与典型位置](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md)，再取一次子列，可使局部位置测量趋于某个平稳点过程。设 $q=n/r$。在此子列上，
$$
 \lim_{L\to\infty}\overline{\langle q\rangle}=\nu,\qquad
 \limsup_{L\to\infty}\overline{\langle q^2\rangle}\le C_2 . \tag{3.6}
$$
第二个界对所有 $R\ge2$ 一致。极限点过程未必遍历，因而不同大圆盘的密度可以不同。取样只要求每个圆盘经尺度变换后，盘内位置在该盘自身密度 $q$ 下近似均匀。

以下 $Z$ 表示盘内测得的粒子位置构型。取 $\eta_R\downarrow0$ 足够慢，采用[分批取样命题式 (2)](../../supplementary/Quantum-Hall-residual-entropy/复核/典型构型的分批取样.md)中的典型集 $G_{R,n}$，记 $T_n$ 为乘以该集合指示函数的算符。概率 $\mathbb P_L$ 同时包含圆盘的随机选取和位置测量。则
$$
 \lim_{R\to\infty}\limsup_{L\to\infty}
 \mathbb P_L\{Z\notin G_{R,n}\}=0 . \tag{3.7}
$$
具体地，在极限点过程中，选取 $\eta_R$ 使单位盘上 $r^{-1}\sum_i\delta_{z_i/R}$ 与 $q$ 倍均匀概率测度的有界 Lipschitz 距离达到 $\eta_R^3$ 的概率趋零。由二阶阶乘矩密度界，$\sum_{i\ne j}\log_+(2\eta_R R/|z_i-z_j|)\ge\eta_R r^2$ 的概率为 $O(\eta_R)$。通过弱收敛，可将定义典型集的两个严格不等式传回有限曲面，见[点过程论证](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md)。

### 3.4 典型集上的有限维逼近

在圆盘上，单个粒子坐标的次数没有严格上限。我们改为估计在典型集上逼近波函数所需的线性泛函数目。固定 $C>1$，只处理 $n\le Cr$，并固定 $0<\epsilon,\delta<1$。[分批取样命题](../../supplementary/Quantum-Hall-residual-entropy/复核/典型构型的分批取样.md)将坐标分批移到方格上，每一批都利用其他批次的粒子提供的零点。以下用 $M$ 表示可用格点的数目，满足
$$
 M=\max\{\epsilon,1-(m-1)n/r+\epsilon\}\,r+O_C(\sqrt r+1).
$$
对每个 $n$，格点的位置都预先给定，与测量结果无关。在 $n+1$ 份平移方格上，分别选取互异格点来固定 $n-h$ 个坐标，再对余下的 $h\le\min(n,\lfloor\delta r\rfloor)$ 个变量取 Taylor 系数。每对粒子间保留的一阶零点要求所用格点互异，交换对称性使我们只需计数无序子集。由分拆估计，总次数不超过 $\lfloor\delta r^2\rfloor$ 的 Taylor 系数至多给出 $\exp(C_1\sqrt\delta\,r)$ 种选择。因此，按取样命题，可取 $d_{r,n}$ 为 $(n+1)\exp(C_1\sqrt\delta\,r)\sum_{h=0}^{\min(n,\lfloor\delta r\rfloor)}\binom{M}{n-h}$ 的整数部分。对 $n>Cr$ 置 $d_{r,n}=0$。

**两个半径的作用。** 在以下估计中，用 $J$ 表示从 $D_{2R}^n$ 限制到 $D_R^n$ 的压缩映射，$P$ 表示投到大盘内每对粒子相遇时至少有 $m$ 阶零点的全纯子空间的正交投影。由[实空间圆盘上的近零支撑估计](../../supplementary/Quantum-Hall-residual-entropy/复核/实空间圆盘上的近零支撑.md)，存在大盘上的正算符 $\sigma_{x,n}$ 满足
$$
 \begin{gathered}
 0\preceq J\sigma_{x,n}J^*\preceq\rho_{x,n},\qquad
 {\rm Tr}\,\sigma_{x,n}\le\binom{n+\lceil r^2\rceil}{n},\\
 \limsup_L\sum_{n\ge0}\overline{{\rm Tr}\,(\rho_{x,n}-J\sigma_{x,n}J^*)}
                    \le C_3/r,\qquad
 \overline{{\rm Tr}\,(I-P)\sigma_{x,n}}\longrightarrow0
                       \quad(R,n\text{ 固定}).
 \end{gathered} \tag{3.8}
$$
构造时仅收缩小盘外的旁观粒子，并将其中落在三倍半径以内的粒子数限制为至多 $\lceil r^2\rceil$。大盘上的迹可以远大于一，但对 $n\le Cr$ 有上界 $\exp(O_C(r\log r))$。留出径向余量是为了让未取样的变量也能使用全纯函数增长界。

**典型集上的低秩逼近。** 在 $P$ 的像中，令 $U$ 为到取样泛函的 Riesz 代表元所张成空间的正交投影。令 $Q$ 为到 $T_n J U$ 的像的正交投影，秩至多为 $d_{r,n}$。$Q$ 定义在整个小盘的 $n$ 粒子空间上，其像中的函数无需全纯。所有取样泛函在 $P-U$ 的像上均为零。固定充分大的 $R$，再取 $L$ 充分大时，全纯坐标图内积密度与 $e^{-|z|^2}d^2z/\pi$ 之比有与 $R$ 无关的正上下界，见[局部全纯核引理](../../supplementary/Three-body-gaps/复核/局部几何与全纯投影核.md)。由取样命题的一致衰减估计可得
$$
 \|T_n J(P-U)\|^2\le e^{-c_0r^2}. \tag{3.9}
$$
这里已减小 $c_0$ 以吸收体积和权重因子。由于 $Q\preceq T_n$，
$$
 \|(I-Q)J f\|^2
 \le \|(I-T_n)J f\|^2+
      2 e^{-c_0r^2}\|f\|^2+2\|(I-P)f\|^2. \tag{3.10}
$$
只需把典型集内外分开，内部再写 $I=U+(P-U)+(I-P)$，第一项在 $I-Q$ 下消失。

令 $p_{x,n}$ 为 $\rho_{x,n}$ 最大的 $d_{r,n}$ 个本征值之和，维数为零时取零。定义
$$
 u_x=1-\sum_n p_{x,n}.
$$
由 Ky Fan 变分原理，$p_{x,n}\ge {\rm Tr}\,Q\rho_{x,n}$。这样处理后，熵估计无需假设 $Q$ 与局部辅助能量算符对易。

把式 (3.10) 对 $\sigma_{x,n}$ 求迹，连同式 (3.8) 使用。典型集外部分即使放大到 $\rho_{x,n}$，总量仍由式 (3.7) 控制。式 (3.9) 的指数界足以吸收大盘迹和 $O_C(r)$ 个粒子数块。局部不满足零点条件的部分对每个固定 $r$ 由式 (3.8) 消失。最后，$n>Cr$ 的概率由式 (3.6) 控制。因此
$$
 \limsup_{R\to\infty} U_R\le C_2/C^2,\qquad
 U_R=\limsup_{L\to\infty}\overline{u_x}. \tag{3.11}
$$
这里不需要对 $C,\epsilon,\delta$ 一致的取样误差。固定这三者后才取上述极限。

### 3.5 局部密度与熵的严格凹性

由[混态圆盘覆盖式 (11)](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md)，
$$
 \limsup_L S(\rho)/L\le
 \limsup_L\frac1r\overline{\sum_n p_{x,n}\log(d_{r,n}\vee1)}
 +C_4\left(\frac{\log(1+r)}r+\sqrt{U_R}\right). \tag{3.12}
$$
式 (3.12) 的第一项误差控制粒子数分布的熵。被舍去的权重 $u_x$ 仍可能分布在无穷多个盘内轨道上。将全纯单项式正交归一化后，对编号为 $j$ 的轨道赋予代价 $1+j/r$，所得辅助能量的均值为 $O(r)$。对被舍去的本征向量使用该算符的 Gibbs 界，即得与 $\sqrt{U_R}$ 成正比的误差项。

函数 $s_m$ 严格凹。在区间内部
$$
 s_m''(v)=-\frac{1}{v(1-mv)(1-(m-1)v)}.
$$
记 $\ell_\nu(q)=s_m(\nu)+s_m'(\nu)(q-\nu)$ 为支撑直线。存在固定 $\kappa>0$ 使 $s_m(v)\le\ell_\nu(v)-\kappa(v-\nu)^2$ 在整个闭区间成立。对 $d_{r,n}\ge1$ 有
$$
 r^{-1}\log d_{r,n}\le
    \ell_\nu(q)-\kappa(q-\nu)^2+\omega_C(\epsilon,\delta)+o(1), \tag{3.13}
$$
其中 $\omega_C(\epsilon,\delta)\to0$ 当 $\epsilon,\delta\to0$，而 $o(1)$ 是对固定参数令 $R\to\infty$。

验证式 (3.13) 时，将 $d_{r,n}$ 中的二项式之和用最大项乘以项数控制。对于非零的二项式系数，记 $b'=M/r,\ v'=(n-h)/r$。此时 $0\le v'\le b'$，并且
$$
 \frac1r\log\binom{M}{n-h}
 \le b'\log b'-v'\log v'-(b'-v')\log(b'-v').
$$
这可由二项分布中每项概率不超过一直接得到。其余因子只增加 $C_1\sqrt\delta+O_C(\log r/r)$。沿任何 $\epsilon,\delta\to0,\ R\to\infty$ 的序列取收敛子列，$q\to v$，必有 $v'=v+o(1)$，$b'\to\max(0,1-(m-1)v)$。由 $v'\le b'$ 知 $v\le1/m$，右侧趋于 $s_m(v)$。连续性和紧性便给出式 (3.13)。这一比较仅对组合数取极限，取样引理始终在固定参数下使用。

令 $f(q)=\min(1,(q-\nu)^2)$。把式 (3.13) 的右侧放宽为含 $-\kappa f(q)$ 的式子，对 $p_{x,n}$ 求和。要将权重从 $p_{x,n}$ 补成 $\operatorname{Tr}\rho_{x,n}$，平均误差至多为 $C_\nu(U_R+\sqrt{C_2 U_R})$（在取 $L$ 上极限后），因为两权重差非负，总差为 $u_x$，而式 (3.6) 控制 $q$ 的二阶矩。由式 (3.12)，按以下顺序取极限

1. 固定 $C,\epsilon,\delta,R$，沿选定的子列让 $L\to\infty$。
2. 让 $R\to\infty$，用式 (3.11) 和[随机中心式 (2)](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md)的 $q\to Q_\infty$。这里 $Q_\infty$ 是极限平稳点过程中大盘的随机密度，均值为 $\nu$。
3. 让 $\epsilon,\delta$ 趋零，再令 $C\to\infty$。

得到
$$
 \limsup_L S(\rho)/L\le s_m(\nu)-\kappa\,\mathbb E f(Q_\infty).
 \tag{3.14}
$$
这就证明了区间内部的式 (3.2)。结合零模下界和轨道窗口给出的端点估计，定理 3.1 得证。$\square$

**端点的加强。** 若 $\nu=0$ 或 $1/m$，在式 (3.13) 中把切点从 $\nu$ 换成任意内点 $v_0$。由二阶导数的公式，$\kappa$ 可统一选取。先对固定 $v_0$ 取完上述各个极限，得到
$$
 \limsup_L S(\rho)/L
 \le s_m(v_0)+s_m'(v_0)(\nu-v_0)
 -\kappa\,\mathbb E\min(1,(Q_\infty-v_0)^2).
$$
由于 $s_m'$ 在两端至多对数发散，令 $v_0\to\nu$，仍有式 (3.14)。特别地，两端的全部低能态都满足 $Q_\infty=\nu$ 几乎处处。

### 3.6 熵达到上界时的大尺度密度均匀性

**推论。** 设 $0\le\nu\le1/m$，在式 (3.2) 的条件下再假设 $S(\rho)/L\to s_m(\nu)$。例如可取式 (3.3) 中的微正则等权态或低温 Gibbs 态。测量所有粒子的实空间位置，记所得计数测度为 $\mathcal N$。对任意 $\alpha_L\downarrow0$，
$$
 \mathbb E\sup_{\|g\|_\infty\le1,\ {\rm Lip}(g)\le\alpha_L}
 \frac1V\left|\int_X g\,d(\mathcal N-\nu\mu)\right|
 \longrightarrow0 . \tag{3.15}
$$
上确界在取期望之前。允许在看到位置构型后挑选变化缓慢的测试函数。

**证明。** 对任意子列，取[位置过程证明](../../supplementary/Quantum-Hall-residual-entropy/复核/随机中心与典型位置.md)中的收敛子列。由式 (3.14)，$Q_\infty=\nu$ 几乎处处。固定 $R$，记每个中心图中 $D_R$ 内的粒子数为 $n_x$。以 $\chi_x(y)$ 表示这个区域的指示函数。由[覆盖估计](../../supplementary/Quantum-Hall-residual-entropy/复核/混态的实空间圆盘覆盖.md)，
$$
 \int_X\chi_x(y)d\mu(x)=r+o_R(1)
$$
对 $y$ 一致，且 $\chi_x(y)=1$ 时 $d(x,y)\le2R$。因此把
$\int g\,d\mathcal N$ 换成 $\int g(x)n_x/r\,d\mu(x)$，代价至多 $N(O(R\alpha_L)+o_R(1))$。式 (3.15) 左侧的上极限由极限点过程中 $\mathbb E|q-\nu|$ 控制，该值随 $R\to\infty$ 趋零。每条子列都可如此处理，故对完整序列成立。$\square$

在球面及平坦环面上，还可以考察任意增长的半径 $t_L\to\infty$。均匀选取独立于测量结果的中心 $x$，则
$$
 \mathbb E\left|\frac{\mathcal N(B(x,t_L))}{\mu(B(x,t_L))}-\nu\right|\to0.
$$
事实上，取半径 $t=t_L$ 的球平均算符 $A_t$。球体积与中心无关，核对称。上式左侧等于对每个构型先将式 (3.15) 中的 $g$ 限制为 $A_t h$，$|h|\le1$，再取上确界和期望。两圆心距离 $u\le t$ 时，对称差体积不超过两倍的半径 $t$ 到 $t+u$ 的球壳体积。非负曲率下该体积与球体积之比至多为 $(1+u/t)^2-1$，故 $\|A_t h\|_\infty\le1,\ {\rm Lip}(A_t h)\le 6/t$。用式 (3.15) 即得结论。这里是对随机中心的平均，未断言每个给定位置都无局部缺陷。

<a name="sec-4"></a>

## 4. 正能态计数与低温激活界

Laughlin 模型的几种熵密度极限相等，仍允许低能态数比零模数大很多倍。固定粒子数 $N$，将 $[0,E]$ 内的态数写成零模数与 $(0,E]$ 内正能态数之和。要分辨热修正，我们估计后者与前者的比值。这个归一化既适用于致密填充，也适用于更低的填充。在后一种情形下，只估计总态数的下界，单靠零模就可能达到这个下界。

对两种费米相互作用，可以从上下两侧控制该比值。上界要求在谱隙之外进一步控制低能级的简并度。下界则需要构造足够多的激发。即使有限个激发的能量有统一上界，它们对单位面积熵的贡献也随尺寸增大而消失。为此，我们在独立选取的多个位置构造激发，使位置数随能量上限增长。

### 4.1 有零模扇区内的一致估计

现在考虑均匀磁场下最低朗道能级中自旋完全极化的电子。取 $L\to\infty$ 的圆球面，或取最短周期趋于无穷的平坦环面，环面上允许任意平坦酉扭转。这里 Laughlin 模型的指数为 $m=3$，Moore–Read 相互作用对应前述接触模型中的 $k=2,M=1$。两种相互作用各自适用的几何如下表所示。

| 模型 | 相互作用 | 有零模的条件（充分大尺寸） |
|---|---|---|
| 球面 Laughlin $V_1$ | 每对电子相对角动量为一的投影，系数为一 | $L\ge3(N-1)$ |
| 球面 Moore–Read | 相对次数为三的三体接触相互作用（最低反对称次数），或相应投影之和 | $L>2N-3$，或取等号且 $N$ 为偶数 |
| 环面 Moore–Read | 同一[三体模型](../11-Gaps-and-compression/paper.zh-CN.md#sec-2)，归一化使平面上最紧凑的三电子态能量为一 | $L\ge2N$ |

也允许对上述算符作变形，只要变形后的二次型介于原二次型的两个固定正常数倍之间，结论中的常数作相应改变。给定 $\nu_->0$，考虑表中所有满足 $N/L\ge\nu_-$ 且存在零模的扇区，无需对填充率与致密值之差作下界假设。固定磁通，以 $H_n$ 表示限制在 $n$ 电子扇区的哈密顿量。以下 $d_n$ 表示简并度，不再表示局部多项式的最低次数。令
$$
 d_N=\dim\ker H_N,\qquad D_N^+(E)=\operatorname{rank}\mathbf1_{(0,E]}(H_N).
$$
这样，$D_N^+$ 按重数计入严格正的本征值。取 $k_B=1$、$\beta=1/T$，记正则配分函数为 $Z_N(\beta)$，Gibbs 熵为 $S_N$，内能为 $U_N$，自由能为 $F_N$。以下估计中 $c,C$ 表示可依赖于相互作用和 $\nu_-$ 的正常数。

**定理 4.1。** 存在与 $N,L$、扭角及环面形状无关的正常数，使得对所有充分大的尺寸，
$$
 \boxed{\displaystyle
 c E\log(L/E)
 \le \log\frac{D_N^+(E)}{d_N}
 \le C E\log(L/E),\qquad E_*\le E\le e_* L.} \tag{4.1}
$$
其中 $E_*$ 为充分大的固定常数，$e_*$ 为充分小的固定常数。第一激发能以下的正能态数为零，故式 (4.1) 中的能量下限不能任意减小。

进一步，对于全部 $\beta\ge\beta_*$，有
$$
 \boxed{\displaystyle
 a e^{-A\beta}\ \le\
 \frac1L\log\frac{Z_N(\beta)}{d_N},\
 \frac{S_N-\log d_N}{L},\
 \frac{U_N}{L}
 \ \le\ B e^{-b\beta}.} \tag{4.2}
$$
中间三项各自满足两边的不等式。第一项也等于 $(-F_N-T\log d_N)/(TL)$。逆温度 $\beta$ 可以超过体系尺寸，无需先取热力学极限。定理给出了激活型衰减，但未确定单一的激活能，也未给出比热的渐近式。

**例。** 对 $L=2N$ 的平坦环面上的 Moore–Read 模型，$N$ 为偶数时 $d_N=6$，$N$ 为奇数时 $d_N=2$。固定充分大的总能量上限 $E$，严格正能态数随尺寸按多项式增长，幂次的上下界都与 $E$ 成正比。若 $E=\sqrt L$，其数目的对数与 $\sqrt L\log L$ 同阶。若正填充率固定且严格低于 $1/2$，则 $d_N$ 本身已随面积指数增长。式 (4.1) 在这两种情形下都能单独刻画激发的贡献。

### 4.2 降能估计与配分函数上界

对 Moore–Read 模型先取接触相互作用，对 $V_1$ 先取系数为一的二体投影。[配分函数估计](../../supplementary/Quantum-Hall-activation/复核/跨越致密点附近的配分函数上界.md)用到移除电子的完全正映射 $\mathcal J$。记 $H=\bigoplus_n H_n$，则
$$
 \mathcal J^*(I)=H,\qquad
 \mathcal J^*(H)\preceq H^2-\lambda H,\qquad
 \mathcal J(I)\preceq C_0 L I. \tag{4.3}
$$
每次跳跃至多移除固定数目 $K$ 个电子。对正能本征态，第一式给出跳跃的总权重。将权重归一化后，第二式保证平均能量至少下降 $\lambda$。第三式控制所有跳跃流入任一给定方向的总权重。

对球面 $V_1$ 模型，这些性质来自 [OpenAI 的降能定理](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Uniform-Stability-of-the-Spherical-Laughlin-Gap-October-5-2026/build/sections/07-energy.tex#L295-L350)。对三体接触相互作用，采用[三体压缩能估计中的降能构造](../11-Gaps-and-compression/paper.zh-CN.md#sec-3)。该构造依赖[曲面正隙证明中两次远隔接触的项](../11-Gaps-and-compression/paper.zh-CN.md#sec-2)，这一项由 [Seidel 和 Tang 的平面有限证书](https://doi.org/10.5281/zenodo.25621111)在曲面上的应用得到。

因每次跳跃都保留粒子数不超过 $N$ 的子空间，可限制在 $n\le N$ 的扇区上。在能量和粒子数的共同本征基中，令 $a_{ij}=\langle i|\mathcal J(|j\rangle\langle j|)|i\rangle$，并取归一化权重 $p_j\propto e^{-\beta E_j-\alpha(N-n_j)}$，其中 $\alpha\ge0$。记 $h=\sum_jp_j E_j$。当 $h>0$ 时，权重 $p_j a_{ij}/h$ 的和为一。按该权重取平均，$E_j-E_i$ 的均值至少为 $\lambda$，并且每次跳跃都有 $n_j-n_i\le K$。对 $p_i/p_j$ 用 Jensen 不等式，得到 $C_0L\ge\sum_{ij}p_i a_{ij}\ge h e^{\lambda\beta-K\alpha}$。$h=0$ 时同一界显然成立。

固定 $\alpha$ 后，$h$ 等于加权配分函数的对数对 $\beta$ 的导数取负。将其从 $\beta$ 积分到无穷，上端点只余零模。下端点只保留 $N$ 电子项，便得到
$$
 \log\frac{Z_N(\beta)}{d_N}
 \le\log\!\left(\sum_{j=0}^N\frac{d_{N-j}}{d_N}e^{-\alpha j}\right)
     +\frac{C_0 L}{\lambda}e^{-\lambda\beta+K\alpha}.
$$
在致密填充附近，固定磁通只移除一个电子，零模数就可能增大到原来的 $L$ 的某个幂次倍数，因而第一项不可忽略。由精确计数知 $d_{N-j}/d_N\le((4L)^j/j!)^\kappa$，两体和三体模型分别取 $\kappa=3,4$。令 $x=4Le^{-\alpha/\kappa}$，则加权和至多为 $\sum_{j\ge0}(x^j/j!)^\kappa\le e^{\kappa x}$。末步只需在 $\kappa$ 个指数级数的乘积中保留各因子次数相同的项。取 $\alpha=\kappa\lambda\beta/(1+\kappa K)$，使两项的指数衰减速率相等，得到
$$
 \log(Z_N/d_N)\le C_1 L e^{-b_0\beta}. \tag{4.4}
$$
取 $\beta=b_0^{-1}\log(L/E)$，再用 $D_N^+(E)e^{-\beta E}\le Z_N$，即得式 (4.1) 中的上界。[固定磁通下的零模计数比较](../../supplementary/Quantum-Hall-activation/复核/跨越致密点附近的配分函数上界.md)包括表中各扇区的端点简并度。

### 4.3 固定粒子数下稀疏激发给出的下界

为了得到下界，需要在投掉整个零空间后仍能区分所构造的各个态。对接触相互作用，我们使用[局部激发命题](../../supplementary/Quantum-Hall-activation/复核/保持人数的局部激发.md)。从零空间上的等权混态出发，取 $M\ge c_0' L$ 个彼此分离的中心，以下 $M$ 表示这些中心的总数。每选定 $j$ 个中心，就在最低朗道能级内作一次保持粒子数的酉变换，具有以下性质。

- 能量期望至多为 $C_2j$，密度矩阵的最大本征值仍为 $1/d_N$。
- 每个选中位置的检出概率都有固定正下界。所有位置上的检测效应算符之和受哈密顿量的常数倍控制，因而对任何精确零能态都不会误报。

将每个试探态投到严格正能窗 $(0,C_3j]$。投影前高能尾部的概率至多为 $C_2/C_3$，故截去这部分对每个检测效应期望值的影响至多为 $2\sqrt{C_2/C_3}$。取充分大的 $C_3$ 即可保留固定的正检出概率。每个检测效应都湮灭零空间，因而投掉零模完全不改变未归一化的检出概率。投影成功的概率于是有正下界 $\xi_0>0$，归一化后所得态的最大本征值至多为 $1/(\xi_0d_N)$，熵至少为 $\log d_N+\log\xi_0$。

选取 $j$ 个互不相交的组，每组含 $\lfloor M/j\rfloor$ 个位置。各组独立、均匀地选一个中心，对应的归一化投影态再按这些选择取平均。已知某位置被选中时，该处的条件检出概率至少为 $\xi_0$。在平均态中，由能量界知各位置检出概率 $q_i$ 之和至多为 $j$ 的常数倍。因此，在位置 $i$ 作二元测量，即可将相应条件态相对于平均态的相对熵从下方估计为 $\xi_0\log(1/q_i)-\log 2$。

由于各组的选择彼此独立，强次可加性保证所有组的标签与量子态之间的互信息至少为各组互信息之和。对上述二元估计求平均并利用对数的凹性，当 $j/M$ 充分小时可得至少 $c j\log(M/j)$ 的熵增。这里无需同时测量所有位置。减小常数以吸收 $\log\xi_0$，可知能窗维数至少为 $d_N\exp(c'j\log(M/j))$。取 $j=\lfloor E/C_3\rfloor$ 即得式 (4.1) 的下界。完整的投影与熵估计见[位置读出论证](../../supplementary/Quantum-Hall-activation/复核/稀疏激发的位置与正谱计数.md)。

**投影与接触相互作用的换算。** 在球面上以中心 $y$ 为北极，前两个轨道的外积是自旋 $L-1$ 的最高权向量，其旋转轨道张成这一多重态。将相应的二体秩一投影按 $d\mu$ 积分，由 Schur 引理和迹的计算，所得算符恰为 $V_1$ 投影的 $L/(2L-1)$ 倍。提升到 $N$ 粒子空间后就得到局部检测行模方的积分，故前述论证适用。对球面与环面的三体问题，以下一式中的 $T$ 表示三粒子接触映射。[曲面正隙定理](../11-Gaps-and-compression/paper.zh-CN.md#sec-2)在三粒子扇区同时给出
$$
 c_* P_{(\ker T)^\perp}\preceq T^*T
                   \preceq(1+o(1))P_{(\ker T)^\perp},
 \qquad c_*=0.021973974496 .
$$
对所有无序三元组求和，两种算符仍有相同的核。由极小极大原理逐个比较本征值，就可在两种归一化之间传递式 (4.1)、(4.4) 的估计。对二次型介于原算符两个固定正常数倍之间的变形，论证相同。

### 4.4 由态数得到对尺寸一致的低温界

从态数下界推出激活型下界时，必须包括温度极低、相应能量尺度已低于 $E_*$ 的情形。记 $\phi(\beta)=\log(Z_N(\beta)/d_N)$。由式 (4.1) 和零模的贡献，
$$
 \phi(\beta)\ge
 \log\!\left(1+\exp\{c E\log(L/E)-\beta E\}\right)
 \qquad(E_*\le E\le e_*L). \tag{4.5}
$$
取 $A_0\ge 2/c$，先令 $E=L e^{-A_0\beta}$。当 $\beta\ge1$ 充分大时，这一选择满足式 (4.5) 的能量上限。若 $E\ge E_*$，则 $\phi(\beta)\ge\beta L e^{-A_0\beta}$。

否则 $L<E_* e^{A_0\beta}$，将式 (4.5) 用在固定的 $E_*$，得
$$
 \phi(\beta)\ge\tfrac12 e^{-\beta E_*}
       \ge (2E_*)^{-1} L e^{-(A_0+E_*)\beta}.
$$
因此，$\phi(\beta)/L$ 有对所有低温和所考虑的尺寸一致成立的指数下界。这里仅用到式 (4.1) 的下界。

将所得双边界记为 $a_1e^{-A_1\beta}\le\phi(\beta)/L\le B_1e^{-b_1\beta}$。函数 $\phi$ 递减且凸，$U_N=-\phi'(\beta)$。固定 $D>1$ 使 $b_1D>A_1$。于是
$$
 \frac{\phi(\beta)-\phi(D\beta)}{(D-1)\beta}
 \le U_N\le
 \frac{\phi(\beta/2)-\phi(\beta)}{\beta/2}.
$$
充分低温时左端分子至少为 $\phi(\beta)/2$。吸收多项式因子得到式 (4.2) 的内能界。再用
$S_N-\log d_N=\phi(\beta)+\beta U_N$
即得熵界。$\square$

### 4.5 下界的适用范围与无隙情形

[局部激发论证](../../supplementary/Quantum-Hall-activation/复核/保持人数的局部激发.md)给出的式 (4.1) 下界及由此得到的配分函数下界，同样适用于局部趋平闭曲面上的玻色和费米 Read–Rezayi、Haffnian 接触模型。条件是单粒子内积权重满足 $0<a\le w\le A$，各受罚行强度有一致正下界和有限上界，所考虑的扇区有零模，填充率有正下界。

这类模型未必满足降能估计 (4.3)。回到平坦环面上 $L=RN$ 的[标准 Haffnian 模型](../../supplementary/Haffnian-thermodynamics/README.md)，其中 $R$ 是相互作用的参数。该模型存在不超过 $C/N$ 的严格正能级。若式 (4.4) 对所有低温和充分大的尺寸一致成立，则固定尺寸让 $\beta\to\infty$，最小正能量就必须至少为 $b_0$，与上述能级的存在矛盾。

<a name="sec-5"></a>

## 5. 结论

在致密填充处，仅凭局部碰撞条件就能证明，平均能量次于面积增长的任意态，其熵也次于面积增长。对固定填充 $0<\nu<1/m$ 的 Laughlin 模型，还能证明整个次广延能窗与其中的精确零模给出相同的每磁通熵。正则系综沿任意降温序列或先取热力学极限再降温，结果相同。对其他接触模型，致密填充以下的一般上界尚不足以确定完整的熵曲线。

低温修正的大小还取决于正能谱的态数。对上述特定的费米 Laughlin 和 Moore–Read 哈密顿量，每磁通的超额熵和内能都介于逆温度的两个指数函数之间。上下界的指数常数未必相同，因而尚未确定单一的激活能或比热渐近式。Haffnian 模型体现了这两类结论的区别。在二维极限下的平坦环面上，其零温熵密度消失，但 $1/N$ 量级或更低的正能级已经排除了对尺寸一致的激活型上界。
