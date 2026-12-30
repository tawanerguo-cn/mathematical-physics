# 两种投影平带超导体的多体能隙与有限磁通响应

**摘要**　我们研究正方形 $L\times L$ 环面上两种投影到无色散能带的吸引 Hubbard 模型。一个模型取棋盘格拓扑能带的投影，另一个模型的量子几何可调，参数 $\xi\ne0$ 固定。当 $L$ 充分大时，对每个满足 $1\le k<L^2$ 的偶电子数 $2k$，零磁通下的多体能隙都精确等于单对能隙。对四个最短非零动量上的单对态施加赝自旋升算符，便得到整个第一激发空间。记吸引强度为 $g$，单对色散的二次项系数为 $ga$，则能隙为 $4\pi^2ga/L^2+O(gL^{-4})$。在 $L^2E/g$ 的固定能窗内，只要上端点避开极限谱，全部能级就对填充率一致地收敛到按玻色统计计数的 $4\pi^2a|n|^2$ 之和。证明用离散梯度估计排除了电子对在碰撞区的集聚。对投影后两自旋密度之差的平方和，比较绕数不同的路径可知，任意电子扭角 $\theta$ 的能量代价都有正的常数倍上下界，尺度为 $g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2$，其中 $\nu=k/L^2$。奇数边长的棋盘格上，直接投影的四费米相互作用在 $\theta=\pi$ 处的基态能量低于零磁通时的值。

<a name="sec-1"></a>

## 1. 引言

在一条无色散能带中，单个电子的能量与动量无关，一对电子的能量却可以随总动量变化。原因在于带投影保留了 Bloch 轨道对动量的依赖，这种依赖又进入了相互作用。若吸引相互作用具有精确的配对对称性，单对色散就在每个部分填充的体系中给出一支中性激发。这支激发的最低正能量能否决定整个体系的能隙，取决于涉及多对电子的态是否能达到更低的能量，或在同一能量上增加简并度。

我们考虑两种方格模型。每个晶胞含两个轨道，两个自旋的能带互为时间反演。模型 I 保留棋盘格拓扑模型的下带投影，舍去残余色散。模型 II 的能带严格平坦，调节量子几何的参数 $\xi$ 取固定非零值。在 $L\times L$ 环面上，每个自旋的下带有 $M=L^2$ 个态。先固定每种自旋各有 $k$ 个电子，记 $\nu=k/M$，取 $1\le k<M$。将两个自旋投影后的局域密度相减，逐点平方求和，再乘以 $g/2$，得到哈密顿量 $H$，其中 $g=|U|$。在零磁通下，$H$ 与直接投影的在位吸引项只差常数 $gk/2$。

对于这两个模型，只要有限环面足够大，零磁通下唯一基态之上的第一正能量就精确等于单对能隙，所需的尺寸阈值与 $k$ 无关。对动量为 $\pm(2\pi/L)e_j$、$j=1,2$ 的四个单对态施加赝自旋升算符，便得到整个第一激发空间。只固定总电子数 $2k$ 时结论仍成立。以 $g$ 为能量单位，能隙为 $4\pi^2a/L^2+16\pi^4b/L^4+O(L^{-6})$，其中 $a,b$ 分别是单对色散沿晶格坐标轴的二次和四次项系数。在原胞坐标下，模型 I 的 $4\pi^2a$ 约为 $1.69372343$，模型 II 的相应系数为 $\pi^2\xi^2/4$。

Herzog-Arbeitman 等人从配对矩阵得到的精确激发支给出了多体能隙的上界。为了和其余所有态比较，我们按总赝自旋 $M/2-r$ 分解态空间，称 $r$ 为赝自旋亏损。沿投影轨道重叠非零的路径连续施行酉反射，就能用局域密度差控制远距离跃迁。在零磁通下，这给出整个赝自旋亏损为 $r$ 的扇区上的能量下界 $cgr/L^2$。因此，即使 $k$ 随面积增长，对于 $L^2E/g$ 的任一固定上限，也只需考察有限个扇区。

固定 $r$ 后，我们用长波单对态构造多对态。对两种自旋分别作反对称化后，配对动量只按无序多重集计数。为了证明这些态穷尽低能谱，先估计两个占据轨道的间距相对环面边长很小时所占的权重。远离这类构型后，低能态的矩阵可以用位置坐标的对称函数逼近，且函数的离散梯度很小。由此得到极限能级 $4\pi^2a\sum_{i=1}^r|n_i|^2$，其中 $n_i\in\mathbb Z^2\setminus\{0\}$，$0\le r\le\min(k,M-k)$。特别地，$r=2$ 时的极限最低能量是 $r=1$ 时的两倍。这个间隔与精确的赝自旋对称性一起，保证了有限尺寸下的能隙相等。

同一套跃迁算符比较还给出穿过环面的磁通所引起的能量变化。两种自旋的电子沿第一方向绕行一周，都获得相位 $e^{i\theta}$。比较绕数相差一的两条路径，可以在任意多体态上提取配对相位 $e^{2i\theta}$。在整个电子磁通周期内，$H$ 的最低能量都与 $g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2$ 同阶。这里允许多体态在每个扭角下重新调整，仅从零扭角的能量曲率无法推出这个结论。要将此界用于直接投影的四费米项，还须跟踪投影算符的对角元。在奇数边长的模型 I 中，轨道权重的指数小偏差改变了半个电子磁通量子处的基态能量。

<a name="sec-2"></a>

## 2. 能带投影与两种投影相互作用

[两个模型](../../supplementary/Flat-band-superconductivity/选题.md)的区别在于 Bloch 轨道。将下带展平后，计算相互作用所需的单粒子信息都保留在带投影中。投影核的非对角元把不同晶胞中的投影轨道连接起来，并决定沿路径累积的相位。对角元则决定了展开投影密度的平方时产生的一体项。

先取扭角均匀分布在环面上的规范。在这一规范中，轨道权重和绕行相位可以直接从动量求和读出，棋盘格模型对边长奇偶性的依赖也随之显现。

### 2.1 Bloch 哈密顿量与周期嵌入

采用 [Gao、Han、Khalaf，附录 B 式 (B1)–(B6)](https://arxiv.org/pdf/2506.18969v4#page=10) 的周期嵌入。用整数晶胞坐标 $R$ 做傅里叶变换，两个轨道 $a=A,B$ 的 Bloch 基底都取相位 $e^{iq\cdot R}$。下文的 $P(q)$ 是自旋向上的下带投影。自旋向下的投影为 $\overline{P(-q)}$，横线表示逐元复共轭。

#### 模型 I　棋盘格能带

令 $h_{\rm I}(q)=B_0(q)I+\boldsymbol B(q)\cdot\boldsymbol\sigma$，其中 $\boldsymbol\sigma$ 作用在轨道指标上。取棋盘格模型的参数 $t_1=1,\ t_2=1/\sqrt2,\ t_5=(1-\sqrt2)/4$。写作
$$
\begin{aligned}
 W(q)&=B_x+iB_y
 =-e^{i\pi/4}(1+e^{i(q_1+q_2)})
   -e^{-i\pi/4}(e^{iq_1}+e^{iq_2}),\\
 B_z(q)&=\sqrt2(\cos q_1-\cos q_2),\\
 B_0(q)&=-2t_5(\cos 2q_1+\cos 2q_2).
\end{aligned}
$$
由 $|W|^2=4(1+\cos q_1\cos q_2)$ 得到
$$
 D^2=|\boldsymbol B|^2=4+2\cos^2 q_1+2\cos^2 q_2
     =6+\cos 2q_1+\cos 2q_2,\qquad
 P(q)=\frac12\begin{pmatrix}
 1-B_z/D & -\overline W/D\\
 -W/D & 1+B_z/D
 \end{pmatrix}.
 \tag{2.1}
$$
$D$ 在实动量上取正根。$B_0$ 只平移同一动量的两条能级，不改变投影。这里保留式 (2.1) 的投影，舍去整个下带色散 $B_0-D$。

该能带来自 [Hofmann、Berg、Chowdhury 的拓扑窄带模型，式 (1)–(3)](https://arxiv.org/pdf/1912.08848#page=2)，其方格磁通模型可追溯到 [Neupert 等](https://arxiv.org/abs/1012.4723)。核对 [Hofmann、Berg、Chowdhury 的补充材料式 (8)–(10)](https://arxiv.org/pdf/1912.08848#page=8) 时，取 $q_1=k_x-k_y,\ q_2=k_x+k_y$，再将 $BA$ 元乘以 $e^{iq_2}$，即把 $B$ 轨道的晶胞标号平移一格，就得到上式。原窄带模型在这组参数下仍有带宽。

#### 模型 II　可调量子几何

对固定实数 $\xi\ne0$，令 $\alpha(q)=\xi(\cos q_1+\cos q_2)$。式 (B2) 取 $t=1,\ \mu=0$，于是
$$
 h_{\rm II}(q)=-\sigma_x\sin\alpha-\sigma_y\cos\alpha,\qquad
 P(q)=\frac12\begin{pmatrix}
 1 & -i e^{i\alpha}\\
 i e^{-i\alpha} & 1
 \end{pmatrix}.
 \tag{2.2}
$$
这正是 [Hofmann、Berg、Chowdhury 的可调量子度规模型，式 (1)](https://arxiv.org/pdf/2204.02994#page=2) 的自旋向上分块，原文参数 $\zeta$ 对应这里的 $\xi$，晶格常数取一。该文把模型归于 [Hofmann、Chowdhury、Kivelson、Berg 的早期工作](https://arxiv.org/abs/2105.09322)。这里仅研究式 (B3) 的投影相互作用，不含额外的近邻耦合。

### 2.2 电子扭角与投影矩阵元

取 $M=L^2$，$\Gamma_L=(2\pi/L)(\mathbb Z/L\mathbb Z)^2$。沿第一方向加扭角。按照式 (B5) 后的约定，两个自旋的 Bloch 函数都在 $q+\mathbf A$ 处取值，$\mathbf A=\theta e_1/L$。因此在位置表象中
$$
 \begin{aligned}
 P^\uparrow_\theta((R,a),(R+d,b))
 &=\frac1M\sum_{q\in\Gamma_L}e^{-iq\cdot d}P_{ab}(q+\mathbf A),\\
 P^\downarrow_\theta&=\overline{P^\uparrow_{-\theta}}.
 \end{aligned}
 \tag{2.3}
$$
第二式由求和变元 $q\mapsto-q$ 得到。两种自旋的电子扭角同号，只有在对自旋向下的空间取复共轭之后，比较的两个投影才分别带 $\theta$ 和 $-\theta$。以下简记 $P_\theta=P^\uparrow_\theta$。

定义无限格上的傅里叶系数和布里渊区平均
$$
 K_{ab}(d)=\langle e^{-iq\cdot d}P_{ab}(q)\rangle,\qquad
 \langle f\rangle=\int_{[0,2\pi]^2} f(q)\,\frac{d^2q}{(2\pi)^2}.
$$
式 (2.1) 在复带 $|\operatorname{Im}q_j|\le\rho$ 中解析，只需取 $2\cosh(2\rho)<6$，此时 $\operatorname{Re}D^2>0$。其中 $\overline W$ 按实轴上共轭后三角多项式的系数和指数延拓。式 (2.2) 是整函数。两者在固定的上述闭带内都有界。对每一坐标将积分路径平移 $-i\rho\,\operatorname{sgn}d_j$，周期性消去侧边积分，故
$$
 |K_{ab}(d)|\le C e^{-\rho |d|_1}.
 \tag{2.4}
$$
这个证明只用投影，不要求选出全局光滑的归一化 Bloch 本征矢。

将绝对收敛的傅里叶级数代入式 (2.3)，对任意整数提升 $d$ 得
$$
 P_\theta((R,a),(R+d,b))
 =e^{i\theta d_1/L}\sum_{n\in\mathbb Z^2} e^{in_1\theta}K_{ab}(d+Ln).
 \tag{2.5}
$$
取 $|d_j|\le L/2$ 就得到环面距离下的一致指数衰减。事实上每个坐标的指数和至多是对应最短距离指数的常数倍。对任意固定 $r$，在 $|d|_1\le r$ 上，$n\ne0$ 各项的绝对值之和至多为 $C_r e^{-\rho L}$，插入因子 $|n_1|$ 或 $n_1^2$ 后亦然。特别地，若 $x=(R,a),\ y=(R+d,b)$，则
$$
 |P_\theta(x,y)-e^{2i\theta d_1/L}P_{-\theta}(x,y)|
 \le C_r e^{-\rho L}|\sin\theta|.
 \tag{2.6}
$$
这里用了 $|\sin(n_1\theta)|\le |n_1||\sin\theta|$。这个因子使误差在 $\theta\in\pi\mathbb Z$ 处精确消失。

#### 投影轨道的范数

记 $p_x(\theta)=\|P_\theta|x\rangle\|^2=P_\theta(x,x)$。式 (2.1)、(2.2) 的对角元在 $q\mapsto-q$ 下不变，所以 $p_x(\theta)=p_x(-\theta)$，两个自旋取值相同。模型 II 恒有 $p_x=1/2$。模型 I 令
$$
 p_{(R,A)}=\tfrac12+\delta_L(\theta),\qquad
 p_{(R,B)}=\tfrac12-\delta_L(\theta),\qquad
 \delta_L(\theta)=-\frac1{\sqrt2 M}\sum_{q\in\Gamma_L}
 \frac{\cos(q_1+\theta/L)-\cos q_2}{D(q+\mathbf A)}.
 \tag{2.7}
$$
在零扭角，交换两个动量坐标使被加函数变号，故 $\delta_L(0)=0$。同理 $K_{aa}(0)=1/2$。偶数 $L$ 时，网格在同时平移 $(\pi,\pi)$ 下封闭，分子变号而分母不变，故对任意 $\theta$ 都有 $\delta_L(\theta)=0$。

任意 $L$ 上，式 (2.5) 的对角元取偶部再减去 $\theta=0$ 的值，结合 $|1-\cos(n_1\theta)|\le 2n_1^2\sin^2(\theta/2)$ 得
$$
 |\delta_L(\theta)|\le C e^{-\rho L}\sin^2(\theta/2).
 \tag{2.8}
$$
对路径估计而言，式 (2.8) 已保证充分大 $L$ 时有 $1/4\le p_x\le3/4$。下文还会证明，对奇数 $L\ge3$，只要 $\theta\notin 2\pi\mathbb Z$，偏差便严格非零。

### 2.3 重叠图的短边与绕行相位

令 $v_x^\theta=P_\theta|x\rangle/\sqrt{p_x(\theta)}$。由投影的幂等性，
$$
 g_\theta(x,y)=\langle v_x^\theta,v_y^\theta\rangle
 =\frac{P_\theta(x,y)}{\sqrt{p_x(\theta)p_y(\theta)}}.
$$
只取从 $(R,B)$ 到 $(R+d,A)$ 的三类无向边及其平移，位移为 $d_0,\ d_1=d_0+e_1,\ d_2=d_0+e_2$。以下用 $d_j$ 表示第 $j$ 类位移，用 $(d)_1$ 表示向量 $d$ 的第一分量。

**模型 I 取 $d_0=0$。** $1/D$ 在两个坐标上分别以 $\pi$ 为周期，傅里叶系数只在两个分量都为偶数时出现。式 (2.1) 的 $-W$ 中四个单项式恰有不同的奇偶类型。因此
$$
 K_{BA}(0)=\tfrac12 e^{i\pi/4}\langle D^{-1}\rangle,\qquad
 K_{BA}(e_1)=K_{BA}(e_2)=\tfrac12 e^{-i\pi/4}\langle D^{-1}\rangle.
$$
无限格上的三个归一化重叠模都等于 $\langle D^{-1}\rangle$，介于 $1/\sqrt8$ 和 $1/2$ 之间。

**模型 II 在 $\xi=1$ 时也取 $d_0=0$。** 对一般固定 $\xi\ne0$，选整数 $m\ge0$ 满足 $4(m+1)>\xi^2$，令 $d_0=(m,m)$。展开两个指数因子，得到对 $u,v\ge0$
$$
 K_{BA}((u,v))=\frac i2(-i)^{u+v}J_u(\xi)J_v(\xi),\qquad
 J_n(\xi)=\sum_{j=0}^{\infty}
 \frac{(-1)^j(\xi/2)^{n+2j}}{j!(n+j)!}.
$$
当 $n=m,m+1$ 时，相邻两项的绝对值之比为 $\xi^2/[4(j+1)(n+j+1)]<1$，交错级数和非零。又因 $e^{-i\xi\cos q_1}$ 模恒为一，Parseval 等式和这两个非零系数给出 $|J_m|,|J_{m+1}|<1$。所以三个归一化重叠模 $|J_m|^2,\ |J_mJ_{m+1}|,\ |J_mJ_{m+1}|$ 都严格介于零和一之间。这一选择允许低阶贝塞尔函数偶然为零。若 $\xi=0$，不同晶胞之间没有边，连通性确实失效。

这里仅用到有限个位移。由式 (2.5)、(2.8)，每类选定边上的重叠模都对 $\theta$ 一致趋于相应的 $2|K_{BA}|$。因此存在只依赖模型的 $c>0$，使得当 $L$ 充分大时，对任意扭角，三类边都满足 $c\le |g_\theta|\le1-c$。在模型 II 中，常数和所需的尺寸阈值都可以依赖 $\xi$。由式 (2.3)，自旋向下的轨道满足同样的界。

**路径。** 在无限格上，沿 $d_j$ 再沿 $-d_0$ 可从 $B_R$ 到 $B_{R+e_j}$，沿 $-d_0$ 再沿 $d_j$ 可从 $A_R$ 到 $A_{R+e_j}$。反向走生成负单位平移。连接两种轨道可用 $d_0$ 边，再补至多 $2|d_0|_1$ 步回到同一晶胞。这既证明了连通性，也给出了每个坐标方向的固定走法。

给定环面上两点，先为终点相对起点的位移选取居中的整数代表 $\Delta$，有两个等长代表时统一取同一侧。在无限格上先沿第二坐标再沿第一坐标行走，最后按需转换轨道，就能分别实现 $\Delta$ 和 $\Delta+Le_1$。投回环面后，两条路径的长度均不超过 $CL$。固定起止轨道的类型和 $\Delta$，改变起点晶胞只会将整条路径平移。故将所有有序点对的两条路径合计，每个顶点至多被访问 $CML$ 次，重复访问也计入次数。

**路径相位。** 对每条有向边 $x\to y$，用该边在无限格上的位移 $d$，定义
$$
 z_\theta(x,y)=
 \frac{g_\theta(x,y)}{|g_\theta(x,y)|}
 \frac{\overline{g_{-\theta}(x,y)}}{|g_{-\theta}(x,y)|}.
$$
由式 (2.6)、范数的偶性和边上重叠下界，
$$
 \big|z_\theta(x,y)-e^{2i\theta (d)_1/L}\big|
 \le C e^{-\rho L}|\sin\theta|.
$$
沿路径将这些单位复数相乘，误差至多逐边相加。记上述两条路径的乘积为 $Z_0,Z_1$，则
$$
 |Z_1-e^{2i\theta}Z_0|\le CL e^{-\rho L}|\sin\theta|,
 \qquad
 |Z_1-Z_0|\ge (2-CL e^{-\rho L})|\sin\theta|.
 \tag{2.9}
$$
即使扭角随尺寸趋近 $\pi\mathbb Z$，因子 $|\sin\theta|$ 仍保证绕行相位差的相对误差一致可控。要用这个相位差给出多体能量下界，还需沿路径比较起点轨道与中途经过的各个轨道。

### 2.4 轨道权重与投影后的在位吸引项

在下带 Fock 空间中，$\bar c_{x\sigma}$ 湮灭未归一化的投影轨道 $P^\sigma_\theta|x\rangle$ 上的电子，记 $\bar n_{x\sigma}=\bar c^\dagger_{x\sigma}\bar c_{x\sigma}$。反对易关系给出 $\bar n_{x\sigma}^2=p_x\bar n_{x\sigma}$，且 $\sum_x\bar n_{x\sigma}=N_\sigma$。在位吸引项已正规排序，故直接投影得到 $H_4=-|U|\sum_x\bar n_{x\uparrow}\bar n_{x\downarrow}$。展开[式 (B3)](https://arxiv.org/pdf/2506.18969v4#page=10) 中的平方和 $H=(|U|/2)\sum_x(\bar n_{x\uparrow}-\bar n_{x\downarrow})^2$，得到
$$
 H(\theta)=H_4(\theta)+\frac{|U|}{2}\sum_{x,\sigma}p_x(\theta)\bar n_{x\sigma}.
 \tag{2.10}
$$
在 $N_\uparrow=N_\downarrow=k$ 的扇区中，若 $p_x=1/2$，就有 $H=H_4+|U|k/2$。因此两者在零扭角下有相同的谱隙。在模型 II 和偶数边长的模型 I 中，两者的基态能量相对零扭角的增量也在每个扭角下相同。其余情形有
$$
 \big\|H(\theta)-H_4(\theta)-|U|k/2\big\|
 \le |U|k|\delta_L(\theta)|.
 \tag{2.11}
$$
这个绝对误差界来自各投影密度的非负性及其总和。误差能否忽略，取决于扭转能量离零有多近。

**零磁通和半个电子磁通量子处的配对态。** 在 $\theta=0,\pi$ 处，令 $D_\theta|R,a\rangle=e^{2i\theta R_1/L}|R,a\rangle$。由式 (2.3) 重标动量可得 $P_{-\theta}=D_\theta P_\theta D_\theta^\dagger$。于是反幺正映射 $T\phi=\overline{D_\theta\phi}$ 将上自旋下带映到下自旋下带，并将每个投影轨道映到对应轨道乘一个相位。取上自旋下带的任一正交归一基，以 $|I\rangle$ 记其 $k$ 粒子 Slater 基，令
$$
 |\Omega_\theta\rangle=\binom Mk^{-1/2}
 \sum_{|I|=k}|I\rangle\otimes(\wedge^k T)|I\rangle .
$$
两个自旋的局域密度矩阵在这对基底中互为复共轭，且都是厄米矩阵。由 $(X\otimes I)\sum_i|i,i\rangle=(I\otimes X^{\mathsf T})\sum_i|i,i\rangle$，每个密度差都湮灭 $|\Omega_\theta\rangle$，故平方形式的基态能量为零。单个自旋的约化态是 $k$ 粒子空间上的均匀混合态，每个单粒子模的平均占据为 $\nu=k/M$，所以 $\langle\bar n_{x\sigma}\rangle=\nu p_x$。

记 $E_4(\theta)$ 为该扇区中 $H_4$ 的最低能量。零扭角有 $E_4(0)=-|U|k/2$。在 $\theta=\pi$ 用上述态变分，式 (2.10) 给出
$$
 E_4(\pi)\le -|U|\nu\sum_x p_x(\pi)^2
 =-|U|k\big(\tfrac12+2\delta_L(\pi)^2\big).
$$
因此模型 I 对每个奇数 $L\ge3$ 和 $1\le k<M$ 都满足
$$
 E_4(\pi)-E_4(0)\le -2|U|k\delta_L(\pi)^2<0 .
 \tag{2.12}
$$
在 $H$ 恰有零模的半磁通点，式 (2.11) 中很小的算子偏差足以使能量增量变为负值。因此，估计整个周期内的扭转能量时，不能把式 (2.11) 当作相对误差界。

### 2.5 奇数边长下轨道权重偏差的符号

这里证明式 (2.12) 用到的非零性，并确定整个周期上的符号。设 $L=2m+1\ge3$，$s=(-1)^m$。则
$$
 s\,\delta_L(\theta)>0\qquad(\theta\notin 2\pi\mathbb Z).
 \tag{2.13}
$$
记 $[f(x)]_\theta$ 为 $x=(2\pi j+\theta)/L$、$0\le j<L$ 上的平均。对 $b\ge5$ 令
$$
 A_\theta(b)=\left[\frac{\cos x}{b+\cos 2x}\right]_\theta,\qquad
 C_\theta(b)=\left[\frac{1}{b+\cos 2x}\right]_\theta.
$$
先确定加权网格平均的符号，再比较扭转前后的网格，最后对所得有理函数积分，还原式 (2.7)。

1. **零扭角的加权平均。** 若光滑函数 $F$ 在 $[b-1,b+1]$ 上满足 $sF^{(m)}\ge0$，则
   $$
   s[\cos y\,F(b+\cos 2y)]_0\ge0.
   $$
   当导数条件严格时结论也严格。事实上，在零扭角网格上 $\cos y=T_m(\cos 2y)$，其中 $T_j(\cos u)=\cos(ju)$。对次数小于 $m$ 的多项式 $Q$，$[\cos y\,Q(\cos 2y)]_0=0$，因为出现的频率绝对值都在 $1$ 与 $2m-1$ 之间。在 $T_m$ 的 $m$ 个根上用次数小于 $m$ 的多项式插值 $F(b+z)$。插值余项是 $2^{1-m}T_m(z)F^{(m)}(b+\eta)/m!$，其中 $\eta\in[-1,1]$。乘上 $T_m(z)$ 后取平均就得到所述符号，且 $y=0$ 处 $T_m(1)\ne0$。特别地，取 $F(u)=1/u$ 得 $s A_0(b)>0$。

2. **改变网格。** 由于 $L$ 为奇数，$2j$ 模 $L$ 遍历全部余数。由切比雪夫多项式的根及首项系数，
   $$
   \prod_{j=0}^{L-1}\big(b+\cos(2(2\pi j+\theta)/L)\big)
   =2^{1-L}\big(T_L(b)+\cos 2\theta\big).
   $$
   重根情形由连续性得到。对 $b$ 取对数导数并除以 $L$，有
   $$
   C_\theta(b)-C_0(b)=C_0(b)\frac{1-\cos 2\theta}{T_L(b)+\cos 2\theta}.
   $$
   右边可写成若干项的非负线性组合，每项是取正值的一次因子倒数的乘积，因此对每个 $j\ge0$ 都有 $(-1)^j\partial_b^j(C_\theta-C_0)\ge0$。另一方面，$A_\theta$ 乘以上面的乘积后，是关于 $\theta/L$ 的偶三角多项式，只有奇数频率，最高为 $2L-1$。它在 $\theta\mapsto\theta+2\pi$ 下不变，所以只剩 $\cos\theta$ 一项。由 $\theta=0$ 定系数得
   $$
   A_\theta(b)=A_0(b)\frac{(T_L(b)+1)\cos\theta}{T_L(b)+\cos2\theta}.
   $$
   分母与分子的差为 $(1-\cos\theta)(T_L(b)-1-2\cos\theta)$。因 $T_L(b)\ge b\ge5$，当 $\theta\notin2\pi\mathbb Z$ 时有 $s A_\theta(b)<s A_0(b)$。

3. **还原平方根。** 代入恒等式 $u^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(u+t)^{-1}\,dt$。对每个 $t\ge0$，式 (2.7) 中分子除以 $D^2+t$ 的网格平均为
   $$
   \big[A_\theta(6+t+\cos 2y)-\cos y\, C_\theta(6+t+\cos 2y)\big]_0.
   $$
   $\theta=0$ 时该式由交换坐标等于零。乘以 $s$ 后，第一项随网格从零扭角改到 $\theta\notin 2\pi\mathbb Z$ 严格减小。对 $F=C_\theta-C_0$ 应用第一步，被减去的第二项乘以 $s$ 后不减。故整个平均乘以 $s$ 后严格为负。对 $t$ 积分并计入式 (2.7) 的负号，即得式 (2.13)。

<a name="sec-3"></a>

## 3. 赝自旋扇区与边界扭转的能量代价

上面构造的短路径有两种用法。在零扭角下，对所有端点的跃迁估计求和，就得到降低总赝自旋所需的能量。在非零扭角下，对起止点相同而绕数不同的两条路径，将对应的跃迁算符相减，就能提取电子对的绕行相位。两种估计都适用于任意多体态。

### 3.1 一致能量界

对 [Gao、Han、Khalaf 附录 B 式 (B1)–(B3) 中的两种下带模型](https://arxiv.org/pdf/2506.18969#page=10)，将密度差平方和写为
$$
 H(\theta)=\frac{g}{2}\sum_x
   \bigl(\bar n_{x\uparrow}(\theta)-\bar n_{x\downarrow}(\theta)\bigr)^2,
 \qquad g=|U|>0. \tag{3.1}
$$
这里 $x$ 指定晶胞与胞内轨道。构造每个投影密度时，都使用电子扭角 $\theta$ 下的能带。两种自旋的电子各绕行一周都获得相位 $e^{i\theta}$，因而一对电子的绕行相位为 $e^{2i\theta}$。

**定理 3.1（一致能量界）。** 固定模型 I 或参数为实数 $\xi\ne0$ 的模型 II。当 $L$ 充分大时，取两种自旋各 $k$ 个电子，$1\le k\le M-1$，记 $\nu=k/M$。零磁通时基态唯一，能量为零。基态正交补上的最低能量满足
$$
 \boxed{c\,g L^{-2}\le\Delta_k(0)\le C\,g L^{-2}.} \tag{3.2}
$$
记这些粒子数下式 (3.1) 的最低能量为 $E_k(\theta)$。对每个 $\theta\in\mathbb R$，有
$$
 \boxed{c\,g\,\nu(1-\nu)\,d(\theta)^2
 \le E_k(\theta)\le C\,g\,\nu(1-\nu)\,d(\theta)^2,\qquad
 d(\theta)=\operatorname{dist}(\theta,\pi\mathbb Z).} \tag{3.3}
$$
常数只依赖模型，不依赖扭角、粒子数、尺寸或 $g$。只固定总粒子数 $2k$、允许改变两个自旋的占据数时，(3.2) 和 (3.3) 同样成立。

证明式 (3.2) 时还会得到各个赝自旋扇区的最低能量下界。后文将用这个更强的估计确定第一激发空间。由式 (3.3)，式 (3.1) 的零能点恰好对应整数个半电子磁通量子。固定内部填充时，只要扭角与这些点相隔一个固定的正距离，即使对所有多体态重新取极小，能量代价也不会随面积增长而趋于零。

[Herzog-Arbeitman、Khalaf 与 Han](https://arxiv.org/abs/2608.27446) 和 [Wu、Li 与 Yao](https://arxiv.org/abs/2608.26245) 已得到零扭角处二阶导数的精确结果。这里直接用给定扭角的绕行相位证明能量下界，只在证明上界时选取配对试探态。

**尺寸范围。** 式 (3.2)–(3.3) 在模型 I 中对所有 $L\ge2$ 成立，在 $\xi=1$ 的模型 II 中对所有 $L\ge3$ 成立。[有限尺寸的绕环比较](../../supplementary/Flat-band-superconductivity/复核/绕环比较.md)给出上述范围内余下小尺寸的证明。各有限图的连通性还保证零扭角零模唯一，有限多个正能隙可并入式 (3.2) 的常数。模型 II 在 $L=2$ 时允许的零场动量只有 $k_x=0,\pi$，因而 $\cos(k_x+\theta/2)=\cos(k_x-\theta/2)$，配对态在每个扭角下都是零模。对其他固定 $\xi\ne0$，我们使用充分大尺寸下的估计。上述尺寸范围仅针对式 (3.2)–(3.3)，不能据此确定精确等隙的尺寸阈值。

### 3.2 自旋密度差的矩阵表示

为从路径终点的提升直接读出相位，将扭转集中到环面的接缝上。这里对零场投影的傅里叶系数采用反向位移，按前面投影核的记号即 $p(n)=K(-n)$。下式中的 $k$ 是积分动量，
$$
 p(n)=\int_{\mathbb T^2} e^{i k\cdot n}P(k)\frac{d^2k}{(2\pi)^2}.
$$
写 $x=(r,\alpha),y=(s,\beta)$，在标准代表域中选取晶胞坐标 $r,s$。第一方向的动量为 $(2\pi j+\theta)/L$。仍以 $P_\theta$ 记此规范中的投影。离散傅里叶求和给出
$$
 (P_\theta)_{xy}=\sum_{n\in\mathbb Z^2}e^{-in_1\theta}
                 p_{\alpha\beta}(r-s+Ln). \tag{3.4}
$$
同一电子扭角下的自旋向下投影为 $\overline{P_{-\theta}}$。矩阵表示两侧扭角异号，来自对自旋向下空间取复共轭。

令 $\mathcal K_\pm=\operatorname{ran}P_{\pm\theta}$，$f_x^\pm=P_{\pm\theta}|x\rangle$，$p_x^\pm=\|f_x^\pm\|^2$，$u_x^\pm=f_x^\pm/\sqrt{p_x^\pm}$。轨道一般不正交，但满足
$$
 \sum_x |f_x^\pm\rangle\langle f_x^\pm|=I_{\mathcal K_\pm},
 \qquad \langle f_x^\pm,f_y^\pm\rangle=(P_{\pm\theta})_{xy}. \tag{3.5}
$$
在 $\bigwedge^k\mathcal K_+\otimes\bigwedge^k\overline{\mathcal K_-}$ 上，记 $\mathrm d\Gamma(A)=\sum_{ij} A_{ij}a_i^\dagger a_j$，并定义
$$
 R(A,B)=\mathrm d\Gamma_\uparrow(A)-\mathrm d\Gamma_\downarrow(B^{\mathsf T}).
$$
这里转置从 $\mathcal K_-$ 的算子到共轭空间的算子，特别是 $(|v\rangle\langle w|)^{\mathsf T}=|\bar w\rangle\langle\bar v|$。它在乘法下反序，故
$$
 [R(A,B),R(C,D)]=R([A,C],[B,D]),\qquad
 \|R(A,B)\|\le\|A\|_1+\|B\|_1. \tag{3.6}
$$
这里 $\|\cdot\|_1$ 是迹范数。对单粒子算子作奇异值分解，每个归一化秩一项的二次量子化都是一个产生算符与一个湮灭算符的乘积，范数至多为 1。所得上界与粒子数无关。

以下固定任意单位态 $\psi$，写 $F_x^\pm=|f_x^\pm\rangle\langle f_x^\pm|$ 和
$$
 b_x=\|R(F_x^+,F_x^-)\psi\|,\qquad
 \mathcal D=\sum_x b_x^2=2\langle\psi,H(\theta)\psi\rangle/g .\tag{3.7}
$$
目标是用这些局部量控制任意两个轨道之间的跃迁。

### 3.3 沿路径匹配局部相位

由前面的[投影核与轨道重叠估计](#sec-2)，构造路径所需的两条性质均已具备。

1. 无限格上 $\|p(n)\|\le C e^{-\mu|n|}$ 且 $p_{\alpha\alpha}(0)=1/2$。故充分大 $L$ 时 $p_x^\pm$ 有统一正下界。
2. 取三类满足 $p_{\alpha\beta}(r-s)\ne0$ 的边及其平移，只需有界步数即可在同一晶胞内改变轨道类型，或沿任一坐标方向平移一格。对充分大的 $L$ 和任意扭角，这些边的归一化重叠模都有统一正下界。

从起点 $x$ 出发，依次将路径经过的每个点提升到无限格。点 $i$ 的提升写作 $\tilde r_i=r_i+L\ell_i$，其中 $\ell_x=0$。重复经过同一物理点时，提升可以不同。每次经过时分别取两组单位向量
$$
 v_i^+=u_i^+,\qquad v_i^-=e^{2i\theta\ell_{i,1}}u_i^- . \tag{3.8}
$$
它们的单点投影都没有改变。

设一对提升点满足
$$
 \min_{n\in\mathbb Z^2\setminus\{0\}}
   |\tilde r_i-\tilde r_j+Ln| \ \ge\ \delta L,
 \qquad |\tilde r_i-\tilde r_j|\le 3L, \tag{3.9}
$$
其中 $\delta>0$ 固定。由 (3.4)，取 $n=\ell_i-\ell_j$ 的两项相位在 (3.8) 后完全一致。其他项之差由指数尾和
$|\sin(m\theta)|\le |m|\,|\sin\theta|$ 控制。对角归一化因子的差也满足同一估计。具体地，把 (3.4) 的求和变量换为 $\ell_i-\ell_j+n$，未归一化的差至多为
$$
 2|\sin\theta|\sum_{n\ne0}|n_1|\,
    |p_{\alpha_i\alpha_j}(\tilde r_i-\tilde r_j+Ln)|.
$$
故
$$
 |\langle v_i^+,v_j^+\rangle-\langle v_i^-,v_j^-\rangle|
       +|p_i^+-p_i^-|\le C e^{-cL}|\sin\theta|=:\varepsilon_L . \tag{3.10}
$$
保留 $|\sin\theta|$ 至关重要。只有一个与角度无关的指数小误差，不能证明直到 $\theta=0,\pi$ 附近任意小尺度的下界。

### 3.4 沿路径搬运一个跃迁端点

写 $E_{ij}^\pm=|v_i^\pm\rangle\langle v_j^\pm|$，
$B_{ij}=R(E_{ij}^+,E_{ij}^-)$。对于一条路径 $\gamma$，只走第 3.3 节选定的有限种边，并要求相邻两点之间、起点 $x$ 与任一经过点之间均满足 (3.9)。以下证明
$$
 \boxed{\|B_{xy}\psi\|\le C\sum_{i\in\gamma}(b_i+\varepsilon_L).} \tag{3.11}
$$
终点 $y$ 的相位由该路径确定。求和按经过次数计。

#### 3.4.1 相邻的两个端点

由 (3.7)、(3.10)，$\|B_{ii}\psi\|\le C(b_i+\varepsilon_L)$。考虑选定的边 $ij$。对于任一套向量，省略 $\pm$，令 $P_i=E_{ii}$，$z=\langle v_i,v_j\rangle$。直接相乘得
$$
 \begin{aligned}
 [P_i,P_j]&=z E_{ij}-\bar z E_{ji},\\
 [P_i,[P_i,P_j]]&=zE_{ij}+\bar zE_{ji}-2|z|^2P_i .
 \end{aligned} \tag{3.12}
$$
由 (3.6)，代入两套向量后对应的对易子正是 $B_{ii}, B_{jj}$ 的对易子。由于 $\|B_{ii}\|\le2$，一重、二重对易子作用在 $\psi$ 上的范数均至多 $C(b_i+b_j+\varepsilon_L)$。两套 $z$ 只差 $O(\varepsilon_L)$，用共同的 $z_+$ 代替它们只产生同阶误差，这是 (3.6) 的迹范数界。两式相加或相减，并用 $|z_+|\ge c$，即得
$$
 \|B_{ij}\psi\|+\|B_{ji}\psi\|
     \le C(b_i+b_j+\varepsilon_L). \tag{3.13}
$$
所以对由这四个 $E_{ab}^\pm$（$a,b\in\{i,j\}$）以有界系数组成的两矩阵，只要两套系数对应相差 $O(\varepsilon_L)$，相应 $R$ 作用在 $\psi$ 上也满足这个上界。

#### 3.4.2 用酉反射移动跃迁端点

对边 $ij$，令 $\alpha_\pm=\overline{z_\pm}/|z_\pm|$，
$$
 w_\pm=\frac{v_i^\pm+\alpha_\pm v_j^\pm}{\sqrt{2+2|z_\pm|}},
 \qquad S_\pm=I-2|w_\pm\rangle\langle w_\pm|.
$$
这是两个酉反射，满足 $S_\pm v_i^\pm=-\alpha_\pm v_j^\pm$。定义
$$
 \mathcal U=\exp\bigl(i\pi R([w_+],[w_-])\bigr),\qquad
 [w]=|w\rangle\langle w|.
$$
由于 $|z_\pm|\ge c$，两套 $[w_\pm]$ 展开到上述四个秩一算子时的系数对应相差 $O(\varepsilon_L)$。谱定理与 (3.13) 给出
$$
 \|(\mathcal U^{\pm1}-I)\psi\|
   \le\pi\|R([w_+],[w_-])\psi\|
   \le C(b_i+b_j+\varepsilon_L).
$$
利用 (3.6) 或直接二次量子化，有
$$
 \mathcal U B_{xi}\mathcal U^\dagger
   =R(S_+E_{xi}^+S_+,S_-E_{xi}^-S_-).
$$
第一项中的矩阵是
$-\bar\alpha_+ E_{xj}^++2\bar\alpha_+\langle w_+,v_x^+\rangle|w_+\rangle\langle v_j^+|$，
第二项有完全相同的分解。后一个加项只涉及 $i,j$ 两端。因 (3.10) 也适用于 $x$ 与 $i,j$，它们在两侧的展开系数对应相差 $O(\varepsilon_L)$。故由 (3.13) 可把后一个加项扣去，再用 $|\alpha_+-\alpha_-|\le C\varepsilon_L$，得
$$
 \begin{aligned}
 \|B_{xj}\psi\|&\le\|\mathcal U B_{xi}\mathcal U^\dagger\psi\|
                  +C(b_i+b_j+\varepsilon_L)\\
 &\le \|B_{xi}\psi\|+C'(b_i+b_j+\varepsilon_L).
 \end{aligned}
$$
末行只用到酉性和 $\|B_{xi}\|\le2$。原误差的系数恰为 1。由 $i=x$ 开始迭代即得 (3.11)。如果只反复使用对易子的范数界，可能每次多出一个常数因子，走过 $O(L)$ 步便无法得到 (3.2) 和 (3.3)。

### 3.5 沿所有路径求和

先对每个有序点对 $x,y$ 选一个位移代表 $d=(d_1,d_2)$，$|d_i|\le L/2$，有两个等长代表时统一取同侧。依次走竖直、水平两段，位移分别为 $d_2,d_1$。每个单位平移与两端的轨道转换都用第 3.3 节中的固定短路径实现。这样实际路径始终在两段折线的常数宽邻域内，长度至多 $CL$，与起点的任一非零周期像相距至少 $L/2-O(1)$，满足 (3.9)。

再取
$$
 \mathcal F=\{(x,y): |d_2|\ge L/32\}.
$$
对这些点对，另选一条路径，只将水平段改为 $d_1+L$。整条水平段与起点所有周期像的竖直距离均至少为 $L/32-O(1)$。故第二条路径也满足 (3.9)，可以统一取 $\delta=1/64$。两条路径到达同一物理点，提升的第一坐标相差 $L$。

记 $B_{xy}^{(j)}$ 为按第 $j$ 条路径定义的末端算子，$j=0,1$。取 $\mathcal F_0$ 为所有点对，$\mathcal F_1=\mathcal F$。对 (3.11) 平方并求和，得到
$$
 \sum_{(x,y)\in\mathcal F_j}\|B_{xy}^{(j)}\psi\|^2
 \le C M L^2 \mathcal D + C M^2 L^2\varepsilon_L^2 . \tag{3.14}
$$
具体地，Cauchy–Schwarz 先给一个路径长度因子 $CL$。固定两端的轨道类型与位移，所有起点对应的路径互为平移。故每个物理点被访问的总次数至多是同类单条路径的点数，即 $CL$，即使有重复访问也成立。位移有 $M$ 种，轨道类型数固定，因而每个 $b_i^2$ 的系数至多 $CML^2$。常数误差按至多 $CM^2$ 个点对计。这证明了 (3.14)。

式 (3.14) 在固定两自旋粒子数的整个希尔伯特空间上成立。零扭角下使用全部点对的估计，有限扭角下则对 $\mathcal F$ 中的点对同时使用两条路径。

### 3.6 降低总赝自旋的能量代价

此时 $\mathcal K_+=\mathcal K_-=\mathcal K$，两套投影轨道相同，$\varepsilon_L=0$。在 $\mathcal K$ 中任取正交基，分别记上自旋与下自旋共轭基的湮灭算符为 $a_i,c_i$。置
$$
 T_{ij}=a_i^\dagger a_j-c_j^\dagger c_i,\qquad
 \mathcal C=\sum_{i,j=1}^M T_{ij}^\dagger T_{ij}.
$$
按 (3.5)，全部 $|f_x\rangle\langle f_y|$ 在矩阵空间构成 Parseval 标架。将 (3.14) 左边的单位向量换成 $f$ 只会使左侧变小。展开到正交基并用两次 (3.5)，得到
$$
 \langle\psi,\mathcal C\psi\rangle=
 \sum_{x,y}\|R(|f_x\rangle\langle f_y|,|f_x\rangle\langle f_y|)\psi\|^2
 \le CML^2\mathcal D. \tag{3.15}
$$

**赝自旋分解。** 令 $\eta^+=\sum_i a_i^\dagger c_i^\dagger$，$\eta^-=(\eta^+)^\dagger$，$\eta^z=(N_\uparrow+N_\downarrow-M)/2$。三者满足自旋对易关系。由反对易关系直接展开，
$$
 \mathcal C=N_\uparrow(M+1-N_\uparrow)+N_\downarrow(M+1-N_\downarrow)
                     -2\eta^+\eta^- .\tag{3.16}
$$
例如同自旋平方和为 $\sum_{ij}a_j^\dagger a_i a_i^\dagger a_j=N_\uparrow(M+1-N_\uparrow)$。每个交叉和都给 $\eta^+\eta^-$。在 $(k,k)$ 扇区，$\eta^z=k-M/2$。将赝自旋总量子数写成 $j=M/2-r$，代入 $\eta^+\eta^-=j(j+1)-\eta^z(\eta^z-1)$，得到
$$
 \mathcal C=2r(M+1-r),\qquad 0\le r\le\min(k,M-k). \tag{3.17}
$$
最高赝自旋表示只出现一次，因为它的最低权空间是唯一真空。故 $r=0$ 在指定扇区只有一个方向
$$
 |\Omega_k\rangle=\frac{(\eta^+)^k|0\rangle}{k!\sqrt{\binom{M}{k}}}.
$$
由 (3.16) 或 $[T_{ij},\eta^+]=0$，每个 $T_{ij}$ 都湮灭此态，所以 (3.1) 也湮灭它。其余方向上 $\mathcal C\ge2M$。与 (3.7)、(3.15) 合用即得唯一性和 (3.2) 的下界。

式 (3.15) 给出了算子不等式 $H(0)\ge c g\mathcal C/(ML^2)$。由于 $T_{ij}$ 与三个赝自旋生成元均对易，$H(0)$ 保持赝自旋分解。由式 (3.16)–(3.17)，在总赝自旋为 $M/2-r$ 的每个扇区内，能量至少为 $cgr/L^2$。因此在 $L^2E/g$ 的固定能窗中，赝自旋亏损的上界与填充率无关。

#### 3.6.1 长波试探态与填充因子

利用 $\Omega_k$ 在上自旋空间的约化态恰为 $\binom{M}{k}^{-1}I$。展开均匀 $k$ 元子集的一点和两点占据数，在任意正交基中得到
$$
 \|\mathrm d\Gamma_\uparrow(A)\Omega_k\|^2
   =\frac{k(M-k)}{M(M-1)}\operatorname{tr}(A^\dagger A)
     +\frac{k(k-1)}{M(M-1)}|\operatorname{tr}A|^2 . \tag{3.18}
$$
对非对角矩阵元，只有反向跳回时迹才非零，相应系数是指定一处占据、另一处为空的概率。对角部分由指定两处同时占据的概率给出。这个推导也适用于非厄米 $A$。

在物理轨道上取 $D_{xx}=\exp(2\pi i r_1/L)$，在带内取 $A=P_0 D P_0|_{\mathcal K}$。平移对称性给出 $\operatorname{tr}A=0$。由 (3.4) 的指数衰减，
$$
 \|[D,P_0]\|_{\rm HS}^2
 =\sum_{x,y}|D_{xx}-D_{yy}|^2 |(P_0)_{xy}|^2
 \le C M/L^2 .
$$
这里使用环距离上的 Lipschitz 界。于是 $\|A\|_{\rm HS}^2=M-\|(I-P_0)DP_0\|_{\rm HS}^2\ge M/2$。另外，令 $F_x=|f_x\rangle\langle f_x|$，则
$$
 \sum_x\|[F_x,A]\|_{\rm HS}^2\le C M/L^2 .
$$
因为 $(A-D_{xx})f_x=P_0[D,P_0]|x\rangle$，对 $A^\dagger$ 同理，把 $[F_x,A]$ 展成两个秩一项即可。

现在 $\psi_A=\mathrm d\Gamma_\uparrow(A)\Omega_k$ 非零并正交于基态，且 $R(F_x,F_x)\psi_A=\mathrm d\Gamma_\uparrow([F_x,A])\Omega_k$。用 (3.18) 后，分子与分母中全部填充因子精确相消，故
$$
 \frac{\langle\psi_A,H(0)\psi_A\rangle}{\|\psi_A\|^2}
 =\frac{g}{2}\,\frac{\sum_x\|[F_x,A]\|_{\rm HS}^2}{\|A\|_{\rm HS}^2}
 \le C g/L^2 .
$$
这就证明了式 (3.2) 在平衡扇区中的结论。迹恒等式 (3.18) 还将给出有限扭角下变分能量对填充率的依赖。

### 3.7 两条路径给出全磁通区间的下界

对 $(x,y)\in\mathcal F$，(3.8) 在起点的相位都是 1，第一套向量在两条路径上相同。第二套的两个终点恰差 $e^{2i\theta}$。将两个 $B_{xy}^{(j)}$ 相减，第一套的跃迁完全消掉，第二套跃迁前的因子模为 $2|\sin\theta|$。把终点与起点从单位向量换回 $f^-$，再用 (3.14)，得到
$$
 \sin^2\theta\sum_{(x,y)\in\mathcal F}
   \|\mathrm d\Gamma_\downarrow(|\bar f_y^-\rangle
               \langle\bar f_x^-|)\psi\|^2
 \le CML^2\mathcal D+CM^2L^2 e^{-cL}\sin^2\theta . \tag{3.19}
$$
式 (3.19) 对扭角引起重排的电子对数没有限制。要据此估计能量，还需确定 $\mathcal F$ 中保留了多少跃迁权重。

**远距离跃迁的权重下界。** 置 $v_x=\bar f_x^-$，$A_{yx}=c^\dagger(v_y)c(v_x)$。对所有点对求和，(3.5) 和 (3.16) 的单自旋计算给出
$$
 \sum_{x,y}\|A_{yx}\psi\|^2=k(M-k+1).
$$
若 $k\le M/2$，右边至少 $Mk/2$。固定 $x$ 时，未被选入 $\mathcal F$ 的 $y$ 不超过 $2L(2L/32+1)\le M/4$ 个（$L$ 充分大）。每个这样的项至多为 $\|c(v_x)\psi\|^2$。由 $\sum_x\|c(v_x)\psi\|^2=k$，选中的点对至少留下 $Mk/4$。

若 $k>M/2$，用反对易关系
$$
 c^\dagger(v_y)c(v_x)=\langle v_x,v_y\rangle I-c(v_x)c^\dagger(v_y).
$$
右边第二项是 $M-k$ 个空穴的同类跃迁，指标颠倒，使用共轭标架。直接计算也有 $\sum_x\|c(v_x)c^\dagger(v_y)\psi\|^2=(k+1)\|c^\dagger(v_y)\psi\|^2$，对 $y$ 求和得 $(k+1)(M-k)$。$\mathcal F$ 关于两点交换对称。由上段，空穴项至少留下 $M(M-k)/4$ 的平方和。第一项在 $\mathcal F$ 上由 (3.4) 至多为 $C e^{-cL}$，其总平方和至多为 $CM^2e^{-cL}$。用 $\|a-b\|^2\ge\|b\|^2/2-\|a\|^2$ 后，两种情形合并为
$$
 \sum_{\mathcal F}\|A_{yx}\psi\|^2
 \ge c M\min(k,M-k). \tag{3.20}
$$

将 (3.20) 代回 (3.19)。每个允许的填充都有 $\min(k,M-k)\ge1$，故指数小余项可一致吸收，包括任意接近 $\pi\mathbb Z$ 的角度。结合 (3.7)，得到
$$
 \langle\psi,H(\theta)\psi\rangle
 \ge c g\,\frac{\min(k,M-k)}{L^2}\sin^2\theta .
$$
因 $M=L^2$，$\min(k,M-k)/M\asymp\nu(1-\nu)$，且 $|\sin\theta|\asymp d(\theta)$，所求下界成立。

### 3.8 任意扭角下的变分上界

令 $\theta=\pi n+\delta$，$|\delta|=d(\theta)\le\pi/2$。对两套单粒子空间分别作格点相位变换 $e^{\mp i\delta r_1/L}$。这只改变单粒子基和每个 $f_x^\pm$ 的无关整体相位，不改变多体能级。两投影在同一动量网格 $(2\pi j+\pi n e_1)/L$ 上分块，对应块为 $P(p\pm\delta e_1/L)$。故变换后的正交投影 $P',P''$ 满足
$$
 \|P'-P''\|\le C|\delta|/L .
$$
存在把 $\operatorname{ran}P''$ 送到 $\operatorname{ran}P'$ 的酉算子 $W$，$\|W-I\|\le C|\delta|/L$。令 $K=P'P''+(I-P')(I-P'')$，则 $K-I=(P'-P'')(2P''-I)$ 且 $K^\dagger K=I-(P'-P'')^2$。大 $L$ 下 $K$ 可逆，其模与 $P''$ 对易。取 $W=K(K^\dagger K)^{-1/2}$ 即得上述范数界和映射性质。

在这组规范中将两个空间按 $W$ 对齐。记
$$
 A_x=P'|x\rangle\langle x|P'-W P''|x\rangle\langle x|P'' W^\dagger .
$$
这是同一带内空间上的秩至多二的矩阵。由上式和 (3.10)，
$$
 \|A_x\|_{\rm HS}\le C|\delta|/L,\qquad
 |\operatorname{tr} A_x|=|p_x^+-p_x^-|\le C e^{-cL}|\sin\theta|.
$$
在对齐后的两空间取 $\Omega_k$ 作为试探态。由于 $R(B,B)\Omega_k=0$，每个密度差作用于它等于 $\mathrm d\Gamma_\uparrow(A_x)\Omega_k$。代入 (3.18)，
$$
 E_k(\theta)\le C g\left[
   \nu(1-\nu)\frac{M\delta^2}{L^2}+M e^{-cL}\sin^2\theta\right].
$$
用 $M=L^2$ 和 $\nu(1-\nu)\ge (M-1)/M^2$ 吸收第二项，得到 (3.3) 的上界。特别地 $\delta=0$ 时该试探态是精确零模。此证明没有用到无限格上可全局平滑选取的单带规范。

### 3.9 自旋不平衡、直接投影与配对长程序

**只固定总粒子数。** 对这里两个具体模型，带投影的对角元在动量反演下不变，因而 $p_x^+=p_x^-=p_x$。令 $p_{\min}=\min_x p_x$，则局域密度差 $D_x$ 的可能本征值为 $0,\pm p_x$。所以 $D_x^2=p_x|D_x|\ge p_{\min}|D_x|$，由 (3.5)，
$$
 H(\theta)\ \ge\ \frac{g p_{\min}}2 |N_\uparrow-N_\downarrow|
 \tag{3.21}
$$
在每一固定粒子数扇区成立。此处只须对各 $D_x$ 分别取同一符号的不等式 $|D_x|\ge\pm D_x$ 再求和，不需要它们对易。大 $L$ 下 $p_{\min}\ge c>0$。因此固定总数 $2k$ 时，任何不平衡扇区的能量都至少为 $c g$。而 (3.3) 的尺度至多为常数乘 $g$，故降低常数就得到对全体扇区的下界，上界仍由平衡扇区提供。(3.2) 同理。定理 3.1 证毕。

零场时 $p_x=1/2$，(3.21) 在每个扇区还给出精确最低能量 $g|N_\uparrow-N_\downarrow|/4$。先取多出的同一自旋粒子，此时另一自旋为空，由 $\bar n_x^2=p_x\bar n_x$ 知等号成立。再用与 $H(0)$ 对易的 $\eta^+$ 加到指定粒子数即可。初态可取正交基中占据固定轨道的 Slater 态，只要最终每个自旋不超过 $M$，就有足够的空轨道使所得态非零。因而最小的不平衡激发与 (3.2) 的中性集体激发有不同的尺度。

**直接投影的吸引项所引起的能量变化。** 将上述估计用于固定总粒子数的 $H_4(\theta)=-g\sum_x\bar n_{x\uparrow}\bar n_{x\downarrow}$ 时，需计入前面求得的一体修正，
$$
 H(\theta)=H_4(\theta)+\frac g2\sum_x p_x
                    (\bar n_{x\uparrow}+\bar n_{x\downarrow}).
$$
当 $p_x\equiv1/2$ 时，末项在 $2k$ 电子空间上恒为 $gk/2$。因此，式 (3.2) 适用于两种直接投影模型。对模型 II 和偶数边长的模型 I，式 (3.3) 也适用于 $E_4(\theta)-E_4(0)$。这里 $E_4$ 表示 $H_4$ 在所选粒子数扇区中的基态能量。

在奇数边长的模型 I 中，[轨道权重偏差](#sec-2)满足 $|\delta_L|\le C e^{-cL}$ 且 $\delta_L(\pi)\ne0$，故 $|E_4(\theta)-E_4(0)-E_k(\theta)|\le gk|\delta_L(\theta)|$。在 $\theta=\pi$ 处，$H$ 的配对零模在每种自旋上的局域占据期望为 $\nu p_x$，前面的变分估计给出
$$
 E_4(\pi)-E_4(0)\le -2g k\,\delta_L(\pi)^2<0.
$$
在这个扭角下，式 (3.3) 的上下界都等于零，因而无法通过改变常数来吸收上述绝对误差。

**配对长程序和零温刚度。** 在零磁通下记 $\bar a_x^\dagger,\bar c_x^\dagger$ 为两个自旋在投影物理轨道上的产生算符。由 (3.5)，$\sum_x\bar a_x^\dagger\bar c_x^\dagger=\eta^+$。故配对关联矩阵 $\langle\bar a_x^\dagger\bar c_x^\dagger\bar c_y\bar a_y\rangle$ 在归一化常向量上的期望为
$$
 \frac{\langle\eta^+\eta^-\rangle}{2M}=\frac{k(M-k+1)}{2M}.
$$
固定内部填充时它随面积增长。这是已知配对态的非对角长程序。有限环面零场基态唯一，投影随角度解析，可在零附近把单粒子空间解析地对齐。所以 $E_k''(0)$ 存在。式 (3.3) 给出 $E_k''(0)\asymp g\nu(1-\nu)$，若改用配对扭角取导则多除以 4。此处讨论的是零温、固定粒子数的静态扭转能量。它不单独给出有限温度的临界点，也不证明带有任意残余色散和带间散射的模型具有相同性状。

[小环面计算](../../supplementary/Flat-band-superconductivity/checks/README.md)比较了两种自旋扭角的选择。若让两种自旋的电子反向扭转，两条能带始终互为共轭，配对态在所有角度都是零模。同向扭转时则只留下式 (3.3) 给出的零能点。为确定零扭角处的精确曲率和最低中性激发的能量，下面计算单对色散。

<a name="sec-4"></a>

## 4. 单对色散与最低激发的动量

在零扭角下，赝自旋亏损为一的扇区可由两个自旋各有一个电子的情形来研究。记单对空间中配对基态之上的能隙为 $\Delta_1(0)$。采用 [Gao、Han、Khalaf 附录 B 式 (B1)–(B3)](https://arxiv.org/pdf/2506.18969v4#page=10) 的原胞坐标。这里 $q$ 表示一对电子的总动量，沿第 $j$ 个原胞基矢平移一格所得的相位为 $e^{iq_j}$，其中 $q\in\Gamma_L=(2\pi/L)(\mathbb Z/L\mathbb Z)^2$。若改用[另一组棋盘格坐标](#sec-2)，则 $q_1=p_x-p_y,\ q_2=p_x+p_y$，因而 $|q|^2=2|p|^2$，允许的动量网格也要随之变换。

对模型 I 和 $\xi=1$ 的模型 II，只要 $L\ge3$，单对第一正能级就恰好由四个最短非零动量各贡献一个态。这四个动量构成第一动量星，
$$
 q=\pm(2\pi/L)e_1,\quad \pm(2\pi/L)e_2 .
$$
将最低支的能量记为 $g\varepsilon_L(q)$。以 $g$ 为单位，无限体积下的色散在原点附近展开为
$$
 \varepsilon(q)=a|q|^2+b(q_1^4+q_2^4)+c q_1^2q_2^2+O(|q|^6).
 \tag{4.1}
$$
有限动量网格引起的误差指数小。因此要将能隙算到 $L^{-4}$ 阶，只需沿坐标轴的两个展开系数，
$$
 \boxed{\displaystyle
 \frac{\Delta_1(0)}g
 =\varepsilon_L(2\pi e_1/L)
 =\frac{4\pi^2 a}{L^2}+\frac{16\pi^4 b}{L^4}+O(L^{-6}).}
 \tag{4.2}
$$

| 模型 | $a$ | $b$ | $c$ | $4\pi^2 a$ | $16\pi^4 b$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | $0.0429025156443$ | $-0.0030391694380$ | $-0.0033837746794$ | $1.6937234288841$ | $-4.7366837192066$ |
| II，$\xi=1$ | $1/16$ | $-7/768$ | $-1/64$ | $\pi^2/4$ | $-7\pi^4/48$ |

模型 I 中 $a=\mathbf K(1/9)/(12\pi)$，完全椭圆积分 $\mathbf K$ 的自变量采用参数约定。下面将推导三个系数的精确级数。模型 II 取其他固定的 $\xi\ne0$ 时，充分大的 $L$ 下，最低正能量仍在这四个动量处取得。由[赝自旋对称性](#sec-3)，将这些态升至任意 $1\le k<M$ 的填充，能量都保持不变。为了与更大赝自旋亏损的态比较，还需要估计相应的本征矩阵。

### 4.1 单对问题的双轨道配对矩阵

取 $P=P_0$、$\mathcal K=\operatorname{ran}P$。对 $x=(R,\alpha)$，仍记 $f_x=P|x\rangle$、$F_x=|f_x\rangle\langle f_x|$。将 $v\otimes\bar w$ 等同于 $|v\rangle\langle w|$，在 $\operatorname{End}\mathcal K$ 上取内积 $(A|B)=\operatorname{tr}(A^\dagger B)$。密度差对矩阵的作用就是与 $F_x$ 取对易子。利用 $P_{xx}=1/2$ 和 $\sum_x F_x=I$，有
$$
 \frac{H(0)}g A=\frac12\sum_x[F_x,[F_x,A]]
 =\frac12 A-\sum_x F_x(F_x|A).
$$
记 $Vv=\sum_x v_x F_x$。则 $H(0)/g=I/2-VV^\dagger$，而 $G=V^\dagger V$ 的矩阵元为 $|P_{xy}|^2$，行和为 $1/2$。在格点振幅 $v_{R,\alpha}=e^{iq\cdot R}v_\alpha$ 上，$G$ 的符号为
$$
 \begin{aligned}
 h_{\alpha\beta,L}(q)
 &=\sum_d e^{iq\cdot d}|P_{(0,\alpha),(d,\beta)}|^2\\
 &=\big\langle P_{\alpha\beta}(p+q)P_{\beta\alpha}(p)\big\rangle_L,\qquad
 \langle f\rangle_L=M^{-1}\sum_{p\in\Gamma_L} f(p).
 \end{aligned}
 \tag{4.3}
$$
第二行用 $P_{(0,\alpha),(d,\beta)}=\langle e^{-ip\cdot d}P_{\alpha\beta}(p)\rangle_L$。这正是 [Herzog-Arbeitman 等人的式 (12)–(14)](https://arxiv.org/pdf/2209.00007#page=3) 中的配对矩阵。由于 $P_{BB}(p)=1-P_{AA}(p)$ 且两者平均相同，两个对角元相等。写成
$$
 h_L(q)=\begin{pmatrix}u_L(q)&\overline{z_L(q)}\\z_L(q)&u_L(q)\end{pmatrix},
 \quad \lambda_{\pm,L}=u_L\pm|z_L|,\qquad
 \varepsilon_L=\tfrac12-\lambda_{+,L},\quad
 \varepsilon_L^{\rm hi}=\tfrac12-\lambda_{-,L}.
 \tag{4.4}
$$
每个总动量块维数为 $M$，谱包含这两个数和 $M-2$ 个 $1/2$，均以 $g$ 为单位。若某个 $\lambda$ 为零，相应能量也并入 $1/2$。这是 $V$ 在该动量块中只有两列的直接结果。$q=0$ 处 $\lambda_+=1/2$，零态为 $I/\sqrt M$。

### 4.2 最低支的波函数与轨道相位

两模型分别取
$$
 \omega_A=0,\qquad
 \omega_B=\omega=
 \begin{cases}
 (1/2,1/2)&\text{模型 I},\\
 (0,0)&\text{模型 II}.
 \end{cases}
$$
令 $U(p)=\operatorname{diag}(1,e^{ip\cdot\omega})$，将投影写成
$$
 \widetilde P(p)=U(p)^\dagger P(p)U(p)
 =\tfrac12(I-\boldsymbol n(p)\cdot\boldsymbol\sigma).
$$
写 $p=(x,y)$，$c_x=\cos(x/2),\ s_x=\sin(x/2)$，$c_y,s_y$ 同理。代入[两个 Bloch 投影](#sec-2)得到下式，其中模型 I 的 $\boldsymbol B$ 已改用变换后的轨道基底。
$$
 \begin{aligned}
 \boldsymbol B&=\sqrt2(-2c_xc_y,\,2s_xs_y,\,\cos x-\cos y),\\
 D^2&=|\boldsymbol B|^2=6+\cos 2x+\cos 2y,\qquad
 \boldsymbol n_{\rm I}=\boldsymbol B/D,\\
 \boldsymbol n_{\rm II}&=(-\sin\alpha,-\cos\alpha,0),\qquad
 \alpha=\xi(\cos x+\cos y).
 \end{aligned}
 \tag{4.5}
$$
模型 I 的前两个分量对任一坐标平移 $2\pi$ 变号。以下所有含 $p+q$ 的式子都用同一个实数提升，先作加法再代入 (4.5)。整个内积 $\boldsymbol n(p+q)\cdot\boldsymbol n(p)$ 关于 $p$ 仍然周期。

记 $r_L(q)=e^{-iq\cdot\omega}z_L(q)$，则 $r_L$ 是实数。事实上 $\widetilde P_{BA}(-p)=\widetilde P_{BA}(p)$，在 (4.3) 的去相位乘积中作 $p\mapsto-p-q$ 就得到复共轭。只要 $r_L(q)\ge0$，顶本征向量可取 $(1,e^{iq\cdot\omega})/\sqrt2$，从而
$$
 \boxed{\displaystyle
 \varepsilon_L(q)=\frac12-\frac12
 \big\langle\operatorname{tr}\widetilde P(p+q)\widetilde P(p)\big\rangle_L
 =\frac18\big\langle|\boldsymbol n(p+q)-\boldsymbol n(p)|^2\big\rangle_L .}
 \tag{4.6}
$$
当 $r_L(q)<0$ 时，右端给出另一支。下面将证明，若 $L\ge3$，则在整个代表域 $|q_j|\le\pi$ 内，模型 I 和 $\xi=1$ 的模型 II 都满足 $r_L(q)\ge0$。对任意固定 $\xi\ne0$，式 (4.6) 在原点附近仍给出最低支。

**归一化的本征矩阵。** 令 $\mathcal D(q)_{xx}=e^{iq\cdot(R_x+\omega_{\alpha_x})}$。在 $r_L(q)\ge0$ 且 $\lambda_{+,L}>0$ 时，最低支有单位本征矩阵
$$
 A_L(q)=\frac{P\mathcal D(q)P|_{\mathcal K}}{\sqrt{2M\lambda_{+,L}(q)}} .
 \tag{4.7}
$$
这是将轨道本征向量送入 $V$ 再归一化。不同动量的 $A_L(q)$ 彼此正交，$A_L(0)=I/\sqrt M$。对 $q=2\pi n/L$，记 $Q_n=P\operatorname{diag}(e^{iq\cdot R_x})P|_{\mathcal K}$。在原点附近一致地有
$$
 \|A_L(q)\|_{\rm op}\le C M^{-1/2},\qquad
 \|\sqrt M A_L(q)-Q_n\|_{\rm op}\le C|q|,\qquad
 \|A_L(q)-Q_n/\sqrt M\|_{\rm HS}\le C|q|.
$$
这只用到两组相位差至多 $C|q|$ 和 (4.6) 给出的 $2\lambda_{+,L}=1-O(|q|^2)$。模型 I 中，$Q_n/\sqrt M$ 在 Hilbert–Schmidt 范数下逼近 $A_L(q)$，但若直接用它的 Rayleigh 商计算二次色散系数，就会漏掉两轨道之间的一阶相对相位。

### 4.3 第一动量星与其余能级的分离

取 $t=2\pi/L$，$s=\sin(\pi/L)$，$S_q=\sin^2(q_1/2)+\sin^2(q_2/2)$。对 $L\ge3$，除原点和第一星外，$S_q\ge2s^2$。若两个坐标都非零，这是直接的。若只有一坐标非零且至少有两个网格步，则 $L\ge4$，且 $\sin^2(2\pi/L)=4s^2\cos^2(\pi/L)\ge2s^2$。

#### 模型 I

先确定 (4.6) 的适用范围。用半角积化和差，令 $Y_j=\cos(p_j+q_j/2)$，有
$$
 r_L(q)=\left\langle
 \frac{\cos(q_1/2)\cos(q_2/2)+Y_1Y_2}{D(p)D(p+q)}
 \right\rangle_L .
 \tag{4.8}
$$
偶数 $L$ 时第二项在 $p_1\mapsto p_1+\pi$ 下变号，故平均为零。奇数 $L$ 时，把 $1/[D(p)D(p+q)]$ 的两个因子分别按 $(\cos2p_1+\cos2p_2)/6$ 及其平移量展开。总次数 $j$ 的项绝对值至多 $3^{-j}/6$，因为两个 $(1-z)^{-1/2}$ 的系数卷积恒为 1。乘 $Y_1Y_2$ 后，两个频率都是奇数，绝对值之和至多 $2j+2$。在网格上平均非零要求两频率均为 $L$ 的倍数，故 $j\ge L-1$。第二项总贡献的绝对值至多 $3^{1-L}/4$。第一项至少为 $\sin^2(\pi/(2L))/8$，严格更大。对 $L=3$ 比较 $1/32$ 与 $1/36$ 即可，对 $L\ge5$ 用 $\sin(\pi/(2L))\ge1/L$ 和 $3^{L-1}>2L^2$。这证明 $r_L\ge0$，且在第一星严格为正。式 (4.5)–(4.6) 在坐标交换和单坐标反射下不变，所以四处能量严格相等。

**排除其他动量。** 这段估计中用 $K_{\alpha\beta}(d)=P_{(0,\alpha),(d,\beta)}$ 表示有限环面上的投影核。在 $I/2-G$ 中，每条无向边贡献权重 $|K_{\alpha\beta}(d)|^2$ 乘端点振幅差的模平方。先保留同轨道的正方格近邻边，及从 $B$ 指向 $A$、位移在 $\{0,1\}^2$ 中的四类边。两类的单边权重分别记为 $\kappa_A,\kappa_B$。

由对称性及 $D\le\sqrt8$，
$$
 \sqrt{\kappa_A}
 =|K_{AA}(e_1)|=\frac1{2\sqrt2}
 \left\langle\frac{(\cos x-\cos y)^2}{D}\right\rangle_L
 \ge\frac18.
$$
这里用到 $L\ge3$ 时 $\langle(\cos x-\cos y)^2\rangle_L=1$。令 $I_0,I_1,I_2$ 分别为 $1,\cos x,\cos x\cos y$ 除以 $D$ 后的网格平均。将周期投影 $P_{BA}$ 的四个单项式代入可得
$$
 \kappa_B=(I_0+I_2)^2/4+I_1^2>1/24 .
$$
四个位移给出相同的模，因两个相位 $e^{\pm i\pi/4}$ 正交。严格 Jensen 不等式给出 $I_0>1/\sqrt6$，因 $D^2$ 非常数且平均为 6。又 $D^2=4+2\cos^2x+2\cos^2y$，对 $1/D$ 用拉普拉斯积分后，$I_2$ 的被积函数是正权乘 $\langle\cos x\,e^{-2u\cos^2x}\rangle_{x,L}^2$，故 $I_2\ge0$。

保留的同轨道边在每个动量块给出 $4\kappa_A S_q I$。四类异轨道边给出对角元 $4\kappa_B$，非对角元的模为 $4\kappa_B\cos(q_1/2)\cos(q_2/2)$。由算术几何平均不等式，$1-\cos(q_1/2)\cos(q_2/2)\ge S_q/2$。故
$$
 \varepsilon_L(q)\ge(4\kappa_A+2\kappa_B)S_q>\tfrac7{48}S_q
 \quad(q\ne0),\qquad
 \varepsilon_L^{\rm hi}(q)\ge4\kappa_B .
 \tag{4.9}
$$
在 $q=0$，高支更有 $\varepsilon_L^{\rm hi}(0)\ge8\kappa_B>1/3$。

再对第一星作上界。由 $D\ge2$ 及
$|\boldsymbol B'-\boldsymbol B|^2=(D'-D)^2+D'D|\boldsymbol n'-\boldsymbol n|^2$，其中撇号表示动量平移 $te_1$，得到
$$
 \begin{aligned}
 \varepsilon_L(te_1)
 &\le\frac1{32}\big\langle|\boldsymbol B'-\boldsymbol B|^2\big\rangle_L\\
 &=\frac{16\sin^2(t/4)+4\sin^2(t/2)}{32}
 =\frac{1+\sec^2(t/4)}8\,s^2\le\frac7{24}s^2 .
 \end{aligned}
$$
第二行用 (4.5) 分别对 $y$ 和 $x$ 平均。该上界小于 $1/3$，也严格小于 (4.9) 对所有其余非零动量的下界。第一星的每个最低本征值都是单重，故总重数为四。

#### 模型 II

式 (4.3) 在两个坐标上分离。对任意 $\xi$，
$$
 \begin{aligned}
 F_L(v)&=\frac1L\sum_{j=0}^{L-1}
 \cos\!\left(2\xi\sin(v/2)\sin(2\pi j/L+v/2)\right),\\
 u_L&=\tfrac14,\quad z_L=\tfrac14 F_L(q_1)F_L(q_2),\qquad
 \varepsilon_L(q)=\tfrac14(1-|F_L(q_1)F_L(q_2)|).
 \end{aligned}
 \tag{4.10}
$$
指数和的虚部因 $p\mapsto-p-v$ 消失。取 $\xi=1$ 和 $L\ge3$，正弦在该网格上的均方为 $1/2$。用 $|w|\le2$ 时
$\tfrac12\sin^2(1)w^2\le1-\cos w\le w^2/2$，得到
$$
 \sin^2(1)\sin^2(v/2)\le 1-F_L(v)\le\sin^2(v/2).
$$
上界在 $v\ne0$ 时严格，故 $0<F_L(v)<1$。若 $v$ 距原点至少两个网格步，则 $1-F_L(v)\ge2\sin^2(1)s^2>s^2$。若两坐标都非零，乘积严格小于任一因子。故最大非平凡乘积只在第一星取得，且高支至少为 $1/4$。这就证明 (4.2) 中的精确取值和四重性。

**最小尺寸。** $L=2$ 时模型 I 在 $q=0,(\pi,0),(0,\pi),(\pi,\pi)$ 的两个分支依次为 $(0,1/4),(1/4,1/4),(1/4,1/4),(3/8,3/8)$，所以隙为 $g/4$，重数五。模型 II 在 $\xi=1$ 时由 $F_2(\pi)=\cos2$ 得到隙 $g(1-|\cos2|)/4$，重数二。

### 4.4 色散的二次项与四次项

以 $\langle\cdot\rangle$ 表示 $[0,2\pi]^2$ 上除以 $(2\pi)^2$ 的积分。在 (4.3) 中将网格平均替换为积分，所得两个本征值的误差均为 $O(e^{-\mu L})$，对所有允许的 $q$ 一致。事实上[投影的解析性](#sec-2)给出固定复带中的统一界，实平移 $q$ 不改变该界。网格平均只多保留两个频率都是 $L$ 的倍数的傅里叶系数。对指数尾求和，再用厄米矩阵本征值的扰动界即可。

在原点附近对 (4.6) 作 Taylor 展开。分部积分时两因子的边界符号相同，边界项抵消。利用反射与坐标交换对称性，得到
$$
 \begin{aligned}
 \varepsilon(q)&=\tfrac18\langle|(q\cdot\nabla)\boldsymbol n|^2\rangle
 -\tfrac1{96}\langle|(q\cdot\nabla)^2\boldsymbol n|^2\rangle+O(|q|^6),\\
 a&=\tfrac18\langle|\boldsymbol n_x|^2\rangle,\qquad
 b=-\tfrac1{96}\langle|\boldsymbol n_{xx}|^2\rangle,\qquad
 c=-\tfrac1{16}\langle|\boldsymbol n_{xy}|^2\rangle .
 \end{aligned}
 \tag{4.11}
$$
下标指偏导。混合项用到了 $\langle\boldsymbol n_{xx}\cdot\boldsymbol n_{yy}\rangle=\langle|\boldsymbol n_{xy}|^2\rangle$。

**模型 I 的积分化简。** 令 $X=\cos 2x,\ Y=\cos 2y,\ S=6+X+Y$，并记 $J=\langle S^{-1}\rangle,\ Q=\langle S^{-2}\rangle$。有
$$
 \boxed{\displaystyle
 a=\frac J4,\qquad b=-\frac{39Q/2-7J/4}{96},\qquad
 c=-\frac{29Q/2-9J/4}{16}.}
 \tag{4.12}
$$
先由 (4.5) 算得
$$
 |\boldsymbol n_x|^2
 =\frac{2-X-\cos x\cos y}{S}-\frac{1-X^2}{S^2}.
$$
含 $\cos x\cos y$ 的项在 $x\mapsto x+\pi$ 下平均为零。用
$$
 \langle(1-X^2)\partial_X f(X,Y)\rangle=\langle X f(X,Y)\rangle
 \tag{4.13}
$$
处理末项，得到 $\langle|\boldsymbol n_x|^2\rangle=2J$。式 (4.13) 就是对 $\partial_x[\sin(2x)f(X,Y)]$ 积分。

计算四次项时，置 $U=1-X^2,\ V=1-Y^2$。对 $\boldsymbol n=S^{-1/2}\boldsymbol B$ 求两次导数，略去在 $x$ 或 $y$ 平移 $\pi$ 后变号的项，得到
$$
 \begin{aligned}
 \langle|\boldsymbol n_{xx}|^2\rangle
 &=\left\langle\frac{5/4+X}{S}+\frac{4X^2-16X}{S^2}
       +\frac{(2X-20)U}{S^3}-\frac{3U^2}{S^4}\right\rangle,\\
 \langle|\boldsymbol n_{xy}|^2\rangle
 &=\left\langle\frac1{4S}+\frac{(2-Y)U+(2-X)V}{S^3}
       -\frac{3UV}{S^4}\right\rangle .
 \end{aligned}
$$
第一行可先用 $f=S^{-1/2}$，将平方展开后含 $\partial_x|\boldsymbol B_x|^2$ 的项分部积分，得到
$\langle f^2|\boldsymbol B_{xx}|^2+(2f_x^2-4ff_{xx})|\boldsymbol B_x|^2+f_{xx}D_{xx}\rangle$。再反复用 (4.13)，上面两行分别化为
$$
 \left\langle\frac{5/4+X}{S}+\frac{5/2-6X-X^2}{S^2}\right\rangle,\qquad
 \left\langle\frac1{4S}+\frac{-2X+XY/2}{S^2}\right\rangle .
$$
代入 $\langle X/S^2\rangle=(J-6Q)/2$，$\langle X^2/S^2\rangle=Q+\langle X/S\rangle$ 和 $\langle XY/S^2\rangle=17Q-3J$ 即得 (4.12)。最后一个恒等式来自 $(X+Y)^2=(S-6)^2$。

两个积分均可用正项级数复算。由 $(X+Y)^{2j}$ 的常数项为 $\binom{2j}{j}^2/4^j$，奇数次平均为零，有
$$
 w_j=\frac{\binom{2j}{j}^2}{144^j},\qquad
 J=\frac16\sum_{j\ge0}w_j=\frac{\mathbf K(1/9)}{3\pi},\qquad
 Q=\frac1{36}\sum_{j\ge0}(2j+1)w_j .
$$
这里 $\mathbf K(m)=\int_0^{\pi/2}(1-m\sin^2 u)^{-1/2}\,du$。逐项展开就给出上式，且 $w_{j+1}/w_j<1/9$。

**模型 II 的完整极限色散。** 令 $J_0(z)=\langle\cos(z\sin x)\rangle_x$ 为零阶贝塞尔函数。由 (4.10)，
$$
 \begin{aligned}
 \varepsilon(q)&=\tfrac14\left(1-
 \left|J_0(2\xi\sin(q_1/2))J_0(2\xi\sin(q_2/2))\right|\right),\\
 a&=\xi^2/16,\qquad b=-\xi^2/192-\xi^4/256,\qquad c=-\xi^4/64.
 \end{aligned}
$$
对固定 $\xi\ne0$，$|J_0(z)|<1$ 对任意实 $z\ne0$ 成立，因为单位复数 $e^{iz\sin x}$ 的相位非常数。故极限色散只在原点为零。在原点小邻域内可将 $\varepsilon(q)$ 夹在 $(1\pm1/4)a|q|^2$ 之间，邻域外有统一正下界。第二星起 $|q|^2\ge2t^2$，故计入指数小网格误差后，(4.2) 与四重性对每个固定 $\xi\ne0$ 和充分大的 $L$ 仍成立。

**缩放能量有界的单对能级。** 两模型都满足 $\varepsilon_L(q)\ge c_0|q|^2$ 及 $\varepsilon_L^{\rm hi}(q)\ge c_0$，其中 $|q_j|\le\pi$，$c_0>0$ 与充分大的 $L$ 无关。前者对模型 I 来自 (4.9)，对模型 II 来自刚才的邻域划分。故 $L^2 E/g$ 有界的单对能级只能来自 $q=2\pi n/L$ 中有界的整数向量 $n$，每个这样的 $n$ 贡献一个态。由 (4.1)，
$$
 L^2\varepsilon_L(2\pi n/L)
 =4\pi^2a |n|^2+\frac{16\pi^4}{L^2}
 \big[b(n_1^4+n_2^4)+c n_1^2n_2^2\big]+O_n(L^{-4}).
$$
因此在极限谱中，$4\pi^2 a\,m$ 的重数是 $n_1^2+n_2^2=m$ 的有序带符号整数解数。取任意不在极限谱上的固定上端点，以下所有能级连同重数都由这一列给出。有限尺寸的四次项可以拆分同一 $m$ 下不同对称轨道的能量。

### 4.5 量子度规、配对逆质量与刚度

以每自旋一条下带计算，最小量子度规的布里渊区平均为
$$
 \mathcal G_{ij}^{\min}
 =\tfrac12\left\langle\operatorname{tr}
    (\partial_i\widetilde P)(\partial_j\widetilde P)\right\rangle
 =\tfrac14\langle\partial_i\boldsymbol n\cdot\partial_j\boldsymbol n\rangle
 =2a\delta_{ij}.
$$
这里已取到最小值。若将 $\omega$ 再改为 $\omega+d$，$BA$ 元多出 $e^{-ip\cdot d}$。度规的线性修正因 $\widetilde P_{BA}(p)$ 为偶函数而积分为零，剩下的增量是 $\langle|\widetilde P_{BA}|^2\rangle d_i d_j$，为半正定矩阵。嵌入只把配对矩阵作酉共轭，其本征值不变。模型 I 若直接用周期嵌入下的度规代替最小值，就会高估坐标轴上的曲率。

按 [Herzog-Arbeitman 等人的式 (E18)–(E23)](https://arxiv.org/pdf/2209.00007#page=40)，配对能量的二次系数为 $g\mathcal G^{\min}/N_L$，这里有效轨道数 $N_L=2$。逆质量取配对总动量的二阶导数，故
$$
 (m_{\rm pair}^{-1})_{ij}=2ga\,\delta_{ij}=g\mathcal G^{\min}_{ij}.
$$
模型 I 的 $(m_{\rm pair}^{-1})_{11}/g=0.0858050312886\ldots$，与 [Gao 等图 2 后的数值](https://arxiv.org/pdf/2506.18969v4#page=4) 一致。模型 II 每方向为 $\xi^2/8$，两个方向的迹为 $\xi^2/4$。

**电子扭角下的能量曲率。** 记 $C_{k,L}=E_k''(0)$，其中 $E_k$ 是密度差平方和在平衡扇区中的最低能量，求导变量是电子绕行一周的总扭角。当单对的零场基态非简并时，有精确的有限尺寸公式
$$
 C_{1,L}=\frac g{L^2}\langle|\boldsymbol n_x|^2\rangle_L .
 \tag{4.14}
$$
为验证 (4.14)，令 $A=\theta/L$，$\delta=Ae_1$。零扭角下基态非简并，故固定 $L$ 时，足够小的扭角下基态仍在总动量为零的分块内。把 (4.3) 中两个投影改为 $P(p+\delta),P(p-\delta)$。去掉 $2\delta\cdot\omega$ 的相位后，非对角元由 $p\mapsto-p$ 可知为实，且在零附近为正。两个对角元之差为 $O_L(A^2)$，因为轨道权重是 $A$ 的偶函数且零场时相等。该差只在 $O_L(A^4)$ 改变顶本征值。

还须计入[平方形式的一体项](#sec-2)。它偏离 $gI/2$ 的部分为 $O_L(A^2)$。二次项在零场单对基态上的期望为零，因为两个轨道的权重之和恒为 1，且基态在两轨道上平均占据相同。故到二阶可用
$g\langle|\boldsymbol n(p+\delta)-\boldsymbol n(p-\delta)|^2\rangle_L/8$ 计算基态能量，立即得到 (4.14)。这个论证也包括奇数 $L$ 的模型 I。

最后采用 [Wang、Braunstein、Wang 的有限尺寸式 (S3)](https://arxiv.org/pdf/2610.24877#page=16)。这里满带时两自旋局域权重相等，故 $C_{M,L}=0$。在基态唯一的各平衡扇区，取 $\nu=k/M$，得到
$$
 C_{k,L}=g\frac{M}{M-1}\nu(1-\nu)\langle|\boldsymbol n_x|^2\rangle_L
 \ \longrightarrow\ 8ga\nu(1-\nu)
 =4\nu(1-\nu)(m_{\rm pair}^{-1})_{11}.
$$
极限沿填充率收敛的序列取。[Herzog-Arbeitman、Khalaf、Han 的式 (5)、(27)、(54)](https://arxiv.org/pdf/2608.27446#page=5) 以 $\lim C_{k,L}/4$ 定义刚度，[Wu、Li、Yao 的式 (S112)–(S114)](https://arxiv.org/pdf/2608.26245v2#page=26) 采用 $\lim C_{k,L}$。统一扭角约定后，两套量子几何嵌套的刚度公式相符。对配对扭角 $2\theta$ 求二阶导数，所得曲率为对电子扭角 $\theta$ 求导的四分之一。

### 4.6 色散与曲率的数值核对

从仓库根目录运行 `python -B supplementary/Flat-band-superconductivity/checks/dispersion/verify.py`，只依赖 NumPy。[脚本](../../supplementary/Flat-band-superconductivity/checks/dispersion/verify.py)从周期投影做两次离散傅里叶变换，扫描每种模型的 17 个尺寸，逐一计数最低正能级。在 $2\le L\le8$ 的每个动量及更大尺寸的四个代表点上，再用 (4.3) 的直接动量和及适用时的 (4.6) 交叉检查。它还在 $4\pi$ 周期上独立用傅里叶导数复算 (4.11)，并在 $L=2,3,4,5$ 用零总动量的完整单对块差分检查 (4.14)。

本次两种算法的能量及矩阵元最大绝对差小于 $4\times10^{-15}$，三个色散系数最大差小于 $10^{-17}$，对 $A$ 求导的曲率最大差小于 $3\times10^{-10}$，均取 $g=1$。[结果表](../../supplementary/Flat-band-superconductivity/checks/dispersion/gaps.csv)的 `L4_after_leading` 为 $L^4[\Delta_1(0)/g-4\pi^2a/L^2]$，可与 `quartic` 列的 $16\pi^4b$ 比较。上述解析估计已确定相应尺寸范围内的单对重数。要判定这些态能否给出整个第一激发空间，还须控制赝自旋亏损至少为二的所有扇区。

<a name="sec-5"></a>

## 5. 多体能隙与完整低能谱

固定赝自旋下的能量界将比较范围缩小到有限多个赝自旋亏损。对其中每个亏损值，可以先在电子对数固定时计算低能态数目，再用精确升算符恢复任意填充下的谱。

### 5.1 能隙相等与极限谱

记 $H_k$ 为零扭角下两种自旋各有 $k$ 个电子时的[密度差平方和哈密顿量](#sec-3)。为了突出能隙对边长的依赖，以下将原先记作 $\Delta_k(0)$ 的零扭角能隙改记为 $\Delta_k(L)$。下述结论适用于模型 I 和参数为任意固定实数 $\xi\ne0$ 的模型 II。

**定理 5.1（有限尺寸下的精确等隙）。** 存在只依赖模型的尺寸阈值 $L_0$，使得
$$
 \boxed{\ \Delta_k(L)=\Delta_1(L)
 \qquad(L\ge L_0,\quad 1\le k\le M-1).\ } \tag{5.1}
$$
整个第一激发空间恰为单对第一激发空间在 $(\eta^+)^{k-1}$ 下的像。因此重数为四，第一动量星的四个动量各贡献一个态。只固定总电子数 $2k$、允许两种自旋的电子数改变时，能隙与本征空间的结论仍然成立。紧性论证未给出 $L_0$ 的具体数值。

为证明等隙，我们在 $g/L^2$ 尺度的固定能窗中计数全部能级。以 $P_{0\alpha,d\beta}$ 记无限格带投影核，$\alpha,\beta$ 是轨道标号。记配对矩阵 $h_L(q)$ 的无限体积极限为 $K(q)$，以 $Q(n)$ 记整数动量格上的二次型能量。用无量纲色散的 Hessian 矩阵可写为
$$
 K_{\alpha\beta}(q)=\sum_{d\in\mathbb Z^2}
 |P_{0\alpha,d\beta}|^2 e^{iq\cdot d},\qquad
 \varepsilon(q)=\tfrac12-\lambda_{\max}(K(q)),\qquad
 Q(n)=2\pi^2 n^{\mathsf T}\nabla^2\varepsilon(0)n .
 \tag{5.2}
$$
对这里的两条能带，上面求得的色散给出正定二次型 $Q(n)=4\pi^2a|n|^2$。因此 $\omega_*=\min_{n\in\mathbb Z^2\setminus\{0\}}Q(n)=4\pi^2a$，且 $L^2\Delta_1(L)/g\to\omega_*$。

**定理 5.2（完整低能谱）。** 以 $g/L^2$ 为能量单位。取固定的 $0<B<\infty$，使 $B$ 不能写成有限个非零整数动量对应的 $Q$ 值之和。则在 $[0,B]$ 中，$H_k$ 的谱连同重数对 $k$ 一致地收敛到
$$
 \left\{\ \sum_{i=1}^{r}Q(n_i):
 0\le r\le \min(k,M-k),\
 n_i\in\mathbb Z^2\setminus\{0\},\
 \sum_i Q(n_i)\le B\ \right\}. \tag{5.3}
$$
不同动量按无序多重集计数，允许同一动量重复出现。即使能量相同，不同的多重集也分别计数。空集对应唯一零能态。一致收敛是指存在所有允许的 $k$ 共用的尺寸阈值，超过该阈值后两边的能级数相同，按升序配对所得的最大能量误差对 $k$ 一致趋于零。这包括 $k$ 随 $L$ 增长的情形。

固定总赝自旋为 $M/2-r$ 时，式 (5.3) 中只保留恰有 $r$ 个非零动量的项。对每个固定的 $r$，最低能量为 $(r\omega_*+o(1))g/L^2$。因此，在任一固定的有限亏损范围内，充分大 $L$ 时各扇区的最低能量严格递增。

#### 单对激发与多对态的比较

[Herzog-Arbeitman 等](https://arxiv.org/pdf/2209.00007#page=3)已求出单对激发和密度激发的有效哈密顿量。精确升算符保证这支谱在每个内部填充出现，从而得到 $\Delta_k\le\Delta_1$。对于自旋 $1/2$ 海森堡铁磁体，[Nachtergaele、Spitzer 与 Starr](https://arxiv.org/abs/1509.00907)在大盒子中证明了各扇区最低能量的渐近排序，并给出了低能自旋波的计数。这里的投影轨道彼此不正交，多体态是这些轨道张成的单粒子空间的外幂上的矩阵。如[相关谱定理的比较](../../supplementary/Flat-band-superconductivity/低能谱查新.md)所示，若在某个正交基中只保留成对占据的构型，便会遗漏一部分态空间。

先将单对模相乘，构造多对近似本征矩阵。为证明它们穷尽低能空间，还需一致估计两对电子相互靠近的构型所占的权重。得到这一估计后，紧性论证就能把计数问题化为有限个傅里叶模的比较。

### 5.2 从赝自旋亏损到固定粒子数

在零场下带 $\mathcal K=\operatorname{ran}P$ 中，令 $p=\|f_x\|^2=1/2$，$u_x=f_x/\sqrt p$。对 $F_x=|f_x\rangle\langle f_x|$，前面的[投影估计](#sec-2)给出
$$
 \sum_x F_x=I,\quad
 |\langle u_x,u_y\rangle|\le C e^{-c\,d(x,y)}, \tag{5.4}
$$
其中 $d$ 是环面上晶胞的距离。另有有限种重叠模统一大于零的短边，可以连通两种轨道并生成单位平移。

先固定 $r\ge1$，令 $L\to\infty$。作为中间步骤，考虑两种自旋各有 $r$ 个电子的 $H_r$。当 $L$ 充分大时，其赝自旋亏损可以从零取到 $r$。稍后将减去 $H_{r-1}$ 的谱重数，单独取出亏损为 $r$ 的部分。利用 $\bigwedge^r\mathcal K\otimes\overline{\bigwedge^r\mathcal K}\simeq\operatorname{End}(\bigwedge^r\mathcal K)$，将每个态表示为矩阵 $A$，其范数为 Hilbert–Schmidt 范数 $\|\cdot\|_2$。在这一表示下，
$$
 \mathscr H_r A=\frac{H_r}{g}A=
 \frac12\sum_x [\mathrm d\Gamma(F_x),[\mathrm d\Gamma(F_x),A]],
 \qquad
 \mathcal E(A)=\tfrac12\sum_x\|[\mathrm d\Gamma(F_x),A]\|_2^2. \tag{5.5}
$$
令 $N_x=\mathrm d\Gamma(|u_x\rangle\langle u_x|)$ 为占据投影，$b_x=\|[N_x,A]\|_2$，故 $\sum_x b_x^2=2\mathcal E(A)/p^2$。

现在对指定的位移应用[零场下沿路径的跃迁估计](#sec-3)。令
$$
 B_{xy}(A)=[\mathrm d\Gamma(|u_x\rangle\langle u_y|),A].
$$
对任何晶胞位移 $d$，取绝对值最小的坐标代表。固定两端轨道类型，有
$$
 \sum_{x\ {\rm of\ fixed\ type}}\|B_{x,x+d}(A)\|_2^2
 \le C(1+|d|)^2\mathcal E(A). \tag{5.6}
$$
这里 $x+d$ 包括指定的终点轨道类型。选取一条长度至多为 $C(1+|d|)$ 的短边路径，并考察它的所有平移。Cauchy–Schwarz 不等式给出一个路径长度因子，对平移后的路径统计访问次数再给出一个。零扭角下两组投影轨道完全相同，故路径可以经过起点的周期像。无需假定两端轨道的重叠模有正下界。

### 5.3 长波单对模的对易子估计

将前面计算色散时用 $V$ 表示的映射记为 $T$。它把轨道振幅映为单对矩阵。由 $F_x^2=p F_x$，
$$
 \mathscr H_1 C=pC-\sum_x F_x\operatorname{tr}(F_x C)
              =p C-TT^\dagger C,\qquad Tz=\sum_x z_x F_x.
$$
以 $K_L(q)=h_L(q)$ 记 $T^\dagger T$ 的动量分块。在允许的动量网格上，$K_L(q)=K(q)+O(e^{-cL})$。也可直接从周期化的投影核看出这一点。取模平方后，不同周期像之间的交叉项指数小，而各周期像的模平方之和给出式 (5.2) 中的傅里叶符号。

$T^\dagger T$ 的行和为 $p$。在 $q=0$ 处，$K(0)$ 的最大本征值 $p$ 是单重的，本征向量为 $(1,1)^{\mathsf T}$。由式 (5.4)，$K(q)$ 在零附近解析，且 $K(-q)=\overline{K(q)}$，所以相应色散是偶的实解析函数。只用重叠图还可以得到一个下界。对二维轨道空间中的单位向量 $v$，有
$$
 v^\dagger(pI-K(q))v=
 \frac12\sum_{\alpha,\beta,d}|P_{0\alpha,d\beta}|^2
     |v_\alpha-e^{iq\cdot d}v_\beta|^2 . \tag{5.7}
$$
从模最大的分量 $v_\alpha$ 出发，沿短路径走到两个方向的相邻晶胞中同一类型的轨道。沿路径将差分逐项相加，得到右边的下界 $c\sum_j|1-e^{iq_j}|^2$。这也从重叠图解释了 $Q$ 的正定性，并排除了其他动量零点。对固定的 $n\in\mathbb Z^2$，令 $q_n=2\pi n/L$，记 $\epsilon_{n,L}=\varepsilon_L(q_n)$。于是
$$
 \epsilon_{n,L}=p-\lambda_{\max}(K_L(q_n)),\qquad
 L^2\epsilon_{n,L}\longrightarrow Q(n).
$$

为构造多体态，将最低支的归一化本征矩阵 $A_L(q_n)$ 记作 $C_n$，它满足 $\mathscr H_1 C_n=\epsilon_{n,L} C_n$。将其按投影密度展开，得到
$$
 C_n=M^{-1/2}\sum_x e^{iq_n\cdot r_x}v_{\alpha_x,L}(q_n)F_x,\qquad
 v_{\alpha,L}(q_n)=1+O_n(L^{-1}). \tag{5.8}
$$
这里 $r_x,\alpha_x$ 是晶胞和轨道。取 $K_L$ 最大本征值对应的单位本征向量，选相位使它接近 $(1,1)^{\mathsf T}/\sqrt2$，再除以 $\sqrt{\lambda_{\max}(K_L)}$ 即得，因 $p=1/2$。对任意固定有限组不同的 $n$，大 $L$ 时各 $C_n$ 两两正交，$C_0=I/\sqrt M$。

令 $D_n$ 为物理空间上对角的 $e^{iq_n\cdot r_x}$。由 (5.8) 和压缩，
$$
 \|C_n\|\le C_n'/\sqrt M,\qquad
 \|C_n-M^{-1/2}PD_nP\|_2=O_n(L^{-1}). \tag{5.9}
$$
没有下标的范数为算子范数。构造多对态时还需要更强的对易子估计。记 $Z_{x,n}=[F_x,C_n]$。对任意复数组 $a$，
$$
 \left\|\sum_x a_x Z_{x,n}\right\|_2
    \le \frac{C_n'}{L\sqrt M}\|a\|_{\ell^2}. \tag{5.10}
$$
的确，$(C_n-M^{-1/2}e^{iq_n\cdot r_x})f_x$ 和伴随的对应向量，长度均至多 $C_n'/(L\sqrt M)$。这是因为 (5.8) 系数偏差至多 $C_n'/L$，对其余部分用
$\|(D_n-e^{iq_n\cdot r_x})f_x\|\le C_n'/L$，后式由 (5.4) 得出。将 $Z_{x,n}$ 拆成 $|f_x\rangle\langle z_x|$ 与 $|z'_x\rangle\langle f_x|$ 之差，两个小向量满足刚才的界。列向量为 $f_x$ 的矩阵算子范数等于 1，另一矩阵的 Hilbert–Schmidt 范数至多为 $\|a\|_{\ell^2}\max_x\|z_x\|$，这就证明了 (5.10)。

### 5.4 多对近似本征态的构造

令 $\Pi$ 为 $\mathcal K^{\otimes r}$ 上向反对称子空间的正交投影。在分离出最低权子空间之前，允许动量为零。对无序多重集 $\mathbf n=(n_1,\ldots,n_r)$，定义
$$
 W_{\mathbf n}
  =\left.\Pi(C_{n_1}\otimes\cdots\otimes C_{n_r})\Pi
                    \right|_{\wedge^r\mathcal K}. \tag{5.11}
$$
同时置换左右两边的因子，两个反对称符号相消，因此 (5.11) 只依赖于多重集。对固定的 $\mathbf n,\mathbf m$，
$$
 \langle W_{\mathbf n},W_{\mathbf m}\rangle_{\rm HS}
 =\mathbf1_{\{\mathbf n=\mathbf m\}}
       \frac{\prod_b k_b!}{(r!)^2}+O_{\mathbf n,\mathbf m}(M^{-1}), \tag{5.12}
$$
$k_b$ 是标号 $b$ 在 $\mathbf n$ 中的次数。

为证 (5.12)，在内积的迹中展开两个 $\Pi$，得到两个置换 $\sigma,\tau$。若 $\sigma\tau=1$，逐个收缩得到单对内积之积，非零时两个标号列表经置换后相同，且符号为正。若 $\sigma\tau\ne1$，将乘积按循环分成迹，每个长度 $l$ 的循环含 $2l$ 个矩阵，故由 (5.9) 绝对值至多为 $C M^{1-l}$。此时至少一个循环长度大于 1，总贡献为 $O(M^{-1})$。

对每个乘积态，本征方程的残差满足
$$
 \left\|\left(\mathscr H_r-\sum_{j=1}^r\epsilon_{n_j,L}\right)
                         W_{\mathbf n}\right\|_2
       \le C_{\mathbf n} L^{-2} M^{-1/2}. \tag{5.13}
$$
将 $\mathrm d\Gamma(F_x)$ 写成张量积上单体算符之和，它与 $\Pi$ 对易。两次取对易子都作用于同一因子时，正好给出单对能量。落在不同因子上时，需要控制
$\sum_x Z_{x,n_i}\otimes Z_{x,n_j}$ 的 Hilbert–Schmidt 范数。由 (5.10) 对第二因子的任意正交展开逐列使用，得到至多
$$
 \frac{C}{L\sqrt M}\Big(\sum_x\|Z_{x,n_j}\|_2^2\Big)^{1/2}
 =\frac{C\sqrt{2\epsilon_{n_j,L}}}{L\sqrt M}.
$$
其余因子范数为 1，左右压缩不会使范数变大，故 (5.13) 成立。

(5.12)–(5.13) 说明每个固定动量多重集都贡献一个渐近正交的近似本征方向，乘以 $L^2$ 后误差仍趋于零。现在需要证明不存在额外的低能方向。

### 5.5 低能态不能集中在碰撞区

乘积态的构造可能遗漏集中在小间距构型上的低能态，这里的间距与 $L$ 相比很小。下面直接在投影轨道上估计这些构型的权重。固定 $r$，取 $\|A\|_2=1$ 且 $L^2\mathcal E(A)\le B$。除另有说明外，常数可以依赖模型、$r$ 和 $B$。

#### 5.5.1 两个占据轨道的离散梯度

先说明当 $x\ne y$ 时，
$$
 1-|\langle u_x,u_y\rangle|^2\ge c>0\qquad(L\ \text{充分大}). \tag{5.14}
$$
由式 (5.4)，只需在无限格上检查有限个位移。若不同晶胞内同类型轨道的两列成比例，则在相应投影对角元非零的开集上，平移产生的非常数相位必须取常值，矛盾。对两种不同类型的轨道，模型 I 的两个 Bloch 对角元之比随动量变化，排除了成比例的可能。在模型 II 中，若两列成比例，则 $e^{i\xi(\cos q_1+\cos q_2)}$ 必为单个傅里叶单项式，这与 $\xi\ne0$ 矛盾。故式 (5.14) 成立。

对 $x\ne y$，写
$$
 v_{y|x}=\frac{u_y-\langle u_x,u_y\rangle u_x}
                  {\sqrt{1-|\langle u_x,u_y\rangle|^2}},\qquad
 G(x,y)=\|a(v_{y|x})a(u_x) A\|_2 .
$$
这里 $a(v)$ 在 $A$ 的输出侧湮灭一个粒子。令 $G(x,x)$ 等于 $G(x,\hat x)$，$\hat x$ 是同一晶胞内的另一轨道。用 (5.14)、$a(u_x)^2=0$ 和两次 (5.4)，得到
$$
 \sum_{x,y}G(x,y)^2\le C_r. \tag{5.15}
$$
事实上，$\sum_{x\ne y}\|a(u_y)a(u_x)A\|_2^2=r(r-1)/p^2$，补入的对角线另有 $\sum_x G(x,x)^2\le\sum_{x\ne y}G(x,y)^2$。

**引理 5.3。** 对第二个变量，记 $y\sim z$ 表示在同一晶胞内转换轨道类型，或在保持轨道类型不变时移动到相邻晶胞。则
$$
 \sum_x\sum_{y\sim z}|G(x,y)-G(x,z)|^2
          \le C_r\mathcal E(A). \tag{5.16}
$$

**证明。** 当 $y=x$ 或 $z=x$ 时，将该点替换成 $\hat x$。所以只须处理 $y,z\ne x$ 且两点间距有界的情形。若两点相同则无需估计。取单位相位 $\alpha$ 使 $\langle v_{y|x},\alpha v_{z|x}\rangle$ 非负实，令 $w$ 为 $v_{y|x}+\alpha v_{z|x}$ 的归一化向量。该和的模至少为 $\sqrt2$。反射 $S=I-2|w\rangle\langle w|$ 固定 $u_x$ 并把 $v_{y|x}$ 送到 $-\alpha v_{z|x}$。令 $U=\exp(i\pi \mathrm d\Gamma(|w\rangle\langle w|))$ 为其在 $r$ 粒子上的作用。把反射搬过两个湮灭算符，利用范数不变性，得到
$$
 \begin{aligned}
 |G(x,y)-G(x,z)|
 &\le \|a(u_x)(UAU^\dagger-A)\|_2\\
 &\le \pi\,\|a(u_x)[\mathrm d\Gamma(|w\rangle\langle w|),A]\|_2 .
 \end{aligned} \tag{5.17}
$$
末行沿酉群积分。因 $w\perp u_x$，积分中的 $a(u_x)$ 可以越过左侧酉算子到达 $r-1$ 粒子空间，范数不变。

关键是保留 (5.17) 中的 $a(u_x)$ 直至对 $x$ 求和。由 (5.4)、(5.14)，可写
$$
 w=c_y u_y+c_z u_z+c_x u_x,\qquad
 |c_y|+|c_z|\le C,\quad |c_x|\le C e^{-c d(x,y)}.
$$
展开 (5.17) 的秩一投影，所有系数均有界。对不含 $x$ 的四项，固定 $i,j\in\{y,z\}$，
$$
 \sum_x\|a(u_x)B_{ij}(A)\|_2^2
       =\frac r p\|B_{ij}(A)\|_2^2 .
$$
所需子和小于等于此式。再对有限种局部位移使用 (5.6)，合计至多 $C_r\mathcal E(A)$。替换 $\hat x$ 后的端点组合也只是有限种位移，固定 $x$ 时重数有界。

对含 $x$ 的项可以直接用 $\|a(u_x)\|\le1$。其系数指数小，按 $y-x$ 的位移求和，用 (5.6) 分别控制 $B_{xy},B_{yx},B_{xz},B_{zx},B_{xx}$，总贡献至多为
$$
 C_r\mathcal E(A)\sum_{d\in\mathbb Z^2}(1+|d|)^2 e^{-c|d|}.
$$
两组相加即得 (5.16)。证毕。

#### 5.5.2 平移平均排除集聚

由 (5.16) 和沿坐标路径的望远镜求和，对任意整数平移 $h$，
$$
 \sum_{x,y}|G(x,y+h)-G(x,y)|^2
             \le C_r |h|_1^2\mathcal E(A).
$$
取 $0<\delta<a<1/4$。将 $G(x,y)$ 写成平移后的值与平移前后之差的和，用两项平方和的两倍控制 $G(x,y)^2$。在 $d(x,y)\le\delta L$ 上求和，再对 $|h|_\infty\le aL$ 求平均。固定 $x$ 和平移后的终点，至多有 $C(1+\delta L)^2$ 个平移可使原来的点落在这个小邻域内。由式 (5.15)，
$$
 \limsup_{L\to\infty}\sum_{d(x,y)\le\delta L} G(x,y)^2
       \le C_{r,B}\left(a^2+\delta^2/a^2\right).
$$
取 $a=\sqrt\delta$（$\delta$ 足够小），得到上界 $C_{r,B}\delta$。同样的结论对 $A^\dagger$ 成立，因为 (5.5) 在取伴随后不变。

现在令 $X=(x_1,\ldots,x_r)$ 为有序轨道组，定义
$$
 w_X=f_{x_1}\wedge\cdots\wedge f_{x_r}.
$$
约定正交单位向量的外积范数为 1。由 (5.4)，
$$
 \sum_X |w_X\rangle\langle w_X|=r!\,I .
 \tag{5.18}
$$
若 $X$ 中有两个晶胞距离不超过 $\delta L$，称 $X$ 属于 $\mathcal B_\delta$。当 $r\ge2$ 时，固定前两个点 $x,y$，对其余指标求和，利用 (5.18) 的 $r-2$ 版本，有
$$
 \sum_{X:\ x_1=x,x_2=y}\|A w_X\|^2
 =(r-2)!\,\|a(f_y)a(f_x)A^\dagger\|_2^2 .
$$
当 $x=y$ 时右边为零，否则它不超过 $(r-2)!\,p^2 G_{A^\dagger}(x,y)^2$。对所有指标对作并集上界，得到
$$
 \limsup_{L\to\infty}
 \sum_{X\in\mathcal B_\delta}\bigl(\|A w_X\|^2+\|A^\dagger w_X\|^2\bigr)
       \le C_{r,B}\delta. \tag{5.19}
$$
当 $r=1$ 时，碰撞集为空，式 (5.19) 自动成立。

### 5.6 低能矩阵的紧性

有了碰撞区的权重估计，就可以舍去晶胞重合点附近的一个小邻域。对余下的构型，占据轨道近似正交，对易子给出的能量控制了矩阵元在相邻构型之间的变化。

**引理 5.4。** 给定 $r,B$ 以及 $\tau>0$，存在有限整数 $J$，使得当 $L$ 充分大时，对每个满足 $\|A\|_2=1$ 和 $L^2\mathcal E(A)\le B$ 的矩阵，
$$
 \operatorname{dist}_2\left(A,\operatorname{span}
 \{W_{\mathbf n}:\max_i|n_i|_\infty\le J\}\right)<\tau .
 \tag{5.20}
$$

#### 5.6.1 远离碰撞区的标量近似

固定 $\delta>0$，先看 $\mathcal B_\delta$ 之外。此时 $u_{x_i}$ 的 Gram 矩阵指数接近恒等，故 $\|w_X\|^2$ 一致接近 $p^r$。令
$$
 a_X=\frac{\langle w_X,A w_X\rangle}{\|w_X\|^2},\qquad
 e_X=A w_X-a_X w_X,\qquad
 e'_X=A^\dagger w_X-\bar a_X w_X .
$$
$a_X$ 关于指标置换对称。

因 $N_{x_i} w_X=w_X$，有
$(I-N_{x_i})A w_X=[A,N_{x_i}]w_X$。
矩阵 $\sum_{i=1}^r(I-N_{x_i})$ 的核恰为 $w_X$ 张成的直线，核外至少为 $1/2$。的确，$\sum_i N_{x_i}$ 是单体矩阵 $\sum_i |u_{x_i}\rangle\langle u_{x_i}|$ 的二次量子化。其 $r$ 个非零单体本征值之和为 $r$，最小值至少为 $1/2$。全占据时能量为 $r$，漏掉任一个就至少降低 $1/2$。

固定一个 $x_i=x$ 后，余下指标的标架算子为 $(r-1)!\,\mathrm d\Gamma(F_x)$，范数至多 $(r-1)!p$。对 $A,A^\dagger$ 分别求和，得到
$$
 \sum_{X\notin\mathcal B_\delta}
  (\,\|e_X\|^2+\|e'_X\|^2\,)\le C_r\mathcal E(A).
 \tag{5.21}
$$
此处对任意固定的正 $\delta$ 都成立，所需尺寸阈值可依赖 $\delta$。

#### 5.6.2 用有限个平面波逼近

若 $X,Y$ 仅有一个轨道沿选定的短边移动，且都不属于 $\mathcal B_\delta$，则 $|\langle w_Y,w_X\rangle|\ge c_r>0$。这是因为重叠行列式的主项是 $p^{r-1}$ 乘被移动的两轨道的内积，其余项指数小。对同一矩阵元 $\langle w_Y,A w_X\rangle$ 从两边展开，得
$$
 |a_X-a_Y|\le C_r(\|e_X\|+\|e'_Y\|).
$$
所以由 (5.21)，这种边上的差平方和至多为 $C_r\mathcal E(A)$。

取关于构型最小两点距离的对称截断 $\chi$，在距离不超过 $2\delta L$ 时为零，不小于 $3\delta L$ 时为 1，中间线性。$r=1$ 时恒为 1。定义 $b_X=\chi(X)a_X$，在未定义 $a_X$ 的区域直接置零。由 (5.18)、$\|w_X\|^2\ge p^r/2$ 和 (5.19)，
$$
 \begin{split}
 &\sum_X |b_X|^2\le C_r,\qquad
 \limsup_{L\to\infty}\sum_X\|Aw_X-b_X w_X\|^2\le C_{r,B}\delta,\\
 &\sum_{X\sim Y}|b_X-b_Y|^2\le C_{r,B,\delta}L^{-2}.
 \end{split}\tag{5.22}
$$
末行的邻接指任一坐标沿晶胞轴移动一格或在同一晶胞内转换轨道类型。先对选定短边用上面的差分界以及 $\chi$ 的 $C/(\delta L)$ 斜率。若截断后任一端非零，则两端在大 $L$ 时都不属于 $\mathcal B_\delta$。再把单位平移和换型各分解成固定短路径，重数有界。这就证明了 (5.22)。

由末行，先对每个胞内类型求平均的 $\ell^2$ 误差为 $O_{r,B,\delta}(L^{-1})$。对晶胞坐标作离散傅里叶变换。某个频率分量的居中代表绝对值超过 $J$ 时，平方差分乘子之和至少为 $cJ^2/L^2$。故舍弃这些频率的 $\ell^2$ 误差至多 $C_{r,B,\delta}/J$。保留部分是有限个函数
$$
 M^{-r/2}\prod_{i=1}^r e^{2\pi i n_i\cdot r_{x_i}/L},
       \quad |n_i|_\infty\le J
$$
的线性组合，系数的平方和一致有界。

#### 5.6.3 重建原矩阵

定义
$$
 \mathcal R(b)=\frac1{r!}\sum_X b_X|w_X\rangle\langle w_X|.
$$
由 (5.18) 和矩阵乘积的范数界，
$$
 \|A-\mathcal R(b)\|_2^2\le\frac1{r!}\sum_X\|A w_X-b_Xw_X\|^2,\qquad
 \|\mathcal R(b)\|_2^2\le\frac1{r!}\sum_X |b_X|^2\|w_X\|^2 .
$$
第一式只需将差写成以 $A w_X-b_Xw_X$ 为列的矩阵乘以标架分析算子再除以 $r!$。由于 $w_X=\sqrt{r!}\Pi(f_{x_1}\otimes\cdots\otimes f_{x_r})$，对上节任意一个平面波，$\mathcal R$ 的像恰是将 (5.11) 中的 $C_{n_i}$ 换成 $M^{-1/2}P D_{n_i}P$。由 (5.9)，固定 $J$ 时换回 $C_{n_i}$ 的总误差为 $o(1)$。先取 $\delta$ 小，再取 $J$ 大，最后取 $L$ 足够大，即由 (5.22) 得 (5.20)。引理 5.4 证毕。

### 5.7 低能态计数的完备性

先证明 $r$ 固定、两自旋各 $r$ 个粒子时，$L^2\mathscr H_r$ 在任意固定有界窗口内的极限谱为
$$
 \sum_{i=1}^r Q(n_i),\qquad
 n_i\in\mathbb Z^2\quad\text{允许为零，按多重集计数}. \tag{5.23}
$$
取端点不在 (5.23) 中的有界区间 $I$。处理 $[0,B]$ 时，由非负性可改用 $(-1,B]$。由 $Q$ 正定，落在其中的多重集只有有限个。按 (5.12)–(5.13)，它们的近似本征矩阵投影到真正的谱子空间 $\mathbf1_I(L^2\mathscr H_r)$ 后各只改变 $o(1)$，因而给出所需的维数下界。

若上界沿无穷多个尺寸失效，可在该谱子空间内取单位态 $A_L$，使它与所有目标值在 $I$ 中的 $W_{\mathbf n}$ 正交。对引理 5.4 取 $\tau=1/2$，用 $I$ 的能量上端作为 $B$。若一个保留的 $\mathbf n$ 的目标值在 $I$ 外，由 (5.13) 以及它到 $I$ 的正距离，$W_{\mathbf n}$ 投影到 $I$ 的范数为 $o(1)$。故 $A_L$ 与所保留的每个 $W_{\mathbf n}$ 的内积趋于零。由 (5.12)，这组有限个不同多重集的 Gram 矩阵一致可逆，所以 $A_L$ 到它们的张成空间的距离趋于 1。这与 (5.20) 矛盾。把区间分别缩到每个目标能量的任意小邻域，即得包含重数的收敛。

#### 从固定电子对数到任意填充

对 $j\le M/2$，以 $\mathcal P_j$ 记 $(j,j)$ 扇区中 $\eta^-$ 的核。它由赝自旋 $M/2-j$ 的所有最低权向量组成。根据[零扭角下的赝自旋分解](#sec-3)，在任意有限尺寸下都有包含重数的谱恒等式
$$
 \operatorname{spec} H_k
 =\biguplus_{j=0}^{\min(k,M-k)}
       \operatorname{spec}\bigl(H_j|_{\mathcal P_j}\bigr). \tag{5.24}
$$
升降时粒子数差保持为零，每个赝自旋表示在指定的权上恰有一个方向。不同粒子数间的升算符乘上该表示所需的归一化常数即为等距映射，并且保持能量。

对固定 $r\ge1$，将 $k=r$ 和 $k=r-1$ 的窗口计数相减，恰好只剩 $\mathcal P_r$。在 (5.23) 中，同一相减就是删去所有含一个或更多零动量的多重集，因为给一个长度 $r-1$ 的多重集添加一个零标号是一一对应。故 $\mathcal P_r$ 的极限谱只取非零动量，其最低值为 $r\omega_*$。

[固定赝自旋下的能量下界](#sec-3)对 $0\le j\le M/2$ 一致成立，给出
$$
 \left.\frac{L^2}{g}H_j\right|_{\mathcal P_j}\ge c j .
$$
将 $c$ 缩小到不超过 $\omega_*/2$，则当 $j>B/c$ 时，有限尺寸谱与极限谱都在能窗之上。因此，给定能量上限 $B$，只需处理有限多个 $j\le B/c$，无须将固定 $r$ 时的收敛估计外推到电子对数随尺寸增长的情形。由式 (5.24)，所有填充共用同一尺寸阈值。定理 5.2 得证。

取严格位于 $\omega_*$ 与 $2\omega_*$ 之间、避开式 (5.23) 中能级的上端点。对充分大的 $L$ 和每个内部填充，该能窗内的激发空间非空，并且全部由 $\mathcal P_1$ 中的态经精确升算符生成。单对计算已将最低正能级确定为第一动量星的四个模。因而其能量和重数在有限尺寸下都精确保持不变。定理 5.1 得证。若只固定总电子数 $2k$，自旋不平衡的能量下界保证每个不平衡扇区的最低能量都不低于 $g/2$。因此当 $L$ 充分大时，这些扇区都落在任一给定的固定缩放能窗之外。

上述证明用到了零扭角下的赝自旋分解。在有限扭角下，[由绕行路径得到的上下界](#sec-3)直接适用于全空间中的能量极小值，无需将取到极小值的态归入某一支零场激发。

<a name="sec-6"></a>

## 6. 结论

在这两种投影平带中，当环面充分大时，四个波长最长的非零动量单对模决定了所有内部填充下的多体能隙和重数。证明没有给出等隙成立的具体尺寸阈值。按玻色统计计数的能量可加性成立于 $L^2E/g$ 有界的缩放极限，允许有限尺寸下有更小量级的相互作用修正，也不排除指定总动量下的束缚态。

零温下，式 (3.1) 的密度差平方和在 $\theta\in\pi\mathbb Z$ 处的基态能量为零。不能由此推断整个有限尺寸谱具有 $\pi$ 周期。模型 II 和偶数边长的棋盘格模型中，直接投影的在位吸引项与密度差平方和给出相同的能量增量。奇数边长的棋盘格上，前者在 $\theta=\pi$ 处的能量增量严格为负。以上结论针对无色散的下带，不能据以确定转变温度或带间混合的影响。
