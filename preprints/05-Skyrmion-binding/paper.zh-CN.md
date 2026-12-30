# 填充因子为一的量子霍尔铁磁体中的自旋纹理与同号电荷束缚

**摘要**　我们研究填充因子为一的量子霍尔铁磁体，取零层厚，将库仑排斥投影到最低朗道能级。球面有 $m$ 个磁通量子，记 $M=m+1$，$g=e^2/(\epsilon\ell_B)$。在零塞曼劈裂下，增减一个电子后，若能量高出相应基态 $o(g/\sqrt m)$，则宏观自旋各阶矩的极限只能来自径向纹理经整体旋转后的概率混合。在 $g/\sqrt m$ 的静电能尺度上，利用电子计数的整数性和局域自旋约束，对每个固定净电荷数得到有理或反有理映射上的变分极限。映射的面积雅可比决定给定自旋场时的条件电荷密度。单电荷的静电能是磁化强度的严格凸函数。取塞曼劈裂为 $2hg/(M\sqrt{2m})$，固定 $h$ 令 $m\to\infty$，当 $0\le h\le1$ 时，两个同号电荷分置两球更有利，当 $h\ge100$ 时则同处一球更有利。另一个单电荷下界证明，固定充分小的正劈裂也会发生束缚。此时在无穷平面上分离整体磁平移，净电荷为 $\pm e,\pm2e,\pm3e$ 的内部基态能级均为孤立本征值，基态在相对距离上指数局域。在所有翻转数扇区的直和中，内部本质谱从基态能量上方一次劈裂处起覆盖整条半直线。

<a name="sec-1"></a>

## 1. 引言

在量子霍尔铁磁体中，斯格明子的自旋方向随位置逐渐转动，电荷随之分散在许多个磁长的范围内。纹理展宽会降低静电自能，却会增加塞曼场中翻转的自旋数。两个同号带电纹理若在远处的横向自旋分量相消，节省的塞曼能就可能抵消相互间的库仑排斥。要从微观模型判定是否束缚，必须给出对关联态同样成立的单电荷能量下界。即便合在一起的能量更低，还要判断无穷平面上的相对运动是否存在束缚本征态。

我们考虑零厚度的二维电子层，保留两个自旋分量，只取最低朗道能级，相互作用为无屏蔽的库仑势。以磁长 $\ell_B$ 定义能量单位 $g=e^2/(\epsilon\ell_B)$。球面有 $m$ 个磁通量子，向上自旋能带恰好填满时有 $M=m+1$ 个电子。记 $N=M+dk$，其中 $k\ge1$ 固定，$d=\pm1$ 表示电子数变化的符号。以正电荷 $e$ 为单位，相对于满带的净电荷为 $-dk$。即使塞曼劈裂为零，轨道磁场仍然存在。

先看零劈裂下的单电荷。若能量高出相应基态 $o(g/\sqrt m)$，则对任意固定夹角 $0<\theta<\pi$，共同旋转两点后取平均的自旋关联趋于 $\cos\theta$。沿大圆传递的轨道跃迁上界与整数占据数给出的下界在极限中同时饱和，因而确定了这个关联。在任一收敛子列上，宏观自旋的联合矩都描述形如 $x\mapsto Ax$ 的随机场，其中 $A$ 为正交矩阵，$\det A=d$。即使态在整体自旋旋转下不变，各点的自旋期望均为零，联合矩仍能识别纹理。

当超额能量达到 $g/\sqrt m$ 量级时，电荷可以在球面上重新分布。单电荷的极限自旋场为 Möbius 或反 Möbius 变换，给定该场时的条件电荷密度由面积雅可比给出。相对于均匀电荷分布的最低静电能是平均自旋长度 $p$ 的严格凸函数 $\Phi(p)$。取劈裂为 $2hg/(M\sqrt{2m})$，$h\ge0$ 时由 $\Phi'(p)=h$ 决定磁化曲线，初始斜率为 $dp/dh=1/2$。推广到多个电荷时，局域约束只给出覆盖次数的上界 $k$。通过统计小球冠对应的轨道子空间中的电子数，可以得到反向不等式，从而证明全部 $k$ 个单位的电荷都体现在极限纹理中。

在两个相同且彼此无相互作用的球面上，比较总净电荷相同的两种电荷分配，每个球面上均匀净电荷的静电能都计入比较。固定 $h$ 取大球面极限，当 $0\le h\le1$ 时，两个同号电荷分置两球更有利，当 $h\ge100$ 时则同处一球更有利。若固定物理劈裂 $\tau g>0$，则 $h=\tau M\sqrt{2m}/2$ 随 $m$ 增长，超出了球面变分极限已知的一致收敛范围。

在角尺度逐渐缩小的窗口上另作估计，可以证明对所有充分小的固定 $\tau>0$ 都有严格束缚。在 $\tau\downarrow0$ 且 $M\tau^{2/3}\to\infty$ 的联合极限中，束缚节省的能量与 $g\tau^{1/3}$ 之比趋于无穷。对单电荷，若局域极限自旋场是一次非常值映射，自旋亏损的积分就会对数发散。证明还需估计许多窗口中自旋翻转的均方贡献之和，以排除翻转分散到整个球面的情形。高次试探纹理则可以避免这种发散。

最后，以向上自旋满带为真空转到电子空穴表象。固定 $\tau>0$，扣除关于粒子数的仿射基准能后，球面谱底收敛到相应的平面谱底。对非零净电荷，分离整体磁平移后，逐一比较所有团簇解离通道。在充分小的正劈裂下，净电荷为 $\pm e,\pm2e,\pm3e$ 时，代价最低的通道由带电基态和远处的中性自旋波组成。内部基态能量是有限重的孤立本征值，比本质谱下端恰好低一次塞曼劈裂。

<a name="sec-2"></a>

## 2. 单电荷径向纹理的刚性

[球面小体系的计算](https://arxiv.org/pdf/cond-mat/9507054#page=2)预言了径向纹理，[Yoshioka](https://arxiv.org/pdf/cond-mat/9806363#page=3) 得到了相应的半经典自旋关联。[硬核相互作用的精确多体态](https://arxiv.org/pdf/cond-mat/9510080#page=3)和[球面上的 Hartree–Fock 试探态](https://arxiv.org/pdf/cond-mat/9612210#page=20)给出了具体例子。对库仑相互作用，首先要确定任意多体态的能量接近基态到何种精度时，必然出现这种关联。

### 2.1 能量精度与宏观自旋观测量

记 $H_m(N)$ 为零塞曼劈裂下的[球面库仑哈密顿量](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-2)。球面半径为 $\sqrt{m/2}\,\ell_B$，相距三维弦长 $r$ 的两个电子之间的势能为 $e^2/(\epsilon r)$。投影到最低朗道能级后，每种自旋有 $M=m+1$ 个轨道，能量单位取 $g=e^2/(\epsilon\ell_B)$。在填充因子为一的体系中增减一个电子，固定电子数变化的符号 $d$，即
$$
 N=M+d,\qquad d\in\{-1,+1\}.
$$
令 $E_m(N)$ 是该粒子数空间中的最低能量。考虑任意纯态或混态序列，唯一的能量条件为
$$
 \boxed{\qquad \langle H_m(N)\rangle-E_m(N)=o(g/\sqrt m).\qquad} \tag{2.1}
$$
特别地，库仑哈密顿量的每个精确基态都满足 (2.1)。对波函数、总自旋和轨道角动量不作假设。对混态 $\rho$，以下所有 $A\psi$ 的范数和内积估计统一使用 $A\sqrt\rho$ 的 Hilbert–Schmidt 范数和内积，不要求各个纯分量分别满足 (2.1)。

对单位球上的位置 $x$，以 $d\sigma$ 表示球面概率测度。令 $z_xz_x^\dagger=(I+x\cdot\boldsymbol\sigma)/2$，$u_x=z_x^{\otimes m}$，$P_x=|u_x\rangle\langle u_x|$。使用 Pauli 矩阵归一化的局域自旋和宏观自旋平均量为
$$
 {\bf s}(x)=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),\qquad
 {\bf M}_m(f)=\int f(x){\bf s}(x)\,d\sigma(x).
 \tag{2.2}
$$
总自旋算符为 $\mathbf S_{\rm tot}=(M/2)\mathbf M_m(1)$。这种相干态约定确定了空间与自旋的相对取向。

**定理 2.1　总自旋和空间关联。** 对 $0<\theta<\pi$ 固定，取 $x\cdot z=\cos\theta$，$R$ 按 $SO(3)$ 上的 Haar 概率分布取值。则
$$
 \begin{aligned}
 \lim_{m\to\infty}
   \int_{SO(3)}\langle {\bf s}(Rx)\cdot{\bf s}(Rz)\rangle\,dR
    &=\cos\theta ,\\
 \lim_{m\to\infty} M^{-2}\langle{\bf S}_{\rm tot}^2\rangle&=0 .
 \end{aligned} \tag{2.3}
$$
在有确定总自旋 $S$ 的态中，第二式即 $S/M\to0$。若选其最高权分量，少一个电子时向下自旋数为 $m/2-o(m)$。这里并没有证明每个有限尺寸的基态都是最小总自旋。

**定理 2.2　全部宏观自旋矩及取向。** 任一满足 (2.1) 的序列都有子列，存在概率测度 $\pi$ 支撑在
$$
 \mathcal R_d=\{A\in O(3):\det A=d\}
$$
上，使沿该子列对任意有限个连续测试函数和任意自旋分量都有
$$
 \boxed{\displaystyle
 \lim_{m\to\infty}
  \left\langle\prod_{j=1}^k M_m^{a_j}(f_j)\right\rangle
   =\int_{\mathcal R_d}
        \prod_{j=1}^k\left[\int f_j(x)(Ax)_{a_j}\,d\sigma(x)\right]
            d\pi(A).} \tag{2.4}
$$
所有子列极限都具有这种形式。反之，每个这样的概率混合都可由满足 (2.1) 的态实现。特别地，如取每个基态空间上的归一化投影，则 $\pi$ 必为相应分支上的均匀测度，无须再选子列。

因此极限分布中的每个样本都是覆盖球面一次的单位自旋场。少一个电子时，它是 $-x$ 的某个整体自旋旋转，多一个电子时是 $x$ 的某个整体自旋旋转。以
$$
 B^{(m)}_{ab}=3 M_m^a(x_b)
$$
为观测量矩阵，(2.4) 特别给出 $\langle\det B^{(m)}\rangle\to d$，其中每个三次单项式按任意固定顺序相乘，或作完全对称化。把所有方向均匀混合时，一点自旋期望为零，仍可由 (2.3) 和这一三点统计量辨别纹理及其取向。

**定理 2.3　能量精度的必要性。** 若将 (2.1) 放宽为 $O(g/\sqrt m)$，则存在满足这一条件、总自旋期望的模与 $M$ 同阶的 Slater 行列式。在第 2.2 节扣除均匀项后，即使已知 $g\langle W_m\rangle$ 与 $\sqrt{\pi/32}\,g$ 之差为 $O(g/\sqrt m)$，仍不足以推出 (2.3)。

#### 轨道跃迁强度的上下界

为证上界，先计算相距几个磁长的相干轨道之间的跃迁强度，将估计沿大圆传递，再利用自旋关联核的正定性改进上界。下界来自沿任意轴的角动量分量最高的 $i+1$ 个轨道，其中的电子数只有整数本征值。将由此得到的方差不等式对 $i$ 求和，就能证明跃迁强度在极限中达到上界。

### 2.2 电荷谐波与能量界

以下均以 $g$ 为单位。设 $T(B)=\mathrm d\Gamma(B\otimes I_{\rm spin})-\operatorname{tr}B$，$D_x=T(P_x)$。扣除均匀电荷项后的算符和交换积分写为
$$
 W_m=H_m(N)/g-\tfrac12\big(\sqrt{2/m}\,N^2-C_m N\big),\qquad
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
[单电荷试探态](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-4)和[附带静电修正的下界](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md)给出
$$
 \frac{C_m}4-O(m^{-3/4})\le\min\operatorname{spec} W_m
           \le \frac{m}{M}\frac{C_m}4 .
$$
故 (2.1) 等价于 $\langle W_m\rangle=C_m/4+o(m^{-1/2})$。这个精度会在低阶球谐上用到。

在单粒子轨道矩阵上用 Hilbert–Schmidt 内积。取按旋转分解的正交归一基 $A_{l r}$，$0\le l\le m$，固定 $l$ 有 $2l+1$ 个矩阵。定义
$$
 \begin{gathered}
 L_l=l(l+1),\qquad X_l=L_l/m,\qquad
 p_l=\frac{(2l+1)(m!)^2}{(m-l)!(m+l+1)!},\\
 d_l=\frac1{2l+1}\sum_r
     \langle T(A_{lr})^\dagger T(A_{lr})\rangle,\qquad
 \nu_m=\sum_{l=0}^m M p_l d_l\,\delta_{X_l}.
 \end{gathered}\tag{2.5}
$$
此处 $d_l$ 为非负谱权重，$d_0=1/M$。$p_l$ 是 $P_x$ 在第 $l$ 个不可约空间的投影范数平方。

[近基态的电荷谐波](../../supplementary/Quantum-Hall-ferromagnets/复核/近基态的电荷谐波.md)证明
$$
 \begin{aligned}
 \|\nu_m\|=M\int\langle D_x^2\rangle\,d\sigma(x)&\longrightarrow1,
       &\nu_m&\ \Longrightarrow\ v e^{-v}dv,\\
 \int_{v>0}\frac{d\nu_m(v)}v&\longrightarrow 1,
       &\frac1m\sum_{1\le l\le\sqrt m}\frac{M^2d_l}{L_l}
       &\longrightarrow0 .
 \end{aligned}\tag{2.6}
$$
第一个极限还意味着少一个电子时
$$
 M\int\langle n_{x\uparrow}n_{x\downarrow}\rangle\,d\sigma(x)
       =\tfrac12(\|\nu_m\|-1)\longrightarrow0 ,
 \tag{2.7}
$$
$n_{x\sigma}$ 是相干轨道 $u_x$ 上的相应自旋占据数。平均空轨道概率乘 $M$ 则趋于 1。这里用了 $D_x^2=1-\rho_x+2n_{x\uparrow}n_{x\downarrow}$，$\rho_x$ 为总占据。

为说明 (2.6) 是怎样从能量得到的，记 $\mathcal G(s)=\int(v+s)^{-1}d\nu_m(v)$，$v_m(s)=\sum_l p_l X_l/(X_l+s)$。按[累计电荷恒等式 (3.6)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)，$\mathcal G(s)-v_m(s)$ 为非负项之和，在固定正区间还控制 $\|\nu_m\|-1$。库仑能中的密度平方项就是 $\mathcal G$ 的正权积分乘常数。接近下界使所有固定正 $s$ 的 Stieltjes 变换趋近 $v_m(s)$，这决定 (2.6) 的第一行。

要控制 $\mathcal G^\circ(s)=\mathcal G(s)-1/(Ms)$ 直至 $s=0$，先扣掉常数球谐。令 $\epsilon=1/(4m)$，在 $\epsilon+t$ 处比较 $\mathcal G^\circ$ 与 $v_m$，积分权为 $dt/\sqrt t$。在 $t\ge m^{-1/2}$ 上，用 $\mathcal G^\circ(s)\ge v_m(s)-1/(Ms)$ 所损失的积分至多是 $O(m^{-3/4})$。在余下区间，单调性和右端点下界给出 $\mathcal G^\circ\ge1-O(m^{-1/2}\log m)$，而 $v_m\le1$。因 (2.1) 的误差为 $o(m^{-1/2})$，在 $t\asymp1/m$ 的区间不能再有正的常数级超额。由第一条正谱点 $X_1=2/m$ 即可控制到零，得到 (2.6) 的第二行。保留 Jensen 不等式的余项还可得到更精细的定量估计。

### 2.3 沿大圆的相干轨道跃迁

记 $y=\sin^2(\theta/2)$，$x\cdot z=\cos\theta$，定义
$$
 F_m(y)=\int_{SO(3)}
      \big\langle T(E_{Rx,Rz})^\dagger T(E_{Rx,Rz})\big\rangle\,dR,
 \qquad E_{xz}=|u_x\rangle\langle u_z|.
 \tag{2.8}
$$
相干态相位不影响这个量。起点和终点同时转动，不作自旋平均。它对所有 $y$ 满足
$$
 0\le F_m(y)\le C(y+1/m).
 \tag{2.9}
$$
[电荷与中性比较式 (2.12)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-2)的证明只用 $T$ 的交换子、秩一算符范数和 $M\int\langle D_x^2\rangle d\sigma=O(1)$，不要求粒子数恰为 $M$，所以由 (2.6) 可用在这里。

#### 2.3.1 相隔固定数目的磁长

写 $\mathsf P_l$ 为 Legendre 多项式。[相干轨道跃迁的两种尺度](../../supplementary/Quantum-Hall-ferromagnets/复核/相干轨道跃迁的两种尺度.md)给出精确式
$$
 \begin{aligned}
 F_m(y)&=\sum_{l=0}^m p_l(y)d_l,\\
 p_l(y)&=p_l(0)\,(1-y)^m\,\mathsf P_l\left(\frac{1+y}{1-y}\right),\\
 \int_0^1p_l(y)\,dy&=\frac{2l+1}{M^2},\qquad
 \frac{\int_0^1 y p_l(y)\,dy}{\int_0^1 p_l(y)\,dy}
   =\frac1{m+2}+\frac{L_l}{(m+2)^2}.
 \end{aligned}\tag{2.10}
$$
第二行右边的 $p_l$ 是 (2.5) 的数值，即 $p_l(0)$，$(1-y)^m$ 为乘子。$y=1$ 时取连续延拓。在 $y=s^2/m$ 时，固定 $s\ge0$，由 (2.6)、(2.9) 推出
$$
 \lim_{m\to\infty}M F_m(s^2/m)
   =e^{-s^2}\int_0^\infty v e^{-v} I_0(2s\sqrt v)\,dv=1+s^2
 \tag{2.11}
$$
在 $s$ 的紧区间上一致。$I_0(2s\sqrt v)=\sum_{n\ge0}(s^2v)^n/(n!)^2$。由于 $p_l(y)/p_l(0)$ 在大 $l$ 处会放大，单用弱收敛不能把 (2.6) 代入。这里利用 Legendre 多项式在 $1$ 处展开的系数非负，把尾项同稍大的固定 $s$ 处的 (2.9) 比较，得到一致可积性。

#### 2.3.2 相隔固定角度

现在取固定的 $0<\theta<\pi$。在长为 $\theta$ 的大圆弧上等分成 $n\sim\theta\sqrt m/(2s)$ 段，$s$ 是一个大常数。整条弧上的 $n+1$ 个相干轨道近似正交。[相干轨道的锐路径界](../../supplementary/Quantum-Hall-ferromagnets/复核/相干轨道的锐路径界.md)对其 Gram 矩阵作逆平方根。相邻跃迁振幅的均方根在正交化前后只差 $C(1+s)e^{-cs^2}/\sqrt m$，这个尺度需要 (2.9)，只用算子范数会丢掉 $\sqrt m$。

在这些正交轨道全部单占的子空间，从一个轨道到另一个的与自旋无关的跃迁，其模平方为两自旋单态投影的两倍。对一条由 $n$ 条边组成的自旋链，单态投影满足
$$
 p^-_{0n}\ \le\ n\sum_{i=0}^{n-1}p^-_{i,i+1}.
$$
常数恰为 1，三点上用两个自旋差的加权平方不等式即可逐步合并。全部单占以外的概率至多 $C(n+1)/m$，只需在估计整条弧的端点时付出一次。于是由 (2.11)，
$$
 \limsup_{m\to\infty}\sqrt{F_m(\sin^2(\theta/2))}
 \le\frac{\theta}{2s}\big(\sqrt{1+s^2}+C(1+s)e^{-cs^2}\big)+C e^{-cs^2}.
$$
先取 $m\to\infty$ 再取 $s\to\infty$，就有
$$
 \limsup_m F_m(\sin^2(\theta/2))\le \theta^2/4 .
 \tag{2.12}
$$

### 2.4 由自旋关联核的正定性得到弦长界

记
$$
 C_m^{\rm s}(x\cdot z)=
       \int\langle{\bf s}(Rx)\cdot{\bf s}(Rz)\rangle\,dR,\qquad
 C_m^{\rm d}(x\cdot z)=
       \int\langle D_{Rx}D_{Rz}\rangle\,dR .
$$
旋转平均可以交换两点，所以两者实且对称。由 (2.6) 和 Cauchy–Schwarz 有 $|C_m^{\rm d}|\le\|\nu_m\|/M$。一个精确恒等式是
$$
 \boxed{\quad
 F_m(y)=\tfrac12-\tfrac12\big[C_m^{\rm s}(1-2y)+C_m^{\rm d}(1-2y)\big]
                 +(1-y)^m .
 \quad} \tag{2.13}
$$
证明时写 $R_{xz}=\sum_\alpha c^\dagger_{x\alpha}c_{z\alpha}$，$a=\langle u_x,u_z\rangle$，则 $T(E_{xz})=R_{xz}-\bar a$。由反对易关系和
$\sum_i\sigma^i_{ab}\sigma^i_{cd}=2\delta_{ad}\delta_{bc}-\delta_{ab}\delta_{cd}$，
$$
 T(E_{xz})^\dagger T(E_{xz})
 =\rho_z-\tfrac12(\rho_z\rho_x+{\bf s}(z)\cdot{\bf s}(x))
        +\bar a R_{xz}^\dagger-aR_{xz}+|a|^2 .
$$
其中两项线性跃迁在交换两点后互相抵消，$|a|^2=(1-y)^m$。用 $\rho_z=1+D_z$ 并作旋转平均，就得到 (2.13)。

$C_m^{\rm s}$ 是球面上的正定核，因为它在任意测试函数上的二次型等于三个自旋平均量模平方的期望之和再作旋转平均。相干投影的球谐截在 $m$，故由球谐加法公式，
$$
 C_m^{\rm s}(t)=\sum_{l=0}^m b_{m,l}\mathsf P_l(t),\qquad
 b_{m,l}\ge0,\qquad \sum_l b_{m,l}=C_m^{\rm s}(1)\le3 .
$$
最后一个界也可直接由 $\mathbf s(x)^2=3(1-D_x^2)$ 得到。任意子列都可再取子列，使每个固定 $l$ 上 $b_{m,l}\to b_l$。对 $-1<t<1$，$\mathsf P_l(t)\to0$，这从
$\mathsf P_l(t)=\pi^{-1}\int_0^\pi(t+i\sqrt{1-t^2}\cos v)^l\,dv$
和支配收敛即得。因此在该子列上对所有内点都有
$$
 C_m^{\rm s}(t)\to C(t)=\sum_{l\ge0}b_l\mathsf P_l(t),\qquad
 F_m(y)\to F(y)=\tfrac12[1-C(1-2y)] .
 \tag{2.14}
$$
因为 $\sum b_l\le3$，极限级数在闭区间上一致收敛。$C$ 的连续延拓在 $t=1$ 处不必等于有限球面同点观测量的极限。

由 (2.12) 和非负性，$F(y)\to0$ 当 $y\downarrow0$，故 $\sum b_l=C(1)=1$。再利用 $\mathsf P'_l(1)=L_l/2$，由 Fatou 引理，
$$
 \frac12\sum_l b_l L_l
 \le\liminf_{t\uparrow1}\frac{1-C(t)}{1-t}
 \le1 .
$$
最后一步按 $t=\cos\theta$ 代入 (2.12)。另一方面对 $-1\le t\le1$ 有
$$
 0\le1-\mathsf P_l(t)\le(1-t)L_l/2 .
$$
例如将 $\mathsf P_l'=\sum_{j=l-1,l-3,\ldots\ge0}(2j+1)\mathsf P_j$ 从 $t$ 积分到 1，再用 $|\mathsf P_j|\le1$。代回 (2.14)，得到比 (2.12) 更强的弦长界
$$
 \boxed{\quad 0\le F(y)\le y,\qquad 0<y<1 .\quad} \tag{2.15}
$$
若第 2.3 节路径估计丢掉一个常数，这里也会丢掉相同常数。

### 2.5 整数电荷计数使上界饱和

[累计电荷与宏观跃迁下界](../../supplementary/Quantum-Hall-ferromagnets/复核/累计电荷与宏观跃迁下界.md)证明
$$
 \boxed{\qquad \frac12\int_0^1 y^{-3/2}F(y)\,dy\ge1 .\qquad} \tag{2.16}
$$
说明其中关键的归一化。令 $Q_i(x)$ 是沿 $x$ 从最高权起取 $i+1$ 个轨道的投影，$0\le i<m$，$Z_i=T(Q_i)$。其谱为整数，旋转平均 $\int Z_i\,d\sigma=(i+1)d/M$。因而
$$
 \int\langle Z_i^2\rangle\,d\sigma
     -\left(\frac{i+1}M\right)^2
 \ge\frac{(i+1)(m-i)}{M^2}.
$$
在 $Q_i$ 的展开中去掉标量分量后，第 $l$ 个分量的平方范数乘 $L_l/[(i+1)(m-i)]$ 正是一组正交矩阵元的模方。事实上对 $X=-\Delta_{S^2}/m$，
$X^{1/2}Q_i/\sqrt{(i+1)(m-i)/m}$
构成正交归一系。[电荷隙分析的第 3.3 节](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)用该文第 3.1 节的三项递推式 (3.4) 证明了这一点。它们在角动量 $l=1,\ldots,m$ 的轴对称矩阵方向上恰有 $m$ 个坐标。用上述方差下界逐行求和，得到
$$
 \frac1m\sum_{l=1}^m\frac{M^2 d_l}{L_l}\ge1.
 \tag{2.17}
$$

由 (2.6)，$l\le\sqrt m$ 的和趋零。对 $\sqrt m<l<\delta m$ 作二进区间分组。在 $h\le l<2h$ 的组上，由 (2.10) 的一阶矩，$p_l(y)$ 至少一半质量在 $0\le y\le C h^2/m^2$。用 (2.9) 在这段积分可知，该组对 (2.17) 的贡献至多为 $C h/m$，所有这些组共至多 $C\delta$。所以 (2.17) 的主项必须来自 $l$ 与 $m$ 同阶的角动量。

对剩下的 $l\ge\delta m$，用 $p_l(y)$ 的归一化分布对 $(y+\varepsilon)^{-3/2}$ 取 Jensen 下界。由 (2.10)，
$$
 \liminf_m\frac12\int_0^1\frac{F_m(y)}{(y+\varepsilon)^{3/2}}\,dy
 \ge (1-C\delta)(1+\varepsilon/\delta^2)^{-3/2}.
$$
沿 (2.14) 的子列，先固定 $\varepsilon>0$ 传到极限，再依次让 $\varepsilon,\delta$ 趋零，就得到 (2.16)。这里不能把未正则化的奇异函数直接乘在有限球面上的 $F_m$ 上，因 $F_m(0)>0$。

现在 (2.15)、(2.16) 和 $\frac12\int_0^1 y^{-1/2}\,dy=1$ 合在一起，强制连续函数 $F(y)=y$。因此 $C(t)=t$。所有子列给出同一结果，故 (2.3) 第一式成立。再对两点独立积分，因 $\int x\cdot z\,d\sigma(x)d\sigma(z)=0$，有界收敛给出 (2.3) 第二式。这证明了定理 2.1。

### 2.6 自旋场的重建与手性

这一步有[独立推导](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场的联合矩与手性.md)。对实向量场 $f$ 令 $X_m(f)=\int f(x)\cdot\mathbf s(x)\,d\sigma$。单轨道的局域自旋在单占空间是 Pauli 矩阵，在空位或双占时为零，因此
$$
 \|X_m(f)\|\le\|f\|_1,\qquad
 \|[X_m(f),X_m(h)]\|\le \frac{2N}{M^2}\|f\|_\infty\|h\|_\infty .
$$
第二式使用单粒子矩阵的范数至多为 $\|f\|_\infty/M$。先在可数个稠密光滑测试场的所有乘积上取极限，再使用交换的有界自伴算符的联合谱定理。这给出经典随机场 $w$ 的矩，几乎处处 $|w|\le1$。由 $L^1$ 范数界可把测试扩充到全部连续函数。按 (2.3)，其一次球谐投影 $\Pi_1 w(x)=Ax$ 满足
$$
 \mathbb E\|\Pi_1 w\|_2^2
 =3\iint(x\cdot z)^2\,d\sigma(x)d\sigma(z)=1 .
$$
而 $\|\Pi_1 w\|_2^2\le\|w\|_2^2\le1$。故几乎每个样本都有 $w(x)=Ax$、$|Ax|=1$，即 $A\in O(3)$。这一步只用了两点关联，还不能区分两个取向。

对 $N=M-1$，任取一个保向旋转 $U$，写 $n(x)=Ux$，$q=\langle X_m(n)\rangle$。在局部正向切架 $e_1,e_2$ 上，沿两方向的导数满足
$$
 (\partial_1+i\partial_2)P_x=\sqrt m\,|0\rangle\langle1| .
$$
这里 $0$ 为最高权相干轨道，$1$ 为下一条轨道，选取与切架相容的相位。令 $\alpha,\beta$ 分别表示平行和反平行于 $n(x)$ 的两个自旋态。由 Pauli 矩阵和 $\Delta n=-2n$，在球面分部积分得到
$$
 q=\sqrt m\int\operatorname{Re}\langle c^\dagger_{0\beta}c_{1\alpha}\rangle
                            \,d\sigma(x) .
$$
若最高权轨道已有 $\alpha$ 电子，此跃迁要产生双占。其余可能情形需要该轨道本来为空，跃迁后含 $\beta$ 电子。记 $\delta=M\int\langle n_{x\uparrow}n_{x\downarrow}\rangle\,d\sigma$。对这两部分分别用 Cauchy–Schwarz，得到
$$
 q\le\sqrt{m/M}\left(\sqrt\delta+
               \sqrt{(1+\delta)(m/M-q)/2}\right).
 \tag{2.18}
$$
由 (2.7)，每个极限值都满足 $q_*\le1/2$。

若极限分布的支撑含 $U$，用 $K_m=(1+X_m(n))/2$ 对原态左右各乘 $K_m^p$ 再归一化。每个固定 $p$ 的极限分布即按
$\left[(1+\operatorname{tr}(U^{\mathsf T}A)/3)/2\right]^{2p}$
加权并归一化，分母有正极限。由于 $\|[K_m^p,n_{x\uparrow}n_{x\downarrow}]\|\le2p/M$，这些条件态的双占估计 (2.7) 仍成立。证明时先把双占投影移过 $K_m^p$，对范数平方估计，再乘 $M$，交换子只付出 $O(p^2/M)$。因此 (2.18) 仍限制每个条件极限的 $q_*$ 不超过 $1/2$。但让 $p\to\infty$，权重只在 $A=U$ 达到最大，$q_*$ 必趋于 1。这个矛盾排除了所有正向旋转。

完整粒子空穴反幺正变换在厄米矩阵上将 $\mathrm d\Gamma(B)$ 送到 $\operatorname{tr}(B)-\mathrm d\Gamma(B)$。它保持 $W_m$，交换 $d$ 的两个符号，同时将三个自旋分量都变号。经典矩为实，反幺正变换带来的复共轭不影响它们。因此多一个电子时取向相反，$\det A=+1$。对归一化基态投影，整体自旋旋转不变性使 $\pi$ 左不变，故为该分支的均匀分布。

反过来，[试探态式 (4.4)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-4)中用 $m/2$ 的轨道角动量与 $1/2$ 自旋耦合，取低一支或高一支填满。两种 Slater 行列式的自旋期望各为 $d(m/M)x$，能量满足 (2.1)。在任一 Slater 态上，单体可观测量 $X_m(f)=\mathrm d\Gamma(b)$ 的方差至多为 $N\|b\|^2=O_f(M^{-1})$，这是占据投影 $\Pi$ 给出的 $\operatorname{Tr}\Pi b(I-\Pi)b$。因此所有固定阶矩都收敛到该确定场的矩。逐个旋转自旋方向并按任一指定的概率分布取混态，就实现了对应分支上的任意混合。定理 2.2 证毕。

### 2.7 静电能尺度上的非径向态

调节径向 Slater 行列式中两个自旋分量的相对权重，可以确定刚性失效的尺度。仍取 $N=M-1=m$，在以北极为量子化轴的轨道基 $|l\rangle$ 中占据 $m$ 个正交态
$$
 \varphi_l=a_l |l,\downarrow\rangle-b_l |l+1,\uparrow\rangle,\qquad
 a_l^2=t_l=\frac{\lambda(m-l)}{\lambda(m-l)+l+1},
 \qquad b_l^2=1-t_l,\quad 0\le l<m,
 \tag{2.19}
$$
其中 $a_l,b_l$ 取正，$\lambda>0$ 固定且不等于 1。记占据投影为 $\Pi$，另置 $t_{-1}=1,t_m=0$。则
$$
 \frac{\langle S_{\rm tot}^z\rangle}{M}
 \ \longrightarrow\
 \frac12-\int_0^1\frac{\lambda(1-z)}{\lambda(1-z)+z}\,dz\ne0 .
$$
上述积分在 $\lambda=1$ 时为 $1/2$，且随 $\lambda$ 严格递增。

下面验证能量上界。全极化满带与 $\Pi$ 的逐轨道占据差为 $h_l=t_{l-1}-t_l$，它们非负、和为 1，且由 (2.19) 有 $h_l\le C_\lambda/m$。因此缺电子密度
$\rho(x)=M\sum_{l=0}^{m} h_l|\langle l|u_x\rangle|^2$
一致有界。[稀释电荷式 (5.5)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-5)中相对于均匀密度的静电部分至多 $C_\lambda/\sqrt m$，因为单位球上弦长倒数可积。

用 $J_i$ 表示轨道角动量。写 $b_m=1,a_m=0$。稀释电荷能量分解中式 (5.10) 的相邻轨道恒等式给出
$$
 \sum_i\|[J_i,\Pi]\|_{\rm HS}^2
       =m+2E_- -2\sum_{l=0}^{m-1} t_l^2,\qquad
 E_-=\|(I-\Pi)J_-\Pi\|_{\rm HS}^2 .
$$
把 $J_-\varphi_l$ 投到下一对中与 $\varphi_{l+1}$ 正交的方向。所得振幅的绝对值为
$$
 b_lb_{l+1}\left|
 \sqrt{(m-l)(l+1)}\,\frac{a_l}{b_l}
 -\sqrt{(m-l-1)(l+2)}\,\frac{a_{l+1}}{b_{l+1}}
 \right|=\sqrt\lambda\, b_l b_{l+1}.
$$
最后一对直接取 $|m,\downarrow\rangle$ 为未占方向。因此 $E_-=\lambda\sum_{l=0}^{m-1}b_l^2 b_{l+1}^2$。

令 $D(z)=\lambda(1-z)+z$。上式与 $\sum t_l^2$ 相减，用光滑 Riemann 和得
$$
 E_- -\sum_l t_l^2
 =m\int_0^1\frac{\lambda z^2-\lambda^2(1-z)^2}{D(z)^2}\,dz
   +O_\lambda(1)=O_\lambda(1),
$$
因为被积函数是 $-\lambda\,d[z(1-z)/D(z)]/dz$。于是角动量交换子平方和为 $m+O_\lambda(1)$。由[稀释电荷式 (5.5)–(5.7)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-5)，交换部分至多 $C_m/4+O_\lambda(m^{-1})$。合并静电能，得 $\langle W_m\rangle\le C_m/4+O_\lambda(m^{-1/2})$。粒子空穴变换给出另一侧的例子。若存在子列在 (2.1) 的尺度上也趋于基态，则由定理 2.1 总自旋密度必须趋零，矛盾。故这些例子的超额能量恰为 $\Theta_\lambda(g/\sqrt m)$。定理 2.3 证毕。

### 2.8 宏观自旋矩的物理含义

式 (2.3)、(2.4) 刻画宏观平均量。两点关联对两个位置作共同的空间旋转平均，量子态本身可以不具旋转对称性。这些估计没有给出任意一对固定位置上未经平均的逐点收敛，也没有给出波函数按向量范数向某个 Slater 行列式的收敛。同点的自旋涨落仍是量子涨落。[小球面计算](../../supplementary/Quantum-Hall-ferromagnets/checks/hedgehog/README.md)核验了有限尺寸系数、粒子空穴变换的符号和观测量的归一化。

<a name="sec-3"></a>

## 3. 共形纹理与磁化曲线

上面构造的非径向行列式只需付出 $g/\sqrt m$ 量级的超额能量，就能产生非零的宏观磁化。在这一尺度上，可以确定一般多体态的条件电荷密度，并求出给定宏观形状时的最低能量。同一个行列式族可以达到所得下界。再利用总自旋多重态的投影，便得到精确指定 $S^z$ 时的最低能量。

### 3.1 重标度能量与允许的自旋场

[早期球面研究](https://arxiv.org/pdf/cond-mat/9507054#page=2)预言了带电自旋纹理的角动量，[经典场和微观试探态的比较](https://arxiv.org/pdf/cond-mat/9705125#page=2)考察了梯度能、静电能和塞曼能之间的竞争。已有结果的范围和检索局限见[文献核对](../../supplementary/Quantum-Hall-ferromagnets/静电尺度查新.md)。这里需要对重标度能量有界的所有纯态和混态建立下界。

仍取 $N=M+d$，$d=\pm1$，先令塞曼劈裂为零。扣除均匀电荷项和单电荷能量的主项，定义无量纲超额能量
$$
 \begin{split}
 C_m&=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\\
 W_m&=H_m(N)/g-\tfrac12(\sqrt{2/m}\,N^2-C_m N),\\
 \mathcal E_m&=\sqrt{2m}\,(W_m-C_m/4).
 \end{split}\tag{3.1}
$$
[单电荷能量界](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md)及[径向试探态](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-4)给出 $-O(m^{-1/4})\le\min\operatorname{spec}\mathcal E_m\le0$。因此 $\langle\mathcal E_m\rangle$ 有上界，恰好意味着总能量比该粒子数的基态高至多 $O(g/\sqrt m)$。

极限自旋场是球面到自身的保角双射。对多种形状的混合，须先按自旋场对电荷取条件期望，才能区分各形状静电能的平均值与平均电荷密度所产生的静电能。

#### 3.1.1 观测量与收敛

沿用相干投影 $P_x$、球面概率测度 $d\sigma=d\Omega/(4\pi)$ 和扣去满带贡献的轨道观测量 $T$。对实向量场 $F$ 和实标量函数 $f$，自旋和电荷观测量分别为
$$
 \begin{aligned}
 \mathbf s(x)&=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),
 &X_m(F)&=\int F(x)\cdot\mathbf s(x)\,d\sigma(x),\\
 \mathcal T_m f&=M\int f(x)P_x\,d\sigma(x),
 &Q_m(f)&=d\,T(\mathcal T_m f).
 \end{aligned}\tag{3.2}
$$
这样 $\int\mathbf s\,d\sigma=2\mathbf S/M$，$\mathbf S$ 为总自旋。两侧均以一份净电荷为正，故 $Q_m(1)=I$。$Q_m(f)$ 在 $f\ge0$ 时未必为正。以下测试函数取连续函数，除非另作说明。

若 $P_m,R_m$ 是有限个 $X_m(F)$ 的任意固定有序多项式，将 $X_m(F)$ 换成 $\int F\cdot w\,d\sigma$ 得交换多项式 $P(w),R(w)$。称自旋矩收敛到概率律 $\pi$，是指对所有这样的 $P_m$ 都有
$$
 \lim_m\langle P_m\rangle=\int P(w)\,d\pi(w).
 \tag{3.3}
$$
$\pi$ 可以集中在一个确定的场上，也可以描述许多场的混合。

#### 3.1.2 条件电荷与变分极限

以 $\mathcal M_d$ 表示单位球面上拓扑次数为 $d$ 的共形双射，包括反向情形。取保向立体坐标，在 $d=+1$ 时它们是 $z\mapsto (az+b)/(cz+e)$，$ae-bc\ne0$。在 $d=-1$ 时把 $z$ 换成 $\bar z$。对 $w\in\mathcal M_d$，
$$
 J_w=|\partial_1w\times\partial_2w|=\tfrac12|\nabla w|^2,\qquad
 \int J_w\,d\sigma=1,\qquad
 \mathcal C(w)=\iint\frac{(J_w(x)-1)(J_w(y)-1)}{|x-y|}
                  \,d\sigma(x)d\sigma(y),
 \tag{3.4}
$$
其中两个导数沿单位正交切向，分母是单位球的弦长。

**定理 3.1　自旋矩与静电能。** 对全多体空间中任意纯态或混态序列，若 $\sup_m\langle\mathcal E_m\rangle<\infty$，则可取自旋矩收敛的子列。对任一这样的子列，$\pi$ 集中于 $\mathcal M_d$，并有
$$
 \boxed{\begin{aligned}
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
    &=\int\overline{P(w)}R(w)
                 \left(\int f J_w\,d\sigma\right)d\pi(w),\\
 \liminf_m\langle\mathcal E_m\rangle&\ge\int\mathcal C(w)\,d\pi(w).
 \end{aligned}}\tag{3.5}
$$
反过来，给定 $\mathcal M_d$ 上任一右端有限的概率律，都能构造满足 (3.3)、(3.5) 且能量收敛到该右端的序列。确定的场可用单个 Slater 行列式实现。

若能量确实收敛到下界，则对任意光滑实 $f$ 还有
$$
 \lim_m\langle Q_m(f)^2\rangle
   =\int\left(\int fJ_w\,d\sigma\right)^2d\pi(w).
 \tag{3.6}
$$
因此在最优序列中，自旋形状在均方意义下决定了低阶电荷。具体地，记 $j_f(w)=\int fJ_w\,d\sigma$。由 (3.5)、(3.6)，$\lim_m\langle(Q_m(f)-P_m)^\dagger(Q_m(f)-P_m)\rangle=\|j_f-P\|_{L^2(\pi)}^2$，对所有自旋多项式取下确界即为零。无需对 (3.15) 中另行构造的条件态断言二阶矩收敛。这里没有假设态有给定的自旋、轨道角动量或旋转对称性。

#### 3.1.3 磁化与能量

令 $p(w)=|\int w\,d\sigma|$。每个 $w\in\mathcal M_d$ 都由一个轴对称标准场独立转动自旋和空间坐标得到。对某个唯一的 $0\le r<1$，把密度最大处转到北极后，
$$
 J_r(x)=\frac{1-r^2}{(1-r x_3)^2},\qquad
 p=p(r)=\frac1r-\frac{1-r^2}{r^2}\operatorname{atanh}r .
 \tag{3.7}
$$
在 $r=0$ 取连续值 $p=0$。$p(r)$ 严格递增至 1。以 $\mathsf P_\ell$ 表示 Legendre 多项式，定义
$$
 A_\ell(r)=\frac12\int_{-1}^1\frac{1-r^2}{(1-rt)^2}\mathsf P_\ell(t)\,dt,\qquad
 \Phi(p(r))=\sum_{\ell\ge1} A_\ell(r)^2,\qquad
 \Phi(1)=+\infty .
 \tag{3.8}
$$
则 $\mathcal C(w)=\Phi(p(w))$。$\Phi$ 在 $[0,1)$ 光滑、严格递增且严格凸，并且 $\Phi(p)=p^2+O(p^4)$。

**定理 3.2　磁化与角动量。** 给定允许的自旋磁量子数 $s_m$，若 $2s_m/M\to u\in[-1,1]$，则
$$
 \boxed{\displaystyle\lim_m\min\operatorname{spec}
           \left.\mathcal E_m\right|_{S^z=s_m}=\Phi(|u|).}
 \tag{3.9}
$$
加入塞曼项。对任一固定实数 $h$，
$$
 \boxed{\displaystyle
 \lim_m\min\operatorname{spec}(\mathcal E_m-2hS^z/M)
      =\Phi(p_h)-|h|p_h,\qquad
 p_h\in[0,1),\quad \Phi'(p_h)=|h| .}
 \tag{3.10}
$$
用物理单位表示，带符号的塞曼耦合系数为 $2h g/(M\sqrt{2m})$。若态的能量高出 (3.10) 左侧相应尺寸的最小值 $o(1)$，则按谱测度有 $2S^z/M\to\operatorname{sgn}(h)p_h$ 依概率成立。磁化强度关于 $h$ 的初始斜率为 $1/2$。

对 (3.9) 中 $|u|<1$ 的近极小态和 (3.10) 中的近极小态分别置 $v=u$ 和 $v=\operatorname{sgn}(h)p_h$。每个极限场都满足 $\int w\,d\sigma=v\hat z$。若用 $S,L$ 表示总自旋和总轨道角动量的量子数，还分别有
$$
 \frac{2S}{M}\longrightarrow |v|,\qquad
 \frac{2L}{M}\longrightarrow |v|
 \tag{3.11}
$$
依概率成立。因此两个角动量的重标度大小在极限中相同，零场时两者的方向仍可独立旋转。

### 3.2 能量控制与自旋矩的紧性

同径向情形一样，作用在全部模式上的粒子空穴反幺正变换将厄米矩阵 $B$ 对应的 $\mathrm d\Gamma(B)$ 变为 $\operatorname{tr}B-\mathrm d\Gamma(B)$。它保持 $W_m$ 和 (3.2) 中的 $Q_m$，使 $d$ 和三个自旋分量变号，从而翻转极限场的拓扑次数。复共轭不影响极限场的实矩。自旋旋转将符号相反的塞曼耦合相互对应，因此只须处理 $d=-1$。

记 $D_x=T(P_x)$，$p_i(x)$ 为相干轨道 $u_x$ 恰有 $i$ 个电子的投影。取 $L^2(d\sigma)$ 上实正交归一球谐 $Y_{\ell a}$，$Y_{00}=1$。令 $B\ge0$ 为 $\langle\mathcal E_m\rangle$ 的统一上界。[静电尺度上的谐波能量下界](../../supplementary/Quantum-Hall-ferromagnets/复核/静电尺度上的谐波能量下界.md)证明
$$
 \begin{aligned}
 M\int\langle D_x^2\rangle\,d\sigma
 &=1+2M\int\langle p_2(x)\rangle\,d\sigma=1+O_B(m^{-1/2}),\\
 \langle\mathcal E_m\rangle&\ge
 \sum_{\ell=1}^{J}\frac1{2\ell+1}\sum_a\langle Q_m(Y_{\ell a})^2\rangle
 -C(1+B)\big((J+1)^3/m\big)^{1/4}
 \qquad(J+1\le c m^{1/3}).
 \end{aligned}\tag{3.12}
$$
第一行用了 $D_x^2=p_0(x)+p_2(x)$ 和 $M\int(p_0-p_2)\,d\sigma=I$。第二行保留了整个二阶矩。若只保留电荷均值的平方，就会低估许多形状混合时的能量。

由 $\|X_m(F)\|\le\|F\|_1$ 及
$\|[X_m(F),X_m(G)]\|\le 2N\|F\|_\infty\|G\|_\infty/M^2$，
[联合矩构造第 1 节](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场的联合矩与手性.md)的前半部分给出 (3.3) 的收敛子列。此时只知 $w$ 在 $L^\infty(d\sigma;\mathbb R^3)$ 闭单位球中，概率律按弱星拓扑理解。下面证明 $|w|=1$ 几乎处处。

令 $x\cdot z=t=1-2y$，$E_{xz}=|u_x\rangle\langle u_z|$，用 Haar 概率取平均。相干轨道路径界和自旋恒等式给出
$$
 \begin{aligned}
 F_m(y)&=\int\langle T(E_{Rx,Rz})^\dagger T(E_{Rx,Rz})\rangle\,dR
                   \le C_B(y+1/m),\\
 \int\langle\mathbf s(Rx)\cdot\mathbf s(Rz)\rangle\,dR
 &=1-2F_m(y)+2(1-y)^m
           -\int\langle D_{Rx}D_{Rz}\rangle\,dR .
 \end{aligned}\tag{3.13}
$$
见[径向纹理式 (2.9)、(2.13)](#sec-2)。第一式只需 (3.12) 第一行，第二式是费米反对易关系。末项由 Cauchy–Schwarz 至多 $O_B(1/M)$。这里没有沿用更低能量尺度上才有的低阶电荷消失结论。

把第二行左边展开为 $\sum_{\ell=0}^m b_{m,\ell}\mathsf P_\ell(t)$。由加法定理，
$$
 b_{m,\ell}=\sum_{a,i}\langle X_m(Y_{\ell a}\hat e_i)^2\rangle\ge0,\qquad
 \sum_\ell b_{m,\ell}=\int\langle\mathbf s(x)^2\rangle\,d\sigma\le3 .
$$
由 (3.3)，固定 $\ell$ 时 $b_{m,\ell}\to b_\ell=\int\|\Pi_\ell w\|_2^2d\pi(w)$，其中 $\Pi_\ell$ 为第 $\ell$ 阶球谐投影。对 $-1<t<1$ 有 $\mathsf P_\ell(t)\to0$，所以整条级数逐点收敛到 $\sum b_\ell\mathsf P_\ell(t)$。这条极限级数在闭区间上一致收敛。由 (3.13) 先取 $m\to\infty$ 再令 $y\downarrow0$，得到
$$
 \int\|w\|_2^2\,d\pi=\sum_\ell b_\ell=1 .
$$
结合 $|w|\le1$ 即得所需的单位长度。这里先取不同点的极限，避开了同点自旋平方的量子涨落。

### 3.3 从自旋场恢复电荷

#### 3.3.1 按宏观自旋场取条件期望

由 (3.12)，平均双占乘 $M$ 趋零，平均空位乘 $M$ 趋 1。[自旋场与条件电荷测度](../../supplementary/Quantum-Hall-ferromagnets/复核/自旋场与条件电荷测度.md)证明，在任意 (3.3) 收敛的子列上可再取子列，使每个场有相应的条件概率测度 $\mu_w$，且
$$
 \begin{split}
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
 &=\int\overline{P(w)}R(w)\,\mu_w(f)\,d\pi(w),\\
 \liminf_m\langle Q_m(f)^2\rangle&\ge\int \mu_w(f)^2\,d\pi(w).
 \end{split}\tag{3.14}
$$
关键是 $\sup_x\|[p_i(x),P_m]\|\le C_P/M$。把投影的交换子写成 $[p_i,P_m]p_i+p_i[p_i,P_m]$ 后，空轨道或双占的稀少性再给出 $M^{-1/2}$ 的因子。于是电荷与自旋的交叉矩可用正的空位测度分解。第二行则是在态内积下，将 $Q_m(f)$ 投向全部自旋多项式所给出的下界。

条件电荷测度构造的第 3 节还证明，对几乎每个 $w$ 都可以取随 $m$ 变化的自旋多项式左右作用并归一化，得到一列态 $\omega_{m,w}$，使
$$
 \omega_{m,w}(\mathbf s)\rightharpoonup w,\qquad
 M\int\omega_{m,w}(p_2)\,d\sigma\longrightarrow0,\qquad
 M\omega_{m,w}(p_0)\,d\sigma\rightharpoonup\mu_w .
 \tag{3.15}
$$
这一步用逐次加细的有限划分和条件期望收敛。不能假定新态也有原来那样的能量上界。

#### 3.3.2 接触条件决定手性和面积

[接触约束与共形方程](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md)只用 (3.15) 和 $|w|=1$，证明 $w$ 有光滑代表，并且对正向标准正交切架有
$$
 \partial_2w=-w\times\partial_1w,\qquad
 \tfrac12|\nabla w|^2\,d\sigma\le\mu_w .
 \tag{3.16}
$$
其中的机制可以从一个轨道跃迁看出。取 $|0\rangle=u_x$，$|1\rangle$ 为次高权轨道，选相位使 $(\partial_1+i\partial_2)P_x=\sqrt m\,|0\rangle\langle1|$。以 $G_m(x)$ 表示相干轨道上的 $2\times2$ 一体自旋密度矩阵，$\omega=\omega_{m,w}$。则对单位旋量 $a,b$，
$$
 |a^\dagger(\partial_1+i\partial_2)G_m\,b|
 =\sqrt m\,|\omega(c_{0b}^\dagger c_{1a})|
 \le\sqrt{m\omega(p_2)}+\sqrt{m\omega(p_0)}\sqrt{b^\dagger G_m b}.
$$
跃迁成功时，或者在末态造成双占，或者初态有空位且末态含自旋 $b$。上式给出局部导数的 $L^2$ 界。取 $b$ 在极限投影 $(I+w\cdot\boldsymbol\sigma)/2$ 的核中，右边的 $L^1$ 范数趋零。由此一个复导数的非对角元为零，另一个的模方由 $\mu_w$ 控制，恰得 (3.16)。利用二维雅可比的对数势估计可证弱解连续，再转入立体坐标即得反全纯性。

非常值的反全纯球面映射是反有理函数。它的覆盖次数为 $\int|\nabla w|^2d\sigma/2$，是正整数。(3.16) 右侧只有一个单位的电荷，故次数只能是 1，且 $\mu_w=J_w\,d\sigma$。尚有常值场要排除。仅用 (3.15) 做不到这一点，例如把全极化满带中的一个空穴按任意位置分布混合就能满足 (3.15)。

#### 3.3.3 排除完全极化

先考虑能量与总自旋的共同本征态，$\mathcal E_m\le B$。[排除满极化电荷集中](../../supplementary/Quantum-Hall-ferromagnets/复核/排除满极化电荷集中.md)证明
$$
 \limsup_m (2S/M)^2\le1-\frac{1}{(1+B)(1+2B)} .
 \tag{3.17}
$$
这里只解释排除端点所需的较弱版本。记 $q_{m,\ell}=\sum_a\langle Q_m(Y_{\ell a})^2\rangle/(2\ell+1)$，固定阶上取极限 $q_\ell$。(3.12) 给出 $\sum_{\ell\ge1}q_\ell\le B$。单靠这条和式，不能排除电荷在某几阶上有很大的涨落。利用双重对易子估计
$\langle[Q_m(f),[W_m,Q_m(f)]]\rangle=O_{B,f}(m^{-1/2})$，
证明 $Q_m(Y_{\ell a})$ 作用后的向量仍有消失的积分双占。利用 $D_x^3=D_x$ 和加法定理，得到每一阶的点电荷上界 $q_\ell\le1$。

另一方面，沿任意轴从最高权起取一段连续轨道，其中的电子数有整数谱。把相应的方差下界对方向和区段长度求和，若 $2S/M\to1$，就有
$$
 1\le\sum_{\ell\ge1}\frac{q_\ell}{\ell(\ell+1)} .
$$
这里还用到了 (3.13)。满极化使 $\int_0^1 F_m(y)\,dy\to0$，从而轨道张量阶数与 $m$ 同阶的部分不能贡献。中间阶数的估计见上述排除满极化的证明第 4 节。因为 $\sum_{\ell\ge1}1/[\ell(\ell+1)]=1$，每个 $q_\ell$ 都要等于 1，与总和有限矛盾。

对任意原态取 $\mathcal E_m,4\mathbf S^2/M^2$ 的联合谱测度。在 $\mathcal E_m\le K$ 的部分，(3.17) 使第二个量一致远离 1。另一部分的概率上极限由 (3.1) 后的下界至多为 $B/K$。令 $K\to\infty$，极限概率律在 1 处无原子。由 (3.3) 和有界支撑上的矩唯一性，第二个量的极限律正是 $|\int w\,d\sigma|^2$ 的分布。故常值单位场的概率为零。

这就证明了 $\pi(\mathcal M_{-1})=1$。此时条件测度只能是 (3.4) 的面元，因而 (3.14) 第一行的极限在原先 (3.3) 收敛的子列上已经唯一，得到 (3.5) 第一行。

### 3.4 能量下界和取等时的涨落

对光滑密度 $J$，$\int J\,d\sigma=1$，有
$$
 \iint \frac{(J(x)-1)(J(y)-1)}{|x-y|}\,d\sigma(x)d\sigma(y)
     =\sum_{\ell\ge1}\frac1{2\ell+1}\sum_a
                     \left(\int Y_{\ell a}J\,d\sigma\right)^2.
 \tag{3.18}
$$
先取 $0<t<1$，将核替换成 $(1-2t\,x\cdot y+t^2)^{-1/2}$。生成函数和球谐加法公式在右侧给每阶添加因子 $t^\ell$。令 $t\uparrow1$，左侧用 $t^{-1/2}/|x-y|$ 控制，右侧单调收敛，得 (3.18)。每个 $J_w$ 光滑即可，无须对不同 $w$ 有一致上界。

在 (3.12) 先固定 $J$，沿取得能量下极限的子列用 (3.14)，再令 $J\to\infty$。按 (3.18) 对非负级数与 $\pi$ 交换求和积分，得到 (3.5) 第二行。

若能量收敛到这一界，任意固定有限个实球谐的电荷二阶矩矩阵在极限中都等于相应的经典二阶矩矩阵。这里取对称化乘积。(3.14) 作用于任意实线性组合表明，任一矩阵极限减去经典值均为半正定。若有一个对角元留下严格正的余量，在 (3.12) 保留它并令 $J\to\infty$ 就违反取等条件。常数项由 $Q_m(1)=I$ 直接处理。

为推广到光滑实函数 $f$，将球谐展开分成 $\ell\le K$、$K<\ell\le\lfloor m^{1/4}\rfloor$ 和余项。对第二部分 $f_{\rm mid}$，用 (3.12) 和加权 Cauchy–Schwarz 得
$$
 \langle Q_m(f_{\rm mid})^2\rangle
 \le (B+o(1))\sum_{\ell>K}(2\ell+1)\sum_a |f_{\ell a}|^2 .
$$
余项的 $L^2$ 范数比 $m^{-1}$ 更快趋零，而 $\|Q_m(f)\|\le M\|f\|_1$。最后令 $K\to\infty$，经典一侧用 $\int J_w\,d\sigma=1$ 和球谐展开的一致收敛即可。这就证明了 (3.6)。

### 3.5 达到能量下界的 Slater 行列式

取 $d=-1$。写 $\lambda=(1-r)/(1+r)$，$0<\lambda\le1$，$D(z)=\lambda(1-z)+z$。用轨道角动量 $J_3$ 的权基 $|k\rangle$，其本征值为 $m/2-k$。按[单电荷试探族式 (2.19)](#sec-2)，填满以下 $m$ 个正交归一轨道
$$
 \varphi_k=\sqrt{t_k}|k,\downarrow\rangle-\sqrt{1-t_k}|k+1,\uparrow\rangle,\qquad
 t_k=\frac{\lambda(m-k)}{\lambda(m-k)+k+1},\quad 0\le k<m .
 \tag{3.19}
$$
将 $z_x=(u,v)^{\mathsf T}$ 代入，记 $z=|v|^2=(1-x_3)/2$。因为
$\langle u_x|k\rangle=\sqrt{\binom mk}\bar u^{m-k}\bar v^k$，
每个非零的 $\langle u_x|\varphi_k\rangle$ 都平行于 $(-\bar v,\sqrt\lambda\,\bar u)^{\mathsf T}$。因此自旋方向完全相同，其单位向量为
$$
 w_r(x)=\frac{(-\sqrt{1-r^2}\,x_1,-\sqrt{1-r^2}\,x_2,r-x_3)}{1-r x_3}.
 \tag{3.20}
$$
取 $\lambda=1$ 就是 $-x$。一般地，(3.20) 是先将立体坐标放大 $1/\sqrt\lambda$ 再作对径映射，雅可比为 (3.7)。对任意反 Möbius 变换，先在值域作对径映射，再对表示所得 Möbius 变换的二阶复矩阵作奇异值分解。左右酉矩阵给出两个球面旋转，中间两个正奇异值的比给出伸缩。通过交换两极可将这个比取为不小于 1。故独立作轨道和自旋旋转后，(3.20) 穷尽 $\mathcal M_{-1}$。对 $r\le1-1/n$，两组旋转与伸缩参数构成紧空间，自旋场及雅可比都连续依赖于参数。相同的场有相同的雅可比，故这部分场在弱星拓扑下紧，场到雅可比的映射也连续。取可数并即得所用的 Borel 可测性。

记 $t_{-1}=1,t_m=0$，$h_k=t_{k-1}-t_k$。缺电子密度为
$$
 \begin{gathered}
 \rho_m(x)=M\sum_{k=0}^m h_k\binom mk z^k(1-z)^{m-k},\qquad
 Mh_k=\frac{\lambda}{D(k/M)D((k+1)/M)},\\
 \rho_m(x)=\frac{\lambda}{D(z)^2}+O_\lambda(m^{-1})
          =J_r(x)+O_\lambda(m^{-1}).
 \end{gathered}\tag{3.21}
$$
最后一行是一致估计。在 $k\sim\operatorname{Bin}(m,z)$ 下，$k/M-z$ 的均值和二阶矩都是 $O(1/M)$，用二阶 Taylor 界即可。自旋期望为 $(1-\rho_m/M)w_r$。对任一固定 $F$，Slater 投影 $\Pi$ 下 $X_m(F)=\mathrm d\Gamma(b)$ 的方差为
$\operatorname{Tr}\Pi b(I-\Pi)b\le N\|b\|^2=O_F(1/M)$。
从右向左逐因子替换为极限期望，用 Cauchy–Schwarz 和其他因子的范数界，就得到确定场 $w_r$ 的全部矩。

能量用[稀释电荷式 (5.5)–(5.7)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-5)计算。对轨道角动量 $J_i$ 有
$$
 \begin{aligned}
 \langle\mathcal E_m\rangle&=
 \iint\frac{(\rho_m(x)-1)(\rho_m(y)-1)}{|x-y|}\,d\sigma(x)d\sigma(y)
      +\sqrt{2m}\,(X_m^{\rm ex}-C_m/4),\\
 X_m^{\rm ex}&\le\frac{C_m}{4(m+2)}
                       \sum_i\|[J_i,\Pi]\|_{\rm HS}^2 .
 \end{aligned}\tag{3.22}
$$
[逐轨道计算](#sec-2)给出交换子平方和 $m+O_\lambda(1)$，也可用[精确恒等式](../../supplementary/Quantum-Hall-ferromagnets/checks/conformal/README.md) $M-\sum_{k=0}^m h_k^2$。因此 (3.22) 中第二项的上界为 $O_\lambda(m^{-1/2})$。第一项由 (3.21) 及球面上弦长倒数的可积性收敛到 $\mathcal C(w_r)$。配合第 3.4 节的下界就得到能量收敛。旋转不改变该结论。

对一般的 $\pi$，先取有限原子分布逼近，同时逼近代价积分和全部自旋矩。例如独立按 $\pi$ 取样，以经验分布近似。强大数律对代价及可数稠密测试的全部矩同时成立，选一条这样的实现即可。对每个有限分布，用相应的 Slater 混合实现，按阶梯状对角选取随 $m$ 缓慢增加的原子数，便可使能量和每个固定矩都收敛。由 (3.5) 第一行自动得到含一次电荷的交叉矩。定理 3.1 证毕。

### 3.6 自旋投影与弱场下的角动量

#### 3.6.1 化成一个实变量

由 (3.20) 或其对径场直接积分，
$$
 p(r)=\frac12\int_{-1}^1\frac{r-t}{1-rt}\,dt
     =\frac12\int_{-1}^1 tJ_r(t)\,dt=A_1(r).
 \tag{3.23}
$$
第一项对 $r$ 的导数是 $(1-t^2)/(1-rt)^2$ 的平均，严格为正。结合 (3.18) 就得到 (3.7)、(3.8)。特别地，空间方向的电荷偶极矩与自旋平均有相同的长度，
$$
 \left|\int xJ_w(x)\,d\sigma(x)\right|=p(w).
 \tag{3.24}
$$
两个方向可以独立旋转。

[共形纹理的静电能与磁化曲线](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md)证明，$\Phi(p)-p^2$ 非减且凸。证明将 $A_\ell'(r)$ 和 $p'(r)$ 展开为幂级数，利用 Rodrigues 公式比较同次系数的比值，得 $d A_\ell/dp$ 非负且非减。于是 (3.8) 中第一项就是 $p^2$，余项之和凸。又当 $r\uparrow1$ 时 $J_r\,d\sigma$ 弱收敛到北极点质量，所以每个固定的 $A_\ell\to1$，从而 $\Phi(p)\to\infty$。这已足以证明 (3.10) 中解的唯一性和存在性。

#### 3.6.2 固定 $S^z$

对 $S^z=s_m$ 的态，(3.3) 的一阶和二阶矩使 $\int w_3\,d\sigma=u$ 几乎必然。此时 (3.5) 给出 (3.9) 的下界。若 $|u|=1$，任何能量有界的子列都会违反常值场被排除的结论，所以能量必趋于无穷大。

当 $|u|<1$，先固定 $|u|<p'<1$，取 (3.19) 及适当旋转，使 $2S^z/M$ 的期望趋于 $p'$。方差趋零，故其分解到总自旋 $S\ge|s_m|$ 的概率趋于 1。这里不要求 $S$ 精确等于 $|s_m|$。这个总自旋投影与 $\mathcal E_m$ 对易，且 $\mathcal E_m\ge-o(1)$，所以归一化投影后的能量上极限至多为 $\Phi(p')$。各总自旋多重态中能量与磁量子数无关，且由自旋的奇偶性，每个保留下来的多重态都含磁量子数 $s_m$。因此所求最低能量的上极限也至多是 $\Phi(p')$。令 $p'\downarrow|u|$ 即得 (3.9)，包括 $u=0$。

此论证避开了把 (3.19) 精确投到单个 $S^z$ 数值时可能极小的投影概率。对 (3.9) 的近极小态，由 $\Phi$ 严格递增，必有 $\int w\,d\sigma=u\hat z$ 几乎必然。此处的取等也使 (3.6) 成立。

#### 3.6.3 加入场并确定两个角动量

场项是有界的自旋平均量。在 (3.19) 中取 $p(r)=p_h$，将平均自旋转到 $\operatorname{sgn}(h)p_h\hat z$，由第 3.5 节得到 (3.10) 的上界。因而近极小态的 $\langle\mathcal E_m\rangle$ 有界。在任意 (3.3) 收敛的子列上以 (3.5) 作下界，写 $\mathbf u_w=\int w\,d\sigma$，得到
$$
 \int[\Phi(|\mathbf u_w|)-h(\mathbf u_w)_3]\,d\pi(w)
 \ \ge\ \min_{0\le p<1}\{\Phi(p)-|h|p\}.
$$
右边就是试探上界的最优值。取等要求 $\mathbf u_w=\operatorname{sgn}(h)p_h\hat z$ 几乎必然，同样给出 (3.6)。由各阶自旋矩收敛，$2S^z/M$ 和 $4\mathbf S^2/M^2$ 的谱测度趋于对应点质量。这证明磁化收敛及 (3.11) 中关于自旋的部分。

为控制轨道角动量，注意 $\mathcal T_m x_i=J_i/(m/2+1)$。对 $i=3$ 由第 $k$ 个轨道上 $x_3$ 的平均值 $(m-2k)/(m+2)$ 得到，其余用旋转。令 $\mathbf L$ 为总轨道角动量，结合 (3.6)、(3.24) 得
$$
 \frac{\langle\mathbf L^2\rangle}{(m/2+1)^2}
 =\sum_{i=1}^3\langle Q_m(x_i)^2\rangle\ \longrightarrow\ v^2 .
 \tag{3.25}
$$
若取共同本征态，这已给出 $2L/M\to|v|$。对一般的近极小态，若有沿子列不趋零的概率落在 $|2L/M-|v||\ge\epsilon$，就可投到这一谱空间并归一化。因为该投影与能量、磁量子数及场项均对易，且相对最低能量的超额非负，所得态仍是近极小态。再从中选取能量最低的共同本征态，便同 (3.25) 的本征态结论矛盾。定理 3.2 证毕。

### 3.7 磁化曲线的端点渐近式

用[经典积分的端点展开](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md)，令 $h\ge0$，$e(h)=\Phi(p_h)-hp_h$。当 $h\downarrow0$，
$$
 \Phi(p)=p^2+\frac{81}{100}p^4+O(p^6),\qquad
 p_h=\frac h2-\frac{81}{400}h^3+O(h^5),\qquad
 e(h)=-\frac{h^2}4+\frac{81}{1600}h^4+O(h^6).
$$
当 $h\to\infty$，令 $b=3^{1/3}\pi^{4/3}/16$，有
$$
 1-p_h\sim b\,h^{-2/3}(\log h)^{1/3},\qquad
 e(h)+h\sim3b\,(h\log h)^{1/3}.
$$
在 $h\to\infty$ 的极限中，电荷自能主项是剩余塞曼能 $h(1-p_h)$ 的两倍。两个端点的展开都针对固定 $h$ 令 $m\to\infty$ 后得到的曲线。由此不能确定有限球面上每一级自旋跳变的位置，也不能推出固定物理劈裂下的响应。

[数值核对及数据表](../../supplementary/Quantum-Hall-ferromagnets/checks/conformal/README.md)以两体矩阵元和角动量分解分别计算行列式能量，用两种积分计算极限曲线。$h=1,4,16$ 对应 $p_h$ 约为 $0.385508,0.694431,0.866725$。这些核对只涉及试探态和经典积分。全多体空间的下界用到的是 (3.12)–(3.18)。

<a name="sec-4"></a>

## 4. 固定净电荷的变分极限与球面静电尺度上的束缚

对单电荷，由雅可比的局域上界可知，非常值的极限自旋场必恰好覆盖球面一次。当 $N=M+dk$ 且 $k>1$ 时，局域微分不等式还允许次数小于 $k$ 的映射。若有部分电荷未体现在自旋场中，静电能就会改变，从而影响合并与分离两种情形的能量比较。下面先在固定 $h$ 下定义这个能量差，再借助整数电子计数确定覆盖次数。

### 4.1 两个相同球面上的能量差

两个球面的磁通、半径和轨道磁场均取相同的值。固定 $h\ge0$，各粒子数扇区的基态能量定义为
$$
 E_{m,h}(N)=\min\operatorname{spec}
      \left(H_m(N)-\frac{2hg}{M\sqrt{2m}}S^z\right).
 \tag{4.1}
$$
对 $d=\pm1$，以 $g/\sqrt{2m}$ 为单位，定义两个同号电荷同处一个球面与分置两个球面的能量之差
$$
 B_{m,d}(h)=\frac{\sqrt{2m}}g
       \big[E_{m,h}(M+2d)+E_{m,h}(M)-2E_{m,h}(M+d)\big].
 \tag{4.2}
$$
两边可想成两个相距无穷远、彼此无相互作用的相同球面。总电子数都是 $2M+2d$，所以同一个化学势和固定的均匀背景不会影响比较。若在每个电子数上分别修改背景，使每个球都保持中性，则会改变这个差值。

**定理 4.1　束缚。** 先在每个固定 $h$ 下取 $m\to\infty$，则 $B_{m,d}(h)$ 有与 $d$ 无关的极限 $B(h)$。它连续，满足
$$
 \begin{gathered}
 B(h)>0\quad(0\le h\le1),\qquad B(h)<-\tfrac1{20}(h/100)^{1/3}\quad(h\ge100),\\
 \boxed{\displaystyle B(h)\sim-6b\,(h\log h)^{1/3}
       \quad(h\to\infty),\qquad b=\frac{3^{1/3}\pi^{4/3}}{16}.}
 \end{gathered}\tag{4.3}
$$
因此，对任意固定的 $h\ge100$，在充分大的球面上都有 $B_{m,d}(h)<0$。式 (4.1) 中的物理劈裂随球面增大而趋于零。这里的大 $h$ 渐近式针对完成这一步极限后得到的函数。

[有效场论与 Hartree–Fock 计算](https://arxiv.org/pdf/cond-mat/9704121#page=2)预言了双电荷束缚，并指出对数因子来自一次纹理的远场。[多斯格明子场论](https://arxiv.org/pdf/cond-mat/9705224#page=2)也研究过配对。要确定 (4.2) 中三个多体基态能量组合的符号，须将一种分配的能量上界与另一种分配的能量下界比较。

#### 4.1.1 总静电能与非均匀部分的静电能

令 $\mathcal R_{d,k}$ 表示拓扑次数为 $dk$ 的有理或反有理映射 $w:S^2\to S^2$，$k\ge1$ 为固定整数。保向立体坐标中，这些映射是 $P(z)/Q(z)$ 或 $P(\bar z)/Q(\bar z)$，其中 $P,Q$ 互素且最大次数等于 $k$。现在令 $\mathcal C$ 作用于电荷测度，球面概率测度 $d\sigma$ 的归一化保持不变。记
$$
 \begin{gathered}
 J_w=\tfrac12|\nabla w|^2,\qquad
 p(w)=\left|\int w\,d\sigma\right|,\qquad
 \mathcal C(\nu)=\iint\frac{d\nu(x)d\nu(y)}{|x-y|},\\
 \Psi_k(h)=\min_{w\in\mathcal R_{d,k}}
       \big\{\mathcal C(J_w\,d\sigma)+h(1-p(w))\big\},\qquad \Psi_0(h)=0 .
 \end{gathered}\tag{4.4}
$$
取向翻转不影响最小值。$J_w$ 是无符号面积雅可比，积分为 $k$。当 $k=1$ 时，前面记为 $\mathcal C(w)$ 的代价在此写作 $\mathcal C((J_w-1)d\sigma)$。由于均匀单位电荷在单位球面的势为 1，
$$
 \mathcal C(J_w\,d\sigma)=k^2+\mathcal C((J_w-k)d\sigma).
 \tag{4.5}
$$

定义
$$
 \gamma_m=\sqrt{2/m},\quad C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),
 \quad A_m(N)=\frac{\gamma_m M^2-C_m M}{2}
                 +(\gamma_m M-C_m/2)(N-M).
$$
$g A_m$ 是在填充一处取的仿射基准。[单电荷能量证明](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)所用的 $\mathcal K=H_m/g-A_m(N)$ 满足 $\mathcal K\ge |N-M|C_m/4$。在零塞曼劈裂下 $N=M$ 的全极化满带取等，在 $h\ge0$ 时向上极化还使场项最小。

**定理 4.2　各个固定电荷数的能量。** 对每个固定 $k\ge0$ 和 $h\ge0$，$N=M+dk$ 时有
$$
 \boxed{\displaystyle
 \frac{E_{m,h}(N)}g=A_m(N)+\frac{k C_m}{4}
            +\frac{\Psi_k(h)-h+o(1)}{\sqrt{2m}} .}
 \tag{4.6}
$$
在 $h$ 的紧区间上误差一致。特别地，
$$
 B(h)=\Psi_2(h)-2\Psi_1(h).
 \tag{4.7}
$$
在零塞曼劈裂下，$\Psi_1(0)=1$ 且对每个 $k\ge2$ 有 $\Psi_k(0)>k^2$。即使扣去均匀电荷项，此时多个电荷仍有严格正的球面静电修正。

#### 4.1.2 固定净电荷下的自旋矩

式 (4.6) 采用仿射基准，均匀净电荷的静电能仍计入比较。为单独考察形状的影响，与单电荷问题一样，扣除这一项并将能量重标度，记
$$
 W_m=H_m/g-\tfrac12(\gamma_m N^2-C_m N),\qquad
 \mathcal E_{m,k}=\sqrt{2m}\,(W_m-kC_m/4)
      =\sqrt{2m}\,(\mathcal K-kC_m/4)-k^2 .
 \tag{4.8}
$$
沿用相干投影 $P_x$。对一般的 $k$，自旋和电荷观测量写作
$$
 \begin{aligned}
 \mathbf s(x)&=\mathrm d\Gamma(P_x\otimes\boldsymbol\sigma),&
 X_m(F)&=\int F(x)\cdot\mathbf s(x)\,d\sigma(x),\\
 D_x&=\mathrm d\Gamma(P_x\otimes I_2)-1,&
 Q_m(f)&=dM\int f(x)D_x\,d\sigma(x).
 \end{aligned}\tag{4.9}
$$
这里 $Q_m(1)=kI$，与 $d$ 的符号无关。对任意固定的有序自旋多项式 $P_m$，将其中每个 $X_m(F)$ 换成 $\int F\cdot w\,d\sigma$，记所得为 $P(w)$。一般测试取连续实函数或向量场。

**定理 4.3　任意固定 $k\ge1$ 的变分极限。** 设一列纯态或混态满足 $\sup_m\langle\mathcal E_{m,k}\rangle<\infty$。则可以选取自旋矩收敛的子列。对每条这样的子列，存在 $\mathcal R_{d,k}$ 上的概率律 $\pi$ 使
$$
 \boxed{\begin{aligned}
 \lim_m\langle P_m\rangle&=\int P(w)\,d\pi(w),\\
 \lim_m\langle P_m^\dagger Q_m(f)R_m\rangle
   &=\int\overline{P(w)}R(w)\left(\int fJ_w\,d\sigma\right)d\pi(w),\\
 \liminf_m\langle\mathcal E_{m,k}\rangle
   &\ge\int\mathcal C((J_w-k)d\sigma)\,d\pi(w).
 \end{aligned}}\tag{4.10}
$$
反过来，给定任一右边代价有限的概率律，均有实现这些矩且能量收敛到该下界的序列。对确定的 $w$，可以取单个 Slater 行列式，并使放大后的能量误差为 $O_w(m^{-1/2})$。若在上述自旋矩收敛的子列上，能量期望收敛到 (4.10) 第三行右端，则沿该子列对任意光滑实 $f$ 还有
$$
 \lim_m\langle Q_m(f)^2\rangle
     =\int\left(\int fJ_w\,d\sigma\right)^2d\pi(w).
 \tag{4.11}
$$

这一变分极限的关键是覆盖次数恰为 $k$。逐点微分估计只能证明覆盖次数至多为 $k$，只有取等时，自旋场扫过的面积才足以确定全部条件电荷测度。

### 4.2 覆盖次数守恒

先证 (4.10) 的紧性和下界。作全空间的粒子空穴反幺正变换，$W_m$ 与 $Q_m(f)$ 不变，自旋翻转，$d$ 变号。整体自旋旋转可以将反向的外场转回原向。故对形状只需证少电子的情形。

#### 4.2.1 从局域双占到有理映射

[多电荷的谐波与条件测度](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md)将[单电荷证明](#sec-3)的前三步推广到固定 $k$。下面列出需要的结论。以 $p_i(x)$ 表示相干轨道中恰有 $i$ 个电子的投影，$Y_{\ell a}$ 为球面概率测度下的实正交归一球谐。对 $d=-1$，有
$$
 \begin{aligned}
 M\int\langle p_2(x)\rangle\,d\sigma&\to0,&
 M\int\langle p_0(x)\rangle\,d\sigma&\to k,\\
 \langle\mathcal E_{m,k}\rangle
 &\ge\sum_{\ell=1}^J\frac{\sum_a\langle Q_m(Y_{\ell a})^2\rangle}{2\ell+1}
                  -o(1) &&(J\text{ 固定}).
 \end{aligned}\tag{4.12}
$$

有界的自旋平均在极限中对易。以相干轨道之间的跃迁估计控制两点关联，得到极限的随机自旋场 $w$ 满足 $|w|=1$。按自旋场对电荷取条件均值，得到质量为 $k$ 的正测度 $\mu_w$。由[接触约束](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md)，$w$ 的光滑代表满足
$$
 \partial_2 w=-w\times\partial_1w,\qquad
 J_w\,d\sigma=\tfrac12|\nabla w|^2d\sigma\le\mu_w ,
 \tag{4.13}
$$
这里取正向正交单位切架。于是每个样本或为常值，或为反有理映射，覆盖次数 $a(w)=\int J_w\,d\sigma$ 在 $0,\dots,k$ 之间。此时 (4.10) 后两行的相应结论已对 $\mu_w$ 代替 $J_w\,d\sigma$ 成立。要识别 $\mu_w$，还缺 $\int a(w)\,d\pi\ge k$。

#### 4.2.2 由整数电子计数确定梯度能

以下给出[小球冠与覆盖次数守恒](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md)中关键的两侧估计。沿同一轴取最高的 $i+1$ 个轨道，对其投影作均匀旋转，这次把符号 $d$ 计入 $Z_i$，即用 $d$ 乘其中电子数相对 $i+1$ 的偏差。记 $\alpha_i=(i+1)/M$，$\eta_i=\min(\alpha_i,1-\alpha_i)$。$Z_i$ 的平均为 $k\alpha_i$，补集的电荷为 $k-Z_i$。两者的测量结果均为整数，平方不小于自身，故对旋转和量子测量的共同方差有
$$
 V_i\ge k\eta_i-k^2\eta_i^2 .
$$
为突出面积较小的球冠，对正整数 $n$ 取权重 $(1-2\alpha_i)^{2n}$，得
$$
 I_{m,n}=\frac1m\sum_{i=0}^{m-1}(1-2\alpha_i)^{2n}
     \frac{V_i}{\alpha_i(1-\alpha_i)},\qquad
 \liminf_m(2n+1)I_{m,n}\ge k-\frac{k(k-1)}{2n+2}.
 \tag{4.14}
$$

另一侧须把电子数的方差与真正的自旋变化联系起来。记 $\Pi_j$ 为第 $j$ 阶球谐投影，令
$$
 b_j=\int\|\Pi_j w\|_2^2\,d\pi,\qquad
 F(y)=\tfrac12\sum_{j\ge0}b_j[1-\mathsf P_j(1-2y)] .
$$
$F$ 是两个角距离为 $2\arcsin\sqrt y$ 的相干轨道之间，扣去满带后的跃迁强度的极限，取共同旋转平均。由 $\sum j(j+1)b_j=2\int a(w)\,d\pi$，
$$
 0\le F(y)/y\le k,\qquad
 F'(0+)=\int a(w)\,d\pi .
$$
把 (4.14) 的方差按轨道角动量阶数 $\ell$ 分解，利用[相邻角动量的三项递推](../../supplementary/Quantum-Hall-ferromagnets/复核/累计轨道投影的角动量分布.md)，得到
$$
 \limsup_m(2n+1)I_{m,n}
 \le O_{k,B}((n+1)^{-1/3})+
 \int_0^1\frac{F(y)}y\,
 \frac{y^{-1/2}(1-y)^n}{\mathrm B(1/2,n+1)}\,dy ,
 \tag{4.15}
$$
其中 $B$ 为能量期望的某个非负上界。

为说明系数的来由，低阶 $\ell\le\sqrt m$ 的贡献由 (4.12) 及加权递推矩控制，乘以 $2n+1$ 后，先对 $m$ 取上极限得到 $O_B((n+1)^{-1/3})$，再令 $n\to\infty$ 才消失。中间段 $\sqrt m<\ell<\delta m$ 对 $I_{m,n}$ 至多贡献 $C_{k,B}\delta$。对 $\ell/m\to r>0$，长 $2n$ 的闭合路径使权重趋于 $4^{-n}\binom{2n}n(1-r^2)^n$。相干轨道跃迁核的归一化均值恰趋于 $r^2$，用凸函数 $(1-y)^n(y+\varepsilon)^{-3/2}$ 作 Jensen 估计即可传到 $F$。这里按顺序令 $m\to\infty$、$\varepsilon\downarrow0$、$\delta\downarrow0$，不在有限 $m$ 处积分奇异的 $y^{-3/2}$。常数 $(2n+1)4^{-n}\binom{2n}n/2$ 正好等于 (4.15) 中 Beta 函数的倒数。各段的严格估计见[覆盖次数证明第 3–4 节](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md)。

(4.15) 中概率分布的均值是 $1/(2n+3)$，故令 $n\to\infty$ 并结合 (4.14)，便得到 $k\le F'(0+)=\int a(w)\,d\pi$。由于每个样本均有 $a(w)\le k$，只能几乎必然都取等号。(4.13) 中两侧的质量也相等，从而
$$
 a(w)=k,\qquad d\mu_w=J_w\,d\sigma
 \quad\text{对 }\pi\text{ 几乎每个场成立}.
 \tag{4.16}
$$
这证明了 (4.10) 的三行。条件测度已经唯一，故结论无须在自旋矩收敛的子列上再作抽取。

对于 (4.11)，按[单电荷证明第 3.4 节](#sec-3)，每个有限球谐集的对称二阶矩减去经典值，在极限中为半正定矩阵。由能量取等，所有对角元的余量均须为零。有限球谐和的平方期望因此收敛到相应的经典值。光滑函数可按同一论证截到 $\ell\le m^{1/4}$，此时 (4.12) 的能量误差仍为 $o(1)$，余项用 $\|Q_m(f)\|\le M\|f\|_1$ 即可。

### 4.3 上界与极小值的存在

#### 4.3.1 用 Slater 行列式实现有理映射

给定 $w\in\mathcal R_{-1,k}$，把两个互素多项式齐次化为 $k$ 次多项式对 $A$，使 $A(\bar z_x)$ 的自旋方向是 $w(x)$。将磁通 $m-k$ 的每个轨道振幅乘以这个旋量，便成为磁通 $m$ 的两分量轨道。填满乘法映射的像，得到一个有 $M-k$ 个电子的 Slater 行列式。设 $\Pi$ 是其占据投影。由[任意有理纹理的多体实现](../../supplementary/Quantum-Hall-ferromagnets/复核/任意有理纹理的多体实现.md)，有
$$
 \begin{aligned}
 p(x)&=(I+w(x)\cdot\boldsymbol\sigma)/2,\qquad
 G_m(x)=\langle u_x|\Pi|u_x\rangle=(1-\rho_m(x)/M)p(x),\\
 \|\rho_m-J_w\|_\infty&=O_w(m^{-1}),\qquad
 \sum_i\|[J_i,\Pi]\|_{\rm HS}^2=kM+O_w(1),
 \end{aligned}
$$
$G_m$ 在自旋指标上为矩阵，$J_i$ 是轨道角动量。第一个误差只要把任意一点转到北极，查看前两个权轨道的振幅就能算出。第二个估计用到 $\mathcal T_m(p)=M\int P_x\otimes p(x)\,d\sigma$ 在占据空间上等于恒等算符。因此 $\mathcal T_m(p)-\Pi$ 是迹为 $k$ 的正算符。计算角动量交换子平方和时，它只造成 $O_w(1)$ 的误差，主项正是 $M\int J_w\,d\sigma$。

将这些量代入 Slater 态的[静电和交换能分解](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-5)，对单自旋波权重使用前两个阶乘矩，得到
$$
 \langle\mathcal E_{m,k}\rangle
      =\mathcal C((J_w-k)d\sigma)+O_w(m^{-1/2}).
 \tag{4.17}
$$
有界的自旋平均量方差为 $O(1/M)$，于是所有自旋矩均趋于该确定场的矩。旋转和粒子空穴变换给出另一个取向。对于一般概率律，先用有限原子分布同时逼近可数稠密测试的全部矩和代价积分，再对相应混态对角选取序列。由 (4.10) 第二行的唯一性，电荷交叉矩也自动正确。定理 4.3 证毕。

#### 4.3.2 原始能量与经典最小值

由 (4.8)，极小化 (4.1) 扣去 $A_m$ 及 $kC_m/4$ 后放大 $\sqrt{2m}$ 倍，就是极小化
$$
 k^2+\mathcal E_{m,k}-2hS^z/M .
$$
取定一个形状就有有界的试探上界。因场项的模不超过 $h$，任何极小态都满足定理 4.3 的条件。由 (4.10) 及 (4.5)，下极限至少为
$$
 \int\left[\mathcal C(J_w\,d\sigma)-h\int w_3\,d\sigma\right]d\pi(w)
 \ \ge\ \inf_{w\in\mathcal R_{d,k}}
                  [\mathcal C(J_w\,d\sigma)+h(1-p(w))]-h .
 \tag{4.18}
$$
另一方面，对每个固定的场，旋转其平均自旋使之沿外场方向，用 (4.17) 就得到以该场为参数的上界。于是 (4.18) 两次不等式对极小态的极限都只能取等。几乎每个样本都实现最后的下确界，这同时证明了 (4.4) 的极小值存在。对 $k=0$，(4.6) 由全极化满带直接得到。在 $h$ 的紧区间上，有限球面放大后的能量关于 $h$ 的 Lipschitz 常数至多为 1，故逐点收敛蕴含一致收敛。定理 4.2 中的 (4.6)、(4.7) 得证。

取 $k=1$ 和球面等距映射，$J_w=1$，故 $\Psi_1(0)=1$。若 $k\ge2$ 时 $\Psi_k(0)=k^2$，由静电能的球谐展开，某个极小场必须有 $J_w=k$ 处处成立。它没有分支点，是球面到自身的局部微分同胚。紧致性使它成为覆盖映射，而目标球面单连通，连通覆盖的次数只能是 1，矛盾。这就证明了严格不等式。

### 4.4 束缚能的估计

#### 4.4.1 分离与束缚的充分条件

取单电荷等距映射，得 $\Psi_1(h)\le1+h$。另一方面 $\Psi_2(h)\ge\Psi_2(0)>4$，所以 (4.7) 在 $0\le h\le1$ 时严格为正。函数 $\Psi_k$ 在 $h$ 上非减，且由 (4.4) 是 1-Lipschitz，故 $B$ 连续。

要严格确定负号，用[双电荷束缚的显式充分条件](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷束缚的显式充分条件.md)。取立体坐标 $z$，记 $D_k(a)$ 为映射 $z\mapsto(z/a)^k$ 的完整静电能，$\delta_k(a)=1-p(w)$，$0<a\le1$。由定义域镜像可只考虑保向映射。独立旋转定义域和值域的球面后，任一单电荷形状都可化为这种形式。对双电荷，这只给出一个试探族。积分球面弦长的倒数得到
$$
 \begin{array}{ll}
 D_1(a)>0.462/a,&
 \displaystyle\delta_1(a)=\frac{2a^2(2\log(1/a)-1+a^2)}{(1-a^2)^2},\\[4pt]
 D_2(a)<2.115/a+2.47a,&\delta_2(a)\le\pi a^2.
 \end{array}\tag{4.19}
$$
在 $a=1$ 取连续值。令 $\rho=(h/100)^{1/3}\ge1$，取 $a=1/(7\rho)$ 得 $\Psi_2(h)<21.58\rho$。而对所有单电荷的 $a$，若 $a\ge1/(6\rho)$，单凭磁化亏损就有 $h\delta_1(a)>10.815\rho$。若 $a<1/(6\rho)$，记 $y=1/(a\rho)>6$，则
$$
 \frac{D_1(a)+h\delta_1(a)}{\rho}
    \ge0.462y+200(2\log y-1)/y^2>10.815 .
$$
后一函数在 $[6,\infty)$ 严格凸，极小点在 $14$ 与 $15$ 之间，用 $14$ 处的切线即可。所有有限小数均为严格有理界，[复算脚本](../../supplementary/Quantum-Hall-ferromagnets/checks/binding_certificate/verify.py)用分数运算检查常数。于是 $B(h)<-0.05\rho$。$(1,100)$ 内至少有一个零点。这里不要求零点唯一，也没有把 100 当成临界值。

#### 4.4.2 一次和多次覆盖在大场端的渐近律

[单电荷曲线的端点计算](../../supplementary/Quantum-Hall-ferromagnets/复核/共形纹理的静电能与磁化曲线.md)给出
$$
 \Psi_1(h)=1+\min_{0\le p<1}\{\Phi(p)+h(1-p)\}
            \sim3b(h\log h)^{1/3}.
 \tag{4.20}
$$
这里 $\Phi(p)=D_1(a(p))-1$，$a(p)$ 由 $1-\delta_1(a)=p$ 确定。这个对数出现的原因是单电荷集中到角度 $a$ 附近时，其远场对磁化的贡献含有 $a^2\log(1/a)$。由 (4.19)，双电荷已有 $O(h^{1/3})$ 的上界，且整个静电能非负。代入 (4.7) 即得 (4.3) 的渐近式。定理 4.1 证毕。

同一比较实际上对每个固定 $k\ge2$ 成立，
$$
 \boxed{\displaystyle
 \Psi_k(h)\asymp_k h^{1/3},\qquad
 \Psi_k(h)-k\Psi_1(h)\sim-3kb(h\log h)^{1/3}.}
 \tag{4.21}
$$
证明上界时仍取 $(z/a)^k$。沿自旋南极的磁化亏损为
$2a^2\int_0^\infty(1+u^k)^{-1}(1+a^2u)^{-2}du=O_k(a^2)$。
在 $z=a x$ 的坐标下，电荷密度是 $f_k(x)=k^2|x|^{2k-2}/[\pi(1+|x|^{2k})^2]$，相对于平面面积。球面弦长倒数为
$\sqrt{(1+a^2|x|^2)(1+a^2|y|^2)}/(2a|x-y|)$。
$(1+|x|)f_k(x)$ 有界可积，故静电能为 $O_k(a^{-1})$。取 $a=h^{-1/3}$ 即得上界。

为证下界，旋转后设 $\int w_3\,d\sigma=p(w)$，令 $f=1-w_3$，$\delta=\int f\,d\sigma$。由于 $J_wd\sigma$ 在 $w$ 下的推前为 $k\,d\sigma$，故 $\int fJ_w\,d\sigma=k$。由完整静电能的球谐展开和两次 Cauchy–Schwarz 不等式，
$$
 \begin{aligned}
 k^2
 &\le\mathcal C(J_w\,d\sigma)\sum_{\ell\ge0}(2\ell+1)\|\Pi_\ell f\|_2^2\\
 &\le\mathcal C(J_w\,d\sigma)\,
       \|f\|_2\big(\|f\|_2^2+4\|\nabla f\|_2^2\big)^{1/2}\\
 &\le\mathcal C(J_w\,d\sigma)\sqrt{2\delta}\sqrt{2\delta+8k}.
 \end{aligned}
$$
最后用了 $0\le f\le2$ 和 $\|\nabla w\|_2^2=2k$。于是 $\mathcal C(J_w\,d\sigma)\ge c k^{3/2}\delta^{-1/2}$，与 $h\delta$ 相加后至少为 $c'k h^{1/3}$。这还表明 $k\ge2$ 的极小场必满足 $1-p(w)\asymp_k h^{-2/3}$。比较 $k$ 个相互分开的单位电荷，并不能判定一个 $k$ 电荷态是否还会分成几个各带至少两个电荷的部分。

#### 4.4.3 双电荷在集中尺度上的形状

[双电荷在强场端的平面极限](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷在强场端的平面极限.md)进一步证明
$$
 \lim_{h\to\infty}h^{-1/3}\Psi_2(h)=e_2\in(0,\infty).
$$
用 $d^2z$ 表示通常的平面面积，令
$$
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 f(z)=\frac{A}{(z-z_0)^2+B},\qquad A\ne0.
$$
则
$$
 e_2=\min_{A,B,z_0}
 \left\{\iint_{\mathbb C^2}\frac{q_f(z)q_f(v)}{|z-v|}\,d^2z\,d^2v
        +\frac1{2\pi}\int_{\mathbb C}\frac{|f|^2}{1+|f|^2}\,d^2z\right\}.
 \tag{4.22}
$$
在微分模最大的点，以角长度 $h^{-1/3}$ 放大，经典近极小场适当定向后沿子列光滑收敛到 (4.22) 的极小场。关键在于电荷自能禁止更小尺度上的集中，而平面上的塞曼积分有限又要求有理函数在无穷远至少以二阶趋零。因此整个二次映射留在同一个放大区域，不能分裂成两个相距无穷远的一次映射。最优时 (4.22) 的两项之比为 $2:1$。[Nazarov 与 Khaetskii 的式 (4)](https://arxiv.org/pdf/cond-mat/9703159#page=2)已用同一双极点族解释远场抵消，并报告数值最优间距为零。式 (4.22) 将放大后的极小场限制在这一族中，最优极点间距尚需另行求解。

### 4.5 能量比较中的极限次序

式 (4.2) 为负表明在总净电荷一定时，同处一个球面在能量上更有利。式 (4.10) 用宏观平均量的联合矩描述纯态和混态。这里无需将态限制在接触相互作用的零模空间，也不要求波函数按向量范数收敛到某个 Slater 行列式。

式 (4.21)、(4.22) 描述取完大球面极限后所得曲线的大 $h$ 端。若固定物理劈裂，能量估计必须允许 $h$ 按 $m^{3/2}$ 增长。要进一步证明存在平面束缚态，还须将谱底与每个解离通道的阈值比较。

[多电荷数值核对](../../supplementary/Quantum-Hall-ferromagnets/checks/multiple/README.md)考察了四种形状，其中两种不具轴对称性。核对包括 33 个有限球面样本、34 次原始两体矩阵元比较和角动量递推的独立检验。数值计算用于核验各项系数，式 (4.10)、(4.14)–(4.16) 来自全多体空间上的解析估计。

<a name="sec-5"></a>

## 5. 固定塞曼劈裂下的束缚

当每次自旋翻转的代价固定为 $\tau g$ 时，纹理占据的轨道数可以远小于球面上的轨道总数。固定角尺度的球冠不足以分辨此时的轨道跃迁。让球冠随翻转数所确定的尺度缩小，可以得到在球面增大时一致有效的单电荷能量下界。

### 5.1 物理劈裂与束缚能

改用 $g$ 作能量差的单位，并以无量纲塞曼耦合 $\tau$ 为自变量，记基态能量为
$$
 E_m(N,\tau)=\min\operatorname{spec}\big(H_m(N)-\tau g S^z\big),\qquad \tau\ge0 ,
$$
这就是取 $h=\tau M\sqrt{2m}/2$ 时的 $E_{m,h}(N)$。对 $d=\pm1$，定义
$$
 B_m^d(\tau)=
 \frac{E_m(M+2d,\tau)+E_m(M,\tau)-2E_m(M+d,\tau)}g .
 \tag{5.1}
$$
因此 $B_{m,d}(h)=\sqrt{2m}\,B_m^d(\tau)$。三个粒子数扇区的磁通、半径和塞曼劈裂相同。与前面一样，公共化学势和固定均匀背景在能量差中抵消，均匀净电荷的静电能保留。

**定理 5.1　同号电荷束缚。** 存在 $\tau_0>0$，对每个固定的 $0<\tau<\tau_0$，
$$
 \boxed{\displaystyle
   \limsup_{m\to\infty} B_m^d(\tau)<0 .}
 \tag{5.2}
$$
更强地，对任意满足
$$
 \tau\downarrow0,\qquad M\tau^{2/3}\longrightarrow\infty
 \tag{5.3}
$$
的联合极限，
$$
 \boxed{\displaystyle
 \frac{-B_m^d(\tau)}{\tau^{1/3}}\longrightarrow+\infty,\qquad
 -B_m^d(\tau)=O\big((\tau\log(1/\tau))^{1/3}\big).}
 \tag{5.4}
$$
因此 $\log(-B_m^d(\tau))/\log\tau\to1/3$。乘在 $\tau^{1/3}$ 前的因子必然发散。第二个估计将其增长限制在 $O((\log(1/\tau))^{1/3})$ 以内，尚不足以确定首项系数。

[Nazarov 与 Khaetskii](https://arxiv.org/pdf/cond-mat/9703159#page=2)提出两个纹理的远场可以相消。[Lilliehöök 等](https://arxiv.org/pdf/cond-mat/9704121#page=2)用有效场论和 Hartree–Fock 方法预言了平面弱劈裂下单电荷与双电荷的不同标度律。要证明 (5.2)，必须允许单电荷关联态的能量低于已知试探态的能量。先分离出需要估计下界的能量项。

#### 5.1.1 仿射基准能与自旋翻转数扇区

记 $k=|N-M|$。为区别于下文的尺度参数 $A$，将仿射基准 $A_m(N)$ 改记为 $a_m(N)$。由[电荷隙下界](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)，有
$$
 \begin{gathered}
 C_m=\frac{M}{\sqrt{2m}}\,\mathrm B(m+1,\tfrac12),\qquad
 \gamma_m=\sqrt{2/m},\\
 a_m(N)=\tfrac12(\gamma_m M^2-C_m M)
                  +(\gamma_m M-C_m/2)(N-M),\\
 \mathcal K=H_m(N)/g-a_m(N),\qquad
 \mathcal V_{m,k}=\mathcal K-kC_m/4\ \ge0 .
 \end{gathered}\tag{5.5}
$$
最后的不等式在全空间成立。若用扣除了均匀净电荷项的 $W_m$，则 $\mathcal K=W_m+k^2/\sqrt{2m}$。定义
$$
 e_{m,k}(\tau)=\min\operatorname{spec}_{N=M-k}
          [\mathcal V_{m,k}+\tau K],\qquad
 K=N_\downarrow=(M-k)/2-S^z .
 \tag{5.6}
$$
两项都非负且相互对易。对 $N=M+k$，全模式粒子空穴反幺正变换后再将自旋转过半圈，使 $\mathcal K$ 和 $S^z$ 的联合谱与 $N=M-k$ 时完全相同。因此对两种符号都精确地有
$$
 \frac{E_m(M+dk,\tau)}g
 =a_m(M+dk)+\frac{k C_m}{4}-\tau\frac{M-k}{2}+e_{m,k}(\tau).
 \tag{5.7}
$$
在 $k=0$ 的满带向上极化态上，$e_{m,0}=0$。从而
$$
 B_m^+(\tau)=B_m^-(\tau)=e_{m,2}(\tau)-2e_{m,1}(\tau).
 \tag{5.8}
$$

#### 5.1.2 单电荷的额外代价

**定理 5.2　能量与最优自旋翻转数。** 在 (5.3) 中记
$$
 A=\tau^{-2/3},\qquad T=M/A,\qquad
 \Lambda=1+\log\min\{T,\sqrt A\}.
$$
则
$$
 \begin{aligned}
 &\sqrt A\,e_{m,1}\longrightarrow+\infty,\qquad
      e_{m,1}\le C\Lambda^{1/3}/\sqrt A ,\\
 &c_k/\sqrt A\le e_{m,k}\le C_k/\sqrt A\qquad(k\ge2\text{ 固定}).
 \end{aligned}\tag{5.9}
$$
若在 (5.6) 的最低能量空间选 $K$ 的本征态，则
$$
 \begin{aligned}
 &\frac{K}{A\Lambda^{-2/3}}\longrightarrow+\infty,\qquad
       K\le C A\Lambda^{1/3} &&(k=1),\\
 &c_k A\le K\le C_k A &&(k\ge2\text{ 固定}).
 \end{aligned}\tag{5.10}
$$
特别地，对任一固定 $k\ge1$，$\log K/\log(1/\tau)\to2/3$。在电子过量一侧，(5.10) 指偏离最大允许磁化的翻转数 $(M-k)/2-S^z$。

式 (5.9) 的关键是单电荷下界。它将由下述无塞曼项的命题推出。

**定理 5.3　规定翻转数时的单电荷能量。** 对任意实数序列 $A\to\infty$，$T=M/A\to\infty$，以及任意固定 $C_0>0$，有
$$
 \boxed{\displaystyle
 \sqrt A\min_{\substack{N=M-1,\ \|\psi\|=1\\
              K\psi=j\psi,\ 0\le j\le C_0 A}}
      \langle\psi,\mathcal V_{m,1}\psi\rangle
                  \longrightarrow+\infty .}
 \tag{5.11}
$$
由于 $\mathcal V_{m,1}$ 与 $K$ 对易，对所有支撑在 $K\le C_0 A$ 上的态也有同一下界。这里 $A$ 与 $T$ 各自趋于无穷的快慢没有其他限制。这一点保证最后可以先固定物理劈裂，把球面取得任意大。

### 5.2 单电荷下界的证明

反设有单位向量 $\psi$，向下电子数为 $K\le C_0 A$，且对某个固定 $B$，
$$
 \langle\mathcal V_{m,1}\rangle\le B/\sqrt A .
 \tag{5.12}
$$
在这一反证中，用 $K$ 同时表示翻转数算符和固定扇区中的本征值。令 $d\mu=M d\sigma$，使窗口的测度以轨道数为单位。为与尺度比 $T=M/A$ 区分，将原来记作 $T(H)$ 的中心化轨道观测量写成 $\mathscr D(H)$。沿用相干轨道 $u_x$ 及其投影 $P_x$，记
$$
 \begin{gathered}
 \mathscr D(H)=\mathrm d\Gamma(H\otimes I_2)-\operatorname{tr}H,\qquad
 n_{xa}=c_{xa}^\dagger c_{xa},\qquad
 D_x=\mathscr D(P_x)=n_{x\uparrow}+n_{x\downarrow}-1,\\
 p_2(x)=n_{x\downarrow}n_{x\uparrow},\qquad
 p_0(x)=(1-n_{x\downarrow})(1-n_{x\uparrow}),\qquad
 s_x^+=c^\dagger_{x\uparrow}c_{x\downarrow}.
 \end{gathered}
$$
核心比较量是扣掉满带后，在两个相干轨道之间移动电子的跃迁强度
$$
 F_m(y)=\int\|\mathscr D(|u_{Rx}\rangle\langle u_{Rx'}|)\psi\|^2dR,
 \qquad y=(1-x\cdot x')/2 ,
 \tag{5.13}
$$
$dR$ 为 $SO(3)$ 上的 Haar 概率测度。以下将从 (5.12) 同时推出
$$
 \begin{array}{ll}
 \displaystyle T^2\int_0^{L/T}F_m(y)\,dy\ge c>0
       &\text{某个固定 }L,\text{ 所有充分大的 }m,\\[4pt]
 \displaystyle T^2\int_0^{L/T}F_m(y)\,dy\longrightarrow0
       &\text{每个固定 }L>0 .
 \end{array}\tag{5.14}
$$
第一行来自电荷计数，第二行来自单个电荷允许的自旋场。这就排除了 (5.12)。

#### 5.2.1 总双占趋零

写 $\delta_m=\int\langle p_2(x)\rangle\,d\mu(x)$。空位总数的期望是 $1+\delta_m$，$\int\langle D_x^2\rangle d\mu=1+2\delta_m$。令 $X=-\Delta_{S^2}/m$，用 $d\mu$ 计算向量值函数 $D_x\psi$ 的内积。记
$$
 G(s)=\langle D\psi,(X+s)^{-1}D\psi\rangle_{L^2(\mu)}
         -(P,X(X+s)^{-1}P)_{\rm sp},
$$
第二项对 $x\mapsto P_x$ 用 Hilbert–Schmidt 内积及概率测度 $d\sigma$。[电荷隙证明式 (3.6)–(3.9)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)和[保留首个正项的估计](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md)式 (5) 对任意态给出 $G(s)\ge0$，且 $1\le s\le2$ 时 $G(s)\ge(2\delta_m)/8$。保留常数球谐，用库仑核的预解算子积分得
$$
 \langle\mathcal V_{m,1}\rangle
   =\frac{M}{2\sqrt2\,\pi m}
     \int_0^\infty G\left(\frac1{4m}+t\right)\frac{dt}{\sqrt t}
   \ge\frac{\delta_m}{16\pi}.
 \tag{5.15}
$$
因此 $\delta_m=O_B(A^{-1/2})$。这一步只用了 (5.12) 的能量精度，并未使用球面静电尺度上更强的能量条件。

#### 5.2.2 整数占据对局域跃迁的约束

用立体坐标放大球面，旋转后的窗口写为
$$
 X_0(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \quad x_R(z)=R X_0(z/\sqrt T),\quad
 f_R(x_R(z))=f(z),\quad
 d\mu(x_R(z))=\frac{A\,d^2z}{\pi(1+|z|^2/T)^2}.
 \tag{5.16}
$$
$f$ 为平面上的光滑紧支撑函数。一个固定窗口覆盖的轨道数与 $A$ 同阶，定义局部电荷 $Q(f_R)=-\int f_R D_x\,d\mu$。

[局部电荷与小球冠的尺度下界](../../supplementary/Quantum-Hall-ferromagnets/复核/局部电荷与小球冠的尺度下界.md)从 (5.12) 证明了 (5.14) 的第一行，并同时给出
$$
 T\int\|Q(f_R)\psi\|^2dR\le C_{B,f}.
 \tag{5.17}
$$
说明其中两个与固定球面尺度不同的步骤。球谐 $Y_{\ell a}$ 取 $d\sigma$ 下的实正交归一基。由 (5.15) 中的正性和删去低阶后的 Jensen 界，对所有 $J\ge1$ 有
$$
 \sum_{\ell=1}^{\min(J,m)}\frac{\sum_a\|Q(Y_{\ell a})\psi\|^2}{2\ell+1}
 \le C(B\sqrt T+1+J^3/m).
 \tag{5.18}
$$
这里可取 $J$ 大于 $m^{1/3}$，为此保留了 $J^3/m$。对 (5.16) 的光滑窗，$\ell$ 阶投影的范数平方至多为 $C_f(2\ell+1)T^{-2}(1+\ell(\ell+1)/T)^{-4}$。由旋转正交性，对 $\ell$ 按倍增区间求和就得到 (5.17)。

再取某个方向上角动量最高的 $i+1$ 个轨道。记 $\alpha_i=(i+1)/M$，电子数相对满带的偏差在旋转和测量下的联合方差为 $V_i$。该偏差具有整数谱，均值为 $-\alpha_i$，故 $V_i\ge\alpha_i(1-\alpha_i)$。取 $n=\lceil DT\rceil$，$D$ 为充分大的固定数。于是
$$
 \frac n m\sum_{i=0}^{m-1}(1-2\alpha_i)^{2n}
             \frac{V_i}{\alpha_i(1-\alpha_i)}
       \ge\frac12-o(1).
 \tag{5.19}
$$
将左边按角动量阶数 $\ell$ 分解，(5.18) 和[对所有 $n$ 有效的矩界](../../supplementary/Quantum-Hall-ferromagnets/复核/累计轨道投影的角动量分布.md)使 $\ell\le\sqrt m$ 的贡献至多为 $CB/\sqrt D+o(1)$。余下各阶应用
$$
 F_m(y)\le C_{B,C_0}\min\{y+1/m,1/T\}.
 \tag{5.20}
$$
第一项由相干轨道间的路径界和 (5.15) 得到。第二项由向下电子数为 $K$、向上空穴数为 $K+1$ 直接得到。每个 $\ell$ 的相干跃迁核是正的，归一化后 $y$ 的均值为 $1/(m+2)+\ell(\ell+1)/(m+2)^2$。借此在 $\ell>\sqrt m$ 逐段估计，(5.19) 中必有正的常数量由 $\ell\asymp m/\sqrt T$ 提供，进而得到 (5.14) 第一行。这里不能直接使用在固定 $n$ 下取大球面的极限公式。

#### 5.2.3 单个窗口内的自旋翻转密度

令
$$
 Y_R(f)=A^{-1}\int f_R(x)n_{x\downarrow}\,d\mu(x).
$$
[有限翻转密度的局部自旋极限](../../supplementary/Quantum-Hall-ferromagnets/复核/有限翻转密度的局部自旋极限.md)证明
$$
 \sup_R|\langle Y_R(f)\rangle|\longrightarrow0
 \tag{5.21}
$$
对任何总双占趋零、支撑在 $K\le C_0 A$ 上的态序列都成立。这一结论无需附加能量上界，因而也可用于下文重新选取的态。

证明要点是对任意选取的中心，先由 (5.20) 的第一项和两点自旋恒等式得到局域极限自旋场 $w$ 满足 $|w|=1$。这里的两点在一个固定窗口中取值。利用跃迁模平方非负，可将彼此邻近的局部点对扩展到整球同距离的点对，故共同旋转的估计足够。按极限场作条件化，使用相干轨道上的单占约束，可得
$$
 \partial_2w=-w\times\partial_1w,\qquad
 \frac1{8\pi}\int_{\mathbb C}|\nabla w|^2\,d^2z\le1,\qquad
 \frac1{2\pi}\int_{\mathbb C}(1-w_3)\,d^2z\le C_0.
 \tag{5.22}
$$
梯度能上界的常数 1 来自仅有一个净空位，末式来自最多 $C_0 A$ 个向下电子。用对数截断将有限梯度能的场延拓过无穷远，再用[弱反共形方程的正则性](../../supplementary/Quantum-Hall-ferromagnets/复核/接触约束与共形方程.md)，可知非常值场必须是一次反有理映射。其在无穷远处必须趋向北极，因而对某个 $b$ 和 $c\ne0$，
$$
 1-w_3(z)=\frac{2|c|^2}{|\bar z-b|^2+|c|^2}.
$$
面积积分对数发散，与 (5.22) 矛盾。于是只剩北极常值场，得到 (5.21)。这就是单电荷与多电荷不同的环节。二次映射可以在无穷远按二阶趋向北极。

#### 5.2.4 分散在各窗口中的少数自旋的总贡献

球面上可容纳约 $T$ 个窗口，且 $T$ 可以比 $e^A$ 还大。(5.21) 不能直接乘以 $T$。还须排除每个窗口的信号都很小，叠加起来却给出 (5.14) 第一行的情形。

[局部少数自旋与复导数的均方估计](../../supplementary/Quantum-Hall-ferromagnets/复核/局部少数自旋与复导数的均方估计.md)利用 (5.17)、(5.21) 和 $\delta_m\to0$，证明
$$
 \begin{aligned}
 T\int\|Y_R(f)\psi\|^2dR&\longrightarrow0 ,\\
 T\int\left\|\int_{\mathbb C}(\partial_z f)(z)
                         s^+_{x_R(z)}\psi\,d^2z\right\|^2dR
      &\longrightarrow0 .
 \end{aligned}\tag{5.23}
$$
第一行包含一次重新选态。对非负 $f$，若左侧不消失，就按 $\|Y_R(f)\psi\|^2$ 作权重选取中心，用 $Y_R(f)\psi$ 归一化后作新态。由一、二、三阶矩之间的 Cauchy–Schwarz 不等式，新态在该窗口中可保持非零的翻转密度。与此同时，$K$ 的扇区不变，双占仍趋零。这是因为在原态上
$$
 T\iint\|[p_2(x),Y_R(f)]\psi\|^2\,d\mu(x)dR=O_f(1/A).
$$
故违反 (5.21)。这里若以未经修正的算符范数替代态上的估计，会丢掉少数自旋的比例。

第二行控制的是向量范数。在确定 $K$ 的态中，$s_x^+$ 的期望恒为零，直接考察该期望看不出任何约束。对 (5.23) 中的积分分部，$\partial_z s^+_{x_R(z)}$ 正比于 $c^\dagger_{1\uparrow}c_{0\downarrow}$，其中 $0,1$ 分别为该点的最高权、次高权轨道。把导数移到内积另一侧，跃迁就变成向最高权轨道添加一个向下电子。成功时或者末态双占，或者初态有空位、末态有少数自旋。前者用 (5.15) 控制，后者须将 (5.17) 与 (5.23) 第一行同时用于局部自旋升算符作用后的向量。上述均方估计中的式 (10)–(14) 给出了相应的算符次序和积分估计。

#### 5.2.5 从横向自旋回到跃迁

把 $V_m(z)(R)=\sqrt T\,s^+_{x_R(z)}\psi$ 看成 $L^2(dR;\mathcal H_m)$ 中的向量，$\mathcal H_m$ 为 $N$ 电子空间。其模平方恒为 $(K-\delta_m)/A$。由 (5.23) 第二行，任取随 $m$ 变化的固定单位向量 $u_m$，标量函数 $\langle u_m,V_m(z)\rangle$ 的弱星极限都是有界的反全纯函数，只能是常数。故对任何积分为零的光滑紧支撑函数 $f$，
$$
 \left\|\int_{\mathbb C} f(z)V_m(z)\,d^2z\right\|\longrightarrow0 .
$$
否则可令 $u_m$ 平行于该积分取反证。

为消除弱收敛中可能丢失的短波振荡，用[横向自旋恒等式与平面刚性](../../supplementary/Quantum-Hall-ferromagnets/复核/横向自旋恒等式与平面刚性.md)中的精确式。若 $x=x_R(z)$、$x'=x_R(v)$、$y=(1-x\cdot x')/2$，记
$$
 P_d(y)=\int\|c_{x\downarrow}c_{x'\downarrow}\psi\|^2dR,\qquad
 P_h(y)=\int\|c^\dagger_{x'\uparrow}c^\dagger_{x\uparrow}\psi\|^2dR .
$$
则
$$
 TF_m(y)=\|V_m(z)-V_m(v)\|^2
        +\frac{1+2\delta_m}{A}-T(P_d(y)+P_h(y)).
 \tag{5.24}
$$
相干轨道彼此重叠，直接把它们当成正交轨道会产生误差。式 (5.24) 在取极限前已由反对易关系精确消去相应的迹项。

由 (5.23) 第一行，$T(P_d+P_h)$ 在固定平面窗口内的点对积分趋零。用非负、积分为一的平滑权重 $g$，对 $z,v$ 独立平均 (5.24)。此处的 $g$ 表示测试函数，与库仑能量单位无关。向量差平方的平均为
$2(K-\delta_m)/A-2\|\int gV_m\|^2$。
由于两种这样的权重之差积分为零，换到任意小的固定窗口只改变 $o(1)$。若窗口半径为 $r$，由 (5.20) 知 $TF_m(y)\le C(r^2+1/A)$，于是向量差的平均平方上极限至多为 $C r^2$。令 $r\downarrow0$ 再代回 (5.24)，就得到任意固定窗口内 $TF_m$ 的点对积分趋零。

固定 $L>0$，使第一个点遍历 $|z|\le1$，第二个点遍历半径大于 $1+\sqrt L$ 的圆盘。对充分大的 $T$，这对每个第一点都包括了 $y\le L/T$ 的全部第二点。又 $d^2v\ge\pi T d\sigma(x_R(v))$，而固定第一点后均匀第二点的 $y$ 在 $[0,1]$ 均匀分布。故点对积分至少为 $\pi^2 T^2\int_0^{L/T}F_m(y)dy$。于是 (5.14) 第二行也成立，矛盾。定理 5.3 证毕。

### 5.3 多电荷的能量与最优翻转数

#### 5.3.1 各电荷数下的自旋翻转数下界

以下对任意固定 $k\ge1$ 使用 (5.5) 的 $\mathcal V_{m,k}$。取 $N=M-k$。若 $A,T\to\infty$ 且 $K$ 本征态满足 $\langle\mathcal V_{m,k}\rangle\le B/\sqrt A$，则
$$
 K\ge c_{k,B} A\qquad\text{对充分大的 }A,T .
 \tag{5.25}
$$
对 $k=1$，定理 5.3 更给出 $K/A\to\infty$。要证一般的 (5.25)，只需在 $K\le A$ 的情况下检查，否则已成立。

[局部电荷与小球冠证明](../../supplementary/Quantum-Hall-ferromagnets/复核/局部电荷与小球冠的尺度下界.md)中对应式 (5.14) 第一行的推导对固定 $k$ 依然成立。逐项说明所需的改动。

- 用[多电荷积分界](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷的谐波与条件测度.md)式 (5)–(7)，常数球谐由 1 换成 $k^2$，与预解算子比较的单粒子项由 $v$ 换成 $kv$。式 (5.15) 仍给出 $\delta_m\le16\pi B/\sqrt A$。在积分界的式 (7) 中取下端区间长度为零，上端参数为 $b^2(J+1)^2/m$，$b$ 为充分大的固定常数。利用 $M\Omega_J\le k^2+(2J+1)U_{m,J}$，吸收含 $U_{m,J}$ 的项，得 (5.18)，常数可依赖 $k$。
- $V_i$ 现在至少为 $k\eta_i-k^2\eta_i^2$，$\eta_i=\min(\alpha_i,1-\alpha_i)$，来自[小球冠证明式 (6)](../../supplementary/Quantum-Hall-ferromagnets/复核/小球冠与覆盖次数守恒.md)。除以 $\alpha_i(1-\alpha_i)$ 后下界为 $k-k(k-1)\eta_i/(1-\eta_i)$。乘以 $(1-2\alpha_i)^{2n}$ 所得函数的全变差为 $O_k(1)$，故 Riemann 和误差乘 $n$ 仍为 $O_k(n/m)=o(1)$。由小球冠证明中式 (8) 的积分，(5.19) 下界改为 $k/2-o(1)$。
- (5.20) 中第一项只需 $M\int\langle D_x^2\rangle d\sigma=k+2\delta_m$ 有界。向上空穴数变为 $K+k$，故第二项可直接写为 $2(2K+k)/M$。各个正阶张量与跃迁核的恒等式不变。于是低阶和高阶仍按第 5.2.2 节所引证明的第 4、5 节控制，先把 $D$ 取得充分大，再选取含 $\ell\asymp m/\sqrt T$ 的区间。

因此对一些固定 $L,c>0$ 有
$$
 c\le T^2\int_0^{L/T}F_m(y)\,dy\le 2L(2K+k)/A .
$$
这给出 (5.25)。整个论证没有对 $k\ge2$ 使用 (5.22) 中一次覆盖导致的对数发散。

#### 5.3.2 达到 $A^{-1/2}$ 的多电荷试探态

[收缩轴对称纹理的精确交换子与上界](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md)给出以下构造和误差估计。取 $N=M-k$，用 $J_3$ 权基 $|l\rangle$，从最高权起计数。占据
$$
 \varphi_l=\sqrt{t_l}|l,\downarrow\rangle
     -\sqrt{1-t_l}|l+k,\uparrow\rangle,\qquad
 \frac{t_l}{1-t_l}=(A/m)^k\frac{\binom m{l+k}}{\binom ml},
 \quad 0\le l\le m-k .
 \tag{5.26}
$$
令 $t_l$ 在左侧越界时为 1，右侧越界时为 0。记占据投影为 $\Pi$。利用轨道角动量升降算符可得精确恒等式
$$
 \sum_{i=1}^3\|[J_i,\Pi]\|_{\rm HS}^2
      = kM-k^2\sum_{l=-1}^{m-k}(t_l-t_{l+1})^2 .
$$
由此 Slater 能量中的交换项不超过 $kC_m/4$。缺电子密度相对于 $d\sigma$ 的质量为 $k$，处处介于 0 与 $C_k M/A$ 之间。在弦长 $\sqrt{A/m}$ 以内用密度界，在以外用总质量，得到直接静电能至多 $C_k/\sqrt A$。故 $\langle\mathcal V_{m,k}\rangle\le C_k/\sqrt A$。

当 $k\ge2$ 时 $t_l\le\min(1,(A/(l+1))^k)$，求和给出 $\langle K\rangle\le C_k A$。取 $A=\tau^{-2/3}$，得 (5.9) 第二行上界。因 (5.6) 两项非负，最低能量空间的每个 $K$ 本征态都满足 $\langle\mathcal V_{m,k}\rangle\le C_k/\sqrt A$ 及 $\tau K\le C_k/\sqrt A$。结合 (5.25) 得 $K\asymp_k A$，再由 $\tau K$ 得到能量下界。这证明 (5.9)、(5.10) 的第二行。

#### 5.3.3 单电荷的两个截断尺度

仍取 $A=\tau^{-2/3}$。若存在子列使 $\sqrt A\,e_{m,1}$ 有界，选取最低能量空间中的 $K$ 本征态，则 $\langle\mathcal V_{m,1}\rangle=O(1/\sqrt A)$ 且 $K=O(A)$，与 (5.11) 矛盾。这就证明 (5.9) 第一行的发散结论。

为证上界，记 $A'=A\Lambda^{-2/3}$，两个分支都有 $A'\to\infty$ 且 $M/A'=T\Lambda^{2/3}\to\infty$。若 $T\ge\sqrt A$，由[截尾试探态第 5 节](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md)直接有 $e_{m,1}\le C(\tau\log(1/\tau))^{1/3}$，这时 $\Lambda=1+\tfrac13\log(1/\tau)$。若 $T<\sqrt A$，在 (5.26) 取 $k=1$，将其中的 $A$ 换成 $A'$。此时 $1\ll A'\ll M$，上面相同的交换和直接项估计给出 $\langle\mathcal V_{m,1}\rangle\le C/\sqrt{A'}$。并且
$$
 \langle K\rangle=\sum_l t_l\le C A'(1+\log(M/A'))
 \le C' A'\Lambda.
$$
由 $\tau=A^{-3/2}$ 即得 $e_{m,1}\le C\Lambda^{1/3}/\sqrt A$。再用 $\tau K\le e_{m,1}$ 得到翻转数上界。若在一条子列上有 $K=O(A')$，则其 $\langle\mathcal V_{m,1}\rangle\le C/\sqrt{A'}$ 又违反以 $A'$ 为参数的 (5.11)。定理 5.2 证毕。

### 5.4 返回固定物理劈裂

由 (5.8)、(5.9)，在每条满足 (5.3) 的序列上，
$$
 -B_m^d(\tau)=2e_{m,1}(\tau)(1+o(1)),\qquad
 \frac{-B_m^d(\tau)}{\tau^{1/3}}\longrightarrow+\infty.
$$
结合上界即得 (5.4)。[收缩纹理估计第 5 节](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md)还给出带常数的上限
$$
 \limsup_{\substack{\tau\downarrow0\\ M\tau^{2/3}\to\infty}}
 \frac{-B_m^d(\tau)}{(\tau\log(1/\tau))^{1/3}}
 \le\frac{(3\pi)^{4/3}}{16}.
 \tag{5.27}
$$

特别注意 (5.3) 的量词。对每个固定 $D>0$，存在 $a_D,t_D$，当 $\tau^{-2/3}\ge a_D$ 且 $M\tau^{2/3}\ge t_D$ 时，必有
$$
 B_m^d(\tau)\le -D\tau^{1/3}.
 \tag{5.28}
$$
否则取两个阈值都等于趋于无穷的整数，便得到违反 (5.4) 的序列。取 $D=1$，再将 $\tau$ 固定在足够小的任一正值，第二个阈值对所有充分大的球面都成立，得到 (5.2)。这里没有假定任一无限体积极限的存在。定理 5.1 证毕。

#### 5.4.1 与球面尺度的一致比较

令 $h=\tau M\sqrt{2m}/2$。[球面尺度的变分公式](#sec-4)在固定 $h$ 时给出
$$
 \sqrt{2m}\,B_m^d(\tau)\longrightarrow\Psi_2(h)-2\Psi_1(h).
$$
当 $0\le h\le1$ 时右边为正，在 $h\ge100$ 时严格为负。现在可以把原来关于大球面尺寸的结论在整个弱劈裂范围内统一起来。

**推论。** 存在 $\tau_*>0$ 和 $m_*$，当 $m\ge m_*$ 时，
$$
 \begin{array}{ll}
 B_m^d(\tau)>0, & 0\le\tau\le 2/(M\sqrt{2m}),\\[2pt]
 B_m^d(\tau)<0, & 200/(M\sqrt{2m})\le\tau\le\tau_* .
 \end{array}\tag{5.29}
$$
事实上，先按 (5.28) 取 $\tau_*$ 使第一个阈值恒成立。若 $T=M\tau^{2/3}\ge t_1$，立刻有负号。否则 $h=T^{3/2}\sqrt{m/(2M)}$ 有统一上界。球面变分极限在 $h$ 的紧区间上一致，且其极限在 $h\ge100$ 与 $0\le h\le1$ 分别有严格的负、正余量。这就证明两行。

#### 5.4.2 大劈裂极限与至少两次变号

当 $\tau\ge C_m/2+1/\sqrt{2m}$ 时，
$$
 B_m^d(\tau)\ge\frac1{\sqrt{2m}},\qquad
 \sqrt{2m}\, B_m^d(\tau)\longrightarrow1
 \tag{5.30}
$$
其中极限允许 $\tau$ 随 $m$ 改变，只须满足前述条件。

为证此式，取少电子一侧，先限制在 $K=0$。对填满的向上分量作粒子空穴变换。由[投影密度表示式 (2.5)](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-2)，此时 $\mathcal K$ 是 $k$ 个同自旋空穴的两体库仑排斥加 $kC_m/2$。确切地，$D_x$ 变成空穴密度的负值，两个密度的同粒子项积分给每个空穴 $C_m/2$，其余项是弦长势的正交压缩。于是 $k=1$ 时 $\mathcal V_{m,1}=C_m/4$，$k=2$ 时 $\mathcal V_{m,2}\ge C_m/2+1/\sqrt{2m}$，因为单位球弦长至多为 2。对 $K\ge1$ 的态，单是 $\tau K$ 就至少为 $C_m/2+1/\sqrt{2m}$。由 (5.8) 得 (5.30) 的下界。

对上界，在相反两极各取一个相干态空穴。这两个轨道正交。交换项从直接项中减去且非负，因为弦长核正定。直接项除以 $\sqrt{2/m}$ 是两个独立位置之间的弦长倒数期望，概率密度分别为 $M[(1\pm x_3)/2]^m$，相对于 $d\sigma$。它趋于 $1/2$。事实上，在固定的两个不交极冠内核有界，两个分布弱收敛至对应极点。任一点落在相应冠外的贡献为 $O(M e^{-cm})$，因为该点密度在冠外有这个上界，且核对该点积分为 1。代入 (5.8) 完成证明。

对所有充分大的球面，随 $\tau$ 从零增加到 1，符号因而依次经历正、负、正三个区间。有限维最低能量是连续分段仿射函数，所以至少有两个不同零点。这里没有证明只有两个零点，也没有给出上端临界劈裂的精确值。

#### 5.4.3 从多电荷复合物中分离一个单位电荷

对每个固定整数 $k\ge2$，由 (5.7)、(5.9)，在 (5.3) 中
$$
 \begin{aligned}
 &\frac{E_m(M+dk,\tau)+E_m(M,\tau)
           -E_m(M+d(k-1),\tau)-E_m(M+d,\tau)}g\\
 &=e_{m,k}-e_{m,k-1}-e_{m,1}
 \ \sim\
 \begin{cases}
   -2e_{m,1},& k=2,\\
   -e_{m,1},& k\ge3 .
 \end{cases}
 \end{aligned}
$$
因此对每个这样的 $k$，在充分小的固定正劈裂下，充分大球面上从 $k$ 份电荷中单独拆出一份都要付出正能量。这个结论只比较所列的两种分配。它并不判定四份电荷是否更愿意分成两对，也不决定哪种电荷数的平均能量最低。

### 5.5 从能量不等式到谱判据

式 (5.2) 比较了三个基态能量，推导时无须预设各项扣除基准后都有平面极限。上述估计针对零厚度的投影库仑模型，未引入屏蔽、无序或朗道能级混合。单凭 (5.4) 还不能确定匹配的对数渐近式，也不能给出与[早期数值估计](https://arxiv.org/pdf/cond-mat/9809267#page=8)相比较的临界劈裂。

[有限尺寸核对](../../supplementary/Quantum-Hall-ferromagnets/checks/bulk/README.md)包括 28 组收缩纹理和 60 组多体态与夹角组合，检验了交换子、缺电子数、直接能、同自旋收缩与 (5.24) 的归一化。全空间下界来自 (5.14) 两行之间的矛盾。

要由束缚不等式推出内部能级孤立，还须证明固定 $\tau$ 下的能量收敛，并考察带电和中性团簇参与的全部解离通道。

<a name="sec-6"></a>

## 6. 无穷平面上的束缚态与解离阈值

[球面上的弱劈裂下界](#sec-5)控制了分离一个单位电荷的代价。在平面上，带电复合物还可整体移动而不改变能量。即使存在束缚态，这个自由度也会造成无穷简并。因此先分离整体磁平移，再检验基态能量是否为有限重的孤立本征值。

[早期双电荷配对研究](https://arxiv.org/pdf/cond-mat/9704121#page=2)比较了分裂成两个同号电荷这一通道的能量。在无穷平面上，中性自旋波也可以远离带电复合物。在充分小的正劈裂下，双电荷和三电荷的中性解离阈值远低于分离净电荷的代价，此时本质谱的下端由中性自旋波的能量决定。

### 6.1 电子空穴哈密顿量及其内部谱

以向上自旋占满、向下自旋空的最低朗道能级为真空。一次翻转等于增加一个向下电子和一个向上空穴。考虑 $a$ 个向下电子和 $b$ 个向上空穴，$a,b$ 为任意非负整数。每种粒子内部取费米反对称。以 $e>0$ 为单位记带符号的净电荷为 $q$，它对应球面上的 $q=M-N=-dk$。相对于真空，电子和空穴的总数记作 $n$，即
$$
 q=b-a,\qquad n=a+b .
$$
固定 $\tau>0$，能量单位仍为 $g=e^2/(\epsilon\ell_B)$，翻转一次自旋所需的物理能量为 $\tau g$。将物理位置写为 $\sqrt2\,\ell_B(\operatorname{Re}z,\operatorname{Im}z)$，取面积元 $d^2z/\pi$，电子和空穴的投影核分别为
$$
 P_-(z,w)=\exp\big[-(|z|^2+|w|^2)/2+\bar z w\big],\qquad
 P_+(z,w)=\overline{P_-(z,w)} .
$$
令
$$
 \mathcal H_{a,b}=\bigwedge^a\operatorname{Ran}P_-
                  \otimes\bigwedge^b\operatorname{Ran}P_+,\quad
 \Pi_{a,b}\text{ 为投到该空间的正交投影}.
$$

前 $a$ 个粒子取 $q_i=-1$，后 $b$ 个取 $q_i=+1$。令
$$
 \begin{aligned}
 V_{a,b}&=\Pi_{a,b}\left(\sum_{i<j}\frac{q_i q_j}{\sqrt2\,|z_i-z_j|}\right)\Pi_{a,b},
 &C_\infty&=\sqrt{\pi/2},\\
 H_{a,b}(\tau)&=\frac{C_\infty+\tau}{2}(a+b)I+V_{a,b},
 &u(a,b)&=\inf\sigma(V_{a,b}).
 \end{aligned}\tag{6.1}
$$
库仑势在投影空间上的压缩按二次型定义，即在该空间中计算势能的矩阵元。[大球面比较第 2 节](../../supplementary/Quantum-Hall-ferromagnets/复核/从大球面到平面各扇区的谱底.md)证明这一二次型有界。异号粒子重合时波函数可以非零，直接乘以库仑势后未必仍平方可积。第 6.2 节的电子空穴变换从原始电子排斥精确给出单粒子自能和异号粒子间的吸引。固定净电荷，允许任意有限的翻转数，得到
$$
 H_q(\tau)=\bigoplus_{b-a=q}H_{a,b}(\tau),\qquad
 \mathcal E_q(\tau)=\inf\sigma(H_q(\tau)).
 \tag{6.2}
$$
$\mathcal H_q$ 是以平面上向上自旋满带为真空的电子空穴 Fock 空间中固定净电荷的子空间，取所有有限翻转数扇区的 Hilbert 空间直和。真空能量置零。以下结论限于这一真空表示。此处 $\mathcal E_q$ 表示以 $g$ 为单位的平面谱底，与球面重标度超额能量 $\mathcal E_{m,k}$ 有别。

对 $q\ne0$ 有共同磁平移的分解
$$
 \mathcal H_q\simeq\mathcal G_q\otimes\mathcal H_q^{\rm int},\qquad
 H_q(\tau)\simeq I_{\mathcal G_q}\otimes H_q^{\rm int}(\tau),
 \tag{6.3}
$$
其中 $\mathcal G_q$ 承载整体磁平移的不可约表示，第二个因子描述带电复合物的内部运动。第 6.3 节给出这一分解的构造。

**定理 6.1　平面上的内部束缚。** 存在 $\tau_0>0$，对 $0<\tau<\tau_0$ 和 $|q|=1,2,3$，
$$
 \boxed{\displaystyle
 \sigma_{\rm ess}(H_q^{\rm int}(\tau))
     =[\,\mathcal E_q(\tau)+\tau,\infty).}
 \tag{6.4}
$$
因此 $\mathcal E_q(\tau)$ 是内部算符的孤立有限重本征值。该本征值与第一个更高的内部谱点之间有正隙，但 (6.4) 给出的是到本质谱的距离，不排除区间内还有离散激发。恢复整体磁平移后，整个算符依然有同一谱隙，基态则有无穷重数。

令 $D(Z)=\max_{i,j}|z_i-z_j|$，一个粒子时取零。所有归一化的完整基态均满足
$$
 \sum_{b-a=q}\int e^{c D(Z)}|\psi_{a,b}(Z)|^2
                  \prod_{i=1}^{a+b}\frac{d^2z_i}\pi\le C
 \tag{6.5}
$$
其中 $c>0,C<\infty$ 可依赖 $q,\tau$。没有要求复合物的整体位置也局域在某个固定地点。

**定理 6.2　解离判据。** 对一切 $\tau>0$，有 $\mathcal E_{-q}=\mathcal E_q$，且
$$
 \begin{array}{ll}
 \inf\sigma_{\rm ess}(H_1^{\rm int})=\mathcal E_1+\tau,\\
 \inf\sigma_{\rm ess}(H_2^{\rm int})=\min\{\mathcal E_2+\tau,\ 2\mathcal E_1\},\\
 \inf\sigma_{\rm ess}(H_3^{\rm int})=\min\{\mathcal E_3+\tau,\ \mathcal E_2+\mathcal E_1\}.
 \end{array}\tag{6.6}
$$
特别地，双电荷内部谱底与本质谱分离的充要条件是 $\mathcal E_2<2\mathcal E_1$，三电荷的条件是 $\mathcal E_3<\mathcal E_2+\mathcal E_1$。对足够小的正 $\tau$，
$$
 2\mathcal E_1-\mathcal E_2\gg\tau^{1/3},\qquad
 \mathcal E_1+\mathcal E_2-\mathcal E_3\gg\tau^{1/3}.
 \tag{6.7}
$$
此处 $\gg$ 表示当 $\tau\downarrow0$ 时比值趋于正无穷。在允许所有翻转数的直和中，阈值 $\mathcal E_q+\tau$ 可由带电基态加一个远处的中性自旋波逼近。该构造比原基态多一次翻转，不能视为在同一个固定翻转数扇区内的衰变过程。对 $q=2,3$ 和 $\tau\ge q C_\infty/4$，内部谱底等于 $q(C_\infty+\tau)/2$，且不是本征值。

### 6.2 球面能量向平面谱底的收敛

#### 6.2.1 电子空穴变换及其常数

为确定电子空穴哈密顿量的能量零点，使用[球面投影密度公式](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-2)。取 $M=m+1$ 和 $N=M-q$，仿射基准由下式给出
$$
 \begin{gathered}
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12),\qquad
 \gamma_m=\sqrt{2/m},\\
 a_m(N)=\tfrac12(\gamma_m M^2-C_mM)
              +(\gamma_m M-C_m/2)(N-M).
 \end{gathered}
$$
这里 $a_m$ 为基准能，$a$ 为向下自旋电子数。沿用相干态记号 $d\mu=M\,d\sigma$ 和 $D_x=\mathrm d\Gamma(P_x\otimes I_2)-1$，原库仑算符满足
$$
 \mathcal K=H_m(N)/g-a_m(N)
   =\frac12\iint\frac{D_xD_y}{\sqrt2\,d_m(x,y)}\,d\mu(x)d\mu(y),
 \qquad d_m(x,y)=\frac{\sqrt m}{2}|x-y| .
 \tag{6.8}
$$
对占满的向上分量作粒子空穴变换。在权基里用 $h_j^\dagger=c_{j\uparrow}$，$h_j=c_{j\uparrow}^\dagger$，向下电子保持原来的产生湮灭算符。于是
$$
 \mathrm d\Gamma_\uparrow(P_x)=\operatorname{tr}(P_x)I-
                                  \mathrm d\Gamma_h(P_x^{\mathsf T}),\qquad
 D_x=\mathrm d\Gamma_\downarrow(P_x)-\mathrm d\Gamma_h(\overline{P_x}).
$$
在 $a$ 个电子、$b$ 个空穴的空间，
$S^z=M/2-(a+b)/2$。将 (6.8) 展开，不同粒子项给出与 (6.1) 同符号的压缩两体势 $V^{(m)}_{a,b}$，距离为 $d_m$。同一粒子的项因 $q_i^2=1$ 一律为正。单粒子矩阵 $\iint P_x P_y/(\sqrt2\,d_m(x,y))\,d\mu(x)d\mu(y)$ 与所有旋转对易，按迹计算为 $C_m I$。空穴取共轭后结论相同。因此精确有
$$
 H_m(N)/g-\tau S^z-a_m(N)+\tau M/2
   =\frac{C_m+\tau}{2}(a+b)I+V^{(m)}_{a,b}.
 \tag{6.9}
$$

#### 6.2.2 各扇区的谱底收敛

记 $u_m(a,b)=\inf\sigma(V^{(m)}_{a,b})$。[大球面到平面的比较](../../supplementary/Quantum-Hall-ferromagnets/复核/从大球面到平面各扇区的谱底.md)证明，对每个固定的 $a,b$，
$$
 |u_m(a,b)-u(a,b)|\le C_{a+b}m^{-1/5}.
 \tag{6.10}
$$
这一步需要允许部分粒子远离其余粒子，不能预先把整个球面的波函数放进一张小坐标图。简述证明。

- 用带标号的乘积投影 $P$，选定常数 $B$ 大于两侧压缩势能的范数。在整个反对称空间延拓成 $P(V-B)P$，其谱底就是所求谱底减 $B$。高斯投影核保证库仑奇点可积，延拓后的核有高斯衰减。这种延拓允许对还没有投回最低朗道能级的局域向量直接比较。
- 用半径 $R$ 的窗口在各坐标局域化，对同种粒子置换后的各个窗口取均方根，使局域化保持反对称性。利用高斯界，平均能量的改变为 $O_{a+b}(R^{-2})$。
- 将相邻窗口合为一块。不同块之间的距离至少为 $R$，块内距离为 $O_{a+b}(R)$。各块可分别放到另一空间互相远离的位置。同种粒子在块的并集上使用完全相同的单粒子坐标和相位变换。在局部坐标 $z$ 下，球面电子核含因子 $(1+\bar z w/m)^m$，和两端归一化量及面积元一起给出与平面核 $O_{a+b}(R^4/m)$ 的相对误差。块间势为 $O_{a+b}(R^{-1})$。双向比较并取 $R=m^{1/5}$ 就有 (6.10)。

由 (6.9)、(6.10) 和[逐电荷全空间下界](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)，有
$$
 \frac{C_\infty}{2}(a+b)+u(a,b)\ge\frac{C_\infty}{4}|b-a|.
 \tag{6.11}
$$
因此，零劈裂时中性扇区内相互作用能与自能之和非负。当 $\tau>0$ 时，附加的 $\tau(a+b)/2$ 项保证 (6.2) 中的自伴直和在任一有界能量区间内都只涉及有限多个扇区。

#### 6.2.3 允许所有翻转数

球面上的 $\mathcal K$ 也有同样的非负下界。固定 $\tau>0$ 和 $q$，只放 $|q|$ 个同号粒子已给出关于 $m$ 一致有界的试探能量，因为固定扇区的势能有一致范数界。故无论在球面还是平面，求最低能量时都可限制到 $a+b\le n_0(q,\tau)$。对 $\tau$ 在 $(0,\infty)$ 中的紧区间上可用同一个截断。由 $C_m=C_\infty+O(1/m)$，逐项用 (6.10)，得到
$$
 \boxed{\displaystyle
 \frac{E_m(M-q,\tau)}g-a_m(M-q)+\frac{\tau M}{2}
       =\mathcal E_q(\tau)+O_{q,\tau}(m^{-1/5}).}
 \tag{6.12}
$$
这里 $E_m$ 是球面上的物理基态能量。误差在 $\tau\in(0,\infty)$ 的任一紧子区间上一致，这一估计不要求在零点附近仍有一致性。

交换电子与空穴并对波函数取共轭，得到 $\mathcal E_{-q}=\mathcal E_q$。记 $k=|q|$，定义
$$
 F_k(\tau)=\mathcal E_q(\tau)-k(C_\infty/4+\tau/2).
$$
由 (6.11)、(6.12) 和[固定劈裂下的球面能量分解式 (5.6)、(5.7)](#sec-5)，
$$
 F_k(\tau)=\lim_{m\to\infty}e_{m,k}(\tau)\ge0,\qquad F_0(\tau)=0 .
$$
对满足 $\tau\downarrow0$ 和 $M\tau^{2/3}\to\infty$ 的任意序列，式 (5.9) 和 (5.10) 分别给出球面能量修正 $e_{m,k}$ 和最优自旋翻转数 $K$ 的界。选取适当的序列应用式 (5.9)，可得平面能量修正的界
$$
 \begin{aligned}
 &F_1(\tau)/\tau^{1/3}\longrightarrow\infty,\qquad
 F_1(\tau)\le C(\tau\log(1/\tau))^{1/3},\\
 &c_k\tau^{1/3}\le F_k(\tau)\le C_k\tau^{1/3}
       \quad(k\ge2\text{ 固定}).
 \end{aligned}\tag{6.13}
$$
确切地，对任一 $\tau_j\downarrow0$，逐个选取充分大的 $m_j$ 使 $M_j\tau_j^{2/3}\ge j$ 且 $|e_{m_j,k}(\tau_j)-F_k(\tau_j)|\le\tau_j^{1/3}/j$，再用该联合极限即可。并未互换两个非一致的极限。由于
$$
 2\mathcal E_1-\mathcal E_2=2 F_1-F_2,\qquad
 \mathcal E_1+\mathcal E_2-\mathcal E_3=F_1+F_2-F_3 ,
$$
式 (6.7) 得证。

### 6.3 整体移动与内部解离

#### 6.3.1 平移自由度和紧性

带电系统中的共同磁平移分解是已知方法，见[Avron、Herbst 与 Simon 定理 5.3](https://math.caltech.edu/SimonPapers/90.pdf#page=16)及[二维电子空穴复合物的处理](https://arxiv.org/pdf/cond-mat/0001312#page=2)。为直接适用于投影空间，[整体磁平移与内部紧性](../../supplementary/Quantum-Hall-ferromagnets/复核/整体磁平移与内部紧性.md)给出显式酉变换。

把单个电荷 $s=\pm1$ 的相干向量 $P_s(\cdot,z)$ 送到 $L^2(\mathbb R)$ 中的 $W_s(z)g_0$，其中
$$
 (W_s(x+iy)f)(t)=e^{2isy(t+x/2)}f(t+x),
 \qquad g_0(t)=(2/\pi)^{1/4}e^{-t^2}.
$$
两侧内积相同且张成稠密子空间。在乘积中将 $t_1,\dots,t_n$ 换成
$$
 t=\frac{\sum_i q_i t_i}{q},\qquad t_j-t_1\quad(2\le j\le n).
$$
共同平移只作用在 $t$ 上，恰为 $W_q$，是平面平移群的不可约射影酉表示。同种粒子的反对称投影与共同平移对易，因而只作用于第二因子。所有固定 $q$ 的扇区都使用同一第一因子，这就证明 (6.3)。

将 $\mathbf1_{\{D\le R\}}$ 压缩到 $\mathcal H_{a,b}$ 得 $I\otimes C_R$。利用相干态的恒等分解，将位置换成整体平移和各坐标相对第一个坐标的位移。前者积分等价于对整体因子 $\mathcal G_q$ 取偏迹，再将所得内部算符乘 $1/|q|$，后者在有界区域积分。反对称化给出两个 Gram 行列式，最终
$$
 0\le C_R\uparrow I\quad\text{强收敛},\qquad
 \operatorname{Tr}C_R\le\frac{R^{2(n-1)}}{|q|a!b!}.
 \tag{6.14}
$$
因此相对直径有界的截断在内部空间紧。这个界甚至能在给定净电荷的全部扇区求和。

#### 6.3.2 每个带电扇区的本质谱

记 $\Sigma_{a,b}=\sigma(H_{a,b}(\tau))$，对 $q\ne0$，记 $h_{a,b}$ 为 (6.3) 的内部扇区算符，包含 (6.1) 的常数项。[解离阈值证明](../../supplementary/Quantum-Hall-ferromagnets/复核/平面投影相互作用的解离阈值.md)给出整个本质谱的集合恒等式
$$
 \boxed{\displaystyle
 \sigma_{\rm ess}(h_{a,b})=
    \bigcup_{\substack{a_1+a_2=a,\ b_1+b_2=b\\a_i+b_i>0}}
     \left(\Sigma_{a_1,b_1}+\Sigma_{a_2,b_2}\right).}
 \tag{6.15}
$$
集合之和取其中元素的所有两两之和。两个部分都可以是任意非空的粒子群，包括中性团簇。常数项关于粒子数可加，所以只需对相互作用项证明 (6.15)。单粒子扇区右边为空。

由 (6.14)，内部本质谱对应完整空间的近似本征向量，其落在任意固定相对直径内的概率趋于零。仅仅把整个态平移到无穷远不符合这个条件。直径很大时，按粒子距离将它们分为两团，同团内保留费米反对称性。设 $\chi$ 是相应的平滑分割函数，团间距离至少为 $R$。乘法可能离开最低朗道能级，须使用 $P\chi P$ 将向量送到两个团簇的空间。由高斯核和库仑势的局部可积性，投影交换子与团间势在近似本征方程中造成的误差均为 $O_n(R^{-1})$。若能量远离所有二分的谱和，就不可能存在上述序列。

反过来，把两组近似本征态中的一组整体磁平移到远处，再对所有同种粒子反对称化。不同的分组在极限中正交，反对称化后的范数下界严格为正。团间相互作用趋零，且相对直径逃离每个有界集。这给出 (6.15) 的反向包含。远移构造本身对中性总电荷也成立，因此多于两团的谱和已包括在二分的并集中。

### 6.4 所有解离通道的比较

#### 6.4.1 非空中性团簇的最低代价

由 (6.11)，电子数和空穴数都为 $j\ge1$ 时，总能量至少为 $j\tau$。当 $j=1$ 时，
$$
 \Sigma_{1,1}=[\tau,\tau+C_\infty] .
 \tag{6.16}
$$
[平面中性电子空穴对的计算](../../supplementary/Quantum-Hall-ferromagnets/复核/平面中性电子空穴对的连续谱.md)给出直接证明。将长度以磁长为单位的平面波压缩到单粒子空间，得到高斯形状因子 $e^{-|p|^2/4}$ 乘位移算符。两种电荷的相位相消，形成通常的二维平移表示。其联合谱支撑是整个平面。库仑吸引的绝对值对应函数
$$
 v(t)=\int_{\mathbb R^2} e^{ip\cdot t}e^{-|p|^2/2}\frac{d^2p}{2\pi |p|},
 \qquad v(0)=C_\infty,\quad v(t)\to0\quad (|t|\to\infty).
$$
此函数非负且不超过 $C_\infty$，故得到 (6.16)。中性对的谱底虽然没有归一化的平面本征向量，却可以任意逼近。

#### 6.4.2 固定净电荷下的最低解离阈值

由 (6.11)，任一有界谱窗中只出现有限多个 $(a,b)$。因此固定净电荷的内部本质谱是 (6.15) 在各扇区上的并集，不需要添加来自粒子数趋于无穷的极限点。对 $q\ne0$，(6.15) 两边取下确界，再对所有 $b-a=q$ 合并。若其中一团为中性，必须排除真空，最低代价恰为 (6.16) 的 $\tau$。若两团都带电，可以独立优化各自的翻转数。于是
$$
 \boxed{\displaystyle
 \inf\sigma_{\rm ess}(H_q^{\rm int})=
 \min\left\{\mathcal E_q+\tau,\
      \inf_{j\in\mathbb Z\setminus\{0,q\}}
                 (\mathcal E_j+\mathcal E_{q-j})\right\}.}
 \tag{6.17}
$$
右边在 $|j|\to\infty$ 时因 (6.11) 增长，故第二项也能取到最小值。

记 $c=C_\infty$。由 (6.11) 及将 $j$ 个同号粒子彼此远移的上界，
$$
 |j|(c/4+\tau/2)\le\mathcal E_j\le |j|(c+\tau)/2 .
 \tag{6.18}
$$
只考虑 $q=1,2,3$。若两团电荷异号，交换两团后可写为 $-l,q+l$，$l\ge1$。

- $q=1$ 时，能量之和至少为 $3(c/4+\tau/2)>\mathcal E_1+\tau$。
- $q=2$ 时，能量之和至少为 $4(c/4+\tau/2)\ge\mathcal E_2+\tau$。
- $q=3$ 且 $l=1$ 时，由 $\mathcal E_4\ge c+2\tau\ge\mathcal E_2+\tau$ 得知，能量之和 $\mathcal E_1+\mathcal E_4$ 高于同号分裂阈值 $\mathcal E_1+\mathcal E_2$。$l\ge2$ 时，能量之和至少为 $7(c/4+\tau/2)>\mathcal E_3+\tau$。

于是只需比较同号二分和中性通道，证明了 (6.6)。结合 (6.7)，对充分小 $\tau>0$，三个净电荷数的本质谱下端都是 $\mathcal E_q+\tau$。因为自伴算符的谱底是谱点，且它严格低于本质谱，故它是孤立有限重本征值。

#### 6.4.3 中性阈值以上的整条半直线

对任意 $q\ne0$，取底能所在的某个扇区，再放入 $j$ 对中性电子空穴对。由 (6.15) 的远移构造与 (6.16)，对每个整数 $j\ge1$，
$$
 [\mathcal E_q+j\tau,\ \mathcal E_q+j(\tau+c)]
       \ \subset\ \sigma_{\rm ess}(H_q^{\rm int}).
 \tag{6.19}
$$
这里无需假设原谱底有本征向量。固定净电荷的谱底由某个有限扇区的谱底给出，后者属于该扇区的谱。每加入一个中性对，总电荷都不变，可以反复用 (6.15) 的反向包含。当 $\tau\le c$ 时，相邻区间相交，整个 $[\mathcal E_q+\tau,\infty)$ 都属于内部本质谱。连同第 6.4.2 节即得 (6.4)。

#### 6.4.4 强塞曼劈裂下多电荷扇区的谱底不再是本征值

令 $q=k\ge2$。在 $a=0,b=k$ 的完全极化扇区，任意两个空穴之间的势严格为正。把它们彼此远移可使势能趋零，因此该扇区的谱底为 $k(c+\tau)/2$，但没有本征向量达到。任何 $a\ge1$ 的扇区由 (6.11) 可知能量至少为
$$
 kc/4+\tau(k+2)/2.
$$
当 $\tau>kc/4$ 时，这严格超过完全极化谱底。等号处也没有其他扇区达到它。事实上，每个固定的 $a$ 都有 $(2a+k)c/2+u(a,a+k)-kc/4>0$。若等于零，就会对所有 $\tau>0$ 有 $F_k(\tau)\le a\tau$，与 (6.13) 的小劈裂下界矛盾。故此时整个电荷扇区没有最低本征态。对负电荷取共轭并交换种类。定理 6.2 证毕。

还可由此得到一条关于临界劈裂的结构结论。对 $k=2,3$，内部谱底严格低于本质谱的参数集合在 $(0,\infty)$ 内是有限个开区间的并，其中一个区间以零为左端点。事实上在每个紧区间 $[\tau_1,\tau_2]\subset(0,\infty)$ 上，(6.11) 给出同一个有限翻转数截断。每个 $\mathcal E_j(\tau)$ 是有限多个仿射函数的最小值，故 (6.6) 中的严格不等式只划出有限个区间。靠近零和足够大时的情况已分别确定。这一论证不排除中间还有多次转变。

### 6.5 相对距离的指数衰减

由第 6.4 节，弱正劈裂下的内部最低本征空间有限维。[内禀束缚态的指数局域性](../../supplementary/Quantum-Hall-ferromagnets/复核/内禀束缚态的指数局域性.md)据此推出 (6.5)。其证明处理了两个困难。

第一，乘上 $e^{tD}$ 一般会离开最低朗道能级。因此在整个反对称空间上延拓算符，将正交补赋予一个与目标本征值分离的常数。投影后的库仑项有高斯衰减的积分核，用 $e^{t\min(D,s)}$ 共轭时只引起 $O_n(t)$ 的算符范数变化，关于截断 $s$ 一致。对包围本征值的小圆周积分，就能控制相应的加权谱投影。

第二，完整本征空间无穷维。尽管如此，在本征空间上压缩 $\mathbf1_{\{D\le R\}}$，按 (6.3) 和 (6.14) 所得为整体恒等算符乘一个趋于单位矩阵的有限维压缩。取 $R$ 足够大，这个压缩可逆。因此每个归一化本征态都可写成某个支撑在 $D\le R$ 的有界范数向量的谱投影。应用上一步的加权界再去掉 $s$ 即得 (6.5)。因只有有限多个扇区参与，常数可统一选取。定理 6.1 证毕。

### 6.6 各扇区的解离阈值与自旋翻转数的跳变

中性通道给出的阈值针对固定净电荷下所有扇区的直和。固定翻转数的扇区可以有更高的阈值，而不同翻转数的能级交叉也不要求基态与本质谱之间的间隙闭合。

[有限计算与复算脚本](../../supplementary/Quantum-Hall-ferromagnets/checks/plane/README.md)在 86 个小球面扇区核验了电子空穴变换的全部矩阵元，并比较了平面矩阵元、球面极限和中性对的谱底。解离公式 (6.15) 由局域化论证独立推出。弱劈裂判据未给出临界值的数值，相对距离上的指数衰减估计也不要求在 $\tau=0$ 附近一致。

设 $q=1,2,3$，取充分小的 $\tau>0$。在达到 $\mathcal E_q$ 的各扇区中选 $a$ 最小的一个。该扇区的内部本质谱下端严格高于 $\mathcal E_q+\tau$，允许本质谱为空。这是因为带电二分的代价由 (6.7)、(6.18) 严格高于此值。若拆出一个非空中性团簇，它至少花费 $\tau$，余下的带电团簇的向下电子数更少，谱底严格高于 $\mathcal E_q$。固定 $a,b$ 只有有限个二分，故可用 (6.15) 得到严格结论。

对每个固定 $q\ge1$，最优的翻转数 $a$ 随 $\tau\downarrow0$ 趋于无穷。第 6.4.4 节中固定 $a$ 的论证对 $q=1$ 也成立，因为 $F_1(\tau)\le a\tau$ 会与单电荷下界矛盾。每个固定 $a$ 的正下界与 $F_q(\tau)\to0$ 排除了有界的 $a$。另一方面，每个远离零的紧区间只需有限个扇区，$F_q$ 是斜率为非负整数的仿射函数的下包络。因此必有无穷多个最优翻转数的交叉点趋向零。对 $q=1,2,3$，充分靠近零的这些交叉都在孤立基态空间中发生，交叉并不要求本质谱接触基态。负净电荷情形只需交换两种粒子。

<a name="sec-7"></a>

## 7. 结论

电子计数的整数性在两个尺度上约束自旋纹理。在整个球面上，它迫使自旋场携带全部净电荷，由此得到静电能的变分问题和单电荷磁化曲线。在逐渐缩小的球冠上，电子计数的下界与一次映射的长尾共同表明，单电荷无法同时达到高次纹理所能实现的低能量和低翻转数。因此，固定充分小的正塞曼劈裂时，两个同号电荷发生束缚。若劈裂随半径增大而减小，使 $0\le h\le1$，则两者分置两球更有利。

在无穷平面上，分离整体磁平移后，须将基态能量与所有解离阈值比较。当 $|q|=1,2,3$ 且 $\tau>0$ 充分小时，以 $g$ 为能量单位，中性自旋波使内部本质谱的下端恰为 $\mathcal E_q+\tau$，基态在相对距离上指数局域。这个阈值针对所有自旋翻转数扇区的直和，阈值之下仍可能有离散激发，单个扇区的解离阈值也可能更高。把三电荷复合物的能量与单电荷和双电荷的能量之和比较，尚不能判定双电荷和三电荷哪一种的单位电荷能量更低，也不能判定四电荷复合物分裂成两对在能量上是否有利。
