# 量子霍尔铁磁体中的斯格明子束缚与弱场极限

**摘要**　我们研究填充因子接近一的量子霍尔铁磁体，取零层厚，将无屏蔽库仑相互作用投影到最低朗道能级。记 $g=e^2/(\epsilon\ell_B)$。在有 $m$ 个磁通量子的球面上，固定净电荷，考察静电能尺度 $g/\sqrt m$。电子计数的整数性迫使极限自旋纹理携带全部净电荷。由此得到有理或反有理映射上的变分问题，可据以比较两个同号电荷分置两球和同处一球的能量。在无穷平面上，当塞曼劈裂 $\tau g>0$ 充分小时，净电荷绝对值为一、二、三个单位的内部基态能级均为孤立本征值。当 $\tau\downarrow0$ 时，将双电荷拆成两个单电荷所需的能量为 $g[2C_1(\tau\log(1/\tau))^{1/3}-\mathfrak e_2\tau^{1/3}+o(\tau^{1/3})]$，其中 $C_1=(3\pi)^{4/3}/32$，$\mathfrak e_2=2.868899484129\ldots$。对数因子来自单电荷的自旋长尾。双电荷极限泛函的极小纹理在对称变换下形状唯一，具有二重极点。对净电荷为 $+2e$、能量只高出基态 $o(g\tau^{1/3})$ 的态，我们用测得的向下自旋电子位置确定纹理中心。以此为中心的光滑紧支撑电荷探针具有联合高斯极限律，均值呈环形，协方差取决于位置测量方式。

<a name="sec-1"></a>

## 1. 引言

只有库仑斥力时，两个同号电荷为何能形成束缚态？在量子霍尔铁磁体中，自旋方向随位置逐渐转动，电荷便可分散在许多个磁长的范围内。纹理展宽会降低静电自能，但每翻转一个自旋都要付出塞曼能。两个电荷若共用一个纹理，远处的横向自旋分量可以相消。要判断这能否节省足够的塞曼能以抵消库仑排斥，须给出对关联态同样成立的单电荷能量下界。要进一步判定是否存在束缚态，还须将双电荷的能量与所有解离通道的阈值比较。

我们考虑零厚度的二维电子层，保留两个自旋分量，只取最低朗道能级，相互作用为无屏蔽的库仑势。以磁长 $\ell_B$ 定义能量单位 $g=e^2/(\epsilon\ell_B)$。球面有 $m$ 个磁通量子，向上自旋能带恰好填满时有 $M=m+1$ 个电子。记 $N=M+dk$，其中 $k\ge1$ 固定，$d=\pm1$ 表示电子数变化的符号。以正电荷 $e$ 为单位，相对于满带的净电荷为 $-dk$。即使塞曼劈裂为零，轨道磁场仍然存在。

记 $E_m(N,\tau)$ 为加入塞曼项 $-\tau g S^z$ 后的基态能量。在磁通量相同、彼此无相互作用的两个相同球面上比较两种电荷分配，保留每个球面上均匀净电荷的静电能。定义
$$
 \Delta_m^d(\tau)=
 \frac{2E_m(M+d,\tau)-E_m(M+2d,\tau)-E_m(M,\tau)}{g}
 \tag{1.1}
$$
则 $\Delta_m^d(\tau)>0$ 表示两电荷同处一球更有利。在无穷平面上，以自旋向上满带为真空，用 $\mathcal E_q(\tau)$ 表示净电荷为 $q=-dk$ 时以 $g$ 为单位的谱底。对所有自旋翻转数扇区取直和，分离整体磁平移后，内部哈密顿量记作 $H_q^{\rm int}(\tau)$。

**定理 1.1　同号电荷的束缚能与解离阈值。** 对任一符号 $d$ 和每个固定的 $\tau>0$，极限 $\Delta(\tau)=\lim_{m\to\infty}\Delta_m^d(\tau)$ 存在。记 $\ell=\log(1/\tau)$，$C_1=(3\pi)^{4/3}/32$，$\mathfrak e_2$ 由式 (8.10) 给出。当 $\tau\downarrow0$ 时，有
$$
 \begin{aligned}
 \Delta(\tau)&=2\mathcal E_1(\tau)-\mathcal E_2(\tau)\\
 &=2C_1(\tau\ell)^{1/3}-\mathfrak e_2\tau^{1/3}+o(\tau^{1/3}).
 \end{aligned}\tag{1.2}
$$
对一切充分小的正 $\tau$，$\mathcal E_2$ 是 $H_2^{\rm int}$ 的有限重孤立本征值。它与本质谱的距离为
$$
 \inf\sigma_{\rm ess}(H_2^{\rm int}(\tau))-\mathcal E_2(\tau)
      =\min\{\Delta(\tau),\tau\}=\tau .
 \tag{1.3}
$$

在式 (6.12) 中消去仿射项，即得极限的存在性和式 (1.2) 的第一个等号。式 (9.16) 给出渐近展开。由于 $\Delta(\tau)/\tau\to\infty$，将其代入解离阈值公式 (6.6) 便得到式 (1.3)。代价最低的通道只释放一个中性自旋波，双电荷仍保持束缚。阈值之下还可能存在离散的内部激发。

**两种取极限的次序。** 同一物理劈裂 $\tau g$ 在球面变分问题中对应参数 $h=\tau M\sqrt{2m}/2$。[第 2 至 4 节](#sec-2)先固定 $h$，令 $m\to\infty$。零劈裂下，单电荷的能量若只高出基态 $o(g/\sqrt m)$，则宏观自旋各阶矩的极限只能来自径向纹理经整体旋转后的概率混合。超额能量达到 $g/\sqrt m$ 量级时，纹理可以形变。给定自旋场后的条件电荷密度由面积雅可比决定，单电荷的最低静电代价是磁化强度的严格凸函数。对多个电荷，球冠内轨道占据数的整数性迫使有理或反有理映射保留全部覆盖次数。由此得到能量差 $B(h)=\lim_{m\to\infty}[-\sqrt{2m}\,\Delta_m^d(\tau)]$。当 $0\le h\le1$ 时，两个同号电荷分置两球更有利，当 $h\ge100$ 时则同处一球更有利。

式 (1.2) 则先固定 $\tau>0$ 取大球面极限，再令 $\tau$ 趋于零。此时 $h$ 按 $m^{3/2}$ 增长，超出了球面变分极限一致收敛的紧区间。[第 5 节](#sec-5)改用角尺度逐渐缩小的球冠，直接证明束缚。[第 6 节](#sec-6)转到无穷平面，比较净电荷绝对值为一、二、三个单位时的全部解离通道。

式 (1.2) 的系数来自联合极限 $\tau\downarrow0$、$M\tau^{2/3}\to\infty$ 下的估计。对固定 $k\ge2$，在 $\ell_B\tau^{-1/3}$ 的长度尺度上，有理纹理的自旋亏损可以有有限积分。[第 7 节](#sec-7)允许多个中心在这一尺度上彼此远离，求出能量首项的系数。[第 8 节](#sec-8)证明双电荷的两个极点在最优时重合。对单电荷，自旋亏损随半径按对数累积，直至球面大小或塞曼能截断长尾。[第 9 至 11 节](#sec-9)分别在给定劈裂和给定纵向自旋时计算长尾的能量代价。最后，[第 12、13 节](#sec-12)回到原始量子态。即使平均电荷密度均匀，关联函数和位置测量仍能显出二重极点的形状。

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
在微分模最大的点，以角长度 $h^{-1/3}$ 放大，经典近极小场适当定向后沿子列光滑收敛到 (4.22) 的极小场。关键在于电荷自能禁止更小尺度上的集中，而平面上的塞曼积分有限又要求有理函数在无穷远至少以二阶趋零。因此整个二次映射留在同一个放大区域，不能分裂成两个相距无穷远的一次映射。最优时 (4.22) 的两项之比为 $2:1$。[Nazarov 与 Khaetskii 的式 (4)](https://arxiv.org/pdf/cond-mat/9703159#page=2)已用同一双极点族解释远场抵消，并报告数值最优间距为零。式 (4.22) 将放大后的极小场限制在这一族中。第 7.5.2 节给出这里的归一化与微观弱劈裂极限之间的换算，定理 8.1 确定最优极点间距。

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
与式 (1.1) 比较可得 $B_m^d(\tau)=-\Delta_m^d(\tau)$，并且 $B_{m,d}(h)=\sqrt{2m}\,B_m^d(\tau)$。三个粒子数扇区的磁通、半径和塞曼劈裂相同。与前面一样，公共化学势和固定均匀背景在能量差中抵消，均匀净电荷的静电能保留。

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
因此 $\log(-B_m^d(\tau))/\log\tau\to1/3$。乘在 $\tau^{1/3}$ 前的因子必然发散。第二个估计将其增长限制在 $O((\log(1/\tau))^{1/3})$ 以内，第 9 节将分别求出两种截断机制下的系数。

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

## 7. 双电荷及更高电荷在弱劈裂下的能量首项

式 (5.9) 和 (6.13) 区分了两种能量尺度，足以确定最低解离通道。要计算拆开同号电荷所需的能量，还须求出相应的系数。先取固定的 $k\ge2$，此时能量修正为 $\tau^{1/3}$ 量级。在核心尺度上，几个纹理中心可能彼此远离。推导变分下界时，须计入各中心的电荷，并排除电荷散失在中心之间的可能。

### 7.1 带电纹理的能量重标度

对 $N=M\pm k$，取 $K=(M-k)/2-S^z$，沿用式 (5.5)–(5.7) 的[能量基准](#sec-5)。$\mathcal V_{m,k}$ 与 $K$ 均非负，其联合谱对两种电荷符号相同。能量修正可写成
$$
 \begin{aligned}
 e_{m,k}(\tau)&=\min\operatorname{spec}(\mathcal V_{m,k}+\tau K),\\
 E_m(M\pm k,\tau)/g
 &=a_m(M\pm k)+k C_m/4-\tau(M-k)/2+e_{m,k}(\tau).
 \end{aligned}\tag{7.1}
$$
沿用定理 5.2 中的 $A=\tau^{-2/3}$ 和 $T=M/A$。能量乘以 $\sqrt A$ 后，$\sqrt A\,\mathcal V_{m,k}$ 和 $K/A$ 可以同阶。式 (7.1) 保留了均匀净电荷的静电能，这一项在球面尺度的式 (4.5) 中贡献 $k^2$，在这里重标度后只贡献 $k^2\sqrt{A/(2m)}$，随 $T\to\infty$ 趋于零。

#### 7.1.1 一个有限维变分问题

记 $\mathcal R_k^0$ 为次数恰为 $k$ 且在无穷远处至少有二重零点的有理函数全体。设分子 $P$ 与分母 $Q$ 互素，等价条件为 $\deg Q=k$、$\deg P\le k-2$。对 $f\in\mathcal R_k^0$ 定义
$$
 \begin{gathered}
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 \int_{\mathbb C} q_f\,d^2z=k,\\
 U(f)=\frac1{2\sqrt2}\iint_{\mathbb C^2}
                 \frac{q_f(z)q_f(v)}{|z-v|}\,d^2z\,d^2v,\qquad
 I(f)=\frac1\pi\int_{\mathbb C}\frac{|f(z)|^2}{1+|f(z)|^2}\,d^2z,\\
 \boxed{\displaystyle
 \mathfrak e_k=\inf_{f\in\mathcal R_k^0}\{U(f)+I(f)\},\qquad
 \mathfrak d_k=\inf_{f\in\mathcal R_k^0}U(f)\sqrt{I(f)}
              =2(\mathfrak e_k/3)^{3/2}.}
 \end{gathered}\tag{7.2}
$$
在极点用 $1/f$ 延拓密度。$U$ 是静电代价，$I$ 是翻转数除以纹理面积尺度后的极限。将 $f(z)$ 改成 $f(z/r)$，两项分别乘上 $r^{-1}$ 与 $r^2$。最优尺度上 $U=2I$，这就给出两个常数间的换算。两者均有限且严格为正。

#### 7.1.2 最低能量与翻转数

**定理 7.1。** 令
$$
 A=\tau^{-2/3}\to\infty,\qquad T=M/A\to\infty .
 \tag{7.3}
$$
不再限制两者的相对快慢。对每个固定 $k\ge2$，
$$
 \boxed{\displaystyle
 e_{m,k}(\tau)=(\mathfrak e_k+o(1))\tau^{1/3}.}
 \tag{7.4}
$$
对任意纯态或混态，只要 $\langle\mathcal V_{m,k}+\tau K\rangle=e_{m,k}(\tau)+o(\tau^{1/3})$，就有
$$
 \boxed{\displaystyle
 \frac{\langle K\rangle}{A}\longrightarrow\frac{\mathfrak e_k}{3},
 \qquad
 \sqrt A\,\langle\mathcal V_{m,k}\rangle\longrightarrow\frac{2\mathfrak e_k}{3}.}
 \tag{7.5}
$$
这两个缩放后的量各自在联合谱分布中也依 $L^1$ 收敛到相应常数，允许简并和扇区混合。

**定理 7.2。** 固定 $k\ge2$，规定翻转数 $K=j$。当 $j\to\infty$ 且 $j/M\to0$ 时，有
$$
 \boxed{\displaystyle
 \min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 =\frac{\mathfrak d_k+o(1)}{\sqrt j}.}
 \tag{7.6}
$$
这里规定的是 $S^z$。若规定总自旋量子数恰为 $(M-k)/2-j$，会多出最高权限制。

[早期的场论与 Hartree–Fock 研究](https://arxiv.org/pdf/cond-mat/9704121#page=2)已提出 $\tau^{1/3}$ 标度，并计算了轴对称纹理的系数。[双电荷的数值研究](https://arxiv.org/pdf/cond-mat/9703159#page=2)还考察了两极点间距的影响。要证明 (7.4)，既要确定任意多电子态允许出现哪些极限场，也要排除电荷遗留在这些场所描述的区域以外的可能。

### 7.2 试探态与纹理的分离

以下取 $N=M-k$。任取 $f=P/Q\in\mathcal R_k^0$。用齐次多项式表示 $P,Q$，在球面立体坐标中把自旋方向取为
$$
 X(f(\bar z)),\qquad X(\zeta)=
 \frac{(2\operatorname{Re}\zeta,2\operatorname{Im}\zeta,1-|\zeta|^2)}{1+|\zeta|^2}.
$$
这里 $z$ 是将北极附近放大 $\sqrt{m/A}$ 倍后的坐标。先将磁通量子数减去 $k$，再将所得的每个轨道振幅乘以相应的两分量多项式 $(Q,P)$。填满像空间就得到含 $M-k$ 个电子的 Slater 行列式。由[收缩纹理的交换能和直接能计算](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md)式 (10)–(14)，对每个固定的 $f$，
$$
 \sqrt A\,\langle\mathcal V_{m,k}\rangle\to U(f),\qquad
 \langle K\rangle/A\to I(f).
 \tag{7.7}
$$
其交换能为 $kC_m/4+O_f(A^{-1})$。因为 $\sqrt A\,\tau=1/A$，取下确界得到 (7.4) 的上界。

若 $a_i\ge2$、$\sum_i a_i=k$ 且 $f_i\in\mathcal R_{a_i}^0$，把 $f_i$ 的中心彼此拉开再相加，得到 $\mathcal R_k^0$ 中的函数。各极点主部不变，各图的电荷密度在紧集上收敛，且总质量和恰为 $k$。由密度一致有界，静电能的交叉项趋零。翻转数的尾部用各 $f_i$ 在无穷远的二阶衰减控制。故
$$
 \mathfrak e_k\le\sum_i\mathfrak e_{a_i}
        \le\sum_i\{U(f_i)+I(f_i)\}.
 \tag{7.8}
$$

[平面变分问题的证明](../../supplementary/Quantum-Hall-ferromagnets/复核/平面多电荷变分常数与分裂.md)还给出反向的紧性结论。每个经典极小列取子列后，按极点之间是否相距有界分为若干组。静电能排除了导数无界的小尺度集中，因而平移到各组后可以取光滑极限。每组至少有两个极点，按重数计。所有电荷和翻转数都由这些极限场保留，每个极限场都达到相应次数的最低能量。特别地，**$\mathfrak e_2,\mathfrak e_3$ 都由单个有理函数达到**。若只假设能量一致有界，翻转数可能分散到所有固定窗口以外，该文第 4 节给出四次函数的例子。

### 7.3 完整多电子空间的下界

取使 $\sqrt A\,e_{m,k}$ 趋于下极限的子列，每个球面上取最低能量向量。由于 $\mathcal V_{m,k}\ge0$，其 $K$ 支撑在 $K\le C_k A$ 内。写 $H'=\mathcal V_{m,k}+\tau K$。以下使用[逐个选出纹理的命题](../../supplementary/Quantum-Hall-ferromagnets/复核/在最低能量尺度逐个选出纹理.md)，把向量换成仍然满足
$$
 \|(H'-e_{m,k})\psi_m\|=o(A^{-1/2}),\qquad
 \|\psi_m\|=1,\qquad K\le (C_k+o(1))A
 \tag{7.9}
$$
的向量。为了估计整个空间的谱底，只需在这些新向量上证明能量下界。讨论空间观测量时，则须区分选定中心后的向量和原始态。

#### 7.3.1 单个中心的局部极限

令 $d\sigma$ 为单位球概率面积测度，$d\mu=M\,d\sigma$。任取空间旋转 $R$，使用坐标 $x_R(z)=R X(z/\sqrt T)$。此时 $d\mu=A(1+|z|^2/T)^{-2}d^2z/\pi$，固定窗口约含 $A$ 个轨道，相应物理长度为 $\sqrt{2A}\,\ell_B$。取相干轨道 $u_x$，令 $p_j(x)$ 为该轨道恰有 $j$ 个电子的投影，$\mathbf s(x)$ 为其 Pauli 自旋。由[电荷的预解算子下界](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md)式 (3)，
$$
 \delta_m:=\int\langle p_2\rangle d\mu=O(A^{-1/2}),\qquad
 \int\langle p_0\rangle d\mu=k+\delta_m .
 \tag{7.10}
$$
对测试函数 $g,F$，以 $g_R(x_R(z))=g(z)$ 等方式放到球面上，记
$$
 Y_R(g)=A^{-1}\int g_R n_{x\downarrow}\,d\mu,\qquad
 Z_R(F)=A^{-1}\int F_R\cdot\mathbf s(x)\,d\mu .
$$
[局部自旋极限](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md)给出 $Z_R$ 的联合矩极限。其样本要么是常值北极，要么是 $w(z)=X(f(\bar z))$，$f\in\mathcal R_a^0$，$2\le a\le k$。

简述其中的刚性来源。窗口内两点的局域自旋内积可用轨道跃迁强度表示。把窗口细分后，邻点的跃迁积分小，故几乎每个极限样本都有单位长度。由 (7.10)，在几乎处处单占的条件下，对相干轨道求复导数时，向已占轨道加电子的跃迁只剩一个方向。因而条件化到一个场后，写 $z=s+it$，得到
$$
 \partial_t w=-w\times\partial_s w,\qquad
 \nu\ge\frac{|\nabla w|^2}{8\pi}\,d^2z .
 \tag{7.11}
$$
$\nu$ 是该中心的平均电荷 $\langle p_0-p_2\rangle\,d\mu$ 的局部极限。有限的梯度能允许在无穷远补点，反共形方程使映射反有理。有限的 $\langle K\rangle/A$ 又要求 $I(f)<\infty$，这排除了一阶衰减。式 (7.11) 右端正好是 $q_f(\bar z)d^2z$。

#### 7.3.2 能量损失低于首项的选态过程

在旋转对称态中，指定地点的局部极限可能永远是北极。为此，若尚未选出的区域中
$T\int\|Y_R(g)\psi_m\|^2\,dR$
不趋零，就按该被积函数选取中心，并以归一化后的 $Y_R(g)\psi_m$ 作新向量。[局部测量估计](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md)对 (7.9) 给出
$$
 T\int\langle Y_R(g)\psi_m,(H'-e_{m,k})Y_R(g)\psi_m\rangle\,dR
   =o(A^{-1/2}).
$$
这是对整个旋转群的估计，包含总权重 $T$。由一、二、三阶矩不等式，有固定正概率使新向量在该处的局部翻转密度有正下界。选择其中能量足够低的中心，再用窄谱窗截断即可恢复 (7.9)。之后以 $Z_R$ 的多项式选取一个确定的非常值样本。再次测量前插入谱投影，避免把向量范数小误作能量误差小。旧中心的局部场由渐近对易性保留。

每个中心至少携带两个单位的电荷。由 (7.10)、(7.11)，若以 $\sqrt{2A}\ell_B$ 为单位时各中心间的距离均趋于无穷，则相应的次数之和至多为 $k$。因此选取在有限步后停止，余下区域中上述二阶矩都趋于零。

#### 7.3.3 局部场的总次数与净电荷

记 $F_m(y)$ 为从相干轨道 $u_{x'}$ 向 $u_x$ 作自旋无关跃迁、扣去满带迹后所得向量的模平方，对两点共同旋转取平均，$y=(1-x\cdot x')/2$。[远处涨落的估计](../../supplementary/Quantum-Hall-ferromagnets/复核/已知纹理之外的涨落消失.md)说明，在上述停止条件下，余下区域对固定尺度的两点跃迁不再有贡献。它使用横向自旋的复导数以及向下电子和向上空穴的同自旋收缩恒等式。只看向下电子数的一阶矩不足以推出这个结论。

因此，若选出的场为 $w_i=X(f_i(\bar z))$，$a_i=\deg f_i$，在紧集上作为测度有
$$
 \begin{aligned}
 T F_m(t/T)\,dt&\rightharpoonup \mathscr F(t)\,dt,\\
 \mathscr F(t)&=\sum_i\frac14\int_{\mathbb C}\int_0^{2\pi}
 |w_i(z+\sqrt t e^{i\theta})-w_i(z)|^2\,\frac{d\theta}{2\pi}\frac{d^2z}\pi
 \ \le t\sum_i a_i .
 \end{aligned}\tag{7.12}
$$
最后一式是沿线段积分后对方向取平均，利用 $\int|\nabla w_i|^2d^2z=8\pi a_i$。

相反方向需要一个与 (7.12) **系数相同**的下界。取沿任意轴角动量最高的一组轨道，组内电荷的谱为整数，因而其平方不小于它本身。取旋转平均，再把不同大小的轨道组加权相加。[收缩球冠的次数下界](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩球冠的精确次数下界.md)由此证明对每个固定的 $D\ge1$，
$$
 k\le \frac{C}{\sqrt D}
       +\sqrt{\frac D\pi}\int_0^\infty e^{-Dt}t^{-3/2}\mathscr F(t)\,dt .
$$
其中轨道组的加权矩阶数 $n=\lceil DT\rceil$ 也要趋于无穷。将其角动量递推写成闭路之和，用长为 $2n$ 的随机游走桥的最大位移估计，得到相对中心二项系数尺度的加性误差 $O(n/m)$。这使 $n$ 远大于 $\sqrt m$ 时的估计仍然有效。代入 (7.12) 后积分项至多为 $\sum_i a_i$，令 $D\to\infty$ 即有
$$
 \sum_i a_i=k .
 \tag{7.13}
$$
由 (7.10)、(7.11)，每个中心的局部平均电荷必恰为 $q_{f_i}(\bar z)d^2z$。

#### 7.3.4 上下界的匹配

在各中心保留固定大小的窗口并取极限，再扩大窗口。由 (7.10) 和局部自旋收敛，
$\liminf\langle K\rangle/A\ge\sum_i I(f_i)$。
[分离窗口的静电能下界](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md)则给出
$\liminf\sqrt A\,\langle\mathcal V_{m,k}\rangle\ge\sum_i U(f_i)$。
它从完整多体静电能中先保留低阶电荷二阶矩，再舍去方差，用正的 Abel 核分别保留各窗口内部的相互作用。不能直接把多体能量减去 $kC_m/4$ 后当作平均密度的静电能。

于是由 (7.8)、(7.9)、(7.13)，
$$
 \liminf\sqrt A\,e_{m,k}
 \ge \sum_i\{U(f_i)+I(f_i)\}
 \ge\sum_i\mathfrak e_{a_i}\ge\mathfrak e_k .
 \tag{7.14}
$$
这就证明 (7.4)。所有不等式都取等。特别地，在这些重新选出的向量里，各中心都是相应次数的极小场，翻转数在首阶上也没有损失。这最后一点用到了极小性。

### 7.4 原始态与固定翻转数的扇区

#### 7.4.1 所有近极小态上的翻转数

这一步不做任何局部选取。在 $\mathcal V_{m,k},K$ 的联合谱上记
$$
 u=\sqrt A\,\mathcal V_{m,k},\qquad v=K/A,\qquad
 R_m=u+v-\sqrt A\, e_{m,k}(\tau)\ge0.
$$
对任意固定 $0<h<1$，有逐谱点的不等式
$$
 \frac{\sqrt A[e_{m,k}((1+h)\tau)-e_{m,k}(\tau)]-R_m}{h}
 \le v\le
 \frac{\sqrt A[e_{m,k}(\tau)-e_{m,k}((1-h)\tau)]+R_m}{h}.
 \tag{7.15}
$$
对 (7.5) 的原始态，$\langle R_m\rangle\to0$。固定 $h$ 时两端不含 $R_m$ 的差商由 (7.4) 分别趋于
$\mathfrak e_k[(1+h)^{1/3}-1]/h$ 和
$\mathfrak e_k[1-(1-h)^{1/3}]/h$。
分别控制 $v-\mathfrak e_k/3$ 的正负部，令 $h\downarrow0$，即得 $v$ 的 $L^1$ 收敛。再由 $u=\sqrt A\, e_{m,k}(\tau)+R_m-v$ 得 $u$ 的结论，证明 (7.5)。特别地，最低能量空间中所有最优翻转数都服从这一首项。

#### 7.4.2 规定 $K=j$

任选 $s>0$，取 $\tau=s j^{-3/2}$，则 (7.3) 成立。对 $K=j$ 空间有
$$
 \liminf\sqrt j\,\min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 \ \ge\ \mathfrak e_k s^{1/3}-s .
$$
右端在 $s_0=(\mathfrak e_k/3)^{3/2}$ 处达到 $\mathfrak d_k$。为给出上界，固定 $s>s_0$，取此 $\tau$ 下有确定翻转数 $j'$ 的最低能量向量，并将它选为总自旋平方的本征向量。由 (7.5)，
$$
 j'/j\to(\mathfrak e_k/3)s^{-2/3}<1 .
$$
故最终 $j'<j<(M-k)/2$。自旋下降算符作用 $j-j'$ 次得到非零向量，因为磁量子数在此期间始终为正。该操作保持库仑本征值，故
$$
 \limsup\sqrt j\,\min\operatorname{spec}(\mathcal V_{m,k}|_{K=j})
 \ \le\ (2\mathfrak e_k/3)s^{1/3}.
$$
令 $s\downarrow s_0$ 就得到 (7.6)。这样无需假设每个整数 $j$ 都恰好在某个外场下最优。

#### 7.4.3 原始态中的局部自旋场

给定满足 (7.5) 能量条件的原始态，在任意一列中心上取局部自旋联合矩的极限。则**几乎每个非常值样本都能成为 (7.14) 中某个最优分裂的一员**。特别地，对 $k=2,3$，每个这样的样本都已经用尽全部 $k$ 份电荷，而且其 $f$ 达到 $\mathfrak e_k$。

确实，对混态可先纯化，把所有算符张量上辅助空间的恒等算符。上述证明中的向量范数、算符不等式和双交换子界在这种扩充下不变。由 $\langle R_m\rangle\to0$，将原态投到 $R_m\le r_m$ 上并归一化，$r_m\to0$ 取得足够慢，只损失 $o(1)$ 的向量范数。截断后的向量满足 (7.9)，且所有有界自旋测试的矩极限不变。此时以指定样本开始[纹理选取](../../supplementary/Quantum-Hall-ferromagnets/复核/在最低能量尺度逐个选出纹理.md)第 3 节，再用 (7.14) 的取等条件即可。这个结论允许原始态所有固定地点的极限都是常值。

#### 7.4.4 中心确定后的局部电荷方差

对达到 (7.14) 等号、已有全套确定场的向量，任取固定的实光滑紧支撑 $g$，记 $Q(g_R)=\int g_R(p_0-p_2)\,d\mu$。则
$$
 \sup_R\operatorname{Var} Q(g_R)\longrightarrow0 .
 \tag{7.16}
$$
特别地，各中心处的平滑电荷测量在均方意义下收敛到相应 $q_{f_i}(\bar z)$ 的积分。此处测量的是整个窗口的电荷，没有除以 $A$。

证明如下。用[分离窗口的静电界](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md)的记号，$q_{m,\ell}$ 与 $a_{m,\ell}$ 分别是电荷球谐系数的二阶矩和均值平方，均按该阶的 $2\ell+1$ 个基向量取平均。记 $v_{m,\ell}=q_{m,\ell}-a_{m,\ell}\ge0$，$J_m=\lfloor A^{1/8}\sqrt T\rfloor$。该文式 (6) 至 (7) 舍去了
$T^{-1/2}\sum_{\ell\le J_m} v_{m,\ell}$。若保留这项，仍可对余下的平均电荷作同样的 Abel 核比较。由 (7.14) 中静电下界饱和，必有
$$
 \sum_{\ell\le J_m} v_{m,\ell}=o(\sqrt T).
$$
对任一阶数集合 $B$，令 $\Pi_B$ 为相应球谐投影。对态上中心化的电荷向量用 Cauchy–Schwarz 得
$$
 \operatorname{Var} Q(\Pi_B g_R)
 \le\left(\sum_{\ell\in B}v_{m,\ell}\right)
       \sum_{\ell\in B}(2\ell+1)\|\Pi_{\{\ell\}}g_R\|_{L^2(d\sigma)}^2 .
$$
由同文第 4 节，每阶投影范数平方不超过
$C_g(2\ell+1)T^{-2}(1+\ell(\ell+1)/T)^{-4}$。故 $B=[0,J_m]$ 时第二因子为 $O_g(T^{-1/2})$，整体趋零。对 $B=(H,2H]$，$H=2^jJ_m$，置 $b=H/\sqrt T$。第一因子由同文式 (5) 至多为 $C\sqrt T(1+b^3 T/m)$，第二因子至多为 $C_g T^{-1/2} b^{-5}$。将各区间的标准差相加，因 $J_m/\sqrt T\to\infty$，和也趋零。所有估计关于中心一致，证得 (7.16)。

### 7.5 无穷平面与球面变分曲线

#### 7.5.1 平面直和上的结论

在式 (6.1)–(6.2) 的[平面直和](#sec-6)中，令 $q=b-a$、$k=|q|\ge2$。现在可以将式 (6.13) 精确到首项系数，得到
$$
 \boxed{\displaystyle
 \mathcal E_q(\tau):=\inf\sigma\!\left(
 \bigoplus_{b-a=q}\left[\frac{C_\infty+\tau}{2}(a+b)+V_{a,b}\right]\right)
 = k(C_\infty/4+\tau/2)+(\mathfrak e_k+o(1))\tau^{1/3}.}
 \tag{7.17}
$$
这里 $\tau\downarrow0$，$k\ge2$ 固定。对每个达到最低谱底的扇区，即使谱底本身未必是本征值，$j=\min(a,b)$ 也满足 $\tau^{2/3}j\to\mathfrak e_k/3$。在平面上规定 $j$，有
$$
 \frac{C_\infty}{2}(2j+k)+\inf\sigma(V_{j,j+k})-\frac{k C_\infty}4
 =\frac{\mathfrak d_k+o(1)}{\sqrt j}\qquad(j\to\infty).
 \tag{7.18}
$$

事实上，对每个固定 $\tau>0$，由式 (6.9)–(6.12)，$e_{m,k}(\tau)$ 收敛到 $\mathcal E_q(\tau)-k(C_\infty/4+\tau/2)$。给定任意 $\tau_n\downarrow0$，逐项取足够大的球面使该收敛误差小于 $\tau_n^{1/3}/n$，并使 $T\ge n$。由 (7.4) 得 (7.17)。因自能加相互作用至少为 $k C_\infty/4$，固定 $\tau>0$ 时只需有限多个翻转数便能找到最低的扇区谱底。以各扇区谱底作直线下包络，按 (7.15) 的差商得到最优 $j$。对 (7.18) 则逐个 $j$ 使用固定粒子数谱底收敛，要求误差小于 $1/j$ 且 $M\ge j^2$，再用 (7.6)。两处均不需要把固定参数时的收敛速率当成一致估计。

#### 7.5.2 先取球面变分极限再放大外场

令 $\Psi_k(h)$ 是[球面变分定理](#sec-4)式 (4.4) 的函数。对任何固定 $k\ge2$，
$$
 \boxed{\displaystyle \Psi_k(h)\sim 2^{2/3}\mathfrak e_k h^{1/3}
                               \quad(h\to\infty).}
 \tag{7.19}
$$
给定 $h$，取 $\tau=2h/(M\sqrt{2m})$，由式 (4.6) 和 (7.1)，
$\sqrt{2m}\,e_{m,k}(\tau)+hk/M\to\Psi_k(h)$。
对任意 $h_n\to\infty$，取足够大的 $m_n$，使这一误差及 $h_n k/M$ 均小于 $1/n$，且 $\tau<1/n$。此时 $T^{3/2}=h_n\sqrt{2M/m}\to\infty$，又有 $\sqrt{2m}\,\tau^{1/3}=(4h_n m/M)^{1/3}$，代入 (7.4) 即得 (7.19)。

当 $k=2$ 时，可从式 (4.22) 直接核对因子 $2^{2/3}$。按式 (7.2) 的记号，式 (4.22) 中的泛函为 $2\sqrt2\,U(f)+I(f)/2$。以 $f(z/r)$ 代替 $f(z)$，取 $r=2^{5/6}$，该式即为 $2^{2/3}[U(f)+I(f)]$。因此式 (4.22) 中的常数 $e_2$ 等于 $2^{2/3}\mathfrak e_2$，两种变分问题的最优形状只相差一次伸缩。

### 7.6 轴对称纹理与分离纹理的能量比较

任意 $f\in\mathcal R_2^0$ 在平移、转动、伸缩和自旋相位变化后都能化为 $f_b(z)=1/(z^2+b)$，$b\ge0$。故双电荷问题只需一次实参数优化。取 $b=0$ 的[显式积分](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩轴对称纹理的精确交换子与上界.md)给出
$$
 \mathfrak e_2\le 3\left(\frac{\pi D_0^2}{64}\right)^{1/3}
  =2.86889948\ldots,\qquad
 D_0=\frac\pi2\left(\frac{\Gamma(1/4)^2}{4\sqrt\pi}
                       +\frac{3\pi}{8\sqrt2}\right).
$$
要证明这个上界取等，须比较所有可能的极点间距。对 $k\ge4$，[径向系数的严格比较](../../supplementary/Quantum-Hall-ferromagnets/多电荷弱劈裂首项查新.md)式 (4) 给出不同的结果。即使优化尺度，单个 $z^{-k}$ 的首项系数仍严格大于若干个相距很远的二次、三次映射所给出的系数。这个比较尚不能判定 $\mathfrak e_4$ 是否等于 $2\mathfrak e_2$。

式 (7.17) 给出的谱底渐近值本身不能保证本征态存在。对 $k=2,3$，[平面束缚定理](#sec-6)另行证明，在充分小的固定正劈裂下，内部谱底为孤立本征值。对 $k=1$，$\mathcal R_1^0$ 为空，[单电荷下界](#sec-5)给出 $e_{m,1}/\tau^{1/3}\to\infty$。我们先求出双电荷的有限系数，随后用它与两个分立单电荷的能量作比较。

<a name="sec-8"></a>

## 8. 双电荷的唯一最优形状

尺度固定时，将两个极点分开会减少自旋翻转数。关键在于，重新优化尺度后，库仑自能的增加能否抵消这一收益。库仑积分的平方与翻转数积分的乘积在伸缩下不变，可以直接用来比较不同形状。

[Nazarov 与 Khaetskii](https://arxiv.org/pdf/cond-mat/9703159#page=2)数值求得的最优解具有两个重合的极点。我们将库仑积分展开为正项级数，对所有极点间距给出定量下界。只需在前十三阶作有理数比较，更高阶的项便可用单调性统一控制。

### 8.1 极点间距给出的能量下界

对二次有理函数 $f$，采用完整的库仑双积分 $D(f)=2\sqrt2\,U(f)$，保持 $q_f$ 和 $I(f)$ 的归一化不变，即
$$
 q_f(z)=\frac{|f'(z)|^2}{\pi(1+|f(z)|^2)^2},\qquad
 D(f)=\iint_{\mathbb C^2}\frac{q_f(z)q_f(w)}{|z-w|}\,d^2z\,d^2w,\qquad
 I(f)=\frac1\pi\int_{\mathbb C}\frac{|f|^2}{1+|f|^2}\,d^2z .
$$
条件 $I<\infty$ 要求无穷远处至少为二重零点。令
$$
 f_b(z)=\frac1{z^2+b},\qquad
 D_b=D(f_b),\qquad I_b=I(f_b),\qquad b\ge0 .
$$
平移、空间旋转、自旋相位变换和正的伸缩可把所有允许的 $f$ 化为这一形式。事实上，分子是非零常数，分母是二次式。配方后用伸缩吸收分子的模，再用旋转把分母的常数项移到非负实轴即可。$D^2 I$ 在这四种变换下不变。

**定理 8.1　最优极点间距。** 写 $p=b^2/(1+b^2)$，则
$$
 \boxed{\displaystyle
 \frac{D_b^2 I_b}{D_0^2 I_0}
    \ \ge\ (1+p/500)^2 .}
 \tag{8.1}
$$
因此只有 $b=0$ 达到全局极小。若左端为 $1+\epsilon$，则 $p\le250\epsilon$。特别是极小列在固定尺度后，极点间距 $2\sqrt b$ 必须趋零。

为证明 (8.1)，先由[双极点积分变换](../../supplementary/Quantum-Hall-ferromagnets/复核/双极点库仑积分的正系数展开.md)得到
$$
 I_b=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1+b^2\sin^2\theta}}
 \ge I_0(1+b^2/2)^{-1/2},\qquad I_0=\pi/2 .
 \tag{8.2}
$$
这里对 $(1+x)^{-1/2}$ 使用了 Jensen 不等式。接下来估计库仑积分的增幅，以便与 (8.2) 中翻转数的降幅比较。

### 8.2 所有形状共用的矩序列

对 $n\ge0$，用上升阶乘 $(x)_n=x(x+1)\cdots(x+n-1)$，$(x)_0=1$，令
$$
 c_n=\frac{(7/4)_n(9/4)_n}{(n!)^2},\qquad
 M_n=2\int_0^1 (1-u^2)^n H(u)\,du .
$$
关键表示为
$$
 \frac{D_b}{D_0}=(1-p)^{9/4}\sum_{n=0}^\infty c_n\,\frac{M_n}{M_0}p^n,
 \qquad
 M_0=\frac{16D_0}{15\pi}.
 \tag{8.3}
$$
其中 $H$ 与 $b$ 无关。记
$$
 \alpha=\mathrm B(5/4,5/4),\qquad \beta=\sqrt2\,\mathrm B(3/2,3/2).
$$
对 $0\le u\le1$ 有
$$
 H(u)\ \ge\
 \max\left\{\alpha\sqrt{2u},\
       \sqrt{\alpha^2 u+\beta^2\sqrt{1-u^2}}\right\}.
 \tag{8.4}
$$

说明公式的来源。令 $s=z^2+b$，$t=w^2+b$。对每个变量的两个平方根求和，记 $g(s)=1/[\pi(1+|s|^2)^2]$，可得
$$
 D_b=2\sqrt2\iint g(s)g(t)
 \frac{\sqrt{|s-b|+|t-b|+|s-t|}}{|s-t|}\,d^2s\,d^2t .
$$
将 $s-b,t-b$ 同除以 $\sqrt{1+b^2}$，用一个参数 $a\in(0,1)$ 合并两个分母，再取加权平均坐标与相对坐标。此时 $b$ 只在总体系数和分母的一个线性项中出现。对整体方向平均消去奇次，剩余偶次项都是正的，径向积分为 Beta 积分，给出 (8.3)。

在余下的相对角平均中，两点到第三点的距离可以写成 $|r e^{i\phi}-a|$ 与 $|r e^{i\phi}+1-a|$。其和至少为 1。又由圆周上的对数平均及
$(x,y)\mapsto(1+e^x+e^y)^{1/2}$ 的凸性，含这两个距离的根号平均至少为 $\sqrt{1+2r}$。对 $a$ 作积分时用二维向量的三角不等式就得到 (8.4)。[详细推导](../../supplementary/Quantum-Hall-ferromagnets/复核/双极点库仑积分的正系数展开.md)包括各测度的雅可比、各级数的求和次序和 $H$ 的积分式。

### 8.3 全局下界

#### 8.3.1 用分段线性函数估计矩的下界

[重极点常数的计算](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md)给出
$$
 \begin{gathered}
 L=\frac{\Gamma(1/4)^2}{4\sqrt\pi},\qquad
 D_0=\frac\pi2\left(L+\frac{3\pi}{8\sqrt2}\right),\qquad
 \alpha=L/3,\quad\beta=\sqrt2\,\pi/8,\\
 \alpha>0.618,\qquad \beta>0.555,\qquad M_0<1.434 .
 \end{gathered}\tag{8.5}
$$
以下有限小数均为精确有理数。令 $h$ 为顺次连接下列四点的折线，
$$
 (0,0.555),\qquad(1/3,0.646),\qquad(5/8,0.690),\qquad(1,0.873).
$$
则
$$
 H(u)\ge h(u)\ge0.555+0.21u .
 \tag{8.6}
$$
事实上，(8.4) 右侧两个函数各自为凹函数。前三个节点用第二个函数，后两个节点用第一个函数，在 $5/8$ 两个都用。节点值的比较只需将 (8.5) 的有理下界代入并平方。各段用相应凹函数的弦即可。第二个不等式在节点上直接成立。

记 $T_0=1$，$T_n=\int_0^1(1-u^2)^n\,du=2n T_{n-1}/(2n+1)$。由 (8.6) 有
$$
 \begin{aligned}
 M_1&\ge2\int_0^1(1-u^2)h(u)\,du=\frac{23974567}{27648000},\\
 M_n&\ge 1.110\,T_n+\frac{0.21}{n+1}\qquad(n\ge0).
 \end{aligned}\tag{8.7}
$$
第一个矩需要保留折线的三段，其余各阶只需一条直线。

#### 8.3.2 逐阶比较

令
$$
 B(p)=(1-p)^{-5/2}(1-p/2)^{1/4}=\sum_{n\ge0} b_n p^n,\qquad
 d_n=(5/2)_n/n! .
$$
我们将证明
$$
 \boxed{\displaystyle c_n\,M_n/M_0>\frac{501}{500}\,b_n
                     \qquad(n\ge1).}
 \tag{8.8}
$$
常数项在两边去掉 $501/500$ 后都等于一。由 $B$ 的对数导数可得
$$
 b_{-1}=0,\quad b_0=1,\qquad
 b_n=\frac{(12n+7)b_{n-1}-(4n+1)b_{n-2}}{8n}.
 \tag{8.9}
$$

还有 $b_n/d_n$ 为正且递减。事实上写 $(1-p/2)^{1/4}=1-\sum_{j\ge1}v_jp^j$，则 $v_j>0$ 且 $\sum v_j=1-2^{-1/4}<1$。因
$$
 \frac{b_n}{d_n}=1-\sum_{j=1}^n v_j\frac{d_{n-j}}{d_n},\qquad
 \frac{d_{n-j}}{d_n}=\prod_{r=0}^{j-1}\frac{n-r}{n-r+3/2},
$$
各个乘积都随 $n$ 增大且小于一，断言成立。

下表给出 $10^6[c_n\underline M_n/(1.434\, b_n)-1]$ 向下取整的值。$\underline M_n$ 在 $n=1$ 用 (8.7) 第一行，在 $2\le n\le12$ 用第二行，在 $n=13$ 仅用 $1.110\,T_n$。除 (8.7)、(8.9) 外只需递推 $c_n/c_{n-1}=(4n+3)(4n+5)/(16n^2)$。

| $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 下界 | 2524 | 5552 | 22366 | 33127 | 40426 | 45589 | 49360 |

| $n$ | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 下界 | 52184 | 54340 | 56012 | 57326 | 58367 | 2509 |

每项均大于 $2000$。这些比较可以用[有理数复算程序](../../supplementary/Quantum-Hall-ferromagnets/checks/two_poles/verify.py)逐项验证。对 $n\ge13$，有
$$
 \frac{c_{n+1}T_{n+1}/d_{n+1}}{c_nT_n/d_n}
 =\frac{(n+7/4)(n+9/4)}{(n+3/2)(n+5/2)}>1 .
$$
结合 $b_n/d_n$ 递减，$c_n T_n/b_n$ 递增，故第 13 阶的比较已经涵盖其后所有项。(8.8) 得证。

#### 8.3.3 求和

对 $0\le p<1$，由 (8.3)、(8.8)，
$$
 \begin{aligned}
 \frac{D_b}{D_0}
 &\ge (1-p)^{9/4}\left[B(p)+\frac{B(p)-1}{500}\right]\\
 &= (1+b^2/2)^{1/4}\left(1+\frac{1-B(p)^{-1}}{500}\right)
 \ \ge\ (1+b^2/2)^{1/4}(1+p/500).
 \end{aligned}
$$
最后一步用 $B(p)\ge(1-p)^{-1}$。平方后乘以 (8.2) 即为 (8.1)。整个比较在 $p$ 的全区间成立，不需要在两个极点非常接近或相距很远时另作假设。

### 8.4 能量、翻转数与核心半径

将最优形状代入[定理 7.1 和 7.2](#sec-7)。在 $N=M\pm2$ 时，相应的自旋翻转数为 $K=(M-2)/2-S^z$。

记
$$
 s_*=\left(\frac{D_0}{2\sqrt2\,\pi}\right)^{1/3},\qquad
 \kappa_*=\frac{\pi s_*^2}2=\left(\frac{\pi D_0^2}{64}\right)^{1/3}.
$$
在 (8.1) 已经确定的形状下，极小化 $D_0/(2\sqrt2\,s)+\pi s^2/2$ 得唯一尺度 $s_*$。所以当 $\tau\downarrow0$、$M\tau^{2/3}\to\infty$ 时，
$$
 \boxed{\begin{aligned}
 e_{m,2}(\tau)&=(3\kappa_*+o(1))\tau^{1/3},
 & \mathfrak e_2&=3\kappa_*=2.868899484129\ldots,\\
 \langle K\rangle&=(\kappa_*+o(1))\tau^{-2/3},
 &\kappa_*&=0.956299828043\ldots .
 \end{aligned}}\tag{8.10}
$$
翻转数结论包括所有能量只高出最低值 $o(g\tau^{1/3})$ 的纯态和混态。规定 $K=j$，$j\to\infty$、$j/M\to0$ 时，
$$
 \min\operatorname{spec}(\mathcal V_{m,2}|_{K=j})
  =\frac{D_0\sqrt\pi/4+o(1)}{\sqrt j},\qquad
 D_0\sqrt\pi/4=1.870342369491\ldots .
$$
由[定理 6.1](#sec-6) 和式 (7.17)，无穷平面上双电荷的内部孤立基态能量为
$$
 g\,\mathcal E_{\pm2}(\tau)
  =g\left[\tfrac12\sqrt{\pi/2}+\tau+
                  (3\kappa_*+o(1))\tau^{1/3}\right].
$$
以上各式均按整个双电荷计。无穷平面的翻转数也有 (8.10) 的系数。

#### 8.4.1 纹理的特征半径

取 $N=M-2$，并要求能量满足上述近极小条件。由第 7.4.3 节的多体下界取等条件，局部自旋极限分布中几乎每个非常值样本都必须达到双电荷泛函的极小值。用 $\sqrt2\,\ell_B\tau^{-1/3}$ 作长度单位，将中心平移到原点后，除自旋相位外只剩下一个场
$$
 w(z)=X(s_*^2/\bar z^2),\qquad
 X(\zeta)=\frac{(2\operatorname{Re}\zeta,2\operatorname{Im}\zeta,1-|\zeta|^2)}
                  {1+|\zeta|^2}.
$$
对于确定的极限场，第 7.3.3 节确定了平滑投影电荷的均值，第 7.4.4 节则证明静电能下界取等时其方差趋于零。纵向自旋分量和相应的电子亏缺密度为
$$
 w_3(z)=\frac{|z|^4-s_*^4}{|z|^4+s_*^4},\qquad
 q_*(z)=\frac{4s_*^4|z|^2}{\pi(|z|^4+s_*^4)^2}.
$$
纵向分量在物理半径
$\sqrt2\,s_*\,\ell_B\tau^{-1/3}=1.103448575008\ldots\,\ell_B\tau^{-1/3}$
处变号。电荷密度在这个半径的 $3^{-1/4}$ 倍处最大，积分为两个单位。尺度参数为 $s_*=0.780255970079\ldots$，而翻转数的系数须对翻转密度作积分，结果为 $\pi s_*^2/2$。

这些轮廓描述宏观局部自旋场的非常值样本，以及具有确定极限纹理的态序列。在未经筛选的量子态中，对称性可能使一阶矩无法显出该轮廓。变分不等式 (8.1) 也不能推出有限劈裂下的基态就是具有这一轮廓的 Slater 行列式。

#### 8.4.2 偏离重极点和最优尺度的代价

对一般 $f_b(z/s)$，令 $s_b=[D_b/(4\sqrt2\,I_b)]^{1/3}$，$r=s/s_b$。它的极限代价除以最优值等于
$$
 \left(\frac{D_b^2 I_b}{D_0^2 I_0}\right)^{1/3}
 \frac{2/r+r^2}{3}
 \ \ge\ (1+p/500)^{2/3}\left(1+\frac{(r-1)^2(r+2)}{3r}\right).
$$
该式同时控制偏离最优值的极点间距与尺度。它针对极限泛函，未给出有限磁通量下的收敛速率。计算束缚能只需要这个泛函的最小值。比较中的另一项来自单电荷纹理，此时积分 $I$ 发散。

<a name="sec-9"></a>

## 9. 单电荷的长尾与同号双电荷的束缚能

一次有理映射若在无穷远处趋于零，该处必为一阶零点。其自旋翻转密度按半径的平方反比衰减，因而半径每增大一倍，翻转数就增加近似相同的量。球面面积有限会截断长尾，塞曼能也可能使自旋翻转在到达这一尺度之前便受到抑制。要对任意关联态给出下界，就必须估计压低长尾所需的能量。

我们先算出单电荷能量中的对数项和双重对数项。平面上的首项系数与 [Lejnell、Karlhede 和 Sondhi 的有效场论预言](https://arxiv.org/pdf/cond-mat/9809267#page=5)一致。在这一精度下，单电荷能量的误差已小于双电荷能量修正的首项，因而可以确定束缚能的前两项。

### 9.1 两种截断尺度与束缚能

少一个电子时，式 (5.5)–(5.7) 的能量扣除方式给出
$$
 \begin{gathered}
 N=M-1,\qquad K=N_\downarrow=\frac{M-1}2-S^z,\qquad
 \mathcal V_{m,1}=H_m(N)/g-a_m(N)-C_m/4,\\
 H'=\mathcal V_{m,1}+\tau K,\qquad e_{m,1}(\tau)=\min\operatorname{spec} H'.
 \end{gathered}\tag{9.1}
$$
[电荷下界](../04-Charge-and-neutral-spectra/paper.zh-CN.md#sec-3)给出 $\mathcal V_{m,1}\ge0$，其中保留了均匀净电荷的静电能。由式 (5.7) 的[粒子空穴对称性](#sec-5)，$N=M+1$ 时有相同的能量修正 $e_{m,1}$，此时 $K=N_\downarrow-1$ 表示相对于最大极化态的自旋翻转数。

仍取联合极限 $\tau\downarrow0$、$T_0=M\tau^{2/3}\to\infty$。对数因子改变了单电荷核心的面积尺度，以下改用 $A$ 表示这一尺度，并令 $T=M/A$。先前多电荷问题中的 $T$ 现在记作 $T_0$。具体地，令
$$
 \begin{gathered}
 L=\log\min\{T_0,\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\qquad T=M/A,\qquad
 L_1=\log\min\{T,\sqrt A\,L\}=L+\tfrac23\log L,\\
 U_1=\frac{3\pi^2}{64\sqrt2},\qquad
 \lambda_*=(U_1/2)^{1/3}.
 \end{gathered}\tag{9.2}
$$
所有对数均为自然对数。$A$ 以轨道数衡量核心面积，$T$ 给出球面与核心的面积之比的量级。$A,T$ 均比 $L$ 的任意固定幂增长得快。

**定理 9.1　单电荷能量。** 在以上联合极限中，
$$
 \boxed{\displaystyle
 \frac{e_{m,1}(\tau)^3}{27\lambda_*^6\,\tau}
      =L+\frac23\log L+O(1).}
 \tag{9.3}
$$
误差对两种截断的相对位置一致。等价地，
$$
 \sqrt A\,e_{m,1}(\tau)
 =3\lambda_*^2\left(\frac{L_1}{L}\right)^{1/3}+O(1/L)
 =3\lambda_*^2+\frac{2\lambda_*^2}{3}\frac{\log L}{L}+O(1/L).
 \tag{9.4}
$$

**定理 9.2　翻转数。** 对任意纯态或混态令 $\Delta=\sqrt A\,\langle H'-e_{m,1}(\tau)\rangle$。若 $\Delta=o(1)$，则
$$
 \boxed{\displaystyle
 \left\langle\left|\frac K{AL}-\lambda_*^2\right|\right\rangle+
 \left\langle\left|\sqrt A\,\mathcal V_{m,1}-2\lambda_*^2\right|\right\rangle
 \le C\sqrt{\Delta+1/L}.}
 \tag{9.5}
$$
特别地，所有基态的最优翻转数都为
$(\lambda_*^2+O(L^{-1/2}))\tau^{-2/3}L^{1/3}$。
反过来，规定 $K=j$，令 $j\to\infty$、$j/M\to0$。写
$$
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}),\quad
 H=\log\min\{M/j,\sqrt j\},\quad
 D=\log\min\{(M/j)H,\sqrt{jH}\}.
$$
则
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}=D+O(1).}
 \tag{9.6}
$$
这里固定的是纵向自旋。两种截断各自给出的双重对数系数在 (9.6) 中有所不同，取两者较小即可覆盖过渡区。

**推论 9.3　束缚能。** 对 $d=\pm1$，将两个同号电荷放在同一球面上节省的能量以 $g$ 为单位，即式 (1.1) 和 (5.1) 中的 $\Delta_m^d(\tau)=-B_m^d(\tau)$。在同一联合极限中，
$$
 \boxed{\begin{aligned}
 &\frac{2E_m(M+d,\tau)-E_m(M+2d,\tau)-E_m(M,\tau)}g\\
 &\qquad=6\lambda_*^2(\tau L)^{1/3}
       -\mathfrak e_2\tau^{1/3}+o(\tau^{1/3}),\qquad
 \mathfrak e_2=2.868899484129\ldots .
 \end{aligned}}\tag{9.7}
$$
由于 $L\to\infty$，正的首项占主导。负的第二项来自双电荷纹理，其绝对值大于两个单电荷能量的双重对数修正。

### 9.2 试探态与核心的定位

先看为什么对数里的两个截断有这样的形式。若一次纹理的核心横跨 $\lambda^2 A$ 个轨道，则编号为 $l\gg\lambda^2 A$ 的轨道的翻转概率约为 $\lambda^2 A/l$。在 $l$ 达到 $1/\tau$ 时平滑截断，交换能的额外代价为 $O(\tau A)$。如果更早遇到球面尽头，翻转数只累加到 $m$。由[两个截断尺度的行列式构造](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md)式 (1)，对有正下界、有有限上界的 $\lambda$ 一致地有
$$
 \sqrt A\,e_{m,1}(\tau)
 \le \frac{U_1}{\lambda}+\lambda^2\frac{L_1}{L}+O(1/L).
 \tag{9.8}
$$
第一项来自核心电荷的库仑自能。取 $\lambda=\lambda_*(L/L_1)^{1/3}$，即得 (9.4) 的上界。

对下界，取 $H'$ 和 $K$ 的共同本征态 $\psi$，$H'\psi=e\psi$，其中 $e=e_{m,1}(\tau)$。由 (9.8) 和两项非负，
$$
 K\le CAL,\qquad \sqrt A\,\langle\mathcal V_{m,1}\rangle_\psi\le C.
 \tag{9.9}
$$
这个态可以没有明确的纹理中心。以下先找出一个中心和一个新态。新态能量只比 $e$ 高 $o(1/(L\sqrt A))$，在这个中心的局部自旋平均都足够确定，可以继续使用几何论证。

用球面和旋转群的概率测度 $d\sigma,dR$，写 $d\mu=M\,d\sigma$，$\mathcal I=T\int dR$。令
$$
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \qquad x_R(z)=R X(z/\sqrt T),\qquad h_R(x_R(z))=h(z).
$$
取光滑径向函数 $0\le\chi\le1$，在单位盘内等于一，半径二以外为零，置 $\chi_L=\chi(\,\cdot\,/L^2)$。在相干轨道 $u_x$ 上记向下电子数为 $n_{x\downarrow}$，令
$$
 Y=Y_R=\frac1A\int(\chi_L)_R n_{x\downarrow}\,d\mu,\qquad
 M_i=\mathcal I\langle Y^i\rangle_\psi .
$$
由 $d\mu(x_R(z))=A(1+|z|^2/T)^{-2}d^2z/\pi$ 和旋转平均，
$$
 0\le Y\le4L^4,\qquad M_1\le4L^4\langle K\rangle_\psi/A\le C L^5.
$$
[核心窗口检出命题](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷核心窗口的检出.md)给出 $M_2\ge L^{-9}$。其关键输入是[不要求翻转数除以 $A$ 有界的球冠跃迁下界](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷核心尺度的跃迁下界.md)。这个下界结合电荷的局部涨落估计，排除所有窗口的翻转密度同时太小。

按 $T\|Y_R\psi\|^2dR/M_2$ 取样，写 $\phi_R=Y_R\psi/\|Y_R\psi\|$。由 Cauchy–Schwarz，
$$
 \mathbb E\langle Y\rangle_{\phi_R}=M_3/M_2
 \ge M_2/M_1\ge cL^{-14}.
$$
由 $Y$ 的上界，
$\mathbb P(\langle Y\rangle_{\phi_R}\ge L^{-20})\ge c' L^{-18}$。
还要保证这么小的一批样本中有能量足够低的态。

为此将窗口尺度改写成 $A'=AL^4,\ T'=T/L^4$。这时 $Y=L^4 Y'_R(\chi)$，$\mathcal I=L^4\mathcal I'$。由[局部测量的双交换子估计](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md)式 (7)–(15)，
$$
 \mathcal I\langle Y\psi,(H'-e)Y\psi\rangle
 \le C L^{12}(A')^{-3/2}=C L^6 A^{-3/2}.
 \tag{9.10}
$$
这里直接使用那里的有限维计算。$Y'_R$ 与 $\tau K$ 对易，$kC_m/4$ 是标量，式 (6) 只需 $e=O(1)$，式 (12)、(15) 所需的谱支撑 $K\le C A'$ 来自 (9.9)。因此可取 $k=1$，也无需令 $\tau=(A')^{-3/2}$。取样后能量超出 $e+A^{-1}$ 的概率至多 $C L^{15}A^{-1/2}=o(L^{-18})$。故对同一个 $R$ 有
$$
 \langle Y\rangle_{\phi_R}\ge L^{-20},\qquad
 \langle H'-e\rangle_{\phi_R}\le A^{-1}.
 \tag{9.11}
$$

### 9.3 由核心次数与远场得到的多体下界

固定 (9.11) 的中心。用 Pauli 矩阵定义 $\mathbf s(x)=\mathrm d\Gamma(|u_x\rangle\langle u_x|\otimes\boldsymbol\sigma)$，令 $Z_R(F)=A^{-1}\int F_R\cdot\mathbf s\,d\mu$。需要许多个 $Z_R(F)$ 在同一个态上的方差都很小。它们未必对易，但每次测量对早先读数的影响可以用交换子估计。

具体选取如下参数，幂次只为方便衔接。置 $d_0=21,\ P=50,\ b=L^P$。在[从定向自旋平均到近反共形场](../../supplementary/Quantum-Hall-ferromagnets/复核/从定向自旋平均到近反共形场.md)中取
$$
 P_s=41P,\quad B_s=201P,\quad D_s=8(P_s+B_s+1),\quad C'=2D_s+2P_s .
$$
该文给出的测试数目、支撑半径及一阶范数都有固定的多项式上界。对 (9.11) 的 $\phi_R$，在[保持能量的多次自旋测量](../../supplementary/Quantum-Hall-ferromagnets/复核/保持能量的多次自旋测量.md)中用 $c=1/2,\ D=20,\ \kappa=1/8,\ B=C'$，采用全部这些测试。所得同一个态 $\psi'$ 满足
$$
 \begin{gathered}
 \sqrt A\,\langle H'-e\rangle_{\psi'}\le A^{-1/8},\qquad
 \langle Y\rangle_{\psi'}\ge\tfrac12 L^{-20}\ge L^{-d_0},\\
 \operatorname{Var}_{\psi'}Z_R(F)\le L^{-C'}\qquad\text{对每个所选的 }F .
 \end{gathered}\tag{9.12}
$$
由第一行与 (9.8)，(9.9) 的两个期望上界仍成立。应用前述平滑命题，就得到了 $|z|\le4b^{40}$ 内的球面值近似 $w$。平滑半径、近似的平方误差积分、反共形方程的平方误差积分和能量测度上界的余项都满足[核心的次数、尺度和远场留数](../../supplementary/Quantum-Hall-ferromagnets/复核/核心的次数尺度和远场留数.md)的式 (3)。其式 (2) 由 $0\le\chi_L\le\mathbf1_{|z|\le2L^2}$ 和 (9.12) 得到。

简述余下的关键估计。把 $w$ 在两个半径上分别延拓为无穷远朝上的场。自旋翻转数的上界保证延拓代价足够小，(9.12) 的局部信号排除次数零。总空位数接近一，因而两次延拓的次数均为 $-1$。[一次球面映射的刚性](../../supplementary/Quantum-Hall-ferromagnets/复核/一次纹理的定量球面刚性.md)把场与一次反有理映射比较。它的电荷密度和远场横向自旋的第一角谐波由同一个尺度 $\lambda$ 决定，前者决定静电能，后者决定长尾里至少要有多少次翻转。

记相干轨道双占投影为 $p_2(x)$，$\delta=\int\langle p_2(x)\rangle_{\psi'}d\mu(x)$。由[核心命题](../../supplementary/Quantum-Hall-ferromagnets/复核/核心的次数尺度和远场留数.md)式 (4)，对某个有正下界和有限上界的 $\lambda$，
$$
 \begin{aligned}
 \sqrt A\,\langle\mathcal V_{m,1}\rangle_{\psi'}&
       \ge U_1/\lambda+c\sqrt A\,\delta-O(L^{-2}),\\
 \langle K\rangle_{\psi'}/A&
       \ge \lambda^2 L_1-C(1+\sqrt{L\sqrt A\,\delta}).
 \end{aligned}\tag{9.13}
$$
第二行的对数来自在核心长度单位下一直积分到 $\min(\sqrt T,A^{1/4}\sqrt L)$。若场在抵达这一半径前显著衰减，第二行容许的损失要由第一行的双占代价支付。将第二行除以 $L$，再与第一行相加，配方吸收平方根，得到
$$
 \begin{aligned}
 \sqrt A\, e
 &\ge \frac{U_1}{\lambda}+\frac{L_1}{L}\lambda^2
       +\frac c2\sqrt A\,\delta-O(1/L)-A^{-1/8}\\
 &\ge 3\lambda_*^2(L_1/L)^{1/3}-O(1/L).
 \end{aligned}\tag{9.14}
$$
这与 (9.8) 的最小值匹配，证得 (9.4)。两端取三次方再乘 $L$ 即得 (9.3)。所用各估计只要求 $A,T$ 对固定幂次的增长条件和 (9.2) 的恒等式。若误差常数不能统一，可以取一列违反所给界且归一化误差发散的参数，再逐步套用同一证明，得到矛盾。

从 (9.8)、(9.14) 还可读出在 (9.12) 选出的态上
$\sqrt A\,\delta=O(1/L)$、$\lambda=\lambda_*+O(L^{-1/2})$。这些估计针对已经选定中心的态。为控制原始态中的翻转数，下面利用谱底对劈裂的依赖关系。

### 9.4 由能量反推翻转数和束缚能

因为 $\mathcal V_{m,1}$ 与 $K$ 对易，可以在联合谱上逐点估计。记 $r=\sqrt A(H'-e)$，对 $0<h\le1/2$ 有
$$
 \frac{\sqrt A[e_{m,1}((1+h)\tau)-e]-r}{h}
 \le\frac K{AL}\le
 \frac{\sqrt A[e-e_{m,1}((1-h)\tau)]+r}{h}.
 \tag{9.15}
$$
确实，左式只用到当劈裂变大时原谱点依然是变分上界，右式同理。把 $\tau$ 改为 $(1\pm h)\tau$，(9.2) 中两个对数各改变 $O(h)$，故它们的最小值也改变 $O(h)$。由 (9.3)，
$$
 \sqrt A\,e_{m,1}((1\pm h)\tau)
 =3\lambda_*^2(1\pm h)^{1/3}(L_1/L)^{1/3}+O(1/L).
$$
(9.15) 两端去掉 $r$ 的差商都等于
$\lambda_*^2+O(h+1/(Lh)+\log L/L)$。取 $h=\sqrt{\Delta+1/L}$，对绝对值取期望得 (9.5) 第一项。利用
$\sqrt A\,\mathcal V_{m,1}=\sqrt A\,e+r-K/(AL)$
即得第二项。即使误差中有很小的高能部分，也无需额外的谱支撑假设。

对于 (9.6)，[固定翻转数的上界](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md)式 (12) 已利用试探态的翻转数方差和总自旋下降算符给出所需上界。为证下界，取
$$
 \tau=\frac{U_1\sqrt D}{2j^{3/2}},\qquad
 T_0=\lambda_*^2(M/j)D^{1/3},\qquad
 \tau^{-1/3}=\lambda_*^{-1}\sqrt j\,D^{-1/6}.
$$
由于 $H+\tfrac12\log H\le D\le H+\log H$，有 $L=H+O(\log H)$。再将后两个量乘以 $L^{2/3}$，分别与 $(M/j)H,\sqrt{jH}$ 相差有界正倍数，故 $L_1=D+O(1)$。代入 (9.3) 并减去 $\tau j$，
$$
 v_{m,j}\ge e_{m,1}(\tau)-\tau j
 =\frac{3U_1}2\sqrt{D/j}\,(1+O(1/H))-\frac{U_1}2\sqrt{D/j}
 =U_1\sqrt{D/j}\,(1+O(1/H)).
$$
平方乘以 $j$ 即得 (9.6) 的另一边。

最后，(9.7) 左端精确等于 $2e_{m,1}-e_{m,2}$，这里 $e_{m,2}$ 是[同号电荷能量分解](#sec-5)中同一基准下的双电荷修正。由[多电荷极限定理](#sec-7)和[双电荷全局最小值](#sec-8)，$e_{m,2}=(\mathfrak e_2+o(1))\tau^{1/3}$。对单电荷，(9.4) 的首项以外合计为
$O(\tau^{1/3}L^{-2/3}\log L)=o(\tau^{1/3})$。这就证明了 (9.7)。

### 9.5 无穷平面的公式

在[平面哈密顿量](#sec-6)中，将式 (6.12) 后引入的单电荷能量修正 $F_1$ 记为 $e_1$。有 $j$ 次自旋翻转和一个净空穴的扇区中，相互作用为 $V_{j,j+1}$。记
$$
 C_\infty=\sqrt{\pi/2},\qquad e_1(\tau)=\mathcal E_1(\tau)-C_\infty/4-\tau/2,\qquad
 \ell=\log(1/\tau),\qquad C_1=\frac{(3\pi)^{4/3}}{32}=0.6221257704\ldots .
$$
则当 $\tau\downarrow0$，
$$
 \boxed{\begin{aligned}
 e_1(\tau)&=C_1\{\tau[\ell+2\log\ell+O(1)]\}^{1/3},\\
 j_{\rm opt}&=(C_1/3+O(\ell^{-1/2}))\tau^{-2/3}\ell^{1/3},\\
 2\mathcal E_1(\tau)-\mathcal E_2(\tau)
   &=2C_1(\tau\ell)^{1/3}-\mathfrak e_2\,\tau^{1/3}+o(\tau^{1/3}).
 \end{aligned}}\tag{9.16}
$$
这里 $j_{\rm opt}$ 可取任何达到最低能量的翻转数。对规定的 $j\to\infty$，有
$$
 \frac j{U_1^2}\left[\frac{(2j+1)C_\infty}2+
       \inf\sigma(V_{j,j+1})-\frac{C_\infty}4\right]^2
   =\tfrac12\log j+\tfrac12\log\log j+O(1).
 \tag{9.17}
$$

由[球面到平面谱底收敛](#sec-6)式 (6.9)–(6.12)，固定 $\tau>0$ 时 $e_{m,1}\to e_1$。沿任意 $\tau_n\downarrow0$，逐项取足够大的球面使 $T_0>\tau^{-1/3}$，且 (9.3) 左侧换成平面值的误差小于 $1/n$。于是 $L=\ell/3$，由 $C_1^3=9\lambda_*^6$ 得 (9.16) 的第一式。对平面各扇区谱底用 (9.15) 同样的差商论证，得到第二式。[多电荷平面极限](#sec-7)再给出第三式。取另一条对角列，逐个 $j$ 使 $M>j^2$ 且 (9.6) 左端换成平面值时误差小于 $1/j$，即得 (9.17)。

式 (9.16) 的最后一行即式 (1.2)。代入式 (6.6) 的[解离判据](#sec-6)便得到式 (1.3)，定理 1.1 得证。

物理电荷隙也可直接读出。加一个电子和减一个电子的总能量差相加，除以 $g$，所得平面值为 $\sqrt{\pi/8}+\tau+2e_1(\tau)$。这与 (9.16) 中同号电荷的束缚能是两个不同的实验量。

在 $M\tau^{2/3}\to\infty$ 的前提下，以上证明对球面增大与劈裂减小的相对速度没有其他限制。中等劈裂下的配对临界值仍待确定。在弱劈裂极限中，要算出对数展开 (9.3) 和 (9.16) 中余下的 $O(1)$ 项，须进一步估计长尾偏离一次有理映射时的能量代价。

<a name="sec-10"></a>

## 10. 远场交换能与单电荷能量的常数项

截短长尾会节省塞曼能，也会增加交换能。推导对数项时采用的双占概率估计只能控制这笔代价的量级。将轨道逐个纳入考察范围，利用各组轨道的累计占据数，便能求出所需的交换能系数。在平面上，这一贡献使能量修正取三次方并归一化后的常数项恰好增加 $3$。

### 10.1 平面能量与翻转数的常数项

对式 (6.1)–(6.2) 中的[单净空穴扇区](#sec-6)，沿用第 9.5 节中的 $e_1$、$\ell$ 和 $C_1$，以及式 (9.2) 中的 $\lambda_*$。记 $\beta$ 为交换能系数，令
$$
 \begin{gathered}
 \beta=\sqrt{\pi/8},\qquad
 c_0=3(\log\beta-2\gamma_{\rm E}-2\log\lambda_*)-2\log3 .
 \end{gathered}\tag{10.1}
$$
这里 $\gamma_{\rm E}$ 是欧拉常数，$C_1=0.6221257704\ldots$，$c_0=-3.4415224628\ldots$。

**定理 10.1。** 对 $\tau\downarrow0$，有
$$
 \boxed{\begin{aligned}
 \frac{e_1(\tau)^3}{C_1^3\tau}
     &=\ell+2\log\ell+c_0+O(\log\ell/\ell),\\
 \frac{\tau^2 j^3}{(C_1/3)^3}
     &=\ell+2\log\ell+c_0-3+O(\log\ell/\ell)
        \qquad(j\text{ 为任意最优翻转数}).
 \end{aligned}}\tag{10.2}
$$
由[平面束缚定理](#sec-6)，在充分小的固定正劈裂 $\tau$ 下，谱底确为本征值。将上式代入电荷隙 $\sqrt{\pi/8}+\tau+2e_1(\tau)$，即得到以 $g$ 为单位的电子添加能与移除能之和的相应修正。

### 10.2 球面尺度与塞曼截断尺度之间的过渡

在球面上，沿用式 (9.1) 的[单电荷哈密顿量](#sec-9)和式 (9.2) 的尺度。在联合极限 (5.3) 中，两种截断尺度的比值 $u=M\tau$ 可以趋于零、趋于有限正数或发散。下文的函数 $h(u)$ 描述这一过渡，须与第 4 节中的球面场强参数 $h=\tau M\sqrt{2m}/2$ 区分。定义
$$
 \begin{gathered}
 L=\log\min\{M\tau^{2/3},\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\quad T=M/A,\quad \Omega=\min(T,\sqrt A L),\\
 u=M\tau,\qquad \mu=u/\beta,\qquad
 G(\mu)=-1-\sum_{k=1}^\infty
 \frac{(2k+1)\mu}{k(k+1)[k(k+1)+\mu]},\\
 h(u)=\log\max(1,u)+G(u/\beta),\quad
 D(u)=-\mu G'(\mu).
 \end{gathered}\tag{10.3}
$$
$u$ 衡量球面大小与 Zeeman 衰减尺度平方之比。两端为
$$
 \begin{array}{c|cc}
       & u\to0 & u\to\infty\\ \hline
 h(u)  & -1 & \log\beta-2\gamma_{\rm E}\\
 D(u)  & 0 & 1 .
 \end{array}
$$
[远场一维变分问题](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md)给出函数的等价闭式、连续性及 $0<D(u)<1$。

**定理 10.2。** 对上述任意联合极限，
$$
 \boxed{\displaystyle
 \frac{e_{m,1}(\tau)^3}{27\lambda_*^6\tau}
 = L+\frac23\log L-2\log\lambda_*+h(u)
          +O(\log L/L).}
 \tag{10.4}
$$
这里 $L+\tfrac23\log L=\log\Omega$，且 $\log\Omega+h(u)=\log T+G(\mu)$。两段截断在 $u=1$ 交替时，两项中各自的折点相消。

借助隐式参数可以将误差控制到逆对数的任意固定阶。这里 $s$ 是描述单电荷的对数变量，取为下列方程满足 $s>1$ 的解
$$
 s-\tfrac23\log s=L+h(u)-2\log\lambda_*-1
 \tag{10.5}
$$
再令
$$
 B=\lambda_*^2(\tau s)^{-2/3},\qquad
 \mathcal F=\tau B(3s+1),\qquad
 \mathcal J=B(s+1-D(u)).
 \tag{10.6}
$$
对充分大的 $L$，该解存在唯一且 $s=L+O(\log L)$。对每个固定 $p>0$，
$$
 \boxed{\begin{aligned}
 e_{m,1}(\tau)&=\mathcal F+O_p(\tau B L^{-p}),\\
 K_{\rm opt}&=\mathcal J+O_p(B L^{-p}).
 \end{aligned}}\tag{10.7}
$$
这里 $K_{\rm opt}$ 可取任何一个基态扇区的翻转数。相应的库仑能修正为 $\tau B(2s+D(u))+O_p(\tau B L^{-p})$。误差是相对于发散的 $B$ 给出的，尚不足以选出具体的整数翻转数。

在无穷平面上，只需令 $L=\ell/3$、$h=h(\infty)$、$D=1$、$e_{m,1}=e_1$，(10.5)–(10.7) 仍然成立。当 $K=j$、$1\ll j\ll M$ 时，第 10.6 节将反解参数，得到同样精度的结果。若只需[固定翻转数时的常数项](#sec-11)，还可免去反解这一步。

### 10.3 多电子态中长尾的交换能

先固定式 (10.10) 误差估计中的正整数 $n$，取 $\epsilon=L^{-8(n+2)}$ 和 $y_{\max}=2L^{20(n+2)}$。在选态之前，按下文累计占据数估计的要求选取充分大的整数 $P=P(n)$，使 $b=L^P$ 满足 $(1+y_{\max})b^{-2}\sqrt L\le L^{-4(n+2)}$。用这个 $P$ 代替第 9.3 节中的 $50$，按该节的公式重算 $P_s,B_s,D_s,C'$，再按[单电荷下界证明](#sec-9)的式 (9.11)–(9.14) 选态并估计其能量。测试的数目和精度要求仍只涉及 $L$ 的固定幂次。选出的态 $\psi'$ 可以依赖于 $n$。由式 (9.12)，该态的超额能量乘以 $L\sqrt A$ 后至多为 $L A^{-1/8}=o(L^{-n})$。

以下在 $\psi'$ 上取期望。记近似核心的一次反有理映射的中心和尺度为 $z_0,\lambda$，以轨道数衡量的核心面积尺度为 $B_\lambda=\lambda^2 A$。沿用第 9.3 节的 Pauli 自旋，定义
$$
 \begin{gathered}
 p(z)=\langle s^+_{x_R(z)}\rangle
     =\tfrac12\langle s_1(x_R(z))+i s_2(x_R(z))\rangle,\\
 y=r^2/\Omega,\qquad
 J(y)=\frac r{2\pi}\int_0^{2\pi}e^{-i\theta}p(z_0+r e^{i\theta})\,d\theta .
 \end{gathered}
$$
选定自旋相位，使 $J(r_0^2/\Omega)=\lambda+O(b^{-3})$，其中匹配半径满足 $b^3\le r_0\le2b^3$。对理想的一次纹理，翻转密度在平面坐标下的积分为
$$
 \int_{|z-z_0|^2\le\epsilon\Omega}
   \frac{\lambda^2}{|z-z_0|^2+\lambda^2}\frac{d^2z}{\pi}
   =\lambda^2\log(1+\epsilon\Omega/\lambda^2).
$$
对选出的多电子态，令 $a=\Omega/T=\min(1,1/u)$，由[核心与远场的匹配估计](../../supplementary/Quantum-Hall-ferromagnets/复核/核心与远场之间的精确匹配.md)式 (4)–(7) 得到下界
$$
 \begin{aligned}
 \frac{\langle K\rangle}{A}
 &\ge \lambda^2(\log\Omega-2\log\lambda+\log\epsilon)\\
 &\quad+\int_\epsilon^{y_{\max}}\frac{|J(y)|^2}{(1+ay)^2}\frac{dy}{y}
       -O_n(\sqrt\epsilon+L^{3/2-2P}).
 \end{aligned}
$$
内区估计将 $J$ 控制到 $y=\epsilon$，使匹配半径 $r_0$ 在结果中消去。外区积分来自 $|p(z)|^2\le\langle n_{x_R(z)\downarrow}\rangle$ 及各圆周上的 Cauchy–Schwarz 不等式。按上述 $\epsilon$ 和 $P$ 的取法，余项为 $O_n(L^{-n})$。

困难在于截尾会付出多少交换能。单个相干轨道的双占概率能限制 $J$ 的变化，但所得系数偏小。改用以 $x$ 为北极的前 $i+1$ 个轨道，记它们的总占据数减去 $i+1$ 为 $Z_i(x)$。由整数性，
$Z_i^2+Z_i\ge2\mathbf1_{\{Z_i>0\}}$。把一个电子从子空间外移入会使 $Z_i$ 增加一，所以正偏差概率控制了从 $Z_i\ge0$ 出发的那部分自旋跃迁矩阵元。从 $Z_i<0$ 出发的部分由第 $i$ 个轨道的向下电子概率与子空间缺电子概率之积的平方根控制，其远场积分可由核心外缺电子的估计压低。对前 $i+1$ 个轨道的横向自旋求导，内部项恰好相消，剩下的正是边界上的这次跃迁。

[累计占据数下界](../../supplementary/Quantum-Hall-ferromagnets/复核/累计占据数给出的远场交换能.md)把上述观察放回原始库仑算符的非负分解中。不同 $i$ 的边界导数在与缓慢变化的函数配对时都给出同一个 $J'$。相应的权重之和趋于 $\beta$。关键是这些权重与核心静电下界能同时保留。记 $d=\sqrt A L/\Omega=\max(1,1/u)$，合并上述估计得到一维变分公式
$$
 h(u)=\min_{f(0)=1}\left\{
 \beta d\int_0^\infty |f'(y)|^2dy
 +\int_0^\infty\left(\frac{|f(y)|^2}{(1+ay)^2}-\mathbf1_{y<1}\right)\frac{dy}{y}
 \right\}.
 \tag{10.8}
$$
将最优函数代入第一项就得到 $D(u)$。这里 $f$ 描述 $J/\lambda$ 的变化。下界证明把最优函数用作对偶测试函数，无需预设量子态本身具有确定的径向形状。[微观上界](../../supplementary/Quantum-Hall-ferromagnets/复核/按远场最优衰减截尾的微观上界.md)利用角动量交换子的平方恒等式精确消去核心处的常数，使同一个 Slater 行列式同时实现这两项。

为表述匹配结果，对 $B'>0$ 定义
$$
 \mathscr E(B';\tau)=
 \frac{U_1}{\sqrt{B'}}+\tau B'\left(\log\frac M{B'}+G(M\tau/\beta)\right).
 \tag{10.9}
$$
给定 $0<\lambda_-<\lambda_*<\lambda_+<\infty$，[核心与远场之间的精确匹配](../../supplementary/Quantum-Hall-ferromagnets/复核/核心与远场之间的精确匹配.md)式 (2) 及其上界证明，对任意固定整数 $n>0$ 有
$$
 e_{m,1}(\tau)=
  \min_{\lambda_-^2 A\le B'\le\lambda_+^2 A}\mathscr E(B';\tau)
    + O_n(\tau A L^{-n}).
 \tag{10.10}
$$
确实，在所引式中令 $B'=\lambda^2 A$，用 $\tau\sqrt A L=1/A$ 和 $\log\Omega+h(u)=\log T+G(\mu)$ 即可。下界所给的 $\lambda$ 趋于 $\lambda_*$。式 (10.9) 只在 (10.10) 指定的区间使用，将它外推到无穷大的 $B'$ 会失去下界。

### 10.4 能量极小化与原始态中的翻转数

在 (10.10) 的区间中，$\partial_{B'}^2\mathscr E=3U_1/(4{B'}^{5/2})-\tau/B'>0$ 对充分大的 $L$ 成立，因为 $\tau A^{3/2}=1/L$。令 $s=\log(M/B)+G(\mu)-1$，驻点条件即
$$
 \frac{U_1}{2B^{3/2}}=\tau s .
$$
消去 $B$，用 $\log(M\tau^{2/3})+G(\mu)=L+h(u)$ 得到 (10.5)。左端在 $s>1$ 时严格递增，右端为 $L+O(1)$，故 $s=L+O(\log L)$，$B/A\to\lambda_*^2$。驻点属于指定区间且最小值为 $\mathcal F$。这证明 (10.7) 第一行。

由 (10.5) 还可得
$$
 \begin{aligned}
 s&=L+\tfrac23\log L+h(u)-2\log\lambda_*-1+O(\log L/L),\\
 \frac{\mathcal F^3}{27\lambda_*^6\tau}
     &=\frac{(3s+1)^3}{27s^2}
       =s+1+\frac1{3s}+\frac1{27s^2}.
 \end{aligned}\tag{10.11}
$$
将 (10.7) 第一行的误差也计入，即得 (10.4)。

再考察精确谱底关于 $\tau$ 的斜率。以下对数导数 $\dot X$ 都表示保持 $M$ 不变的 $\tau\partial_\tau X$。在 $u=1$ 处也可以使用平滑的 $\log(M\tau^{2/3})+G(\mu)$。由 (10.5)–(10.6)，
$$
 (1-2/(3s))\dot s=2/3-D(u),\qquad
 \frac{\dot B}B=-\frac23\left(1+\frac{\dot s}s\right).
$$
由[一维变分解](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md)式 (4)，$D$ 的级数逐项对 $\log u$ 求导后绝对值仍被原项控制，故 $|\dot D|\le D\le1$。由驻点条件，求最小值的导数时只需对 (10.9) 中的显式 $\tau$ 求导。因此
$$
 \mathcal F'(\tau)=\mathcal J,\qquad
 \frac{\dot{\mathcal J}}{\mathcal J}=-\frac23+O(1/L),\qquad
 |\tau\mathcal F''(\tau)|\le C B L .
 \tag{10.12}
$$
这些估计在 $[\tau/2,2\tau]$ 一致成立，这个区间上 $L$ 至多改变常数，$B$ 只相差有界正倍数。

对 $0<t<1/2$，在 $K=j$ 的任一基态扇区上作变分比较，
$$
 \frac{e_{m,1}((1+t)\tau)-e_{m,1}(\tau)}{t\tau}
 \le j\le
 \frac{e_{m,1}(\tau)-e_{m,1}((1-t)\tau)}{t\tau}.
$$
先用 (10.10) 换成 $\mathcal F$，再用 (10.12) 估计差商，有
$$
 |j-\mathcal J|\le C B L t + C_n B L^{-n}/t .
$$
取 $t=L^{-p-2}$，整数 $n>2p+2$，即得 (10.7) 第二行。这个证明不要求谱底可微。还可以对任意纯态或混态，在上式右边加上
$\langle H'-e_{m,1}\rangle/(t\tau)$，将左边换为 $\langle |K-\mathcal J|\rangle$。这是在 $\mathcal V_{m,1},K$ 的联合谱上逐点用同样的差商再取期望。因而这条误差界也允许简并和多个扇区的混合。

### 10.5 平面极限及其与场论结果的比较

固定 $\tau$ 时，球面谱底收敛给出 $e_{m,1}(\tau)\to e_1(\tau)$。沿任意 $\tau\downarrow0$ 逐项取足够大的球面，使 $L=\ell/3$，使 $h(u)$ 与 $h(\infty)$ 的差和谱底的换算误差均小于所需精度。这里对每个固定的 $n$ 都可单独取对角列。由于 (10.5) 左边的导数有正下界，得到 (10.7) 第一行的平面版本。再对平面各翻转数扇区用第 10.4 节的差商，便得第二行。平面上 $D=1$，$\mathcal J=Bs$，因此
$$
 \frac{\tau^2\mathcal J^3}{(C_1/3)^3}=3s,\qquad
 \frac{\mathcal F^3}{C_1^3\tau}=3s+3+\frac1s+\frac1{9s^2},
$$
其中用了 $C_1^3=9\lambda_*^6$。代入 (10.11) 即证定理 10.1。

为了与场论结果比较，取 $R=\sqrt{2B}$ 为以磁长为单位的平面核心半径。由 (10.9) 和 $G(M\tau/\beta)=\log(\beta/(M\tau))-2\gamma_{\rm E}+o(1)$，依赖于半径的能量为
$$
 \frac{3\pi^2}{64R}+
 \frac{\tau R^2}{2}\log\frac{2\beta e^{-2\gamma_{\rm E}}}{\tau R^2}.
 \tag{10.13}
$$
[Lejnell、Karlhede 与 Sondhi 第 4 页式 (20)](https://arxiv.org/pdf/cond-mat/9809267#page=4)的塞曼能积分给出同一对数减一。这里的 $R$ 对应原文的 $2\lambda$。该积分与[一维变分解](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md)式 (4) 中的 $Z(\infty)$ 吻合。若直接将它加到核心自能上，就得到原文式 (21)。将其[第 5 页式 (24)](https://arxiv.org/pdf/cond-mat/9809267#page=5)换算到 (10.2) 第一行的归一化，常数为 $c_0-3$。再加上 $D(\infty)=1$ 对应的 $\tau R^2/2$，才得到 (10.13)。

[Fal’ko 与 Iordanski 第 4 页式 (7) 后的计算](https://arxiv.org/pdf/cond-mat/0003224#page=4)同时优化了交换能和塞曼能，得到与 (10.13) 一致的因子 $2e^{-2\gamma_{\rm E}}$。他们所考虑的激活过程和对朗道能级混合的假设有所不同，详见[半径、单位与系数的比较](../../supplementary/Quantum-Hall-ferromagnets/单电荷常数项查新.md)。累计占据数的估计在投影库仑算符的完整多体空间中给出了这一谱底系数，同时还确定了有限 $u$ 时的修正和 (10.7) 中的误差界。

### 10.6 固定翻转数时的参数反解

设 $j\to\infty,\ j/M\to0$，取
$$
 H=\log\min\{M/j,\sqrt j\},\qquad
 \tau_0=\lambda_*^3\sqrt H/j^{3/2},\qquad
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}).
$$
在 $[\tau_0/2,2\tau_0]$ 内，令 $\tau_j$ 为 $\mathcal J(\tau_j)=j$ 的解。用下标 $j$ 表示在该参数处取值。则对任意固定 $p>0$，
$$
 \boxed{\begin{aligned}
 v_{m,j}&=\tau_j B_j(2s_j+D_j)+O_p(\tau_j B_j H^{-p}),\\
 \frac{j\,v_{m,j}^2}{U_1^2}
  &=(s_j+1-D_j)\left(1+\frac{D_j}{2s_j}\right)^2+O_p(H^{-p}).
 \end{aligned}}\tag{10.14}
$$

由 $M\tau_0^{2/3}=\lambda_*^2(M/j)H^{1/3}$ 及 $\tau_0^{-1/3}=\lambda_*^{-1}\sqrt j\,H^{-1/6}$，在上述区间 $L=H+O(\log H)$，且 $\mathcal J(\tau_0)=j(1+O(\log H/H))$。故 (10.12) 保证充分大时解存在唯一，$\tau_j/\tau_0\to1$。

下界用 $v_{m,j}\ge e_{m,1}(\tau_j)-\tau_j j$。上界将劈裂稍增至 $\tau'=\tau_j(1+t)$，其中 $t=H^{-p-3}$。由 (10.12)，$\mathcal J(\tau')$ 比 $j$ 少的量在 $cjt$ 与 $Cjt$ 之间。在 (10.7) 中取高于 $p+4$ 的误差阶数，便可选出该劈裂下的基态翻转数 $j'<j$，且 $j-j'\le Cjt$。在 $\tau_j$ 处的任意一个基态扇区亦有 $K_{\rm opt}\le2j$，用它作试探态得到
$e_{m,1}(\tau')-e_{m,1}(\tau_j)\le 2jt\tau_j$。由 $j<N/2$ 和[总自旋下降算符的单调性](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md)，
$$
 v_{m,j}\le v_{m,j'}=e_{m,1}(\tau')-\tau' j'
      \le e_{m,1}(\tau_j)-\tau_j j+C\tau_j jt .
$$
代入 (10.6)、(10.7)，用 $j=O(B_j H)$ 得 (10.14) 第一行。再用 $U_1=2\tau_j B_j^{3/2}s_j$ 得第二行。这证明规定整数 $j$ 时也能保留任意固定阶的逆对数精度。

平面上取 $D_j=1$，下式中取 $s_j>1$ 的解。若 $v_{\infty,j}$ 是[固定扇区的平面库仑代价](#sec-11)式 (11.10) 方括号中的量，则
$$
 s_j-\frac12\log s_j
   =\frac12\log j+\log(\beta/\lambda_*^3)-2\gamma_{\rm E}-1,\qquad
 \frac{j\,v_{\infty,j}^2}{U_1^2}=s_j+1+\frac1{4s_j}+O_p((\log j)^{-p}).
 \tag{10.15}
$$
这是取 $j=B_js_j$，消去 $\tau_j$ 后的公式。由固定 $j$ 的球面到平面谱底收敛，可以在 (10.14) 中逐个 $j$ 取足够大的 $M$，使 $H=\tfrac12\log j$，$D_j,h(M\tau_j)$ 与平面值以及谱底的替换误差均小于所需精度。由 (10.5)、(10.12) 的导数界，参数解也趋于相应平面值。这样不需要在平面上对无穷多个电子直接实施总自旋下降。

<a name="sec-11"></a>

## 11. 固定纵向自旋时的有限尺寸过渡

固定翻转数时，参数反解把能量误差控制到了逆对数的任意固定阶。若要把常数项直接写成 $j$ 和 $M$ 的函数，只需在一个辅助劈裂下计算过渡函数。直接构造上界还能说明，试探行列式中翻转数的涨落为何不改变这一常数。

### 11.1 翻转数决定的过渡尺度

沿用[单电荷的能量基准式 (9.1)](#sec-9)，取 $N=M-1$，保留均匀净电荷的球面静电能。以 $g$ 为单位，定义受约束的最低库仑能
$$
 K=N_\downarrow=N/2-S^z,\qquad
 v_{m,j}=\min\operatorname{spec}(\mathcal V_{m,1}|_{K=j}).
$$
这里只固定纵向自旋 $S^z$，允许总自旋 $S$ 变化。以下 $u$ 表示 $M$ 与前面反解翻转数时所用辅助劈裂 $\tau_0$ 的乘积。具体地，令
$$
 \begin{gathered}
 U_1=\frac{3\pi^2}{64\sqrt2},\qquad
 \lambda_*=(U_1/2)^{1/3},\qquad
 \beta=\frac12\sqrt{\pi/2},\\
 H=\log\min\{M/j,\sqrt j\},\qquad
 u=\frac{\lambda_*^3 M\sqrt H}{j^{3/2}} .
 \end{gathered}
$$

**定理 11.1　固定纵向自旋。** 对任意 $j\to\infty$、$j/M\to0$ 的整数序列，
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}
   =\log\!\left(\frac Mj H\right)+G(u/\beta)+o(1).}
 \tag{11.1}
$$
这里仍用[远场变分极小值](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md) $h$，有 $G(u/\beta)=h(u)-\log\max\{1,u\}$。将该变分解式 (8) 的级数中的 $G(0)$ 单独提出，得到
$$
 G(\mu)=-1-\sum_{n=1}^\infty
 \frac{(2n+1)\mu}{n(n+1)[n(n+1)+\mu]} .
 \tag{11.2}
$$
因此从球面一端看，远场的修正从 $-1$ 开始随 $u$ 平滑下降。$u=1$ 处比较两种截断尺度时出现的折点在式 (11.2) 中消失了。

为了与[双重对数估计式 (9.6)](#sec-9)比较，记截断产生的对数为 $D=\log\min\{(M/j)H,\sqrt{jH}\}$，以区别于前面的交换能贡献 $D(u)$。由于 $(M/j)H/\sqrt{jH}=u/\lambda_*^3$，式 (11.1) 等价于
$$
 \frac{j\,v_{m,j}^2}{U_1^2}
   =D+h(u)+\log\frac{\min\{u,1\}}{\min\{u,\lambda_*^3\}}+o(1).
 \tag{11.3}
$$
这里加在 $D$ 上的函数在 $[0,\infty]$ 上有连续的有界延拓。两端分别用 $h(0)=-1$ 和 $h(\infty)=\log\beta-2\gamma_{\rm E}$，得到
$$
 \boxed{\displaystyle
 \frac{j\,v_{m,j}^2}{U_1^2}=
 \begin{cases}
 \log(M/j)+\log\log(M/j)-1+o(1), & u\to0,\\[2pt]
 \tfrac12\log j+\tfrac12\log\log j+c_{\rm pl}+o(1), & u\to\infty ,
 \end{cases}}
 \tag{11.4}
$$
其中
$$
 c_{\rm pl}=\log\frac{\beta}{\sqrt2\,\lambda_*^3}-2\gamma_{\rm E}
           =-0.1578289541\ldots .
$$
确实，$u\to0$ 时最终有 $M/j<\sqrt j$。只要 $u$ 有正下界，便有 $M/j\ge c\sqrt{j/H}$，所以 $H=\tfrac12\log j+O(\log H)$。平面常数中的 $-\tfrac12\log2$ 正来自 $\tfrac12\log H$。

在给定大小的球面上，过渡发生在翻转数与
$$
 j_\times(M)=\lambda_*^2 M^{2/3}\left(\frac{\log M}{3}\right)^{1/3}
$$
同阶时。若 $j/j_\times(M)\to r\in(0,\infty)$，则 $H\sim(\log M)/3$，$u\to r^{-3/2}$。对固定 $M$，$H/j^3$ 的两个候选分支在 $j\ge2$ 且 $j<M$ 时都严格递减。故与任意固定倍数的 $j_\times$ 比较可知，$j/j_\times\to0$ 对应平面端，$j/j_\times\to\infty$ 对应球面端。

在过渡区，式 (11.4) 的平面展开还须加上 $\Delta(r^{-3/2})$，其中
$$
 \Delta(u)=G(u/\beta)+\log u-h(\infty).
$$
由[一维问题式 (4)、(7)](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md)，在 $0<u<\infty$ 时，$\mu=u/\beta$ 满足 $0<-\mu G'(\mu)<1$。因此 $d\Delta/d\log u=1+\mu G'(\mu)>0$。又 $\Delta(\infty)=0$，所以过渡区内的常数项始终低于平面值，随球面增大而连续趋近平面值。

### 11.2 辅助劈裂给出下界

取 $\tau=\lambda_*^3\sqrt H/j^{3/2}$，因而 $M\tau=u$。此时 $\tau\downarrow0$ 且 $M\tau^{2/3}=\lambda_*^2(M/j)H^{1/3}\to\infty$，可以应用[单电荷能量的常数项公式](#sec-10)。写
$$
 \begin{gathered}
 L=\log\min\{M\tau^{2/3},\tau^{-1/3}\},\qquad
 A=(\tau L)^{-2/3},\qquad
 \Omega=\min\{M/A,\sqrt A\,L\},\\
 Q=\log\Omega-2\log\lambda_* .
 \end{gathered}
$$
由 $\tau^{-1/3}=\lambda_*^{-1}\sqrt j\,H^{-1/6}$ 得 $L=H+O(\log H)$。再用 $\tau A^{3/2}L=1$，可得
$$
 \frac jA=\lambda_*^2 H^{1/3}L^{2/3},\qquad
 \Omega=\frac{M/A}{\max\{1,u\}},\qquad
 Q=\log\!\left(\frac Mj H\right)-\log\max\{1,u\}
      +\frac23\log\frac LH .
 \tag{11.5}
$$
最后一项趋于零，因而式 (11.1) 的目标值就是 $Q+h(u)+o(1)$。同时 $Q=L+\tfrac23\log L-2\log\lambda_*=H+O(\log H)$。

令 $e=\min\operatorname{spec}(\mathcal V_{m,1}+\tau K)$。由给定劈裂的定理，
$$
 W=\frac{e^3}{27\lambda_*^6\tau}=Q+h(u)+o(1)=H+O(\log H).
$$
在 $K=j$ 的空间内，辅助劈裂只将所有能量抬高 $\tau j$。故
$$
 \frac{v_{m,j}}{U_1\sqrt{H/j}}
 \ \ge\ \frac{e-\tau j}{U_1\sqrt{H/j}}
 =\frac32(W/H)^{1/3}-\frac12
 =1+\frac{W-H}{2H}+O\!\left(\frac{(\log H)^2}{H^2}\right).
$$
右端最终为正。平方后乘 $H$，余项为 $O((\log H)^2/H)=o(1)$，得到
$$
 \frac{j\,v_{m,j}^2}{U_1^2}\ge Q+h(u)+o(1).
 \tag{11.6}
$$
这里只用了一次变分不等式，无需假设存在某个劈裂恰好使 $K=j$ 成为基态扇区。

### 11.3 固定整数翻转数的能量上界

取任一使 $u\to u_0\in[0,\infty]$ 的子列。先设 $u_0>0$，令 $a_0=\min\{1,1/u_0\}$、$d_0=\max\{1,1/u_0\}$。取光滑非增、紧支撑、在零附近等于一的函数 $0\le f\le1$。记
$$
 X=\beta d_0\int_0^\infty |f'(y)|^2dy,\qquad
 Z=\int_0^\infty
 \left(\frac{f(y)^2}{(1+a_0 y)^2}-\mathbf1_{y<1}\right)\frac{dy}{y}.
$$
由[一维变分问题的近似结论](../../supplementary/Quantum-Hall-ferromagnets/复核/远场一维变分问题的解.md)，$X+Z$ 可以任意接近 $h(u_0)$。若 $u_0=0$，直接用未截尾的 $f=1$，取 $X=0$、$Z=-1$。这也给出 $X+Z=h(0)$。

对上述固定的 $f$，[球面行列式的微观上界](../../supplementary/Quantum-Hall-ferromagnets/复核/按远场最优衰减截尾的微观上界.md)在 $\lambda$ 的任一正紧区间上一致给出
$$
 \begin{aligned}
 \sqrt A\,\langle\mathcal V_{m,1}\rangle
   &\le U_1/\lambda+\lambda^2 X/L+o(L^{-1}),\\
 \langle K\rangle/A
   &=\lambda^2\big[Q-2\log(\lambda/\lambda_*)+Z\big]+o(1),
 \qquad \operatorname{Var}K\le\langle K\rangle .
 \end{aligned}
 \tag{11.7}
$$
给定任意 $\eta>0$，选
$$
 \lambda^2=\frac{j/A}{Q+Z+\eta}.
$$
由 (11.5) 有 $\lambda\to\lambda_*$，所以 (11.7) 中的均值满足
$$
 (j-\langle K\rangle)/A=\lambda_*^2\eta+o(1).
$$
在取极限前，均值比 $j$ 少了约 $\lambda_*^2\eta A$ 次翻转。这个差额远大于标准差。由 Chebyshev 不等式，
$$
 \mathbb P(K>j)\le C_\eta\,j/A^2=O_\eta(L^2/j)=o(L^{-1}),
 \tag{11.8}
$$
其中 $j\ge e^{2H}$。最后再让 $\eta$ 趋于零即可消去差额的影响。

为把 (11.8) 用于固定 $K$ 的谱底，沿用[总自旋下降算符的论证](../../supplementary/Quantum-Hall-ferromagnets/复核/单电荷的两个截断尺度与系数上界.md)。对 $i\le j\le N/2$，在 $K=i$ 的最低能量空间取总自旋平方的本征向量。它的 $S\ge N/2-i$，连续作用 $j-i$ 次总自旋下降算符后仍非零，且库仑能不变。故 $v_{m,i}\ge v_{m,j}$。因 $\mathcal V_{m,1}\ge0$ 且与 $K$ 对易，
$$
 v_{m,j}\,\mathbb P(K\le j)\le \langle\mathcal V_{m,1}\rangle .
$$
于是 (11.7) 中的能量上界对 $\sqrt A\,v_{m,j}$ 仍成立，除以 $\mathbb P(K\le j)$ 只增加 $o(L^{-1})$。平方后得到
$$
 \begin{aligned}
 \frac{j\,v_{m,j}^2}{U_1^2}
  &\le \frac{j}{A\lambda^2}
       +\frac{2\lambda}{U_1}\frac{j}{AL} X+o(1)\\
  &=Q+Z+\eta+X+o(1).
 \end{aligned}
 \tag{11.9}
$$
第二行用了 $j/(AL)\to\lambda_*^2$ 及 $2\lambda_*^3=U_1$。这解释了给定劈裂和规定翻转数两种问题为什么出现同一个远场泛函。微调核心尺度贡献 $Z$，交换能与核心静电能的交叉项恰好贡献 $X$。

先对固定的 $f,\eta$ 取上极限，再对 $f$ 取下确界并令 $\eta\downarrow0$，便有 $\limsup(jv_{m,j}^2/U_1^2-Q)\le h(u_0)$。任意序列都能抽出 $u$ 在 $[0,\infty]$ 中收敛的子列。由 $h$ 的连续性和 (11.6)，每条这样的子列上都有 $jv_{m,j}^2/U_1^2-Q-h(u)\to0$，故全序列也满足 (11.1)。

### 11.4 固定翻转数时的平面库仑能

在[平面电子空穴模型](#sec-6)中，取一个净空穴和 $j$ 次翻转，可将式 (9.17) 进一步精确到常数项，得到
$$
 \boxed{\displaystyle
 \frac j{U_1^2}
 \left[\frac{(2j+1)C_\infty}2+\inf\sigma(V_{j,j+1})-\frac{C_\infty}4\right]^2
 =\frac12\log j+\frac12\log\log j+c_{\rm pl}+o(1).}
 \tag{11.10}
$$
由第 6.2 节的式 (6.9)–(6.10)，对每个固定的 $j$，$v_{m,j}$ 都收敛到方括号中的量。对每个 $j$ 分别取足够大的球面，使 $M>j^2$ 且归一化后的能量平方相差小于 $1/j$。此时 $u\to\infty$，应用式 (11.4) 即得 (11.10)。这里无需扇区谱底的收敛速率对 $j$ 一致。

<a name="sec-12"></a>

## 12. 两点关联与双电荷的空间轮廓

束缚能比较的是谱底，与电荷的位置无关。要检验束缚对的形状，须回到能量下界证明中局部选态之前的量子态。即使该态的电荷期望完全均匀，两点测量仍能分辨自旋之间的相对位置。还有一种消除中心位置不确定性的办法，即在同一次位置测量中找出两种载流子分布的共同中心。

### 12.1 双电荷近极小态中的观测量

回到[球面库仑模型](#sec-7)中 $N=M-2$ 的情形。另一种电荷符号由粒子空穴变换和自旋翻转得到。现在恢复双电荷的面积尺度 $A$ 和相应的面积比 $T$，两者都不再含有单电荷的对数因子。用 $H$ 表示缩放后的哈密顿量，令
$$
 A=\tau^{-2/3}\to\infty,\qquad T=M/A\to\infty,\qquad
 H=\sqrt A\,\mathcal V_{m,2}+K/A,\qquad K=N_\downarrow .
$$
任取纯态或混态 $\omega_m$，只要求
$$
 \omega_m(H)-\min\operatorname{spec}H\longrightarrow0 .
 \tag{12.1}
$$
这等价于要求能量只比相同粒子数下的最低值高 $o(g\tau^{1/3})$。以下三个极限直接针对原始态，不需要预先选定中心或用局部测量筛选该态。

以 $\sqrt{2A}\,\ell_B$ 作长度单位，记 $d\lambda(z)=d^2z/\pi$，并将二重极点的最优尺度 $s_*$ 简记为 $s$。三个观测量中出现的轮廓为
$$
 \begin{gathered}
 s=0.780255970079\ldots,\qquad
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},\\
 w_*(z)=X(s^2/\bar z^2),\qquad
 n_*(z)=\frac{s^4}{s^4+|z|^4},\qquad
 q_*(z)=\frac{4s^4|z|^2}{\pi(s^4+|z|^4)^2}.
 \end{gathered}\tag{12.2}
$$
其中 $s$ 由[二重极点的积分](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md)确定。$w_*$ 为 Pauli 自旋场，$n_*d\lambda$ 是翻转数除以 $A$ 后的极限测度，$q_*d^2z$ 描述电子亏缺。两种测度的质量分别为
$\kappa_*=\pi s^2/2=0.956299828043\ldots$ 和 $2$。记 $\widehat q_*(v)=\int e^{-iv\cdot z}q_*(z)d^2z$，因径向性也写成 $\widehat q_*(|v|)$。

#### 12.1.1 两点跃迁强度

用 $d\sigma$ 表示单位球面的归一化面积测度，令 $d\mu=M\,d\sigma$。对相干轨道 $u_x$ 取 $P_x=|u_x\rangle\langle u_x|$，以 $dR$ 表示旋转群上的 Haar 概率测度。以下 $H_m(x,x')$ 表示跃迁强度，与库仑哈密顿量 $H_m(N)$ 用自变量区分。令
$$
 \begin{gathered}
 \mathscr D(B)=\mathrm d\Gamma(B\otimes I_2)-\operatorname{tr}(B)I,\qquad
 E_{xx'}=|u_x\rangle\langle u_{x'}|,\qquad
 H_m(x,x')=\omega_m(\mathscr D(E_{xx'})^\dagger\mathscr D(E_{xx'})),\\
 F_m(y)=\int H_m(Rx,Rx')\,dR,\qquad y=|x-x'|^2/4 .
 \end{gathered}
$$
$\mathscr D(E_{xx'})$ 是在两个轨道间移动电子的算符，扣除了满带的迹。$Ty$ 正好是按球面弦长及所选长度单位计算的距离平方乘 $M/m$。

**定理 12.1。** 对所有距离同时有
$$
 \boxed{\displaystyle
 \sup_{0\le t\le T}|T F_m(t/T)-\mathcal F_*(t)|\longrightarrow0,\qquad
 \mathcal F_*(t)=\frac14\int_{\mathbb C}\int_0^{2\pi}
 |w_*(z+\sqrt t\,e^{i\theta})-w_*(z)|^2
                      \frac{d\theta}{2\pi}\,d\lambda(z).}
 \tag{12.3}
$$
极限函数满足
$\mathcal F_*(0)=0$、$\mathcal F_*'(0+)=2$、$\mathcal F_*(+\infty)=2\kappa_*$。在已知最优形状族内，这就给出 $s=\sqrt{\mathcal F_*(+\infty)/\pi}$。不涉及一般密度的 Fourier 相位恢复。

#### 12.1.2 净电荷的结构因子

令 $Y_{\ell a}$ 为 $L^2(d\sigma)$ 下实正交归一球谐，定义
$$
 Q(f)=-\int f(x)\mathscr D(P_x)\,d\mu(x),\qquad
 q_{m,\ell}=\frac1{2\ell+1}\sum_a\omega_m(Q(Y_{\ell a})^2).
$$
$q_{m,0}=4$。这里保留平均值的平方和方差，使用的是最低朗道能级内的投影电荷。

**定理 12.2。** 令 $J_m=\lfloor A^{1/8}\sqrt T\rfloor$。有
$$
 \boxed{\displaystyle
 \frac1{\sqrt T}\sum_{\ell=0}^{J_m}
 \left|q_{m,\ell}-|\widehat q_*(2\ell/\sqrt T)|^2\right|
 \longrightarrow0 .}
 \tag{12.4}
$$
这是对一段随 $m$ 增长的波数区间取绝对误差后积分。它不要求某一个指定阶数的误差逐项趋零。

#### 12.1.3 两类载流子分布的共同中心

以填满自旋向上分量的状态为真空，先测得 $K=j$，再在电子空穴表象中，按波函数模平方测量 $j$ 个自旋向下电子和 $j+2$ 个自旋向上空穴的位置。混态取相应的对角分布。每个位置赋质量 $1/A$，将两种粒子的经验测度分别记作 $\xi_\downarrow,\xi_{\rm h}$。用距离
$d_T(x,x')=\sqrt T|x-x'|/2$
定义测度间的有界 Lipschitz 距离 $d_{\rm BL}$，测试函数的上确界范数和 Lipschitz 常数各至多为一。对 $R\in SO(3)$，令
$$
 x_R(z)=R X(z/\sqrt T),\qquad \nu_{R,m}=(x_R)_*(n_*d\lambda).
$$

**定理 12.3。** 在原始态的测量概率下，
$$
 \boxed{\displaystyle
 \inf_R\left[d_{\rm BL}(\xi_\downarrow,\nu_{R,m})
              +d_{\rm BL}(\xi_{\rm h},\nu_{R,m})\right]
           \ \xrightarrow{\ \mathbb P\ }\ 0 .}
 \tag{12.5}
$$
取下确界时，两类粒子共用同一个旋转。有界 Lipschitz 距离下的收敛同时控制定义中的全部测试函数。每个粒子的质量只有 $1/A$，因此式 (12.5) 仍容许未缩放的差值 $A(\xi_{\rm h}-\xi_\downarrow)$ 存在涨落，见第 12.6 节。

### 12.2 从选定中心的态到原始态的观测量

证明的共同工具是[用微小扰动检验原始近极小态](../../supplementary/Quantum-Hall-ferromagnets/复核/用微小扰动检验原始近极小态.md)。以自伴算符 $O_m$ 表示所需观测量，考虑
$$
 H+\epsilon\alpha_m O_m,\qquad
 \epsilon=\pm1,\quad \alpha_m\to0,\quad
 A^{-1}+\omega_m(H)-\min\operatorname{spec}H=o(\alpha_m).
$$
取扰动问题的最低能量向量。通过局部测量选出一个中心确定的样本，同时将能量误差控制在 $o(\alpha_m)$。把原始态用作扰动问题的试探态，将所得不等式除以 $\alpha_m$，再分别取正负两个符号，便得到原始态中观测量极限的上下界。这一步要求观测量与局部测量算符的双交换子足够小。若直接用测后态的期望代替原态的期望，选取中心的过程可能引入偏差。

具体地，[双交换子估计](../../supplementary/Quantum-Hall-ferromagnets/复核/保留观测量的双交换子估计.md)给出该方法适用的三个量，以下写 $\mathcal I_R=T\int dR$。

- 对任意 $t_m\in[0,T]$，期望为 $T F_m(t_m/T)$ 的算符。
- 对任意固定的 $B>0$ 和任意 $0\le\eta_{m,\ell}\le1$，期望为 $\sum_{\ell\le B\sqrt T}\eta_{m,\ell}q_{m,\ell}/\sqrt T$ 的算符。各阶权重允许随序列变化。
- 对固定的非负光滑紧支撑函数 $h$，测量
$$
 B_h=\mathcal I_R Y_R(h)^2,\qquad
 Y_R(h)=A^{-1}\int h_R(x)n_{x\downarrow}\,d\mu(x),
 \qquad h_R(x_R(z))=h(z).
$$
这里 $n_{x\downarrow}$ 是轨道 $u_x$ 上的向下电子数。

据此，对这些量只须考察有确定双电荷场的近极小向量。把其确定中心旋转至北极，取 $x_I(z)=X(z/\sqrt T)$。极限场可为 $w_*$ 的平移及绕第三轴的自旋转动，不影响下文的积分。若平移量为 $a$，可把中心移到 $x_I(a)$，由第 12.3 节图间变换公式，紧集上坐标相差趋于这一平移。为简洁起见写成 $w_*$。记
$$
 n_x=n_{x\downarrow},\qquad h_x=1-n_{x\uparrow},\qquad
 D_x=\mathscr D(P_x)=n_x-h_x=p_2(x)-p_0(x).
$$
这里 $p_i(x)$ 表示该相干轨道恰有 $i$ 个电子的投影。将测度拉回北极局部坐标系，利用第 7.3 节和第 7.4 节给出的[多电荷能量下界的取等条件](#sec-7)，得到
$$
 \begin{aligned}
 \langle n_x\rangle\,d\mu/A,\quad
 \langle h_x\rangle\,d\mu/A &\ \rightharpoonup\ n_*(z)\,d\lambda(z),\\
 \langle p_0(x)\rangle\,d\mu &\ \rightharpoonup\ q_*(z)\,d^2z,\qquad
 \int\langle p_2(x)\rangle d\mu\to0 .
 \end{aligned}\tag{12.6}
$$
上述收敛包含总质量的收敛。由 $2n_x=1+D_x-s_3(x)$ 及 $\int\langle D_x^2\rangle d\mu=2+o(1)$ 得到前两种测度的局部极限。二者的质量分别为 $\langle K\rangle/A$ 和 $(\langle K\rangle+2)/A$，都趋于 $\kappa_*$。空位测度的极限来自确定场的次数为二及总质量趋于二。因此三种正测度都具有紧性。

### 12.3 位置测量中的轮廓

对任意上述 $h$，先证
$$
 \boxed{\displaystyle
 \omega_m(B_h)\longrightarrow
 b_h:=\int_{\mathbb C}\left|\int_{\mathbb C}
                h(v)n_*(a+v)\,d\lambda(v)\right|^2 d\lambda(a).}
 \tag{12.7}
$$
只须考虑 (12.6) 的确定场向量。记 $o=X(0)$，在 $Ro=x_I(a)$ 的各旋转中，还剩一个均匀的转角 $\theta$。可以取
$$
 x_R(v)=x_I\left(\frac{a+e^{i\theta}v}
                               {1-\bar a e^{i\theta}v/T}\right),\qquad
 T\,dR=(1+|a|^2/T)^{-2}d\lambda(a)\,\frac{d\theta}{2\pi}.
$$
对固定 $a,\theta$，图中测试趋于 $h(e^{-i\theta}(z-a))$，支撑留在固定紧集内。由
$2n_x=1+D_x-s_3(x)$，$Y_R(h)$ 中的 $D_x$ 项作用在向量上的范数为 $O_h(A^{-1/2})$，这由 Cauchy–Schwarz 及 $\int\langle D_x^2\rangle d\mu=2+o(1)$ 得到。确定自旋场的矩收敛故给出
$$
 \langle Y_R(h)^2\rangle\to
 \left|\int h(v)n_*(a+e^{i\theta}v)\,d\lambda(v)\right|^2 .
$$
先在固定圆盘上用有界收敛。设 $h$ 的支撑半径为 $d$，对满足 $d_T(Ro,o)>L+d$ 的中心，其整个窗口在 $d_T(x,o)>L$ 内。利用 $Y_R(h)^2\le\|h\|_{L^1(\lambda)}Y_R(h)$ 和 $\mathcal I_R h_R(x)\le\|h\|_1$，这部分积分至多为 $\|h\|_1^2\int_{d_T(x,o)>L}\langle n_x\rangle\,d\mu/A$，由 (12.6) 可使其任意小。最后用 $n_*$ 径向以及 $d\lambda$ 的平移、旋转不变性得到 (12.7)。第 12.2 节把该结果传回原始态。

[单次位置测量的证明](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md)从 (12.7) 推出定理 12.3。关键在于消除选取中心引入的偏差。取非负且不恒为零的 $h$，则 $b_h>0$。对每个测得的粒子配置，给中心 $R$ 赋予权重
$\xi_\downarrow(h_R)^2$。将位置空间中的乘法算符及其最低朗道能级压缩 $Y_R(h)$ 分别作用于同一向量，所得向量之差的范数平方按 $\mathcal I_R$ 积分，至多为 $\|h\|_2^2\langle K\rangle/A^2$。因此可通过作用 $Y_R(h)$ 后的量子态研究加权取样。转到以所选中心为原点的坐标系，测后态仍然近极小，局部自旋的极限分布不再含有常值样本。每个余下的样本都给出全部缩放后的翻转数 $\kappa_*$，故在带权分布下有 (12.5)。

为恢复原态的测量分布，考察每个配置的总权重 $W=\mathcal I_R \xi_\downarrow(h_R)^2$。当配置接近理论轮廓时，无论中心在哪里，$W$ 都接近 $b_h$。另一方面，由 (12.7) 和上述压缩误差，原测量分布下的 $\mathbb E W$ 也趋于 $b_h$。在 $K\le C A$ 的截断下，两者相合迫使原测量中接近理论轮廓的概率趋于一。最后，(12.1) 保证截断造成的概率损失可取为 $o(1)$。整个论证无须事先假设原始态在某处有显著的自旋翻转信号。

### 12.4 两点跃迁在全部距离上的一致极限

先对满足 (12.6) 的向量考察任意 $t=t_m\in[0,T]$。总能量有界给出[相干跃迁的路径界](../../supplementary/Quantum-Hall-ferromagnets/复核/收缩球冠的精确次数下界.md)式 (10)，即
$T F_m(t/T)\le C(t+T/m)$。
因此 $t\to0$ 时结论成立。

若 $t\to t_0\in(0,\infty)$，先将第一点限在北极放大图的有界圆盘内，第二点则在以第一点为心、$d_T$ 距离等于 $\sqrt t$ 的圆周上均匀分布。由[确定场的圆周平均](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md)式 (15) 及其后的坐标公式，得到 (12.3) 中以 $\sqrt{t_0}$ 为位移长度的局部极限。那里使用的雅可比收敛和轨道重叠 $(1-t/T)^{m/2}\to0$ 对趋向任意正 $t_0$ 的序列同样成立。由
$$
 H_m(x,x')\le 2\langle n_{x'}+h_x\rangle
$$
和两点间距离有界，(12.6) 使外部的贡献随圆盘扩大一致趋零。

最后设 $t\to\infty$。令 $s_x^+=c_{x\uparrow}^\dagger c_{x\downarrow}$。由[横向自旋恒等式](../../supplementary/Quantum-Hall-ferromagnets/复核/已知纹理之外的涨落消失.md)式 (10)，
$$
 \begin{aligned}
 H_m(x,x')={}&
 \|(s_x^+-s_{x'}^+)\psi_m\|^2+\langle p_0(x)+p_2(x')\rangle\\
 &-\|c_{x\downarrow}c_{x'\downarrow}\psi_m\|^2
  -\|c^\dagger_{x'\uparrow}c^\dagger_{x\uparrow}\psi_m\|^2 .
 \end{aligned}
$$
最后两项的绝对值分别不超过两点处 $\langle n\rangle$、$\langle h\rangle$ 的较小值，因为同类产生或湮灭算符可以交换次序并改变符号。两点中至少一个在 $d_T(x,o)\ge\sqrt t/2$ 的区域。故各减项乘 $T$ 的旋转平均由 (12.6) 趋零。横向自旋的交叉项同样趋零，按远处端点分两部分后，分别用 Cauchy–Schwarz 和 $\|s_x^+\psi_m\|^2=\langle n_x-p_2(x)\rangle$ 即可。空位与双占的贡献为 $(2+o(1))/A$，剩余两项合计趋于 $2\kappa_*$。

连续函数 $\mathcal F_*$ 在无穷远也趋于 $2\kappa_*$，因为 $w_*-o$ 的 $L^2(d\lambda)$ 范数平方为 $4\kappa_*$，与其远距离平移的内积趋零。零点右导数由[位移积分公式](../../supplementary/Quantum-Hall-ferromagnets/复核/多电荷局部极限与跃迁密度.md)第 6 节为二。这样三种子列已覆盖所有距离。若原始态上的 (12.3) 不成立，取一列偏差有正下界的 $t_m$，用第 12.2 节的第一类观测量，就与确定场向量的结论矛盾。

### 12.5 电荷结构因子的绝对误差

#### 12.5.1 有界波数区间内的负偏差

对确定场向量，写 $d\nu_m=\langle p_0-p_2\rangle\,d\mu$，由球谐加法定理和方差非负，
$$
 q_{m,\ell}\ge\iint P_\ell(x\cdot y)\,d\nu_m(x)d\nu_m(y)
 \tag{12.8}
$$
其中 $P_\ell$ 为 Legendre 多项式。若 $\ell/\sqrt T\to u$ 且 $u$ 有限，在放大图中对紧集一致有
$$
 P_\ell(x_I(z)\cdot x_I(v))\longrightarrow J_0(2u|z-v|).
$$
确实，设两点的球面夹角为 $\gamma$，则 $\sqrt T\,\gamma\to 2|z-v|$。用
$P_\ell(\cos\gamma)=\int_0^{2\pi}(\cos\gamma+i\sin\gamma\cos\theta)^\ell\,d\theta/(2\pi)$，
括号的幂趋于 $\exp(2iu|z-v|\cos\theta)$，模不超过一，平均即为零阶 Bessel 函数。圆周积分恒等式也可将各阶乘以 $r^\ell$ 求和，按几何级数积分得到 Legendre 生成函数。

因 (12.6) 及 $|P_\ell|\le1$，(12.8) 右端趋于
$$
 \iint J_0(2u|z-v|)q_*(z)q_*(v)\,d^2z\,d^2v
 =|\widehat q_*(2u)|^2=:a(u).
$$
等式再次用了圆周平均和径向性。对固定 $B$，在 $0\le\ell\le B\sqrt T$ 各阶的这一比较误差一致趋零，否则可取 $\ell/\sqrt T$ 收敛的反例子列。

在原始态中选
$\eta_{m,\ell}=\mathbf1_{\{q_{m,\ell}<a(\ell/\sqrt T)\}}$。
将它们作为固定权重用于第 12.2 节的第二类观测量。对新向量不再改变这些权重。由 (12.8) 的下界和正号微扰，有
$$
 \frac1{\sqrt T}\sum_{\ell\le B\sqrt T}
       \big(a(\ell/\sqrt T)-q_{m,\ell}\big)_+\longrightarrow0 .
 \tag{12.9}
$$
这里 $q_{m,\ell}$ 已经回到原始态中。紧区间的积分误差可控，即使原始态的平均密度谐波为零也没有影响。

#### 12.5.2 由总能量控制正偏差

由[分离窗口的静电界](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md)式 (6) 和[最优能量的分配](#sec-7)式 (7.5)，对原始态有
$$
 \limsup_m\frac1{\sqrt T}\sum_{\ell=0}^{J_m}q_{m,\ell}
 \le \sqrt2\,\lim_m\sqrt A\,\omega_m(\mathcal V_{m,2})
 =\frac12\iint\frac{q_*(z)q_*(v)}{|z-v|}\,d^2z\,d^2v
 =\int_0^\infty a(u)\,du .
 \tag{12.10}
$$
最后的归一化可由[径向投影公式](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷束缚的显式充分条件.md)式 (7) 核对。将 $q_*$ 沿一轴投影为 $P(s)$ 后，完整库仑双积分等于 $\pi\int P(s)^2ds$，再用一维 Plancherel 公式即可。$q_*$ 光滑，任意阶偏导都可积，故 $\widehat q_*$ 在无穷远快于任意负幂衰减。因而 $\sum_{\ell=0}^{J_m}a(\ell/\sqrt T)/\sqrt T$ 趋于 (12.10) 右端的积分。由此也可把 (12.9) 放宽到 $J_m$，因为低估量不超过 $a$。再用 (12.10) 控制有符号误差的和，得到绝对误差 (12.4)。

#### 12.5.3 用实空间窗口检验净电荷

对任意固定光滑紧支撑 $h$，包括复值，(12.4) 推出
$$
 \boxed{\displaystyle
 T\int \omega_m(Q(h_R)^\dagger Q(h_R))\,dR
 \longrightarrow\int_{\mathbb C}
       \left|\int_{\mathbb C} h(z)q_*(z-a)\,d^2z\right|^2 d\lambda(a).}
 \tag{12.11}
$$
令 $\Pi_\ell$ 为球谐投影。由旋转正交性，左端为 $T\sum_\ell q_{m,\ell}\|\Pi_\ell h_I\|_2^2$。由[光滑窗口的估计](../../supplementary/Quantum-Hall-ferromagnets/复核/分离窗口的静电能下界.md)第 4 节，$\ell>B\sqrt T$ 的贡献随 $B\to\infty$ 一致趋零，且 $T^{3/2}\|\Pi_\ell h_I\|_2^2$ 一致有界。对 $\ell/\sqrt T\to u$ 有
$$
 T^{3/2}\|\Pi_\ell h_I\|_2^2
 \longrightarrow 2u\iint\overline{h(z)}h(v)J_0(2u|z-v|)
                                \,d\lambda(z)d\lambda(v).
$$
这是加法定理和第 12.5.1 节的核极限。由 (12.4)，左端的二阶矩和可以用 $a(u)$ 代替 $q_{m,\ell}$ 后取积分极限。把 $J_0$ 写成方向平均，令平面波数模为 $2u$，由二维 Plancherel 公式得到 (12.11)。

### 12.6 由位置得到的电荷与投影电荷

对单次位置测量所得的粒子配置直接计算球谐函数，记
$$
 Q_{\rm pos}(f)=\sum_{\rm h} f(x_i)-\sum_{\downarrow} f(x_i).
$$
它的二阶矩与定理 12.2 的差额有精确公式，
$$
 \frac1{2\ell+1}\sum_a\mathbb E\,Q_{\rm pos}(Y_{\ell a})^2
   = q_{m,\ell}+(2\omega_m(K)+2)(1-\lambda_{m,\ell}),\qquad
 \lambda_{m,\ell}=\prod_{r=1}^\ell\frac{M-r}{M+r}
 \quad(0\le\ell\le m).
 \tag{12.12}
$$
这一项与[球面结构因子中的投影修正](https://arxiv.org/pdf/2410.00165#page=4)来源相同。涉及不同粒子的项完全一致。对于同一粒子，若先将乘法算符平方再投影，并对同阶球谐函数取平均，加法定理给出单位算符。若先投影再平方，旋转不变性保证平均后得到标量算符。利用相干态重叠核的球谐系数计算其迹，即得 $\lambda_{m,\ell}$。电子与空穴的电荷平方都是一，因此两者的粒子数相加。详见[归一化与前人结果的比较](../../supplementary/Quantum-Hall-ferromagnets/双电荷的可观测轮廓查新.md)。

若 $\ell/\sqrt T\to u<\infty$，则
$A(1-\lambda_{m,\ell})\to u^2$，因为对数的主项是 $-\ell(\ell+1)/M$，余项为 $O(\ell^4/M^3)$。因此 (12.12) 中的附加量趋于 $2\kappa_*u^2$。它在 (12.5) 的尺度下消失，在净电荷的尺度下仍可见。此处的测量指定了电子空穴表象。若对所有物理电子直接作位置测量，同粒子项的粒子数会相应改变。

### 12.7 无穷平面上的观测量

用[平面哈密顿量](#sec-6)的直和与能量单位。在净电荷 $+2$ 的任意态 $\rho_\tau$ 中，若
$\langle H_2(\tau)\rangle_{\rho_\tau}-\mathcal E_2(\tau)=o(\tau^{1/3})$，则以下三条结论同时成立，特别包括充分小的正 $\tau$ 下全部归一化基态及它们的混合。

- 把相干跃迁强度对第一点按纹理坐标面积元 $d\lambda$ 积分，对第二点的位移方向取均匀平均，所得函数在 $0\le t<\infty$ 上一致趋于 (12.3) 的 $\mathcal F_*(t)$。
- 在纹理坐标的波数 $2u$ 处，把投影净电荷的模平方对波矢方向取平均，所得 $S_A^\rho(u)$ 满足 $\int_0^{A^{1/8}}\big|S_A^\rho(u)-|\widehat q_*(2u)|^2\big|\,du\to0$。未压缩的位置电荷二阶矩多出 $(2\langle K\rangle+2)(1-e^{-u^2/A})$，一般有限能量直和态上的等式按径向波数几乎处处理解。
- 在同一纹理坐标中，位置经验测度 (12.5) 取欧氏距离，模板取 $n_*(z-a)d\lambda(z)$，两种粒子共用一个平移 $a$。整体磁平移可以任意叠加。

[平面极限的证明](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷观测量的平面极限.md)将给定平面态连同观测量一起放到大球面上。有限能量只保证平均粒子数有限，未必有有限的粒子数二阶矩。证明用投影电荷二阶矩对径向波数的积分等于库仑能乘上一个已知因子来处理直和尾部。这样无须假设基态的整体位置已经局域。

<a name="sec-13"></a>

## 13. 位置测量中净电荷的高斯涨落

测量空穴与电子的位置时，体系的总电荷恰为两个单位，但在局部窗口中，两类粒子的计数之差仍有涨落。位置结构因子中的附加项能反映这种涨落，单凭二阶矩还无法确定其分布。下面推导一组光滑探针的联合极限律，允许用同一次测得的自旋向下电子位置来确定所有探针的中心，并比较两种测量净电荷的方式。

### 13.1 两种位置测量及其极限律

仍取 $N=M-2$，沿用式 (12.1) 的[近极小条件](#sec-12)，其中 $A=\tau^{-2/3}\to\infty$，$T=M/A\to\infty$。先测 $K=N_\downarrow$，再依照相应扇区的波函数模平方测量位置，混态取对应的概率混合。以下分别考虑两种测量。

- **全部电子。** 记录 $K$ 个自旋向下电子和 $M-2-K$ 个自旋向上电子的位置。用填满一个自旋分量时的均匀背景减去全部实际电子的位置测度。
- **电子与空穴。** 以自旋向上满带为真空，记录 $K$ 个自旋向下电子与 $K+2$ 个自旋向上空穴的位置。用空穴的位置测度减去自旋向下电子的位置测度。空穴位置由共轭最低朗道能级投影对应的位置测量定义，不能从第一种测量的连续位置数据逐点取补得到。

两个概率空间中，向下电子的边缘分布相同。以下对每种测量分别取极限。

#### 13.1.1 从位置数据确定中心

以 $\sqrt{2A}\,\ell_B$ 作长度单位。记 $o=(0,0,1)$，对 $R\in SO(3)$，用图
$$
 X(z)=\frac{(2\operatorname{Re}z,2\operatorname{Im}z,1-|z|^2)}{1+|z|^2},
 \qquad x_R(z)=R X(z/\sqrt T),\qquad f_R(x_R(z))=f(z).
$$
这张图在中心每单位坐标的实际物理长度为 $\sqrt{2A}\ell_B\sqrt{m/M}$，末因子趋于一。紧支撑测试在对跖点取零。取一个具体的径向窗
$$
 h(z)=\begin{cases}
 \exp[-1/(1-|z|^2)] & |z|<1,\\
 0 & |z|\ge1 .
 \end{cases}
$$
选择使 $\sum_{i\in\downarrow}h_R(x_i)$ 最大的中心 $\widehat c=Ro$。它以趋于一的概率唯一。若有并列可作任意可测选择。对非径向的测试，在给定该中心后独立均匀选取绕中心的方位，得到旋转 $\widehat R$。同一次实验的所有测试共用一个方位。若估计的中心以趋于一的概率落在与南极距离有固定正下界的区域内，还可以直接取从北极到该中心的最短圆弧旋转，无需随机方位。

球面概率面积为 $d\sigma$，$d\mu=M\,d\sigma$，平面上 $d\lambda=d^2z/\pi$。对任意实光滑紧支撑 $f$，取
$$
 \begin{aligned}
 \Xi^{\rm el}(f)&=\int f_{\widehat R}\,d\mu
                      -\sum_{\text{全部电子}} f_{\widehat R}(x_i),\\
 \Xi^{\rm eh}(f)&=\sum_{\text{向上空穴}} f_{\widehat R}(x_i)
                      -\sum_{\text{向下电子}}f_{\widehat R}(x_i).
 \end{aligned}\tag{13.1}
$$
第一行背景项的精确值为 $A\int f(z)(1+|z|^2/T)^{-2}d\lambda(z)$。若直接用平面背景代替，误差可以达到 $A/T$ 量级，在这里允许的联合极限中未必消失。两行都以电子电荷的绝对值为单位，不除以 $A$。

#### 13.1.2 极限场

沿用式 (12.2) 中的 $n_*$ 和 $q_*$，取[二重极点的最优尺度](../../supplementary/Quantum-Hall-ferromagnets/复核/双电荷重极点的精确常数.md) $s=0.780255970079\ldots$。相应的归一化为 $\int n_*\,d\lambda=\kappa_*=\pi s^2/2$ 和 $\int q_*\,d^2z=2$。

**定理 13.1　测得的中心附近的电荷涨落。** 式 (13.1) 的每种测量在任意有限组测试上的联合分布收敛到
$$
 \boxed{\displaystyle \Xi(f)=\int_{\mathbb C} f(z)q_*(z)\,d^2z+\mathcal G(f) .}
 \tag{13.2}
$$
$\mathcal G$ 是均值为零的高斯随机分布，两种测量的协方差分别为
$$
 \boxed{\begin{aligned}
 \mathbb E[\mathcal G^{\rm el}(f)\mathcal G^{\rm el}(v)]
      &=\frac1{4\pi}\int_{\mathbb C}\nabla f\cdot\nabla v\,d^2z ,\\
 \mathbb E[\mathcal G^{\rm eh}(f)\mathcal G^{\rm eh}(v)]
      &=\frac1{2\pi}\int_{\mathbb C}n_*(z)\,\nabla f\cdot\nabla v\,d^2z .
 \end{aligned}}\tag{13.3}
$$
无穷平面上，本结论适用于[内部处于束缚基态](#sec-6)的任意归一化完整平面态及其混合，也适用于同一精度的平面近极小态。整体磁平移自由度任意。平面只需按测得的中心作平移，坐标轴方向可保持固定。

式 (13.3) 给出极限律的协方差。对一般近极小序列，用测量数据确定中心后的分布收敛并不保证所有无界矩都收敛。边界突变的圆盘指示函数不属于这里的测试函数类。证明也不要求粒子位置服从行列式点过程。

式 (13.3) 第一行的 Dirichlet 积分也出现在[满带行列式点过程的极限定理](https://arxiv.org/pdf/1106.4902#page=1)中。这里允许任意关联态，自旋纹理带有净电荷，中心也由位置数据确定。证明通过特征函数展开，将投影电荷的方差与位置测量额外引入的涨落分开。

### 13.2 含有自旋纹理的固定坐标图

取北极图，以 $\mu_{\rm d}$ 表示向下电子位置测度除以 $A$。暂将 (13.1) 中 $\widehat R$ 换成恒等旋转，在这个固定图中计算净电荷 $\Xi_m$。

**固定坐标图中的极限。** 若近极小态序列的局部自旋矩极限赋予常值北极场的概率为零，则对任一种测量，取子列后有
$$
 (\mu_{\rm d},\Xi_m)\ \Longrightarrow\
 \left(n_*(z-a)d\lambda(z),\ q_*(z-a)d^2z+\mathcal G_a\right).
 \tag{13.4}
$$
这里 $a$ 是有限的随机平移位置。给定 $a$，高斯项的协方差由 (13.3) 将 $n_*(z)$ 换成 $n_*(z-a)$ 得到。第一种测量的协方差不含 $a$。第一坐标按有限正测度的弱拓扑，第二坐标按 $H^{-7}_{\rm loc}$ 取极限。后者仅为方便平移光滑测试所选的弱拓扑。

(13.4) 的证明分三步。

1. [局部相位的迹范数展开](../../supplementary/Quantum-Hall-ferromagnets/复核/局部相位乘法的迹范数展开.md)证明，对固定实光滑紧支撑 $f$，用 $\mathcal T_m$ 表示单粒子最低朗道能级压缩，有
$$
 \mathcal T_m(e^{if_I})=
     e^{i\mathcal T_m(f_I)}
       \exp\!\left[-\frac1{8A}\mathcal T_m((|\nabla f|^2)_I)\right]
      +o_{\rm tr}(1).
 \tag{13.5}
$$
误差的迹范数为 $O(A^{-1/2}+T^{-1})$。一阶指数给投影电荷，衰减因子来自位置乘法把一部分向量送到所保留的能级之外。系数可由坐标方差恒等式
$\mathcal T_m(x_i^2)-\mathcal T_m(x_i)^2=\mathcal T_m(1-x_i^2)/(m+2)$
读出。因收缩算符外幂之差的算符范数不超过单粒子之差的迹范数，误差不会再乘上粒子数。

2. [多电子特征算符](../../supplementary/Quantum-Hall-ferromagnets/复核/位置统计的多电子特征算符.md)将 (13.5) 用于位置统计。在确定的非常值自旋场上，[双电荷唯一性](#sec-8)已确定形状和尺度，[局部电荷方差消失](#sec-7)则保证投影净电荷在均方意义下等于由这个场给出的电荷。对全部电子，(13.5) 的衰减指数内出现的是向上、向下电子的密度之和，除以 $A$ 后极限为 $d\lambda$。对电子空穴，出现的是向下电子与向上空穴密度之和，极限为 $2n_*(z-a)d\lambda$。指数中的 $1/8$ 因而给出 (13.3) 中两种不同的方差。

3. [随机局部图像的联合律](../../supplementary/Quantum-Hall-ferromagnets/复核/从确定场的特征函数到随机局部图像.md)把确定场结论提升到概率混合。特征算符与局部自旋的交换子趋零，故可在每个极限场样本上确定条件特征函数。该文另证，对于给定紧集内的测试，$\mathbb E|\Xi_m(f)|^2\le C\|f\|_{C^4}^2$，从而得到随机分布的局部紧性。这一步保证中心误差即使仅为 $o(1)$，也可以移动净电荷的测试。直接将误差乘以图中的粒子数，得不到这个结论。

### 13.3 根据位置数据选取辅助窗口

原始态的局部自旋矩极限可能只包含常值北极场，此时无法直接应用 (13.4)。为此我们引入一个辅助窗口。这个窗口只在证明中使用，实际的测量程序无须这一步。

按[一次位置测量](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md)第 2 节，先纯化并在放大能量上窄谱截断。对整个位置测量结果的概率律，这只带来 $o(1)$ 的总变差。截断后的向量 $\psi$ 支撑在 $K\le C A$，且 $\|(H-e)\psi\|=o(1)$，$H=\sqrt A\,\mathcal V_{m,2}+K/A$，$e=\min\operatorname{spec}H$。下文在这个态上证明分布收敛，最后再恢复原态。

#### 13.3.1 加权前后整个粒子配置的极限分布

设 $\mathbb P$ 为截断态的位置律。对任一位置配置及辅助中心 $c=Ro$，置
$$
 C_R=A^{-1}\sum_{i\in\downarrow}h_R(x_i),\qquad
 W=T\int C_R^2dR,\qquad Z=\mathbb E_{\mathbb P}W .
$$
由于 $h$ 径向，$C_R$ 只依赖于 $c$。对 $c$ 用概率面积，方位先独立均匀给定。引入联合概率
$$
 d\mathbb Q=Z^{-1}C_R^2\,T\,dR\,d\mathbb P .
 \tag{13.6}
$$
按[一次位置测量](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md)式 (1)、(15)、(16)，原配置中的向下电子经验测度依概率接近某个平移模板，故
$$
 W\ \xrightarrow{\mathbb P}\
 b_h=\int\left|\int h(v)n_*(a+v)d\lambda(v)\right|^2 d\lambda(a)>0 .
$$
两种测量的向下电子边缘律相同，因而都适用。又
$0\le W\le \|h\|_\infty\|h\|_{L^1(\lambda)}(K/A)^2$
在截断后有一致上界，故 $Z\to b_h$ 且 $\mathbb E_{\mathbb P}|W/Z-1|\to0$。因此，在 $\mathbb Q$ 下对 $R$ 积分后，整个粒子配置的边缘分布与 $\mathbb P$ 的总变差距离趋于零。即使最终观测的是两类位置数据相减后仅为一量级的差值，这个概率比较依然适用。

#### 13.3.2 在辅助窗口内应用固定坐标图的极限律

令 $P$ 为各带标号粒子最低朗道投影的乘积，$Y_R=P C_R P$，$U_R$ 表示只旋转轨道的幺正算符。旋转后两种位置表示中 $Y_R$ 对应同一个向下电子数平均算符。由[一次位置测量式 (4)、(5)](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md)，
$$
 T\int\|(C_R-Y_R)\psi\|^2 dR
 \le \frac{\langle K\rangle}{A^2}\int h^2d\lambda=O(A^{-1}).
 \tag{13.7}
$$
对全部实际电子的测量也成立，因为乘法只作用于向下电子，其他坐标仍在最低朗道能级中。

因此，先按 $\mathbb Q$ 测位置再用 $R^{-1}$ 旋转整个粒子配置，所得概率分布与以下混态的位置测量分布之间的总变差距离为 $o(1)$，
$$
 \rho_h=\frac{T\int U_R^\dagger Y_R|\psi\rangle\langle\psi|Y_R U_R\,dR}
                   {T\int\|Y_R\psi\|^2dR}.
$$
这由 (13.7) 中的平方范数比较、归一化和 Cauchy–Schwarz 得到。分母趋于 $b_h$。由[局部测量的能量估计](../../supplementary/Quantum-Hall-ferromagnets/复核/保持最低能量的局部自旋测量.md)式 (1)，分子与 $H-e$ 的配对趋零，因而 $\rho_h$ 是近极小态。它仍支撑在 $K\le CA$。

另一方面，按 (13.6)，
$$
 \mathbb Q\{C_R\le\delta\}
 \le\frac{\delta T}Z\int\mathbb E_{\mathbb P} C_R\,dR\le C_h\delta .
$$
在转回北极的图中，$C_R$ 就是 $\mu_{\rm d}(h)$。由[位置测量与纵向自旋的比较](../../supplementary/Quantum-Hall-ferromagnets/复核/一次位置测量中的双电荷轮廓.md)第 4 节，该量的分布极限为 $\int h(1-w_3)d\lambda/2$。因而任一子列极限都不可能给北极常值场正质量。于是 (13.4) 对转回北极后的联合配置适用。

这段证明还允许用一个随辅助中心 $c$ 确定的方位，代替独立均匀的方位。只需将 (13.6) 和 $\rho_h$ 中的旋转测度换成用此方位的面积平均。(13.7) 和能量的旋转积分只依赖中心，因为 $h$ 径向，且 $U_R$ 与 $H$ 对易。

### 13.4 用同一次测量确定探针中心

在转回北极的图中，对联合收敛 (13.4) 取几乎必然收敛的表示。可先对每条子列抽取所需的局部自旋律，再对正测度和局部负阶 Sobolev 空间中的随机元使用 Skorokhod 表示。以下在每个收敛样本上讨论，平移量为 $a$。

#### 13.4.1 最大值位置

设 $S_{T,b}$ 是从 $o$ 到 $x_I(b)$ 的最短圆弧旋转。在北极坐标中，它的作用是
$$
 z\longmapsto\frac{z+b}{1-\bar b z/T}.
$$
中心候选点为 $x_I(b)$ 时的经验值除以 $A$ 等于
$$
 J_m(b)=\int h\left(\frac{z-b}{1+\bar b z/T}\right)\,d\mu_{\rm d}(z).
$$
在固定的有界 $b$ 集中，被积函数作为 $z$ 的函数支撑在共同的紧集内。这是因为到候选中心的 $d_T=\sqrt T\,|x-y|/2$ 距离不超过一。分母为零的点按零延拓。由 $\mu_{\rm d}\rightharpoonup n_a d\lambda$，在 $b$ 的任一紧集上有 $C^2$ 收敛
$$
 J_m(b)\to J(b)=\int h(z-b)n_*(z-a)d\lambda(z).
$$
确实，前两阶导数涉及的测试在共同紧集上一致趋于相应的平移测试，极限测试族紧，故可用有限网同时控制。若某列候选中心与北极的 $d_T$ 距离趋于无穷，则由测度紧性其得分趋零。这也覆盖对跖点。

$J$ 在 $b=a$ 有唯一最大值。将 $h$ 按水平集写成圆盘指示函数的积分，每个正半径圆盘在径向严格递减的 $n_*$ 上都以同心为唯一最优。该点的 Hessian 为负定，因为对任一单位向量 $v$，
$$
 v^\mathsf{T}(\nabla^2 J)(a)v
   =-\int(\partial_v h)(z)(\partial_v n_*)(z)d\lambda(z)<0 .
$$
严格性来自 $0<|z|<1$ 内两个径向导数同为负。因此所有最大点均趋于 $a$，且充分大时最大点落在同一个严格凹邻域内，故唯一。以 $\widehat b_m$ 表示该点。由此得到最大点以趋于一的概率唯一，并有 $\widehat b_m\to a$ 于上述表示中。

#### 13.4.2 移动净电荷探针

先在辅助图中再沿最短圆弧转到 $x_I(\widehat b_m)$。对任一 $f$，在辅助图中须测试的函数变为
$$
 f_m(z)=f\left(\frac{z-\widehat b_m}{1+\overline{\widehat b_m}z/T}\right).
$$
在每个上述样本上，$f_m$ 最终支撑在某个固定紧集并按 $C^7$ 收敛到 $f(z-a)$。旋转保持背景测度，所以没有额外常数项。由 (13.4)，在这组随机测试上
$$
 \Xi_m(f_m)\longrightarrow
 \int f(z-a)q_*(z-a)\,d^2z+\mathcal G_a(f(\cdot-a)).
$$
给定 $a$ 时，右端的联合律由平移换元恰为 (13.2)、(13.3)，已不再依赖 $a$。这就解释了为何从同一批位置确定中心没有在极限中另添一个方差。

#### 13.4.3 坐标轴方位的选取

当 (13.6) 用均匀方位时，原图中所用旋转为 $R S_{T,\widehat b_m}$。在固定原配置和辅助中心后，将 $R$ 换为 $R U$，其中 $U$ 是绕北极的转动。由于最大点唯一，转回北极图中的最大点跟着转过 $U^{-1}$，相应最短圆弧旋转变成 $U^{-1} S_{T,\widehat b_m} U$。所以合成旋转变为 $R S_{T,\widehat b_m}U$。这正是给定原配置后在估计中心处取均匀方位。对跖点或最大点不唯一的事件概率趋零。由第 13.3.1 节的总变差比较，可去掉加权，恢复原始测量的定义。

若估计中心以高概率与南极保持固定正距离，在 (13.6) 取从北极到辅助中心的最短圆弧旋转 $R$。估计中心与辅助中心之间的 $d_T$ 距离依概率有界，故实际球面距离依概率趋零。最短圆弧旋转作为目标点的函数，在离开南极的紧集上一致连续。因此 $R S_{T,\widehat b_m}$ 与直接从北极到估计中心的最短圆弧旋转之间只差一个依概率趋于恒等的方位转动。在 $\widehat b_m$ 有界的事件上，相应测试差在固定紧集内的 $C^7$ 范数依概率趋零。由 (13.4) 的局部紧性，净电荷配对差也依概率趋零。先让该有界事件的概率任意接近一，就得到固定方位规则的结论。

对每种测量，以上论证在任意子列上给出的极限都相同。恢复第 13.3 节截断前的态，即得球面上的结论。

### 13.5 无穷平面上的位置测量

在[平面直和模型](#sec-6)中取净电荷 $+2$，以填满自旋向上的最低朗道能级的状态为真空，按 $\sqrt{2A}\ell_B$ 缩放物理坐标。对给定配置，最大化 $\sum_{i\in\downarrow} h(z_i-b)$ 得 $\widehat b$，取 $f(z-\widehat b)$ 为测试函数。第一种测量以 $A\,d\lambda$ 为均匀背景，计入测试函数支撑内的全部实际电子。第二种测量仍是对两组有限位置数据分别求和后作差。以 $g$ 为能量单位，要求
$$
 \langle H_2(\tau)\rangle-\mathcal E_2(\tau)=o(\tau^{1/3}).
$$
[满带真空的位置测量与平面涨落](../../supplementary/Quantum-Hall-ferromagnets/复核/满带真空的位置测量与平面涨落.md)构造了第一种测量的局部有限点过程，并把给定平面态和两种位置统计嵌入越来越大的球面。逐项固定平面态及其近似精度，可以使最大点以高概率留在球面北极附近。由第 13.4.3 节的最短圆弧规则，极限中可以保留平面原来的坐标轴。该证明只用有限位置窗中的统计和逐项选取的球面，不要求无限满带真空含有有限个实际电子。

### 13.6 用光滑窗口恢复总电荷

对同一个测试函数，两种测量的极限方差之差为
$$
 \operatorname{Var}\mathcal G^{\rm eh}(f)-\operatorname{Var}\mathcal G^{\rm el}(f)
 =\frac1{4\pi}\int (2n_*-1)|\nabla f|^2d^2z .
$$
梯度若只在半径 $s$ 内非零，第二种测量的极限方差更大，若只在半径 $s$ 外非零，更大的是第一种。这里假设测试不恒为零。

两种测量都可用逐渐扩大的平滑窗读出总电荷。取光滑 $\chi:\mathbb R\to[0,1]$，在 $t\le0$ 时等于一，在 $t\ge1$ 时等于零，令 $f_R(z)=\chi(\log(|z|/R)/\log R)$，$R>1$，原点补一。此处下标 $R$ 表示半径。它在半径 $R$ 内恒为一，在半径 $R^2$ 外为零。直接计算得
$$
 \int|\nabla f_R|^2d^2z
 =\frac{2\pi}{\log R}\int_0^1|\chi'(t)|^2dt .
$$
在电子空穴测量中，梯度所在区域还有 $n_*(z)\le s^4/R^4$。所以两种极限方差都趋零，而均值由单个积分中的控制收敛趋于二。因此对任意 $\epsilon>0$，
$$
 \lim_{R\to\infty}\limsup_{\text{弱劈裂极限}}
      \mathbb P\{|\Xi(f_R)-2|>\epsilon\}=0 .
$$
此处 $\Xi$ 表示 (13.1) 中的实际测量。先对每个固定平滑窗取弱劈裂极限，再扩大窗口，不要求对任意随磁通或劈裂变化的窗口一致收敛。

<a name="sec-14"></a>

## 14. 结论

两个同号电荷的能量排序取决于塞曼劈裂如何随球面大小变化。固定 $h$ 时，球面变分问题中保留了均匀净电荷的静电能。当 $0\le h\le1$ 时，分置两球更有利，当 $h\ge100$ 时，同处一球更有利。固定充分小的 $\tau>0$ 取平面极限时，两个电荷形成束缚态。在这一次序下，单电荷的自旋长尾给出式 (1.2) 首项中的对数因子，双电荷的二重极点确定第二项。截短长尾所需的交换能在更高精度下才显现。与只计核心自能和优化后的塞曼能积分相比，计入交换能使 $e_1$ 归一化三次方展开中的常数恰好增加 $3$。

在充分小的正劈裂下，$|q|=1,2,3$ 的平面内部基态在相对距离上指数局域。对所有翻转数扇区取直和时，远处的中性自旋波使本质谱下端位于 $\mathcal E_q+\tau$。单个扇区的阈值可以更高。复合物的整体位置仍可自由移动，球面上的平均电荷密度因而可以均匀。对双电荷，两点关联和相对于实测中心的位置分布仍能显出最优轮廓。两种位置测量具有相同的环形均值和不同的高斯涨落。对第 13.6 节的光滑窗口，先取弱劈裂极限再扩大窗口，两种测量的极限方差均趋于零。

极限形状尚不能确定有限劈裂下的精确波函数或配对消失时的临界劈裂。证明复合物分出一个单位的电荷需要付出能量，也不足以判定哪种复合物的单位电荷能量最低。特别是，双电荷和三电荷之间的这一比较仍未解决。当 $k\ge4$ 时，径向映射 $z^{-k}$ 并非最优，但 $\mathfrak e_4$ 是否等于 $2\mathfrak e_2$、四个电荷是否会分裂成两对仍是开放问题。
