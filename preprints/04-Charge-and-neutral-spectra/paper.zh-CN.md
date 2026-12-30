# 填充因子为一的量子霍尔铁磁体的电荷隙与中性激发谱

**摘要**　研究球面最低朗道能级中的库仑相互作用。设磁通量子数为 $m$，塞曼劈裂为零，并记 $g=e^2/(\epsilon\ell_B)$。在填充因子为一处，固定磁通时基态能量对电子数的二阶差为 $g[\sqrt{\pi/8}+\sqrt{2/m}+O(m^{-3/4})]$，其中第二项来自均匀净电荷的静电能。对任意电子数偏差 $1\le d=o(m)$，扣除均匀静电能 $g d^2/\sqrt{2m}$ 和关于电子数的仿射项后，每单位电荷的最低能量均趋于 $g\sqrt{\pi/32}$。下界利用累计轨道占据数的整数约束和库仑核的预解算子正分解，带电自旋纹理给出首项相同的变分上界。在中性扇区，将激发能乘以 $m/g$ 后，我们确定了每个固定有界能窗内的极限谱及其重数。总自旋比最大值少 $r$ 时，极限能量为 $r$ 个非常数球谐模式的能量之和。证明中的紧性估计排除了多个自旋翻转集中在同一点附近所产生的额外低能态。对充分大的 $m$，铁磁基态多重态上方的第一能级具有轨道角动量一，重数恰为 $3m$，激发能的首项为 $g\sqrt{\pi/2}/m$。

<a name="sec-1"></a>

## 1. 引言

填充因子为一时，最低朗道能级中平均每个空间轨道有一个电子。塞曼劈裂为零时，极化方向在空间中缓慢转动只需很小的能量。即使加入或移走一个电子，自旋也可以随之重排，使净电荷分散到整个样品。样品越来越大时，这样的带电态至少要付出多少能量？在电子数不变时，多个自旋一起翻转又能否把激发能降到最低非均匀自旋波之下？

我们考虑球面上的零厚度电子层，库仑势中的距离取三维空间的弦长。磁通量子数为 $m$ 时，最低朗道能级有 $M=m+1$ 个空间轨道。在同一球面上比较 $M-1$、$M$ 和 $M+1$ 个电子的基态能量，取二阶差可消去化学势的贡献，同时保留净电荷的静电能。记 $g=e^2/(\epsilon\ell_B)$，则电荷隙趋于 $g\sqrt{\pi/8}$。电子数固定为 $M$ 时，整个铁磁基态多重态之上的第一激发能，其首项仅为 $g\sqrt{\pi/2}/m$。

[带电自旋纹理的连续理论](https://doi.org/10.1103/PhysRevB.47.16419)已预言这一极限能量，径向试探态则给出相应上界。对相同的微观球面模型和固定磁通二阶差，[Physics Commons 的问题 PC-90734](https://github.com/OpenRSI-Foundation/physics-commons/issues/5723)提出了尚缺的下界问题。在该讨论的[一致正下界](https://github.com/OpenRSI-Foundation/physics-commons/issues/6490)基础上，[Qian 的双轨道估计](https://github.com/OpenRSI-Foundation/physics-commons/issues/6609)将结果推进至 $\liminf_m\Delta_m^{\rm c}/g\ge0.471486$。后一工作还算出了径向试探上界，按本文记号，其非常数球谐部分正是式 (3.2) 中的 $m C_m/(2M)$。这里在整个带电空间得到首项相合的下界，并控制扣除常数球谐后的误差。

两项估计都从一个归一化相干轨道的占据数出发。占据数相对于一个电子的偏差只能取 $-1,0,1$。估计密度涨落的角动量分布的二阶矩，就能用库仑能控制这一偏差的平方积分。对 $N$ 个电子，若所用测度的总质量为 $M$，这一积分至少为 $|N-M|$。在中性扇区，同一估计控制局部轨道旋转对多体态的作用。沿大圆逐段施加旋转并取平均，得到正比于总自旋亏损的能量下界，因而激发能乘以 $m/g$ 后，只有有限多个总自旋扇区可能进入给定的低能窗口。

Moon 等人构造的带电自旋纹理给出了达到有效理论预言能标的试探态。要把这一预言确立为对全部多体态取极小的结果，还需给出相应的下界。沿任一量子化轴，按角动量分量从高到低逐个计入空间轨道，累计占据数相对于单占据的偏差始终是整数，每一步至多改变一。因此，相邻两个累计偏差的乘积非负。把库仑核写成预解算子的正组合，就能将这些不等式转化为能量下界，其系数由单粒子交换积分确定。直接计算两个占据空间互补的试探行列式，既得到首项相同的上界，也建立了试探能量与轨道角动量一的自旋波能量之间的关系。

电子数偏差为 $d=|N-M|$ 时，均匀净电荷的静电能正比于 $d^2$。即使缺陷密度趋于零，这一项仍可能超过正比于 $d$ 的缺陷能。为分辨这两项，我们先分离常数球谐分量，再估计其余分量的预解算子，并用经过正交化的轨道簇构造试探行列式。所得上下界表明，无论 $d$ 固定，还是随 $m$ 增长而满足 $d/m\to0$，扣除静电能后的单位电荷代价都趋于同一数值。取 $d=1$ 还可确定电荷隙的第一项有限尺寸修正。

在中性扇区，已知的单自旋波色散给出了最低激发能的候选值。为了数清 $g/m$ 能标上的全部能级，我们先将色散写成正权重平均，再用有限个单波模式的乘积构造近似本征态。要证明这些态已经完备，困难在于多个相干轨道可能接近重合。短距离估计排除了态在这类构型上集中，球冠平均则给出远离重合区域时所需的紧性。最后按总自旋分解，去掉整体自旋旋转对应的零模。按上述尺度重标度后，剩余能级按重数收敛到球谐模式能量 $\sqrt{\pi/2}\,l(l+1)/2$ 的和，其中 $l\ge1$。

<a name="sec-2"></a>

## 2. 两种能隙与投影密度估计

电荷隙比较三个不同电子数扇区的基态能量。中性隙则在同一电子数扇区内计算激发能，须扣除由整体自旋旋转生成的全部基态。对投影密度的同一个估计可以同时约束这两类极小值。

### 2.1 哈密顿量与两项谱定理

球上有 $m\ge1$ 个磁通量子，球半径 $R=\sqrt{m/2}\,\ell_B$。最低朗道能级的空间轨道数为 $M=m+1$。每个电子有两个自旋态，塞曼劈裂为零。令 $g=e^2/(\epsilon\ell_B)$，把介电常数和库仑定律中的常系数按此定义吸收。用单位向量 $x,y\in S^2$ 表示物理位置 $Rx,Ry$。在严格二维电子层中取**三维弦长**库仑势
$$
 V(x,y)=\frac{g\ell_B}{R|x-y|}
       =\frac{g}{\sqrt{2m}}\frac1{\sqrt{1-t}},\qquad
 t=\frac{1+x\cdot y}{2}.
$$
在 $N$ 粒子反对称空间把 $\sum_{i<j} V(x_i,x_j)$ 正交压缩到最低朗道能级，记作 $H_m(N)$，最低特征值记作 $E_m(N)$。改变 $N$ 时保持球面不变，不引入随粒子数变化的中和背景。关于 $N$ 的仿射项在二阶差 $\Delta_m^{\rm c}=E_m(M+1)+E_m(M-1)-2E_m(M)$ 和每个中性激发能中都会消去。

**定理 2.1（电荷隙）。** 对所有 $m\ge1$，
$$
 \boxed{\ E_m(M+1)+E_m(M-1)-2E_m(M)
 \ \ge\ g\,\frac{M\sqrt{2/m}}{\sqrt{8m+1}}
 \ >\ \frac{g}{2}.\ } \tag{2.1}
$$
这一估计对自旋和轨道角动量均一致成立。结合[累计轨道占据数给出的下界](#sec-3)与[带电试探态](#sec-4)给出的上界，可以确定极限值
$$
 \boxed{\displaystyle\lim_{m\to\infty}\frac{E_m(M+1)+E_m(M-1)-2E_m(M)}g=\sqrt{\pi/8}.}
$$
保留均匀净电荷时，无量纲电荷隙的第一项[有限尺寸修正](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md)为 $\sqrt{2/m}+O(m^{-3/4})$。先给出式 (2.1) 的简短证明，因为这一证明在净电荷为零时仍能控制密度涨落。

**定理 2.2（中性隙）。** 在 $N=M$ 时，基态恰是总自旋 $S=M/2$ 的一个多重态。记其上方的第一正激发能为 $\Delta_m^{\rm n}$。对充分大的 $m$，
$$
 \boxed{\ \frac{\Delta_m^{\rm n}}{g}
 =\frac{M\,\mathrm B(m+1,\tfrac12)}
             {\sqrt{2m}\,(m+2)}
 =\frac{\sqrt{\pi/2}}{m}+O(m^{-2}).\ } \tag{2.2}
$$
$\mathrm B$ 是欧拉贝塔函数。这个能级的轨道总角动量为 $1$，总自旋为 $M/2-1$，在全部自旋分量合计的重数恰为 $3(M-1)$。[中性低能谱](#sec-7)还给出在 $m(E-E_m(M))/g$ 有界时，全部激发能的渐近值与计数。

[Nakajima 与 Aoki](https://arxiv.org/pdf/cond-mat/9408004#page=4) 已通过角动量重耦合求出球面单自旋波的色散。[Wójs 与 Quinn](https://arxiv.org/pdf/cond-mat/0109548#page=3) 研究了小球面体系中的多自旋波。要由单波色散推出式 (2.2) 及其重数，还须证明其他总自旋扇区没有能量更低或相同的激发。下面先用统一下界排除总自旋亏损足够大的扇区。

### 2.2 精确的投影密度表示

以下矩阵都在有限维空间内。球面概率测度记为 $d\sigma=d\Omega/(4\pi)$，取 $d\mu=M\,d\sigma$。空间轨道为 $\mathcal K_m=\operatorname{Sym}^m\mathbb C^2$，角动量 $j=m/2$。对 $x\in S^2$，取单位旋量 $z_x$ 使 $z_x z_x^\dagger=(I+x\cdot\boldsymbol\sigma)/2$，用 $u_x=z_x^{\otimes m}$ 和 $P_x=|u_x\rangle\langle u_x|$。旋量相位在投影中消去。则
$$
 \int P_x\,d\mu(x)=I,\qquad
 \operatorname{tr}(P_xP_y)=|\langle u_x,u_y\rangle|^2=t^m.
 \tag{2.3}
$$
第一式由旋转不变性、不可约性和迹给出，第二式由两个旋量的内积给出。球面最低朗道能级的齐次多项式表示使乘法算符 $a(x)$ 的压缩等于 $\int a(x)P_x\,d\mu(x)$，这里对 $d\mu$ 取轨道函数 $\phi_l(x)=\langle u_x|l\rangle=\sqrt{\binom m l}\,\bar z_0^{m-l}\bar z_1^l$，从而压缩矩阵元为 $\int \bar\phi_i a\phi_j\,d\mu$。另一种磁场方向对应整体复共轭，不改变谱。

令 $\rho_x=\mathrm d\Gamma(P_x\otimes I_{\rm spin})$，即该单位轨道上两种自旋的占据数之和，$D_x=\rho_x-1$。注意
$$
 \int D_x\,d\mu(x)=(N-M)I,\qquad
 \operatorname{spec}D_x\ \subseteq\{-1,0,1\}. \tag{2.4}
$$
为方便比较，把能量除以 $g$。置
$$
 v=V/g,\quad
 a_0=\int v(x,y)d\mu(y)=M\sqrt{2/m},\qquad
 c_0=\int v(x,y)t^m d\mu(y)
     =\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
此处 $t$ 在 $d\sigma(y)$ 下均匀分布于 $[0,1]$。则有精确恒等式
$$
 \frac{H_m(N)}g=\mathcal K(N)+a_0(N-M/2)I-\frac{c_0}2 N I,\qquad
 \mathcal K(N)=\frac12\int\!\!\int
                 v(x,y)D_xD_y\,d\mu(x)d\mu(y).
 \tag{2.5}
$$
为证此式，将 $\rho_x\rho_y$ 分成不同粒子的和与同一粒子的和。前者积分后除以 2 正是两体作用。后者含 $\int\!\!\int v P_xP_y$，它与所有旋转对易，按迹计算恰为 $c_0 I$。再把 $\rho_x=D_x+1$ 代回去即得。由核的对称性，(2.5) 既不需要假设不同点的投影密度对易，也不需要另取正规序。

### 2.3 一个局部矩估计给出电荷隙

设 $\psi$ 为任意单位向量，令 $F(x)=D_x\psi$，按球谐次数 $\ell$ 分解，记
$$
 S_\ell=\|\Pi_\ell F\|_{L^2(d\mu)}^2,\qquad
 S=\sum_{\ell=0}^m S_\ell=\int\|D_x\psi\|^2 d\mu(x).
$$
因为 $P_x$ 是 $x$ 的至多 $m$ 次多项式，高于 $m$ 的分量均为零。对库仑核应用球谐加法定理，
$$
 2\langle\psi,\mathcal K(N)\psi\rangle
 =M\sqrt{2/m}\sum_{\ell=0}^m\frac{S_\ell}{2\ell+1} . \tag{2.6}
$$
可先在 $\sum_{\ell\ge0}r^\ell P_\ell^{\rm Leg}(x\cdot y)=(1-2r x\cdot y+r^2)^{-1/2}$ 上取 $r<1$，再令 $r\uparrow1$。当 $r\ge1/2$ 时，右侧由常数乘 $|x-y|^{-1}$ 控制，可以取极限。特别地 $\mathcal K(N)\ge0$。

(2.6) 中高角动量的权重小。若直接用 $\ell\le m$，所得下界会随 $m$ 趋于零。关键在于，密度涨落不能集中到那么高的角动量。

**引理。** 对每个电子数和任意态，都有
$$
 \sum_\ell\ell(\ell+1)S_\ell\le2m S . \tag{2.7}
$$

**证明。** 令 $P_{x,1}$ 为沿 $x$ 方向角动量 $j-1$ 的单轨道投影，$P_x$ 对应 $j$。取单位球的 Laplace 算子 $\Delta$，其在球谐上的本征值为 $-\ell(\ell+1)$。精确地，
$$
 \Delta P_x=m(P_{x,1}-P_x).
$$
只须在北极核对。沿两条正交大圆的二阶导数之和为
$-[J_1,[J_1,P_x]]-[J_2,[J_2,P_x]]$。
由 $J_-|j,j\rangle=\sqrt m\,|j,j-1\rangle$ 即得。令 $D_{x,1}=\mathrm d\Gamma(P_{x,1}\otimes I_{\rm spin})-1$。因为两轨道正交，$D_{x,1}$ 与 $D_x$ 对易，二者的取值都在 $\{-1,0,1\}$ 中，所以
$$
 -D_x^2\le D_xD_{x,1}\le D_x^2 .
$$
将 $-\Delta F(x)=m(D_x-D_{x,1})\psi$ 与 $F(x)$ 取内积再积分，便得到 (2.7)。证毕。

函数 $(1+4s)^{-1/2}$ 在 $s\ge0$ 上凸且递减。若 $S>0$，以 $S_\ell/S$ 为概率，应用 Jensen 不等式并使用 (2.7)，得到
$$
 \boxed{\quad
 2\langle\psi,\mathcal K(N)\psi\rangle
 \ge \frac{M\sqrt{2/m}}{\sqrt{8m+1}}\,S
 \ge \frac12 S .\quad} \tag{2.8}
$$
$S=0$ 时显然也成立。这是在所有粒子数和所有自旋上的二次型比较。

由 $D_x^2\ge\pm D_x$ 和 (2.4)，$S\ge |N-M|$。取 $N=M$ 且一个自旋分量的全部轨道填满，则每个 $D_x$ 都湮灭该态，故 $\min\mathcal K(M)=0$。因此 (2.5)、(2.8) 还给出更一般的不等式
$$
 \frac{E_m(M+d)-E_m(M)}g
 \ \ge\ (a_0-c_0/2)d+\frac{M\sqrt{2/m}}{2\sqrt{8m+1}}|d|,
 \qquad -M\le d\le M. \tag{2.9}
$$
取 $d=\pm1$，线性项抵消，定理 2.1 的下界成立。这个推导没有把电荷缺陷当成一个被移走的定域电子。即使电荷分摊在整个球面，(2.4) 中的整数占据数约束仍有效。

### 2.4 中性空间中的整体比较

在 $N=M$ 时，$S\ge |N-M|$ 只剩下非负性。为了把密度涨落 $S$ 与总自旋联系起来，我们比较局部密度和任意轨道旋转对多体态的作用。以一个自旋分量的满带为参考，把该分量作粒子空穴变换。若另一分量有 $k$ 个电子，则参考分量有 $k$ 个空穴。对应空间是
$\bigwedge^k\mathcal K_m\otimes\overline{\bigwedge^k\mathcal K_m}$，
亦可视为 $\bigwedge^k\mathcal K_m$ 上的矩阵空间。对单粒子矩阵 $A$，定义
$$
 T(A)=\mathrm d\Gamma_a(A)-\mathrm d\Gamma_b(A^{\mathsf T}).
$$
$a,b$ 分别表示电子和空穴。空穴的转置使 $D_x=T(P_x)$。在矩阵空间，这个作用就是与 $\mathrm d\Gamma(A)$ 取对易子。并有
$$
 [T(A),T(B)]=T([A,B]),\qquad \|T(A)\|\le2\|A\|_1 ,
$$
其中 $\|\cdot\|_1$ 是迹范数，后式由奇异值展开和费米算符范数界得到。

写 $b(x)=\|T(P_x)\psi\|$，$E_{xy}=|u_x\rangle\langle u_y|$。下面证明
$$
 \int\!\!\int\|T(E_{xy})\psi\|^2\,d\mu(x)d\mu(y)
       \le C M m\, S . \tag{2.10}
$$
这一步对所有 $k$ 同时成立。相干态的相位可任取，改变相位不改变左边的范数。

#### 2.4.1 短距离的旋转

令 $\rho(x,y)$ 为单位球面夹角。若 $\rho(y,z)\le A/\sqrt m$，其中 $A$ 固定且 $m$ 足够大，则 $|\langle u_y,u_z\rangle|=\cos^m(\rho(y,z)/2)\ge c_A>0$。可取相位使此内积为正实数 $a$。由
$$
 [P_y,P_z]=a(E_{yz}-E_{zy}),\qquad
 [P_y,[P_y,P_z]]=a(E_{yz}+E_{zy})-2a^2P_y,
$$
再用对易子性质和 $\|T(P_y)\|,\|T(P_z)\|\le2$，得到
$$
 \|T(E_{yz})\psi\|+\|T(E_{zy})\psi\|\le C_A(b(y)+b(z)).
$$
置 $w=(u_y+u_z)/\sqrt{2+2a}$。反射 $S_w=I-2|w\rangle\langle w|$ 把 $u_y$ 送到 $-u_z$。其多体实现 $U=\exp(i\pi T(|w\rangle\langle w|))$ 满足
$$
 \|(U-I)\psi\|+\|(U^\dagger-I)\psi\|
     \le C_A(b(y)+b(z)).
$$
又 $UT(E_{xy})U^\dagger=T(S_wE_{xy}S_w)$，括号中的矩阵等于 $-E_{xz}$ 加上 $E_{yz},P_z$ 的系数有界的线性组合。于是
$$
 \|T(E_{xz})\psi\|\le\|T(E_{xy})\psi\|+C_A(b(y)+b(z)). \tag{2.11}
$$
先前累积的误差以系数 1 传下去。尽管单粒子相干态的相位未必能在整个球面平滑选取，(2.11) 只用两点间的相位，估计的是与相位无关的范数。

#### 2.4.2 沿大圆平均

固定夹角 $\rho$，在一个参考大圆上均分短弧为 $n=\max(1,\lceil\sqrt m\,\rho\rceil)$ 段，再用一个 Haar 均匀的三维旋转同时旋转整条路径。每个分点的边缘分布都是 $d\sigma$。步长不超过 $1/\sqrt m$，此时上述重叠下界可对全部 $m\ge1$ 取统一常数。由 (2.11) 迭代、平方后用 Cauchy–Schwarz，得
$$
 \mathbb E_{\rho}\|T(E_{xy})\psi\|^2
  \le C(1+m\rho^2)\frac{S}{M}. \tag{2.12}
$$
其中 $\mathbb E_\rho$ 表示以上均匀旋转。对 $\rho$ 取密度 $\sin\rho/2$ 即得两个独立均匀点。乘回 $M^2$，得到 (2.10)。另外，对任一 $a>0$，(2.12) 还给出
$$
 \int\!\!\int e^{-am\rho(x,y)^2}\|T(E_{xy})\psi\|^2\,d\mu(x)d\mu(y)
 \le C_a S . \tag{2.13}
$$
这是因为 $\int_0^\pi (1+m\rho^2)e^{-am\rho^2}\sin\rho\,d\rho\le C_a/m$。有局部权重时不再损失 $M m$ 因子。

### 2.5 对所有自旋的统一下界

由 (2.3)，(2.10) 左端等于
$\langle\psi,\mathcal C\psi\rangle$，其中在任意正交轨道基下
$$
 \mathcal C=\sum_{i,j=1}^M
        (a_i^\dagger a_j-b_j^\dagger b_i)^\dagger
        (a_i^\dagger a_j-b_j^\dagger b_i).
$$
这里 $b_i$ 是空穴算符，与前文的函数 $b(x)$ 分开。粒子空穴变换使原来的自旋翻转算符成为 $J^+_{\rm s}=\sum_i a_i^\dagger b_i^\dagger$ 或其伴随。展开平方并用反对易关系，在 $k$ 个电子、$k$ 个空穴的空间，
$$
 \mathcal C=2k(M+1-k)-2J^+_{\rm s}J^-_{\rm s}.
$$
取自旋分量 $J_{\rm s}^z=k-M/2$。此处 $k$ 计数向上自旋。整体自旋旋转可交换两个方向，因此第 7 节以 $k$ 计数向下自旋时仍可使用此界。若总自旋为 $S_{\rm tot}=M/2-r$，代入自旋升降公式，得
$$
 \mathcal C=2r(M+1-r),\qquad 0\le r\le \min(k,M-k).
$$
结合 (2.8)、(2.10)，得到严格的全空间界
$$
 \left.\mathcal K(M)\right|_{S_{\rm tot}=M/2-r}\ge c\,r/m . \tag{2.14}
$$

最大自旋的最低权空间只有填满一个自旋分量的一个斯莱特行列式。由原模型的自旋旋转对称性，它生成的 $M+1$ 维多重态全为基态。(2.14) 排除了其他零模。若 $m\mathcal K(M)$ 在某个固定有界窗口内，则只有有限多个 $r$ 需要进一步研究。

余下只需比较这有限多个扇区。[单自旋波公式](#sec-6)在 $r=1$、轨道角动量为一时给出式 (2.2) 的能量。[中性低能谱的完整计数](#sec-7)将说明，对每个固定的 $r\ge2$，$m\mathcal K(M)$ 的最低值趋于 $r\sqrt{\pi/2}$。结合式 (2.14)，就能在充分大的 $m$ 下把第一正能级与其余能级分开。其轨道重数为 3，自旋重数为 $M-1$。

[有限球面核验](../../supplementary/Quantum-Hall-ferromagnets/checks/README.md)从三维弦长势重新构造哈密顿量。它检验归一化和小尺寸排序，不给出定理 2.2 中的统一尺寸阈值。

先回到带电扇区。局部矩估计控制了密度涨落的大小，却不足以确定涨落在不同角动量上的分布。沿每个方向依次计入更多轨道，便可进一步约束这一分布。

<a name="sec-3"></a>

## 3. 累计轨道占据数与电荷隙下界

在[投影密度表示](#sec-2)中扣除关于 $N$ 的仿射项后，余下的无量纲算符为 $\mathcal K(N)$。下面用交换积分给出它的下界。为与递推系数区分，将该积分记为
$$
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$

**带电扇区的下界。** 对任意 $m\ge1$ 与任意 $0\le N\le2M$，有算子不等式
$$
 \boxed{\qquad \mathcal K(N)\ \ge\ \frac{C_m}{4}|N-M|\,I .\qquad} \tag{3.1}
$$
把 $M-1$ 与 $M+1$ 两个扇区的下界相加，即得下式的左侧不等式。右侧不等式由紧接着构造的[带电试探态](#sec-4)给出。
$$
 \frac{C_m}2\le\frac{\Delta_m^{\rm c}}g
     \le\frac m{2M} C_m+\sqrt{\frac2m},
 \qquad
 \boxed{\ \lim_{m\to\infty}\frac{\Delta_m^{\rm c}}g
                  =\sqrt{\frac{\pi}{8}}\ }. \tag{3.2}
$$
上式使用同一个磁通和同一个半径。若减掉均匀净电荷的静电项，二阶差的变化为 $g\sqrt{2/m}$，不影响极限。

这个下界适用于所有多体态，对自旋和接触相互作用的能量均无要求。证明中沿固定方向依次累加相互对易的轨道占据数。把库仑核写成预解算子的正组合后，相邻两个累计偏差的乘积在分解中带有确定的符号。

### 3.1 沿量子化轴的累计电荷

单粒子空间是角动量 $j=m/2$ 的不可约表示。对单位向量 $x\in S^2$，令 $P_i(x)$ 为 $x\cdot\mathbf J$ 在本征值 $j-i$ 的秩一投影，$0\le i\le m$。于是 $P_0(x)=P_x$ 是相干态投影。沿同一方向的这些投影互相正交。令
$$
 Q_i(x)=\sum_{a=0}^i P_a(x),\qquad
 Z_i(x)=\mathrm d\Gamma(Q_i(x)\otimes I_{\rm spin})-(i+1)I .
$$
约定 $Q_{-1}=0,\ Z_{-1}=0$。有 $Q_m=I,\ Z_m=(N-M)I$，$Z_0=D_x$。

设 $\psi$ 是任意 $N$ 电子单位态，令 $F_i(x)=Z_i(x)\psi$。向量值函数取 $d\mu=M d\Omega/(4\pi)$ 下的内积，记 $d=N-M$。对每个 $i$ 有
$$
 \|F_i\|^2\ge(i+1)|d|,\qquad
 \langle F_i,F_{i+1}\rangle\ge0 \quad (i<m). \tag{3.3}
$$
第一条来自 $Z_i$ 的本征值是整数，故 $Z_i^2\ge\pm Z_i$。又由旋转对称性 $\int Q_i\,d\mu=(i+1)I$，所以 $\int Z_i\,d\mu=(i+1)dI$。第二条来自同一 $x$ 下的 $Z_i,Z_{i+1}$ 对易，联合本征值是两个相差至多 1 的整数。这样的两个数不可能一正一负。这里必须把新增轨道的两种自旋都算进去，再减 1。

令 $X=-\Delta_{S^2}/m$，并记
$$
 c_i=\frac{(i+1)(m-i)}{m},\qquad 0\le i<m .
$$
这里的 $c_i$ 为递推系数，特别是 $c_0=1$，交换积分仍记作 $C_m$。球面微分给出精确的三项递推
$$
 X Q_i=c_i(2Q_i-Q_{i-1}-Q_{i+1}),\qquad
 X F_i=c_i(2F_i-F_{i-1}-F_{i+1}). \tag{3.4}
$$
只须在北极计算。对 $P_a$ 应用 $\sum_{\alpha=1}^3[J_\alpha,[J_\alpha,\cdot]]$，由角动量升降系数，除以 $m$ 后恰为
$c_{a-1}(P_a-P_{a-1})+c_a(P_a-P_{a+1})$，缺项视为零。沿 $a$ 求和即得第一式。第二式中的常数项二阶差为零。

### 3.2 预解算子的非负分解

固定 $s>0$。令 $v_{-1}=1,\ v_m=0$，由边值问题
$$
 v_{i-1}+v_{i+1}=(2+s/c_i)v_i,\qquad 0\le i<m \tag{3.5}
$$
确定其余实数。系数矩阵严格正定，解唯一。离散极小值原理给出内点 $v_i>0$。又由 (3.5) 它严格凸，并在右端达到零，因而递减。与连接 $i$ 和 $m$ 的弦比较，
$$
 0\le\frac{v_{i+1}}{v_i}\le\frac{m-i-1}{m-i}.
$$
于是取 $a_i=v_i^2/c_i$（$0\le i<m$），另设 $a_m=0$，有 $a_i\ge a_{i+1}$。事实上 $i\le m-2$ 时两者之比满足
$$
 \frac{a_{i+1}}{a_i}\le\frac{i+1}{i+2}\frac{m-i-1}{m-i}<1 .
$$

置 $W_i=v_iF_{i+1}-v_{i+1}F_i$，包括 $W_{-1}=F_0$ 与 $W_{m-1}=v_{m-1}F_m$。联立 (3.4)、(3.5)，
$$
 W_{i-1}-W_i=(X+s)\frac{v_i}{c_i}F_i .
$$
记 $\|W\|_s^2=\langle W,(X+s)^{-1}W\rangle$。把上式与 $(X+s)^{-1}(W_{i-1}+W_i)$ 取实内积，接着对 $i$ 求和。左边为平方差的望远镜和，右边将相邻交叉项合并，得到
$$
\begin{aligned}
 \langle F_0,(X+s)^{-1}F_0\rangle
 ={}&\|W_{m-1}\|_s^2
   +\sum_{i=0}^{m-1}\frac{v_i(v_{i-1}-v_{i+1})}{c_i}\|F_i\|^2\\
 &+\sum_{i=0}^{m-1}(a_i-a_{i+1})\operatorname{Re}\langle F_i,F_{i+1}\rangle .
\end{aligned}\tag{3.6}
$$
所有项非负。用 (3.3) 和 $(i+1)/c_i=m/(m-i)\ge1$，
$$
 \boxed{\quad \langle F_0,(X+s)^{-1}F_0\rangle
 \ \ge\ |d|\sum_{i=0}^{m-1} v_i(v_{i-1}-v_{i+1})
 \ =\ |d|\,v_0(s).\quad} \tag{3.7}
$$
最后一个等号只用到两个端值。

### 3.3 化为单粒子积分

本节对**单粒子矩阵值函数**改用概率测度 $d\sigma=d\mu/M$ 和 Hilbert–Schmidt 内积，记为 $(\ ,\ )_{\rm sp}$。多体侧仍用 $d\mu$。由嵌套投影的迹，
$$
 (Q_i,Q_j)_{\rm sp}=1+\min(i,j),\qquad
 (Q_i,XQ_j)_{\rm sp}=c_j\delta_{ij}\qquad (0\le i,j<m).
$$
第二式由第一式与 (3.4) 直接相减。于是
$e_i=X^{1/2}Q_i/\sqrt{c_i}$，$0\le i<m$，是一组正交归一向量。因为 $Q_m=I$ 是常函数，$X^{1/2}Q_m=0$。由 (3.4)，这 $m$ 个向量张成的空间对 $X$ 不变，$X$ 在该基下为 Jacobi 矩阵
$$
 J_{ii}=2c_i,\qquad J_{i,i+1}=J_{i+1,i}=-\sqrt{c_i c_{i+1}} .
$$
令 $h_i=v_i/\sqrt{c_i}$。把 (3.5) 乘上 $\sqrt{c_i}$，用 $c_0=1$，得到 $(J+sI)h=(1,0,\ldots,0)^{\mathsf T}$。故
$$
 v_0(s)=(P_0,X(X+s)^{-1}P_0)_{\rm sp}. \tag{3.8}
$$
没有取任何大尺寸极限。

因此对任意形如
$$
 f(q)=a+\int_0^\infty\frac{d\lambda(s)}{q+s},
 \qquad a\ge0,\quad d\lambda\ge0,\quad f(0)<\infty
$$
的函数，(3.3)、(3.7)、(3.8) 及 $(P_0,XP_0)_{\rm sp}=1$ 给出
$$
 \boxed{\quad \langle F_0,f(X)F_0\rangle
     \ \ge\ |d|\,(P_0,X f(X)P_0)_{\rm sp}.\quad} \tag{3.9}
$$
这里用的是正测度积分，所有谱展开至多只有 $m+1$ 个不同的角动量。

### 3.4 库仑核的下界系数

[密度二次型的球谐展开](#sec-2)给出的乘子为
$$
 f_m(X)=\frac{M}{\sqrt2\,m}
     \left(X+\frac1{4m}\right)^{-1/2}.
$$
它在第 $\ell$ 次球谐上等于 $M\sqrt{2/m}/(2\ell+1)$。因此，式 (3.9) 的左边是 $2\langle\psi,\mathcal K(N)\psi\rangle$。由
$z^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(z+t)^{-1}dt$，
该乘子满足 (3.9) 的条件。

为计算右边，注意 $XP_0=P_0-P_1$。作为积分算子，$f_m(X)$ 用测度 $d\mu(y)$ 的核恰为 $v(x,y)=V(x,y)/g$。固定 $x$，令 $t=(1+x\cdot y)/2$。在以 $x$ 为北极的基中展开 $u_y$，得到
$$
 \operatorname{tr}P_0(x)P_0(y)=t^m,\qquad
 \operatorname{tr}P_1(x)P_0(y)=m(1-t)t^{m-1}.
$$
故
$$
 \begin{aligned}
 (P_0,X f_m(X)P_0)_{\rm sp}
 &=\frac M{\sqrt{2m}}
  \int_0^1\frac{t^m-m(1-t)t^{m-1}}{\sqrt{1-t}}\,dt\\
 &=\frac M{\sqrt{2m}}\left[
    \mathrm B(m+1,\tfrac12)-m\mathrm B(m,\tfrac32)\right]
 =\frac{C_m}2.
 \end{aligned}
$$
代入式 (3.9) 即证式 (3.1)。在 $N=M$ 时，完全极化态使 $\mathcal K(M)$ 的期望值为零。将 $M\pm1$ 两个扇区的下界相加，再减去 $N=M$ 时的两倍基态能量，仿射项相消，便得到式 (3.2) 的左侧不等式。证毕。

### 3.5 从下界到电荷隙极限

由伽马函数的对数凸性，$C_m/2\ge\sqrt{\pi/8}\sqrt{(m+1)/m}$，所以每个有限磁通下的下界都严格大于 $\sqrt{\pi/8}$。又因 $C_m\to\sqrt{\pi/2}$，只要构造一对激发能之和趋近这个下界的态，就能证明保留净电荷项时的最佳统一常数为 $\sqrt{\pi/8}$。要进一步确定[静电修正的系数](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md)，还须分离常数球谐分量。下文在处理任意稀释电荷时一并完成这一步。

<a name="sec-4"></a>

## 4. 径向自旋纹理与电荷隙上界

为了达到累计占据数给出的渐近下界，分别填满单电子希尔伯特空间中两个互补的子空间。一个行列式有 $M-1$ 个电子，它的粒子空穴共轭态有 $M+1$ 个电子。按[固定磁通的约定](../../supplementary/Quantum-Hall-ferromagnets/选题.md)，不扣除随粒子数改变的背景能，两态给出变分上界

$$
\begin{aligned}
\Delta_m^{\rm c}
&=E_m(M+1)+E_m(M-1)-2E_m(M)\\
&\le U_m
=g\sqrt{\frac{2}{m}}
+g\sqrt{\frac{\pi}{8}}\,
\frac{\sqrt m\,\Gamma(m+1)}{\Gamma(m+3/2)} .
\end{aligned}
\tag{4.1}
$$

第一项是两个均匀净电荷的静电能之和。第二项趋于 $g\sqrt{\pi/8}$，正是有效理论中两个无限大斯格明子的能量之和。为了看清这两项的来源，下面直接在最低朗道能级中计算两个行列式的能量。

### 4.1 分离均匀净电荷

计算投影核时，本节用 $d\mu=d\Omega/(4\pi)$ 表示前文记为 $d\sigma$ 的概率测度。因此，归一化的轨道函数多出一个因子 $\sqrt M$。按第 2.2 节的约定，本节取 $(u_x,v_x)^{\mathsf T}=\overline{z_x}$。这里的 $u_x$ 是共轭旋量的第一个标量分量，第 2 节的同名符号则表示相干轨道。令

$$
b(x,y)=u_x\bar u_y+v_x\bar v_y,\qquad
t=|b(x,y)|^2=\cos^2(\theta_{xy}/2).
$$

固定 $x$ 后，$t$ 在 $[0,1]$ 上均匀分布。记 $a=g\ell_B/R=g\sqrt{2/m}$，则 $V(t)=a/(2\sqrt{1-t})$。次数 $m$ 的齐次多项式空间 $\mathcal H_m$ 有正交归一基 $\phi_k(x)=\sqrt{M\binom{m}{k}}\,u_x^{m-k}v_x^k$，$0\le k\le m$。故空间投影核为 $K_m(x,y)=M b(x,y)^m$。改变旋量的局部相位只改变核两端的相位，不影响下文的能量。

为计算式 (4.1) 的静电贡献，先从密度表示中分离出常数球谐。取关于 $d\mu$ 正交归一的实球谐函数 $Y_{\ell r}$，$Y_{00}=1$，令 $A_{\ell r}$ 为乘以 $Y_{\ell r}$ 后压回 $\mathcal H_m$ 的矩阵，$D(A)=d\Gamma(A\otimes I_2)$ 为对应的多体密度算符。弦长库仑核在第 $\ell$ 阶的积分算符本征值为 $c_\ell=a/(2\ell+1)$。由 Legendre 生成函数先展开 $a(1-2s\cos\theta+s^2)^{-1/2}$，再令 $s\uparrow1$ 即得此式。对 $s\ge1/2$，核被 $\sqrt{2}\,V$ 控制，而 $\bar\phi_k\phi_{k'}$ 的球谐次数至多为 $m$，故投影后只有有限项。

从密度平方中扣掉同一个电子贡献的项，得到

$$
\begin{aligned}
H_m\big|_N&=\frac{aN^2-\kappa_m N}{2}+W_m,\\
W_m&=\frac12\sum_{\ell=1}^{m} c_\ell\sum_r D(A_{\ell r})^2\ \ge 0,\\
\kappa_m I_M&=\sum_{\ell=0}^{m} c_\ell\sum_r A_{\ell r}^2,\qquad
\kappa_m=M\int_0^1 V(t)t^m\,dt .
\end{aligned}
\tag{4.2}
$$

这里 $\kappa_m=gC_m$，$W_m$ 具有能量量纲。最后一行的矩阵因轨道旋转不变而为标量，取迹后用 $|K_m(x,y)|^2=M^2 t^m$ 即得积分。填满一个自旋分量的铁磁态 $F$ 满足 $D(A)F=(\operatorname{tr}A)F$。所有 $\ell>0$ 的 $A_{\ell r}$ 都无迹，所以 $W_m F=0$，式 (4.2) 的常数项在 $N=M$ 就是 $E_m(M)$。

在固定正交基中，反幺正粒子空穴变换把各湮灭算符换成产生算符。对厄米的 $A$，它把 $D(A)$ 变为 $2\operatorname{tr}A-D(A)$，因此保持 $W_m$ 不变，并对换 $M-1$ 与 $M+1$ 两个扇区。特别地，

$$
\Delta_m^{\rm c}=a+2\min\operatorname{spec}\!\left(W_m\big|_{M-1}\right).
\tag{4.3}
$$

这也说明为什么即使两个带电态都具有均匀密度，二阶差中仍要保留 $a$。式 (4.3) 单独只给出随半径增大而消失的下界。

### 4.2 两个互补的占据子空间

[Moon 等的式 (126)–(128)](https://arxiv.org/pdf/cond-mat/9407031#page=29) 已给出这对球面径向纹理的多体波函数，[同文式 (104)–(106)](https://arxiv.org/pdf/cond-mat/9407031#page=25) 由有效理论讨论了单个大纹理的能量和加减电子时的能量基准。[Fertig 等的附录 A](https://arxiv.org/pdf/cond-mat/9612210#page=20) 写出对应的两个角动量多重态，并在[附录末段](https://arxiv.org/pdf/cond-mat/9612210#page=21) 指出可减去单个净电荷的球面 Hartree 自能以改善收敛。这里每个净电荷贡献 $a/2$。试探态和极限常数均为已有结果。下面保留两份自能，直接计算固定磁通下二阶差的有限尺寸变分值。

令 $j=m/2$，$\mathbf L$ 为 $\mathcal H_m$ 上的轨道角动量，$\boldsymbol\sigma$ 为自旋 Pauli 矩阵。轨道与自旋同时旋转时，单电子空间分成角动量 $j-1/2$ 和 $j+1/2$ 两个不可约分量。相应的正交投影为

$$
P_-=\frac{jI-\mathbf L\cdot\boldsymbol\sigma}{M},\qquad
P_+=I-P_- .
\tag{4.4}
$$

这是因为 $\mathbf L\cdot\boldsymbol\sigma$ 在两个分量上的本征值分别为 $-(j+1)$ 与 $j$。用 $\Psi_\pm$ 表示各自填满相应分量的斯莱特行列式，粒子数分别为 $M\pm1$。它们互为粒子空穴像。两个行列式都在轨道和自旋的同步旋转下不变，无须再投影到某个固定总自旋。

为算出 $P_-$ 的核，取 $\chi(x)=(v_x,-u_x)^{\mathsf T}$。映射

$$
\mathcal H_{m-1}\longrightarrow\mathcal H_m\otimes\mathbb C^2,\qquad
f(x)\longmapsto\chi(x)f(x)
$$

因 $\chi^\dagger\chi=1$ 而等距。用 $L_+=u\partial_v$、$L_-=v\partial_u$、$L_z=(u\partial_u-v\partial_v)/2$，可直接验证 $(\mathbf L+\boldsymbol\sigma/2)\chi=0$，故像空间正是式 (4.4) 中维数为 $m$ 的分量。于是

$$
\begin{aligned}
P_-(x,y)&=m b(x,y)^{m-1}\chi(x)\chi(y)^\dagger,\\
P_+(x,y)&=M b(x,y)^m I_2-P_-(x,y).
\end{aligned}
\tag{4.5}
$$

这里的 $m-1$ 只用于构造轨道。乘上 $\chi$ 后每一项都是次数 $m$ 的最低朗道能级波函数。缺一个电子时，局部自旋沿 $\chi(x)$ 选定的方向排列，而总密度处处等于 $m$，缺失的单位电荷均匀分布在整个球面上。

### 4.3 库仑积分

对占据投影为 $P$ 的行列式，令 $n_P(x)=\operatorname{tr}_{s}P(x,x)$、$X_P(x,y)=\operatorname{tr}_{s}[P(x,y)P(y,x)]$，其中迹只取自旋指标。反对称性给出精确期望值

$$
\mathcal E(P)=\frac12\iint V(t)
\left[n_P(x)n_P(y)-X_P(x,y)\right]d\mu(x)d\mu(y).
$$

由 $\chi(y)^\dagger\chi(x)=b(x,y)$，得 $\operatorname{tr}_s P_-(x,y)=m b(x,y)^m$。将此式用于 $P_+$ 的交叉项，三态所需的数据为

| 占据空间 | $n_P$ | $X_P$ |
| --- | ---: | ---: |
| 铁磁态 $F$ | $M$ | $M^2t^m$ |
| $\Psi_-$ | $m$ | $m^2t^{m-1}$ |
| $\Psi_+$ | $m+2$ | $m^2t^{m-1}+2Mt^m$ |

因为 $F$ 已达到基态能量，变分原理给出

$$
\begin{aligned}
\Delta_m^{\rm c}
&\le \mathcal E(P_+)+\mathcal E(P_-)-2E_m(M)\\
&=\int_0^1 V(t)\,[1+mM t^m-m^2 t^{m-1}]\,dt\\
&=a+\frac{a}{2}\left[mM\,B(m+1,\tfrac12)-m^2B(m,\tfrac12)\right]\\
&=a+\frac{am}{4}\,B(m+1,\tfrac12)
=a+\frac{m}{2M}\,\kappa_m=U_m .
\end{aligned}
\tag{4.6}
$$

最后一步用了 $B(m+1,1/2)=2m B(m,1/2)/(2m+1)$。将贝塔函数用伽马函数表示，即得式 (4.1)。由 Stirling 展开，

$$
\frac{U_m}{g}=\sqrt{\frac{2}{m}}+
\sqrt{\frac{\pi}{8}}
\left(1-\frac{3}{8m}+\frac{25}{128m^2}+O(m^{-3})\right).
\tag{4.7}
$$

也可直接给出对每个 $m$ 有效的误差。将伽马函数的对数凸性分别用于端点 $(m,m+1)$ 与 $(m+1/2,m+3/2)$，可得

$$
\frac{m}{m+1/2}
\ \le\ \frac{\sqrt m\,\Gamma(m+1)}{\Gamma(m+3/2)}
\ \le\ \sqrt{\frac m{m+1/2}}<1.
$$

所以扣除 $a$ 后，试探能量距极限值最多为 $g\sqrt{\pi/8}/(2m+1)$。结合 $\Delta_m^{\rm c}/g$ 的下界 $C_m/2$，即得电荷隙的极限。刚才的误差界只适用于试探能量，不能据此断定有限 $m$ 时上述行列式恰为带电基态，也不能推出带电基态依范数收敛到某个特定纹理。

### 4.4 试探能量与轨道角动量一的自旋波

式 (4.4) 还给出两个能量之间的有限尺寸恒等式。设 $\varepsilon_{m,1}$ 是铁磁态上轨道角动量为一的单自旋波激发能。对轨道矩阵 $T$，单自旋翻转态

$$
|T\rangle=\sum_{p,q}T_{pq}c^\dagger_{p\downarrow}c_{q\uparrow}F
$$

的范数平方为 $\|T\|_{\rm HS}^2=\operatorname{tr}(T^\dagger T)$。若 $\operatorname{tr}A=0$，则 $D(A)|T\rangle=|[A,T]\rangle$。矩阵空间在旋转下分解为 $0,1,\ldots,m$ 各一次，三个 $L_i$ 张成唯一的角动量一分量。由式 (4.2)，在这三个态上将能量分子和范数平方分别求和，就有

$$
2M j(j+1)\,\varepsilon_{m,1}
=\sum_{\ell>0,r} c_\ell\sum_{i=1}^3
\|[A_{\ell r},L_i]\|_{\rm HS}^2 .
$$

另一方面，$\langle D(A)\rangle_{\Psi_-}=0$ 对所有无迹 $A$ 成立，因为 $\operatorname{tr}_s P_-=(m/M)I_M$。对厄米的 $A$，行列式中 $D(A)$ 的方差为

$$
\begin{aligned}
\operatorname{tr}\left[P_-(A\otimes I_2)P_+(A\otimes I_2)\right]
&=\tfrac12\|[A\otimes I_2,P_-]\|_{\rm HS}^2\\
&=\frac{1}{M^2}\sum_{i=1}^3\|[A,L_i]\|_{\rm HS}^2 .
\end{aligned}
$$

代回式 (4.2)，利用 $U_m-a=2\langle W_m\rangle_{\Psi_-}$，得到

$$
\boxed{U_m-a=\frac{m(m+2)}{2M}\,\varepsilon_{m,1}},
\qquad
\varepsilon_{m,1}=\frac{\kappa_m}{m+2}.
\tag{4.8}
$$

第一式只用了旋转对称的密度平方分解和试探态的占据投影。第二式还用到库仑积分 (4.6)。由于 $\varepsilon_{m,1}$ 的系数随 $m$ 线性增长，同一交换积分可以同时决定 $g/m$ 量级的自旋波能量和 $g$ 量级的带电试探能量。要确定中性能级的次序，还需比较不同总自旋扇区。

### 4.5 试探能量的数值核验

数值复核时，直接用 $L_z,L_\pm$ 构造式 (4.4) 的投影矩阵，用基函数 $\phi_k$ 在北极和夹角 $\theta$ 处求值，再计算三个行列式的直接项和交换项。令 $s=\sin(\theta/2)$，则 $V(t)|dt|=a\,ds$，剩下的被积式为次数至多 $2m$ 的多项式，用 $m+1$ 点 Gauss–Legendre 求积即可。在 $m=1,2,3,5,10,20,50$ 上，双精度计算所得二阶差与式 (4.1) 的最大偏差小于 $7\times 10^{-14}g$。例如 $U_2/g=23/15$，$U_{20}/g\simeq0.931433161179$。这项核验只计算指定行列式的能量。

<a name="sec-5"></a>

## 5. 稀释极限下的单位电荷能量

单个净电荷可以均匀分布在整个球面上。电荷数增多时，均匀分量的静电能随电荷数的平方增长，而所求的缺陷代价只随电荷数线性增长。直接估计总能量，误差就可能掩盖整个线性项。

### 5.1 扣除均匀静电能

在[同一投影库仑模型](#sec-2)中，取 $N=M\pm d$。从这里起，$d=|N-M|$ 为正整数。以 $g$ 为能量单位，记
$$
 \gamma_m=\sqrt{2/m},\qquad
 C_m=\frac{M}{\sqrt{2m}}\mathrm B(m+1,\tfrac12).
$$
本节用 $W_m(N)$ 表示前面计算试探能量时的非常数部分 $W_m$ 除以 $g$ 后得到的无量纲算符。定义
$$
 W_m(N)=H_m(N)/g-\tfrac12\big(\gamma_m N^2-C_m N\big)I,\qquad
 w_m(d)=\min\operatorname{spec} W_m(M-d).
 \tag{5.1}
$$
[经仿射平移的哈密顿量](#sec-2)满足 $\mathcal K(N)=W_m(N)+\gamma_m(N-M)^2 I/2$。$W_m(M)$ 的最低值为零。前面计算[试探态能量时的粒子空穴变换](#sec-4)作用于全部轨道和两种自旋，因此 $W_m(M+d)$ 与 $W_m(M-d)$ 等谱。

**稀释电荷的能量界。** 存在绝对常数 $c,C>0$，对 $1\le d\le c m$，
$$
 \frac{C_m}{4}-C(d/m)^{3/4}
       \ \le\ \frac{w_m(d)}{d}
       \ \le\ \frac{C_m}{4}+C(d/m)^{1/3}. \tag{5.2}
$$
从而对任意 $1\le d=o(m)$，包括固定的 $d$，
$$
 \boxed{\displaystyle \lim_{m\to\infty}\frac{w_m(d)}d
        =\sqrt{\frac{\pi}{32}}.} \tag{5.3}
$$
等价地，以原始两体能量表示，
$$
 E_m(M+d)+E_m(M-d)-2E_m(M)
 =g\left[\sqrt{\frac2m}d^2+
              \sqrt{\frac\pi8}\,d+o(d)\right]. \tag{5.4}
$$
在 $d\gg\sqrt m$ 时，二次项占主导。式 (5.4) 中的误差相对于线性项仍趋于零。要分辨出这一项，估计必须对电荷数一致成立。

### 5.2 扣除常数球谐后的下界

沿用[电荷隙证明中的预解算子](#sec-3)。对任一单位 $N$ 电子态令 $F(x)=(\rho_x-1)\psi$，函数范数用总质量为 $M$ 的 $d\mu=M d\sigma$，$d\sigma=d\Omega/(4\pi)$。令 $X=-\Delta_{S^2}/m$，$\epsilon=1/(4m)$。记
$$
 R(s)=\langle F,(X+s)^{-1}F\rangle,\qquad
 v(s)=(P_0,X(X+s)^{-1}P_0)_{\rm sp}.
$$
右端内积对归一化相干态投影使用单粒子 Hilbert–Schmidt 内积并按 $d\sigma$ 积分。[预解算子比较式](#sec-3)给出 $R(s)\ge d\,v(s)$。常数球谐对 $R$ 的贡献为 $d^2/(Ms)$。令
$$
 R^\circ(s)=R(s)-d^2/(Ms).
$$
它是正系数的 $(s+x_l)^{-1}$ 之和，因而凸。库仑核的预解算子积分给出
$$
 2\langle W_m(N)\rangle
 =\frac{M}{\pi\sqrt2\,m}\int_0^\infty
            R^\circ(\epsilon+t)\frac{dt}{\sqrt t}.
$$
同一公式中把 $R^\circ$ 换成 $v$ 得 $C_m/2$。

直接对 $d v-R^\circ\le d^2/(Ms)$ 积分，会把刚分离出来的均匀静电能全部损失掉。为控制 $s$ 较小的区域，利用[相干态投影的谱权重](../../supplementary/Quantum-Hall-ferromagnets/复核/带电下界.md)。设 $p_l$ 为该投影的第 $l$ 次球谐分量在单粒子内积下的范数平方，则
$$
 v(s)=\sum_{l=1}^m p_l\frac{x_l}{x_l+s},\qquad
 x_l=\frac{l(l+1)}m,\quad
 \sum_{l=1}^m\frac{p_l}{(x_l+s)^2}\le\frac1s .
$$
为证最后一条不等式，由球谐加法公式，$p_l=(2l+1)\int_0^1 z^m P_l^{\rm Leg}(2z-1)\,dz\le(2l+1)/M$。置 $b=ms$。将 $(2l+1)/(l(l+1)+b)^2$ 除以 $1/(l^2+b)-1/((l+1)^2+b)$，比值为 $1+b/(l(l+1)+b)^2\le1+1/b$。从 $l=1$ 起对后一差式求和，中间项相消，和不超过 $1/(1+b)$。再乘上 $m^2/M$，即得上界 $m/(Ms)\le1/s$。

在 $0<t<\eta$ 上以 $dt/(2\sqrt{\eta t})$ 为概率，置 $\bar s=\epsilon+\eta/3$。用 Jensen 得 $\mathbb E R^\circ(\epsilon+t)\ge d v(\bar s)-d^2/(M\bar s)$。在 $\bar s$ 展开每个分式，用线性项均值为零，
$$
 \mathbb E v(\epsilon+t)-v(\bar s)
 =\sum_{l=1}^m p_l\mathbb E\frac{x_l(t-\eta/3)^2}
              {(x_l+\epsilon+t)(x_l+\bar s)^2}\le C\eta .
$$
在其余区间直接用 $d^2/[M(\epsilon+t)]$。总积分损失至多 $C(d\eta^{3/2}+d^2/(M\sqrt\eta))$，取 $\eta=\sqrt{d/M}$ 即得 (5.2) 的下界。

对 $d=1$，粒子空穴对称性给出 $\Delta_m^{\rm c}/g=\gamma_m+2w_m(1)$。把刚证明的下界、径向试探态给出的 $2w_m(1)\le m C_m/(2M)$ 和 $C_m=\sqrt{\pi/2}+O(m^{-1})$ 合起来，便有 $\Delta_m^{\rm c}/g=\sqrt{\pi/8}+\sqrt{2/m}+O(m^{-3/4})$。对随 $m$ 增长的 $d$，还需构造能同时容纳多个缺陷的试探态。

### 5.3 斯莱特行列式的交换能上界

设 $\Pi$ 是单粒子空间 $\mathcal K_m\otimes\mathbb C^2$ 上秩为 $M-d$ 的正交投影，取填满它的斯莱特行列式。令 $P_x=|u_x\rangle\langle u_x|$，写 $A_x=P_x\otimes I_2$。用概率测度定义其缺电子密度
$$
 \rho(x)=M\bigl(1-\operatorname{Tr}(\Pi A_x)\bigr),\qquad
 \int\rho\,d\sigma=d .
$$
对于一般态它不必非负，下面构造的态会使它非负。定义
$$
 \mathfrak C(\nu,\nu)=\iint \frac{d\nu(x)d\nu(y)}{|x-y|}.
$$
$|x-y|$ 为单位球上的弦长。

与计算径向纹理时一样，对任意行列式，轨道密度的方差都可以用对易子表示。令 $\mathscr H_1$ 为以 $g$ 为单位的[单自旋翻转算子](#sec-6)，作用于轨道矩阵。对带自旋的矩阵逐个作用在四个自旋分块上。则
$$
 \langle W_m(M-d)\rangle_\Pi
 =\frac{\gamma_m}2\mathfrak C((\rho-d)d\sigma,(\rho-d)d\sigma)
    +\frac12\langle\Pi,\mathscr H_1\Pi\rangle_{\rm HS}. \tag{5.5}
$$
事实上，密度乘积产生的连通部分为 $\operatorname{Tr}\Pi A_x(I-\Pi) A_y$。与对称核积分后恰好是 $\operatorname{Tr}\Pi[A_x,[A_y,\Pi]]$ 相应积分的一半。按 $\mathscr H_1=\frac12\iint v(x,y)[P_x,[P_y,\cdot]]\,d\mu(x)d\mu(y)$ 和密度二次型前的因子 $1/2$ 得 (5.5)。非连通部分减去均匀电荷项即为第一项，因为均匀概率测度的弦长倒数势恒为 1。

**单波界。** 由[下文证明的单波正权重公式](#sec-6)，第 $l$ 个不可约分量的能量为 $C_m\sum_a p_{l,a}(1-4^{-a}\binom{2a}a)$。其中 $p_{l,a}$ 是概率分布。相邻中心二项系数比给出 $1-4^{-a}\binom{2a}a\le a/2$。且
$$
 \sum_a a p_{l,a}=\frac{l(l+1)}{m+2}. \tag{5.6}
$$
为直接验证这个等式，将单波核积分中的势换成 $1-t$，$t=(1+x\cdot y)/2$。计算相应的贝塔积分可知，第 $l$ 分量相应的核本征值为 $\sum_a (a+1)p_{l,a}/(m+2)$。另一方面，$M\int x_i P_x\,d\sigma=J_i/(j+1)$，其中 $j=m/2$，由旋转协变性和与 $J_i$ 取迹得出。因此该核为
$\frac12(I_{\rm op}-\sum_i J_i(\cdot) J_i/(j+1)^2)$。
由 $\sum_i[J_i,[J_i,B]]=l(l+1)B$，其本征值为 $1/(m+2)+l(l+1)/(m+2)^2$，即得 (5.6)。

由此对任意矩阵 $Y$，
$$
 0\le\langle Y,\mathscr H_1Y\rangle_{\rm HS}
 \le\frac{C_m}{2(m+2)}\sum_{i=1}^3\|[J_i,Y]\|_2^2,
 \qquad \|\mathscr H_1\|\le C_m .
 \tag{5.7}
$$
下标 2 表示 Hilbert–Schmidt 范数。$J_i$ 只在轨道部分作用。因而在 (5.5) 中，只须为每个少掉的电子构造角动量对易子平方和不超过 $m+o(m)$ 的局部变动，再控制相互间的重叠。

### 5.4 在有限轨道簇内移走一个电子

令 $q=m/d$。以下要求 $q$ 大于一个固定阈值。取
$$
 R=\lfloor c_0 q\rfloor,\qquad A=q^{2/3}.
$$
这里的 $R$ 是轨道截断指标，与球面的物理半径无关。$c_0>0$ 是排列轨道簇时选定的小几何常数。可设 $2\le A\le R/4$ 且 $R+2\le m/4$。以任一方向为北极，在 $J_z$ 的本征值 $j-l$ 上取正交基 $|l\rangle$，约定 $J_-|l\rangle=\sqrt{(m-l)(l+1)}|l+1\rangle$。从全上自旋投影 $\Pi_{\rm F}=I\otimes[\uparrow]$ 出发，用以下 $R$ 个正交态替换 $0\le l\le R$ 的 $R+1$ 个上自旋态，
$$
 \varphi_l=a_l|l,\downarrow\rangle+b_l|l+1,\uparrow\rangle ,
 \qquad
 \frac{a_l}{b_l}=\frac{\sqrt{Am}\,\chi_l}{\sqrt{(m-l)(l+1)}},
 \qquad
 \chi_l=\min\{1,2(1-l/R)\}\quad(0\le l<R).
 \tag{5.8}
$$
$a_l,b_l$ 非负且平方和为 1。记所得全空间投影为 $\Pi_*$，$Y_*=\Pi_*-\Pi_{\rm F}$ 支撑在这 $R+1$ 个轨道及两种自旋上。令 $t_l=a_l^2$，并置 $t_{-1}=1,t_R=0$，$h_l=t_{l-1}-t_l$。那么
$$
 \operatorname{tr}_{\rm spin}Y_*=-\sum_{l=0}^R h_l|l\rangle\langle l|,
 \qquad 0\le h_l\le C/A,\quad \sum_{l=0}^R h_l=1 . \tag{5.9}
$$
此处对自旋取迹会去掉交叉项。$t_l$ 递减，因为 $\chi_l$ 递减而 $(m-l)(l+1)$ 递增。对 $l\le R/2$，$t_l=A/(A+(1-l/m)(l+1))$，逐格之差至多 $C/A$。对后半段，分母至少为 $cR$，$\chi_l$ 逐格变动至多 $2/R$，故逐格之差至多 $CA/R^2$。连接处也满足两者之和的界。

#### 角动量代价

令 $E_\pm=\|(I-\Pi_*)J_\pm\Pi_*\|_2^2$，$E_z=\|(I-\Pi_*)J_z\Pi_*\|_2^2$。对 $E_--E_+$ 展开，两个只在占据空间内的迹抵消，由 (5.9) 得
$$
 E_- - E_+=2\operatorname{Tr}(\Pi_*J_z)
          =-m+2\sum_l l h_l=-m+2\sum_{l=0}^{R-1} t_l.
$$
同时 $E_z=\sum_l t_l(1-t_l)$。故
$$
 \sum_{i=1}^3\|[J_i,Y_*]\|_2^2
 = E_++E_-+2E_z
 = m+2E_- -2\sum_l t_l^2 . \tag{5.10}
$$
注意 $\Pi_{\rm F}$ 与全部 $J_i$ 对易。对 (5.8) 施加 $J_-$，输出落在下一对基矢的张成空间。取与下一占据态正交的分量，得到
$$
 E_-=Am\sum_{l=0}^{R-1}b_l^2 b_{l+1}^2
                           (\chi_l-\chi_{l+1})^2\le C m A/R .
$$
最后一项用 $a_R=\chi_R=0,\ b_R=1$，对应下一占据态 $|R+1,\uparrow\rangle$。更外侧的全上自旋轨道在 $J_-$ 下不会产生未占据分量。由此
$$
 \sum_i\|[J_i,Y_*]\|_2^2\le m(1+C A/R). \tag{5.11}
$$
这个构造用平滑切断避免在第 $R$ 个轨道上产生一个与 $m$ 同阶的额外代价。这里没有使用连续场近似。

### 5.5 多个轨道簇的同时嵌入

按 [Gigante–Leopardi 定理 2](https://arxiv.org/pdf/1510.05236#page=5)，单位球可以分成 $d$ 个概率面积均为 $1/d$ 的区域 $B_i$，每个区域包含半径 $c/\sqrt d$ 的球冠且直径至多 $C/\sqrt d$。该定理的假设由单位球连通及半径 $r$ 的小球冠面积与 $r^2$ 同阶满足。有限个小 $d$ 可用等面积经度扇区并调整常数。取内球冠中心 $\xi_i$，则 $\rho(\xi_i,\xi_j)\ge c/\sqrt d$。由面积比较，对每个 $i$，距它在 $[n/\sqrt d,(n+1)/\sqrt d)$ 内的中心数至多 $C(n+1)$。

#### 5.5.1 轨道簇之间几乎正交

记 $T_i$ 为把标准正交基送到以 $\xi_i$ 为北极的 $|0\rangle,\ldots,|R\rangle$ 的列等距矩阵。以下估计也适用于多取一个轨道 $|R+1\rangle$ 的 $T_i^+$。记 $s(x,i)=\sqrt d\,\rho(x,\xi_i)$，$s(i,j)=\sqrt d\,\rho(\xi_i,\xi_j)$。选择小常数 $\beta$ 满足对所有 $i\ne j$ 有 $8\beta<s(i,j)$，取与 $d$ 无关的统一值。只要 $c_0$ 足够小，
$$
 \|(T_i^+)^\dagger u_x\|^2\le
                  C\exp(-c q\,s(x,i)^2)\qquad(s(x,i)\ge\beta). \tag{5.12}
$$
事实上，左端恰是二项分布 $\operatorname{Bin}(m,\sin^2(\rho(x,\xi_i)/2))$ 取值不超过 $R+1$ 的概率。其均值至少为 $q s(x,i)^2/\pi^2$，可保证 $R+1$ 小于均值的一半。二项下尾界给出 (5.12)。积分时，球冠外 $\mu$ 的径向密度至多为 $C q s\,ds$，故 $s(x,i)\ge b\ge\beta$ 部分的积分也至多为 $C e^{-c q b^2}$。

令 $T=(T_1,\ldots,T_d)$，$G=T^\dagger T$。由 $\int P_x d\mu=I$，在 $i\ne j$ 时将积分分为离 $i$ 至少 $s(i,j)/2$ 的部分及其补集，分别对两个单位向量的相干态波函数用 Cauchy–Schwarz，一边用上面的尾界，另一边用总积分为 1，得到
$$
 \|G_{ij}\|\le C e^{-c q\,s(i,j)^2}.
$$
对分块矩阵取加权行和范数
$\|B\|_*=\max_i\sum_j e^{\lambda q s(i,j)}\|B_{ij}\|$。
由三角不等式它对乘法次可乘。固定充分小的 $\lambda>0$，按中心间距分层求和，得到
$$
 \|G-I\|_*\le C e^{-c q},\qquad
 \|G^{-1/2}-I\|_*\le C e^{-c q}. \tag{5.13}
$$
第二式用收敛幂级数。因相应矩阵厄米，通常的算子范数也满足该界。多取一个轨道时两式仍成立。[几何附录](../../supplementary/Quantum-Hall-ferromagnets/复核/稀释几何.md)对 $R+2$ 列所做的估计删去最后一列后仍适用，两种列数下均对各自的 Gram 矩阵取逆平方根。这些误差由 $q=m/d$ 控制，未乘上可能快速增长的中心总数。

#### 5.5.2 正交化后的投影秩与交换能

令 $\widetilde T=T G^{-1/2}$，其列构成正交组。下文将轨道矩阵与自旋恒等矩阵的张量积仍写作原符号。各中心都在自己的 $R+1$ 维轨道空间取 (5.8) 对应的局部改变量，令 $Y$ 是这些局部矩阵的直和。则
$$
 \Pi=\Pi_{\rm F}+\widetilde T Y\widetilde T^\dagger
$$
是严格的正交投影。各中心只在相互正交的轨道子空间中作替换，故它的秩恰为 $M-d$。用未正交化的 $Y^{(0)}=TYT^\dagger$ 作比较。由 (5.13) 和 $\|Y\|_2^2\le C d(R+1)$，
$$
 \|\Pi-\Pi_{\rm F}-Y^{(0)}\|_2^2\le C d R e^{-cq}.
$$
由 (5.7) 的有界算子范数估计，对这个误差作用 $\mathscr H_1^{1/2}$ 后，所得向量的范数平方也满足同阶上界。这里没有对正交化误差直接求角动量导数。

对 $Y^{(0)}$ 求 $[J_a,\cdot]$ 时，每个中心的输出都支撑在其扩大至 $R+2$ 个轨道的子空间中。因为旋转到该中心后，$J_a$ 是三个局部生成元的线性组合，一次作用只会改变一个轨道指标至多一格。于是
$$
 \sum_a\|[J_a,Y^{(0)}]\|_2^2
 \le (1+C e^{-c q})\sum_{i=1}^d\sum_a\|[J_a,Y_i^{(0)}]\|_2^2
 \le dm(1+C e^{-c q})(1+C A/R). \tag{5.14}
$$
第一步将各中心对易子局部矩阵的直和左右乘以 $T^+$ 及其伴随，再用 $\|T^+\|^2\le1+C e^{-cq}$。第二步用 (5.11) 和三个分量平方和的旋转不变性。

$\mathscr H_1$ 湮灭 $\Pi_{\rm F}$。对 (5.14) 用 (5.7)，再用 $\mathscr H_1^{1/2}$ 下的三角不等式加回正交化误差，
$$
 \frac12\langle\Pi,\mathscr H_1\Pi\rangle_{\rm HS}
 \le \frac{C_m}{4}d+C d q^{-1/3}.
 \tag{5.15}
$$
这里使用 $A/R=O(q^{-1/3})$，任意固定幂次的 $q$ 都可被 $e^{-c q}$ 吸收。

### 5.6 轨道簇之间的长程静电作用

写 $\widetilde T_i$ 为正交化后第 $i$ 组列。由 (5.9)，缺电子密度是 $\rho=\sum_i \rho_i$，其中
$$
 \rho_i(x)=M\sum_{l=0}^R h_l
            |\langle u_x|\widetilde T_i|l\rangle|^2,\qquad
 \int\rho_i\,d\sigma=1,\qquad 0\le\rho_i\le C M/A .
$$
这里内积的第二个向量为 $\widetilde T_i|l\rangle$。若 $s(x,i)\ge2\beta$，(5.12)–(5.13) 给出
$$
 \|\widetilde T_i^\dagger u_x\|\le C e^{-c q s(x,i)} .
 \tag{5.16}
$$
事实上在 $\widetilde T_i=\sum_j T_j(G^{-1/2})_{ji}$ 中，$s(i,j)\ge s(x,i)/2$ 的项由加权列和控制，余下各项用 $s(x,j)\ge s(x,i)/2$ 和 (5.12)。因此在 $s(x,i)\ge 2\beta$ 时，$\rho_i(x)\le C(M/A)e^{-c q s(x,i)}$。

令有符号测度 $\nu_i=(\rho_i-d\mathbf1_{B_i})d\sigma$。每个 $\nu_i$ 总质量为零，总变差至多为 2，密度绝对值至多为 $C M/A$。其一阶绝对矩满足
$$
 \int \rho(x,\xi_i)\,d|\nu_i|(x)\le C/\sqrt d . \tag{5.17}
$$
这里双变量 $\rho(x,\xi_i)$ 仍是角距离。该式由分区直径和 (5.16) 积分即得。更具体地，若 $u$ 大于某个固定常数，限制到 $s(x,i)\ge u$ 的变差至多为 $Ce^{-cqu}$，密度至多为 $C(M/A)e^{-cqu}$，常数可在积分后调整。

对球面上总变差为 $b$、密度上界为 $D$ 的测度，其库仑势的绝对值至多为 $C\sqrt{bD}$。把积分按距观察点 $\sqrt{b/D}$ 分开，近处用密度乘以弦长倒数的积分，远处用总变差即可。这里及下文只用单位球弦长与角距离同阶。因此 $\mathfrak C(\nu_i,\nu_j)$ 的绝对值至多为 $C\sqrt{M/A}$。对 $s(i,j)$ 有界的近邻及自作用求和共至多 $Cd\sqrt{M/A}$。

对其余点对，写 $r=\rho(\xi_i,\xi_j)$，在双重积分中将 $K(x,y)=|x-y|^{-1}$ 换成
$$
 K(x,y)-K(x,\xi_j)-K(\xi_i,y)+K(\xi_i,\xi_j).
$$
因两测度总质量均为零，积分完全相同。在 $\rho(x,\xi_i),\rho(y,\xi_j)\le r/4$ 时，上式绝对值至多为
$C r^{-3}\rho(x,\xi_i)\rho(y,\xi_j)$。
这是因为沿两条大圆短弧积分混合二阶导数时，两个位置之间的距离始终至少为 $r/2$。由 (5.17)，这部分至多为 $C/(dr^3)$。

区域外至少有一侧是尾部。对原核，用尾部总变差乘另一侧势的上界。对只含一个积分变量的核，若该变量在尾部，就直接用尾部的密度和总变差估计势，否则仍用另一侧尾部的总变差。常数核使用 $r^{-1}\le C\sqrt d$。合计至多为 $C\sqrt{M/A}e^{-cq s(i,j)}$。按中心距离分层，对远点求和，第一个估计每个中心至多贡献 $C\sqrt d\sum_{n\ge1}n^{-2}$，指数项也可求和。故
$$
 \mathfrak C\left(\sum_i\nu_i,\sum_i\nu_i\right)
    \le C d\big(\sqrt{M/A}+\sqrt d\big).
$$
这正是 (5.5) 所需的二次型。乘以 $\gamma_m/2$ 后至多为 $C d(A^{-1/2}+q^{-1/2})\le C d q^{-1/3}$。结合 (5.15) 与变分原理，即得 (5.2) 的上界。证毕。

### 5.7 与能量密度的关系

令 $\delta=d/M$，并定义去除背景后的每轨道能量 $e_m^\pm(\delta)=\min\operatorname{spec}W_m(M\pm d)/M$。对任意 $0<\delta\le c'$，在网格允许的点上，(5.2) 意味着
$$
 \frac{C_m}4\delta-C\delta^{7/4}
 \ \le\ e_m^\pm(\delta)\
 \le\ \frac{C_m}4\delta+C\delta^{4/3}.
$$
以填充数 $\nu=N/M$ 为横坐标，任一热力学极限能量密度在 $\nu=1$ 处的左导数为 $-\sqrt{\pi/32}$，右导数为 $+\sqrt{\pi/32}$，两者相差 $\sqrt{\pi/8}$，单位为 $g$。即便不先假设固定非整数填充的热力学极限存在，取上、下包络也给出相同的首阶斜率。

这条结论控制的是最小能量。构造中可以选择分区与不同中心处的自旋相位。它没有证明真实低能态选择哪一种晶格、每个缺陷是否有固定形状，或在非零塞曼劈裂下是否仍有相同斜率。局部轨道计算见[径向核验](../../supplementary/Quantum-Hall-ferromagnets/checks/radial/README.md)，分区、正交化和静电估计的补充证明见[稀释几何](../../supplementary/Quantum-Hall-ferromagnets/复核/稀释几何.md)。

<a name="sec-6"></a>

## 6. 单自旋波的色散与能级次序

在带电扇区，单自旋翻转算子通过行列式的交换能进入计算。在 $N=M$ 时，它直接描述中性激发。回到[零塞曼劈裂的哈密顿量](../../supplementary/Quantum-Hall-ferromagnets/选题.md)，从填满向上自旋轨道的铁磁态出发，翻转一个自旋。记轨道总角动量为 $l$ 的激发能为 $E_l$。径向试探能量中出现的自旋波对应 $E_1=\varepsilon_{m,1}$，而 $l=0$ 对应整体自旋旋转。

**单自旋翻转谱。** 对每个 $m$ 都有 $0=E_0<E_1<\cdots<E_m$，且

$$
\boxed{\displaystyle
\frac{E_1}{g}=\frac{M B(m+1,\tfrac12)}{\sqrt{2m}\,(m+2)}
=\frac{\sqrt{\pi/2}}{m}
 \left(1-\frac{11}{8m}+\frac{329}{128m^2}+O(m^{-3})\right).}
\tag{6.1}
$$

对固定的 $l$，写 $\lambda_l=l(l+1)$，则

$$
\frac{E_l}{g}=\sqrt{\frac{\pi}{2}}\left[
\frac{\lambda_l}{2m}
-\frac{\lambda_l(3\lambda_l+5)}{16m^2}+O_l(m^{-3})\right].
\tag{6.2}
$$

单翻转谱中，$E_l=O(g/m)$ 当且仅当 $l$ 保持有界。每个 $l\ge 1$ 给出一个总自旋 $S=M/2-1$ 的轨道多重态。计入全部自旋投影，它贡献 $(2l+1)(M-1)$ 个态，故 $l=1$ 贡献 $3m$ 个态。要把式 (6.1) 和 $3m$ 认定为全空间第一正能量及其确切重数，还需排除 $S\le M/2-2$ 的谱落在 $(0,E_1]$。

### 6.1 一次翻转等价于一个轨道矩阵

记填满向上自旋轨道的态为 $F$，则计算径向纹理时引入的轨道矩阵表示为

$$
|A\rangle=\sum_{a,b}A_{ab}\,c^\dagger_{a\downarrow}c_{b\uparrow}|F\rangle.
$$

这给出从 Hilbert–Schmidt 矩阵空间到 $S_z=M/2-1$ 子空间的等距同构。轨道旋转按 $A\mapsto UAU^\dagger$ 作用，故 $j\otimes j^*$ 中的 $l=0,1,\ldots,m$ 各出现一次。标量矩阵给出 $S^-|F\rangle$ 的倍数。由于 $S^+|A\rangle=(\operatorname{tr}A)|F\rangle$，其余每个 $l$ 的态都是 $S=M/2-1$ 的最高权态。这也给出了上面的重数。

本节沿用计算径向纹理时的测度约定，$d\mu=d\Omega/(4\pi)$ 表示概率测度。用 $|x\rangle$ 表示归一化的相干轨道，则投影 $P_x=|x\rangle\langle x|$ 满足

$$
M\int P_x\,d\mu(x)=I,\qquad
\operatorname{tr}(P_xP_y)=z^m,\qquad z=\frac{1+x\cdot y}{2}.
$$

由 $R=\ell_B\sqrt{m/2}$，弦长为 $2R\sqrt{1-z}$，故 $V(z)=g/\sqrt{2m(1-z)}$。记 $\rho(B)=\sum_{a,b,\sigma}B_{ab}c^\dagger_{a\sigma}c_{b\sigma}$。记 $H=H_m(M)$，完全极化态的能量为 $E_F=E_m(M)$。显式写出因子 $M^2$ 后，投影密度表示为

$$
H-E_F=\frac{M^2}{2}\iint V(z)
\big(\rho(P_x)-1\big)\big(\rho(P_y)-1\big)\,d\mu(x)d\mu(y).
\tag{6.3}
$$

同前，由旋转对称性，单体收缩项 $\rho(P_xP_y)$ 与一次项在积分后都成为固定粒子数空间上的标量。能量基准由 $\rho(P_x)|F\rangle=|F\rangle$ 确定。

由费米反对易关系，$(\rho(P_x)-1)|A\rangle=|[P_x,A]\rangle$。展开式 (6.3) 的双重对易子，交换 $x,y$ 并用旋转对称性，得到矩阵空间上的作用

$$
A\longmapsto \kappa_0 A-\mathcal K(A),\qquad
\mathcal K(A)=M^2\iint V(z)P_x A P_y\,d\mu(x)d\mu(y).
$$

这里 $\mathcal K$ 表示作用在轨道矩阵上的积分映射，满足 $\mathcal K(I)=\kappa_0 I$。完整的对易子算子 $g\mathscr H_1$ 为二者之差 $\kappa_0 I_{\rm op}-\mathcal K$。取迹可得 $\kappa_0=M\int_0^1 V(z)z^m\,dz$，因为固定 $x$ 时 $z$ 在 $[0,1]$ 上均匀分布。本节用轨道角动量 $l$ 标记 $\mathcal K$ 的特征值 $\kappa_l$。因此，这里的 $\kappa_0$ 就是式 (4.2) 中记为 $\kappa_m$ 的交换积分，激发能为 $E_l=\kappa_0-\kappa_l$。

### 6.2 库仑核给出的正权重公式

沿用无量纲交换积分 $C_m$，引入系数 $a_k$ 和权重 $p_{l,k}$，即

$$
\begin{aligned}
C_m&=\frac{\kappa_0}{g}=\frac{M B(m+1,\tfrac12)}{\sqrt{2m}},
& a_k&=4^{-k}\binom{2k}{k},\\
b_l&=\frac{M(m!)^2}{(m+l+1)!(m-l)!}
=\prod_{r=1}^l\frac{M-r}{M+r},
&p_{l,k}&=b_l\frac{\binom{l}{k}\binom{l+k}{k}}{\binom{m}{k}}
\quad(0\le k\le l).
\end{aligned}
$$

以下证明 $\sum_{k=0}^l p_{l,k}=1$，并得到全部单自旋波的精确能量

$$
\boxed{\displaystyle \frac{E_l}{g}=C_m\sum_{k=0}^l p_{l,k}(1-a_k).}
\tag{6.4}
$$

取第 $l$ 个分量的标准正交球张量基 $T_{lq}$，$-l\le q\le l$。在该分量上对 $\mathcal K$ 取迹，给出

$$
\kappa_l=\frac{M^2}{2l+1}
\iint V(z)\sum_q|\langle x|T_{lq}|y\rangle|^2\,d\mu(x)d\mu(y).
$$

求和后的被积函数旋转不变，可将 $x$ 固定在北极。以下用 $|k\rangle=|j,j-k\rangle$，故 $|x\rangle=|0\rangle$，且
$|\langle k|y\rangle|^2=\binom{m}{k}z^{m-k}(1-z)^k$。矩阵元 $\langle 0|T_{lq}|k\rangle$ 只在 $q=k$ 时可能非零，大小为

$$
\frac{M}{2l+1}|\langle 0|T_{lk}|k\rangle|^2=p_{l,k}.
\tag{6.5}
$$

可直接用阶梯算符核对式 (6.5)。记 $J_\pm$ 为单粒子轨道角动量的升降算符，$\operatorname{ad}J_-(A)=[J_-,A]$。取

$$
T_{ll}=\frac{J_+^l}{\|J_+^l\|_{\rm HS}},\qquad
T_{lk}=\sqrt{\frac{(l+k)!}{(2l)!(l-k)!}}\,
(\operatorname{ad}J_-)^{l-k}T_{ll}.
$$

由 $J_+|k\rangle=\sqrt{k(m-k+1)}|k-1\rangle$，

$$
\|J_+^l\|_{\rm HS}^2
=(l!)^2\sum_{n=l}^m\binom{n}{l}\binom{m-n+l}{l}
=(l!)^2\binom{m+l+1}{2l+1}.
$$

又因 $\langle 0|J_-=0$，对易子展开后只剩 $J_-$ 全在右端的一项，其未归一化矩阵元的模方为

$$
|\langle 0|J_+^l J_-^{l-k}|k\rangle|^2
=\frac{(l!)^2m!(m-k)!}{k!((m-l)!)^2}.
$$

相除即得式 (6.5)。因此

$$
\kappa_l=\sum_{k=0}^l p_{l,k}
\int_0^1 V(z)\,\frac{z^{m-k}(1-z)^k}{B(m-k+1,k+1)}\,dz.
\tag{6.6}
$$

把势换成常数 $1$ 时，分辨恒等式给出 $\mathcal K(A)=A$，故权重和为 $1$。对库仑势，式 (6.6) 中第 $k$ 项的积分为

$$
\frac{g}{\sqrt{2m}}\,
\frac{B(m-k+1,k+\tfrac12)}{B(m-k+1,k+1)}
=g C_m a_k,
$$

从而得到式 (6.4)。

### 6.3 严格单调性和低能尺度

对于 $l<m$，相邻两个分布在公共支集上的比值为

$$
\frac{p_{l+1,k}}{p_{l,k}}
=\frac{M-l-1}{M+l+1}\frac{l+1+k}{l+1-k}.
$$

这个比值随 $k$ 严格递增，在 $k=0$ 小于 $1$，此外 $p_{l+1,l+1}>0$。把 $p_{l,l+1}$ 补成 $0$ 后，差 $p_{l+1,k}-p_{l,k}$ 先负后正，总和为零。因 $a_{k+1}/a_k=(2k+1)/(2k+2)<1$，用严格递增的 $1-a_k$ 加权就得到 $E_{l+1}>E_l$。

对 $k\ge 1$ 有 $\tfrac12\le 1-a_k\le 1$，而 $p_{l,0}=b_l$。乘积公式给出
$b_l\le \exp(-\lambda_l/M)$ 和 $1-b_l\le\sum_{r=1}^l 2r/(M+r)\le\lambda_l/M$。于是对所有 $0\le l\le m$，

$$
\frac{C_m}{2}\left(1-e^{-\lambda_l/M}\right)
\le \frac{E_l}{g}\le C_m\min\left\{1,\frac{\lambda_l}{M}\right\}.
\tag{6.7}
$$

由于 $C_m\to\sqrt{\pi/2}$，式 (6.7) 排除了 $l\to\infty$ 的单自旋波留在 $O(g/m)$ 能窗内的可能。

对固定 $l$，有 $b_l=1-\lambda_l/m+O_l(m^{-2})$。式 (6.4) 里 $k=1,2$ 的权重依次为 $b_l\lambda_l/m$ 和 $b_l\lambda_l(\lambda_l-2)/(2m(m-1))$，超出支集的项取零。其余 $k\ge 3$ 的总权重为 $O_l(m^{-3})$。用 $1-a_1=1/2$ 和 $1-a_2=5/8$ 得

$$
\frac{E_l}{g C_m}
=\frac{\lambda_l}{2m}-\frac{\lambda_l(3\lambda_l+10)}{16m^2}+O_l(m^{-3}).
$$

将 Stirling 公式用于 $C_m=\sqrt{\pi}\,\Gamma(m+2)/[\sqrt{2m}\,\Gamma(m+3/2)]$，有

$$
C_m=\sqrt{\frac{\pi}{2}}\left(1+\frac{5}{8m}-\frac{23}{128m^2}+O(m^{-3})\right).
$$

两式相乘给出式 (6.2)。单独取 $l=1$，仅 $p_{1,1}=2/(m+2)$ 对能量有贡献，所以 $E_1/g=C_m/(m+2)$，即式 (6.1)。

### 6.4 角动量重耦合与平面极限

[Nakajima 与 Aoki，第 4 页式 (2)](https://arxiv.org/pdf/cond-mat/9408004#page=4) 已用 Wigner $6j$ 符号给出了整数填充的球面单自旋波。原文的 $2S,L$ 分别对应这里的 $m,l$，$V_J$ 是两电子总轨道角动量 $J$、相对角动量 $m-J$ 的赝势。扣去塞曼项后，原式为

$$
E_l=\sum_{J=0}^m (2J+1)V_J
\left[\frac{(-1)^{m-J}}{M}-
\begin{Bmatrix}j&j&l\\j&j&J\end{Bmatrix}\right].
\tag{6.8}
$$

式 (6.8) 的第一项是两体相互作用与轨道交换算符乘积的迹除以 $M$，等于 $\kappa_0$。第二项将两电子的角动量耦合改成电子和空穴的耦合，对应式 (6.6) 的 $\kappa_l$。具体说，两体矩阵 $W=M^2\iint V(z)P_x\otimes P_y\,d\mu(x)d\mu(y)$ 的指标重排给出 $\mathcal K(A)_{ab}=\sum_{c,d}W_{ad,cb}A_{cd}$。对每个 $J$ 的投影做此重排，在 $l$ 分量上的系数即 $(2J+1)\left\{\begin{smallmatrix}j&j&l\\j&j&J\end{smallmatrix}\right\}$。

还可直接从两电子态计算式 (6.8) 的输入。将第一个相干态固定在北极，第二个轨道基矢 $|k\rangle$ 对应的两电子磁量子数是 $m-k$。与式 (6.6) 相同的径向积分给出

$$
\frac{V_J}{g C_m}=\frac{M}{2J+1}
\sum_{k=0}^m |\langle j,j\,;\,j,j-k\mid J,m-k\rangle|^2 a_k .
$$

用这个式子独立生成赝势，按式 (6.8) 对 $1\le m\le 9$ 的全部 $54$ 个 $(m,l)$ 作精确运算，除去公共因子 $gC_m$ 后均与式 (6.4) 的有理数相等。

[Wójs 与 Quinn，第 3 页图 1 和正文](https://arxiv.org/pdf/cond-mat/0109548#page=3) 同时讨论了球面多自旋波和无限平面的色散。可从式 (6.4) 直接看出平面极限。若 $\lambda_l/m\to u<\infty$，乘积给出 $b_l\to e^{-u}$，对每个固定的 $k$ 有 $p_{l,k}\to e^{-u}u^k/k!$。极限分布总质量为 $1$，故可对有界的 $a_k$ 取期望极限。利用 $a_k=\pi^{-1}\int_0^\pi\cos^{2k}\theta\,d\theta$ 可得

$$
\lim_{m\to\infty}\frac{E_l}{g}
=\sqrt{\frac{\pi}{2}}\left(1-e^{-u/2}I_0(u/2)\right),
$$

其中 $I_0$ 为第一类修正贝塞尔函数。平面波数 $q$ 满足 $q^2\ell_B^2=2u$，与原文的贝塞尔函数自变量一致。若固定 $l$ 求球面最低几个能量，式 (6.2) 中的 $l(l+1)$ 必须保留。用平面对应 $q=l/R$ 直接代入会把 $l=1$ 的领先系数算成实际值的一半。

固定 $l$ 的展开确定了激发能乘以 $m/g$ 后落在有界窗口内的全部单波模式。翻转多个自旋时，这些模式的乘积能否给出同一能窗内的全部激发，仍需证明。

<a name="sec-7"></a>

## 7. 中性低能谱的完备性

翻转多个自旋时，单波模式的乘积给出一组候选态。为考察这组态的完备性，回到[多体密度二次型](#sec-2)。记 $E_{\rm F}=E_m(M)$，用 $\mathcal K=(H_m(M)-E_{\rm F})/g$ 表示无量纲激发哈密顿量。恢复最初的测度记号，用 $d\sigma=d\Omega/(4\pi)$ 表示概率测度，$d\mu=M d\sigma$ 表示相干态测度。单位球面上的角距离记为 $\rho$，电子总自旋记为 $S$，各模式的轨道角动量记为 $l$。

### 7.1 极限能级及重数

给一个球谐标号 $\alpha=(l,q)$ 赋予能量
$$
 \omega_\alpha=\sqrt{\frac{\pi}{2}}\frac{l(l+1)}2,\qquad
 l=0,1,\ldots,\quad -l\le q\le l .
$$
**中性谱定理。** 固定 $r\ge0$，考虑总自旋 $S=M/2-r$ 并固定其中一个允许的自旋分量。$m\mathcal K$ 的谱在每个固定有界的低能窗口内，按重数收敛到
$$
 \left\{\ \sum_{i=1}^r \omega_{\alpha_i}:
                  \ l_i\ge1,\quad -l_i\le q_i\le l_i\ \right\}. \tag{7.1}
$$
计数按无序多重集，允许重复。端点避开极限能级时，两边在窗口内的能级数最终严格相等，排序配对的误差趋于零。全自旋空间中，(7.1) 的每个方向另有 $M-2r+1$ 个自旋分量。给定能量上端，只有有限多个 $r$ 需要计入，该有限集不随 $m$ 增长。

特别地，$r=1$ 的第一组有三个轨道方向，极限能量为 $\sqrt{\pi/2}$。$r=2$ 的第一组有六个方向，极限能量为 $2\sqrt{\pi/2}$。这允许有限球面上的多自旋波相互作用，也允许不同总角动量通道间存在小劈裂。

[单自旋波](#sec-6)给出 $r=1$ 的精确能量。下文先固定翻转自旋数 $k$，不固定总自旋，在允许 $l_i=0$ 的情形证明 (7.1) 的对应版本。随后通过自旋升降将两个相邻 $k$ 的计数相减，去掉标量方向。最后用[对所有自旋成立的统一下界](#sec-2)排除过大的 $r$。

### 7.2 从一个翻转到多个翻转

取 $k$ 个电子和 $k$ 个空穴的表示，即 $\bigwedge^k\mathcal K_m$ 上的 Hilbert–Schmidt 矩阵。记其内积范数为 $\|\cdot\|_2$，单粒子算子的算子范数用 $\|\cdot\|$。用
$$
 T(B)A=[\mathrm d\Gamma(B),A],\qquad
 v(x,y)=\frac{\sqrt{2/m}}{|x-y|}.
$$
则在这个空间内
$$
 \mathscr H_k A=\frac12\int\!\!\int
       v(x,y) T(P_x)T(P_y)A\,d\mu(x)d\mu(y)
 \tag{7.2}
$$
就是 $\mathcal K$ 在相应自旋分量上的限制。由相干态恒等式与局部矩估计，
$$
 \int P_x\,d\mu(x)=I,\qquad
 |\langle u_x,u_y\rangle|\le e^{-m\rho(x,y)^2/8},\qquad
 \mathcal D(A):=\int\|[N_x,A]\|_2^2 d\mu(x)
       \le4\langle A,\mathscr H_k A\rangle ,
 \tag{7.3}
$$
其中 $N_x=\mathrm d\Gamma(P_x)$ 是外幂上的占据投影。第二式用 $\cos(\rho/2)^m\le\exp(-m\rho^2/8)$。

取 $L^2(d\sigma)$ 的实正交归一球谐基 $Y_\alpha$，$Y_{00}=1$。在每个固定 $l$ 下可任意选择实基，$q$ 仅用于标号。定义
$$
 B_\alpha=\int Y_\alpha(x)P_x\,d\mu(x),\qquad
 b_l=\frac{M(m!)^2}{(m-l)!(m+l+1)!},\qquad
 C_\alpha=\frac{B_\alpha}{\sqrt{M b_l}}\quad (l\le m).
$$
旋转协变性使 $B_\alpha$ 位于轨道矩阵空间唯一的角动量 $l$ 分量。由 $\operatorname{tr}(P_xP_y)=((1+x\cdot y)/2)^m$，
$\langle B_\alpha,B_\beta\rangle_{\rm HS}=M b_l\delta_{\alpha\beta}$。这里 $b_l=M\int_0^1 t^m P_l^{\rm Leg}(2t-1)\,dt$，由 Rodrigues 公式分部积分 $l$ 次即得。对固定标号，$b_l=1+O_l(1/m)$。因此 $C_\alpha$ 构成正交归一的单翻转本征矩阵，且
$$
 \mathscr H_1 C_\alpha=\epsilon_{l,m}C_\alpha,\qquad
 m\epsilon_{l,m}\longrightarrow\omega_\alpha,\qquad
 \|C_\alpha\|\le C'_\alpha M^{-1/2}.
 \tag{7.4}
$$
这里 $\epsilon_{l,m}=E_l/g$，能量极限由[固定角动量的单波展开](#sec-6)给出，范数界来自 (7.3) 及 $\|Y_\alpha\|_\infty<\infty$。

#### 长程核造成的交叉项

对固定 $\alpha$，考虑把标量函数映到单轨道矩阵的算子
$$
 U_\alpha f=\int f(x)[P_x,C_\alpha]\,d\mu(x).
$$
其从 $L^2(d\mu)$ 到 Hilbert–Schmidt 空间的算子范数满足
$$
 \|U_\alpha\|\le C_\alpha'/\sqrt{M m}. \tag{7.5}
$$
事实上，令 $z_x=(B_\alpha-Y_\alpha(x)I)u_x$。由 (7.3) 的标架恒等式，
$$
 \|z_x\|^2\le\int |Y_\alpha(y)-Y_\alpha(x)|^2
          |\langle u_y,u_x\rangle|^2 d\mu(y)\le C_\alpha'/m .
$$
最后一步用球谐的 Lipschitz 性和高斯积分。$[P_x,B_\alpha]$ 为 $|u_x\rangle\langle z_x|-|z_x\rangle\langle u_x|$。第一项积分后是范数为 1 的标架合成算子与核 $f(x)\langle z_x|$ 的乘积，Hilbert–Schmidt 范数至多为 $\sup_x\|z_x\|\cdot\|f\|_2$。第二项同理。除以 $\sqrt{M b_l}$ 即得 (7.5)。

点态函数 $[P_x,C_\alpha]$ 对 $x$ 只有 $0$ 至 $m$ 次球谐，因此在交叉项中可将 $v$ 换成截至 $m$ 次的球谐核 $V_{\le m}$。由[库仑核的球谐展开](#sec-2)，其以 $d\mu$ 为测度的 Hilbert–Schmidt 范数平方为
$$
 \sum_{l=0}^m(2l+1)\left(\frac{M\sqrt{2/m}}{2l+1}\right)^2
        =O(m\log(m+1)).
$$
未截断的 $1/|x-y|$ 在两维对角线附近的平方不可积，不能对原核直接用该范数。由 (7.5) 及张量积上的算子范数界，
$$
 \left\|\int\!\!\int v(x,y)
       [P_x,C_\alpha]\otimes[P_y,C_\beta]\,d\mu(x)d\mu(y)\right\|_2
  \le C_{\alpha,\beta}\frac{\sqrt{\log(m+1)}}{m^{3/2}} .
 \tag{7.6}
$$
具体地，左边是 $(U_\alpha\otimes U_\beta)V_{\le m}$ 的范数。

#### 按标号多重集构造近似本征态

记 $\Pi_-$ 为张量空间上的反对称正交投影。对含 $k$ 个标号的无序多重集 $\boldsymbol\alpha$ 定义
$$
 W_{\boldsymbol\alpha}
 =\left.\Pi_-\left(\bigotimes_{i=1}^k C_{\alpha_i}\right)\Pi_-
                    \right|_{\wedge^k\mathcal K_m}.
$$
同一置换在两侧的符号抵消，故无须对标号指定次序。若各标号的重复次数为 $n_\gamma$，对固定的两组标号有
$$
 \langle W_{\boldsymbol\alpha},W_{\boldsymbol\beta}\rangle_{\rm HS}
 =\mathbf1_{\{\boldsymbol\alpha=\boldsymbol\beta\}}
        \frac{\prod_\gamma n_\gamma!}{(k!)^2}+O(M^{-1}).
 \tag{7.7}
$$
将两个反对称投影展开。两个置换的乘积为恒等时，贡献是单轨道矩阵的内积之积，只有标号相配才非零。其他置换对按置换乘积的循环分解成若干个迹。长度为 $a$ 的循环给一个含 $2a$ 个单轨道矩阵的迹，由 (7.4) 至多为 $C M^{1-a}$。至少一个循环长度大于 1，因此余项为 $O(M^{-1})$。

对 (7.2) 展开两个对易子。它们落在同一因子上时得到恰好的单自旋波能量，落在不同因子上时使用 (7.6)。反对称压缩不会放大 Hilbert–Schmidt 范数。由此得到
$$
 \left\|\left(m\mathscr H_k-\sum_i m\epsilon_{l_i,m}\right)
                           W_{\boldsymbol\alpha}\right\|_2
      \le C_{\boldsymbol\alpha}\sqrt{\frac{\log(m+1)}m}=o(1). \tag{7.8}
$$
所以每个多重集至少贡献一个方向。仅由 (7.8) 不能排除还有更低的能级。

### 7.3 球面上的短距离差分

后文要排除两类遗漏。一类是标号趋于无穷的态，另一类是多个翻转集中在相同位置的态。离散平带中相应的碰撞区估计与紧性论证见[多对低能谱分析的第 5.5–5.6 节](../03-Projected-flat-band-superconductivity/paper.zh-CN.md#sec-5)。这里相干态连续，相邻轨道可以任意接近平行，必须另外控制接近重合的点。

置 $h=m^{-1/2}$。对球面上的函数 $f$ 记
$$
 \mathcal G(f)=\int\!\!\int_{\rho(y,z)\le h}
           |f(y)-f(z)|^2\,d\mu(z)d\mu(y).
$$
函数若还含有其他变量，将这些变量按同一测度积分后，下列估计仍成立。

若 $h\le b\le1$，有
$$
 \int d\mu(y)\ \fint_{\rho(y,z)\le b}|f(y)-f(z)|^2 d\mu(z)
        \le C (b/h)^2\mathcal G(f). \tag{7.9}
$$
$\fint$ 表示除以球冠的测度。证明时令 $n=\lceil b/h\rceil$，在极角 $\theta\le b$ 上将连接两点的大圆弧等分为 $n$ 段，同时旋转两个端点。由 Cauchy–Schwarz，旋转平均后的差平方不超过长度 $\theta/n$ 的差平方平均的 $n^2$ 倍。将 $\theta$ 以密度 $\sin\theta/(1-\cos b)$ 积分，换元 $\phi=\theta/n$。新密度在 $0\le\phi\le b/n$ 上至多为 $C\sin\phi/(1-\cos h)$，因为 $b/n\in[h/2,h]$。半径 $h$ 的球冠的 $\mu$ 测度与常数同阶，故得 (7.9)。

记 $S_b$ 为半径 $b$ 的球冠平均算子。由 Jensen 不等式，$\|f-S_b f\|_2^2$ 受 (7.9) 右端控制。固定 $b>0$，$S_b$ 在 $L^2(d\sigma)$ 上是紧算子，其核有界且平方可积。乘上固定的测度因子将 $L^2(d\mu)$ 等距变换到 $L^2(d\sigma)$，平均算子保持不变。因而对固定 $k$，$S_b^{\otimes k}$ 也可在算子范数下由有限球谐截断逼近，误差与 $m$ 无关。

### 7.4 碰撞区的质量趋于零

以下固定 $k,B$，取 $\|A\|_2=1$，$m\langle A,\mathscr H_k A\rangle\le B$。因此 $\mathcal D(A)\le4B/m$。以 $a(u)$ 表示作用在矩阵输出侧的费米湮灭算符。

取一个固定的 $0<\eta<1/8$。在 $\rho(x,y)\ge\eta h$ 时定义
$$
 v_{y|x}=\frac{u_y-\langle u_x,u_y\rangle u_x}
             {\sqrt{1-|\langle u_x,u_y\rangle|^2}},\qquad
 G(x,y)=\|a(v_{y|x})a(u_x)A\|_2.
$$
由 (7.3)，分母至少为 $\sqrt{1-e^{-\eta^2/4}}$。在内球冠 $\rho(x,y)<\eta h$，将 $G(x,y)$ 定义为它在 $\eta h\le\rho(x,y')\le2\eta h$ 上的平均。这样不用在两轨道完全重合时作正交化。因为内球冠与环带面积比有界，利用 $a(u_x)^2=0$ 和 (7.3)，
$$
 \int\!\!\int G(x,y)^2\,d\mu(x)d\mu(y)\le C_{k,\eta}. \tag{7.10}
$$
实际上未作正交化的双湮灭范数平方的积分恰为 $k(k-1)$。

**关键估计。** 对第二变量求差分，有
$$
 \int \mathcal G(G(x,\cdot))\,d\mu(x)\le C_{k,\eta}\mathcal D(A). \tag{7.11}
$$
先只考虑 $y,z$ 都在内球冠外，$\rho(y,z)\le 2h$。取相位 $\alpha$ 使 $\langle v_{y|x},\alpha v_{z|x}\rangle$ 为非负实数，令 $w$ 是 $v_{y|x}+\alpha v_{z|x}$ 的归一化。反射 $I-2|w\rangle\langle w|$ 固定 $u_x$，将 $v_{y|x}$ 送至 $-\alpha v_{z|x}$。令 $U=\exp(i\pi\mathrm d\Gamma(|w\rangle\langle w|))$。越过湮灭算符并在一参数酉群上积分，得到
$$
 \begin{aligned}
 |G(x,y)-G(x,z)|
 &\le\|a(u_x)(UAU^\dagger-A)\|_2\\
 &\le\pi\|a(u_x)T(|w\rangle\langle w|)A\|_2 .
 \end{aligned} \tag{7.12}
$$
第二步中 $w\perp u_x$，所以 $a(u_x)$ 可移过积分中的左侧酉变换，具体地 $a(u_x)U_k(t)=U_{k-1}(t)a(u_x)$，其中 $U_j(t)=\exp(it\,\mathrm d\Gamma_j(|w\rangle\langle w|))$。

沿用[大圆比较估计](#sec-2)中的记号，写 $E_{yz}=|u_y\rangle\langle u_z|$，记 $b_x=\|[N_x,A]\|_2$。由 (7.3)，
$$
 w=c_yu_y+c_zu_z+c_xu_x,\quad
 |c_y|+|c_z|\le C_\eta,\quad |c_x|\le C_\eta e^{-c m\rho(x,y)^2}.
$$
对平方后的 (7.12) 积分，分两类处理。

* 不含 $u_x$ 的四项，保留左侧的 $a(u_x)$ 直到积分。固定 $y,z$ 后，对 $i,j\in\{y,z\}$，
$$
 \int\|a(u_x)T(E_{ij})A\|_2^2 d\mu(x)=k\,\|T(E_{ij})A\|_2^2 .
$$
这里去掉了积分区域中对 $x$ 的限制以取上界。在 $\rho(y,z)\le2h$ 上由短距离对易子界，右边不超过 $C k(b_y^2+b_z^2)$。每个半径 $2h$ 的球冠的 $\mu$ 测度有界，合计为 $O_{k,\eta}(\mathcal D(A))$。
* 含 $u_x$ 的项，系数至少带一个指数衰减因子，可先丢掉范数至多 1 的湮灭算符。对 $E_{xy},E_{yx}$ 先积分 $z$，再用带高斯权重的大圆比较估计对 $x,y$ 积分。对 $E_{xz},E_{zx}$ 交换 $y,z$，利用 $\rho(y,z)\le2h$ 调整指数中的常数即可。对 $E_{xx}$ 直接把高斯和短球冠积分掉。总计同样至多为 $C_{k,\eta}\mathcal D(A)$。

若一个端点在内球冠而另一端在外，使用内球冠定义的环带平均和 Jensen 不等式。被替换的端点移动不超过 $3\eta h$，新两点的距离不超过 $2h$，积分只多出内球冠与环带的面积比。两点均在内球冠时差为零。这证明了 (7.11)。

由 (7.9)–(7.11)，取 $0<\delta<b<1/2$ 且 $m$ 足够大，将 $G(x,y)$ 与距 $y$ 不超过 $b$ 的平均比较，得
$$
 \iint_{\rho(x,y)\le\delta} G(x,y)^2 d\mu(x)d\mu(y)
 \le C_{k,\eta,B}\left(b^2+\delta^2/b^2\right).
$$
确实，平方差项由 (7.9) 至多为 $C b^2m\mathcal D(A)$。对平均后的平方，用 Jensen，交换积分次序。固定 $x$ 与平均后的点 $z$，可选的 $y$ 落在半径 $\delta$ 球冠内，除以半径 $b$ 球冠的面积产生 $\delta^2/b^2$。

在 $\rho(x,y)\ge\eta h$ 时，原始的 $\|a(u_y)a(u_x)A\|_2$ 至多为 $G(x,y)$。而内球冠上的原始平方积分直接由 $\|a(u_y)\|\le1$ 和球冠测度界控制在 $C k\eta^2$。取 $b=\sqrt\delta$，先令 $\delta\downarrow0$，再令 $\eta\downarrow0$，得到
$$
 \lim_{\delta\downarrow0}\limsup_{m\to\infty}
 \iint_{\rho(x,y)\le\delta}
       \|a(u_y)a(u_x)A\|_2^2\,d\mu(x)d\mu(y)=0. \tag{7.13}
$$
估计对所有给定能量上界的单位态一致。由于 $\mathcal D(A^\dagger)=\mathcal D(A)$，对伴随矩阵也成立。

### 7.5 标架重建与紧性

取有序组 $\mathbf x=(x_1,\ldots,x_k)$，记 $w_{\mathbf x}=u_{x_1}\wedge\cdots\wedge u_{x_k}$，正交单位向量的外积归一。以下积分用乘积测度 $d\mu^k$。由 (7.3)，
$$
 \int |w_{\mathbf x}\rangle\langle w_{\mathbf x}|\,d\mu^k=k!I.
$$
固定第一点积分其余变量时得到 $(k-1)!N_{x_1}$。固定前两点，则
$$
 \int \|A w_{\mathbf x}\|^2\prod_{i=3}^k d\mu(x_i)
  =(k-2)!\,\|a(u_{x_2})a(u_{x_1})A^\dagger\|_2^2 .
$$
故由 (7.13)，任意两点距离不超过 $\delta$ 的构型对 $\int\|Aw_{\mathbf x}\|^2$ 的贡献在上述极限中趋于零。$k=1$ 时无碰撞，跳过这一步。

#### 远离碰撞时的标量函数

固定 $\delta>0$，在各点互距大于 $\delta$ 的构型上，单粒子 Gram 矩阵一致趋于恒等。记
$$
 a(\mathbf x)=\langle w_{\mathbf x},A w_{\mathbf x}\rangle/\|w_{\mathbf x}\|^2,\qquad
 e(\mathbf x)=Aw_{\mathbf x}-a(\mathbf x)w_{\mathbf x}.
$$
$a$ 与各旋量的相位选择无关。对 $A^\dagger$ 作相同定义，所得标量为 $\bar a$，余项记为 $e'$。在这一分离区域上，
$$
 \int\bigl(\|e(\mathbf x)\|^2+\|e'(\mathbf x)\|^2\bigr)d\mu^k
       \le C_k\mathcal D(A). \tag{7.14}
$$
理由如下。$\sum_i (I-N_{x_i})$ 的核为 $w_{\mathbf x}$ 的方向，核外至少为 $1/2$。因为单体矩阵 $\sum_i P_{x_i}$ 有 $k$ 个正本征值，总和为 $k$ 且最小者至少为 $1/2$。在 $k$ 粒子空间，漏掉其中一个就会损失至少 $1/2$。又 $(I-N_{x_i})Aw_{\mathbf x}=[A,N_{x_i}]w_{\mathbf x}$。固定 $x_i$ 积分其余变量，用 $(k-1)!N_{x_i}\le(k-1)!I$ 即得 (7.14)。

对两个这样的构型，若只将其中一点移动至多 $h$，则 $|\langle w_{\mathbf y},w_{\mathbf x}\rangle|\ge c_k>0$。重叠行列式的主项是两个移动前后轨道的重叠，其他项指数小。分别从两边展开 $\langle w_{\mathbf y},Aw_{\mathbf x}\rangle$，得到
$$
 |a(\mathbf x)-a(\mathbf y)|
 \le C_k(\|e(\mathbf x)\|+\|e'(\mathbf y)\|).
$$
令 $\chi$ 在最小两点距离不超过 $2\delta$ 时为零，大于等于 $3\delta$ 时为 1，中间线性，$k=1$ 时恒为 1。令 $f=\chi a$，未定义处取零。由 (7.13)、(7.14) 和 $\chi$ 的 Lipschitz 界，
$$
 \begin{aligned}
 &\|f\|_2^2\le C_k,\qquad
 \sum_{i=1}^k\mathcal G_i(f)\le C_{k,\delta,B}/m,\\
 &\lim_{\delta\downarrow0}\limsup_{m\to\infty}
      \int\|A w_{\mathbf x}-f(\mathbf x)w_{\mathbf x}\|^2d\mu^k=0 .
 \end{aligned} \tag{7.15}
$$
$\mathcal G_i$ 表示对第 $i$ 个坐标取短距离差分，再积分所有其余坐标。固定 $\delta$，取 $m$ 充分大使 $h<\delta$。当一个坐标移动至多 $h$ 时，只要起点或终点的 $\chi\ne0$，两种构型的所有点对距离都大于 $\delta$，故均可应用上面对 $a$ 的估计。这里利用了半径 $h$ 球冠的 $\mu$ 测度有界，乘上截断函数的额外差分平方至多为 $C h^2/\delta^2$ 乘以原来标量的模方。

#### 重建

定义
$$
 \mathcal R(f)=\frac1{k!}\int f(\mathbf x)
                  |w_{\mathbf x}\rangle\langle w_{\mathbf x}|\,d\mu^k .
$$
定义 $(F\xi)(\mathbf x)=\langle w_{\mathbf x},\xi\rangle/\sqrt{k!}$。标架恒等式给出 $F^*F=I$。以 $(Aw_{\mathbf x}-f(\mathbf x)w_{\mathbf x})/\sqrt{k!}$ 为向量值积分核定义 $Q$，则 $A-\mathcal R(f)=QF$ 且 $\|QF\|_2\le\|Q\|_2$。在这一分解中取 $A=0$，再用 $\|w_{\mathbf x}\|\le1$，便有 $\|\mathcal R(f)\|_2\le\|f\|_2/\sqrt{k!}$。对一般的 $A$，
$$
 \|A-\mathcal R(f)\|_2^2\le
 \frac1{k!}\int\|A w_{\mathbf x}-f(\mathbf x)w_{\mathbf x}\|^2d\mu^k.
$$
对任意精度要求，先用 (7.15) 取 $\delta$ 小。由 (7.9) 和 (7.15)，$f$ 与 $S_b^{\otimes k}f$ 的 $L^2$ 距离不超过 $C_{k,\delta,B} b$，故可再取 $b$ 小。固定 $b$ 后，球冠平均算子的紧性允许用有限个乘积球谐逼近，截断上限与 $m$ 无关。对每个乘积球谐，
$$
 \mathcal R\left(M^{-k/2}\prod_iY_{\alpha_i}(x_i)\right)
       =\left(\prod_i\sqrt{b_{l_i}}\right)W_{\boldsymbol\alpha}.
$$
这是因为 $w_{\mathbf x}=\sqrt{k!}\Pi_-\bigotimes_i u_{x_i}$。因此对任意 $\varepsilon>0$，存在与 $m$ 无关的 $J$ 使
$$
 \operatorname{dist}_2\bigl(A,\operatorname{span}
   \{W_{\boldsymbol\alpha}: l_i\le J\ \forall i\}\bigr)<\varepsilon .
 \tag{7.16}
$$
该式对大 $m$ 及 $m\langle A,\mathscr H_k A\rangle\le B$ 的所有单位矩阵态同时成立。这里的“单位”仅指 Hilbert–Schmidt 范数为 1。

### 7.6 按重数比较并恢复全部自旋

翻转数为零时只有满带态。其余情形取任意有界区间 $I$，端点避开所有有限个 $\omega_\alpha$ 的和。处理包含零的窗口时，可将左端取为负数。对固定 $k$，先允许 $l=0$。只有有限多个长度为 $k$ 的标号多重集的目标能量落在 $I$。由 (7.7)、(7.8)，将相应的 $W_{\boldsymbol\alpha}$ 投影到 $m\mathscr H_k$ 的真实 $I$ 谱空间，投影只改变 $o(1)$ 的范数，故给出正确的维数下界。

若真实谱空间的维数沿无穷多个尺寸严格更大，就能在其中取单位态 $A_m$ 正交于上面所有目标在 $I$ 内的矩阵。对 $A_m$ 在 (7.16) 取 $\varepsilon=1/2$。其余被保留的有限多个多重集目标值均与 $I$ 相距严格正，由 (7.8) 它们在真实 $I$ 谱空间的投影趋于零。故 $A_m$ 对所有保留方向的内积都趋于零。其 Gram 矩阵由 (7.7) 一致可逆，这与 (7.16) 矛盾。因此每个窗口的计数最终正确。将窗口缩到各目标值的任意小邻域即得排序后的收敛。

在 $k\le M/2$ 时，固定翻转数 $k$ 对应一个固定自旋分量，其中每个总自旋 $M/2-r$，$0\le r\le k$，只出现该表示的一个权。由自旋旋转对称性，从 $k$ 的谱中逐重数减去 $k-1$ 的谱，恰好只剩总自旋 $M/2-k$ 的那一部分。对应的极限多重集计数相减时，给长度 $k-1$ 的多重集补一个零标号，恰与含至少一个零标号的长度 $k$ 多重集一一对应。于是只保留全部标号均非零的情形，得到 (7.1)。若某端点恰为其他总自旋的极限能级，可稍微扩大和缩小区间，令新端点避开所有有限和。固定 $r$ 的极限谱局部有限，两次调整可保持该总自旋的计数不变，故原区间的计数也被确定。

统一下界 $\mathcal K\ge cr/m$ 把 $r$ 限制在仅依赖于能窗的有限集合内。将 $c$ 缩小至不超过 $\sqrt{\pi/2}$，还可同时排除该窗口的极限谱中所有更大的 $r$。由精确的自旋对称性，每个轨道态有 $M-2r+1$ 个自旋分量。对固定的 $r\ge2$，重标度后的最低能量趋于 $r\sqrt{\pi/2}$，而 $r=1$、$l=1$ 的能量趋于 $\sqrt{\pi/2}$。再用单波能量的严格单调性，即知在所有充分大的球面上，第一正能级恰为这一能级。其激发能为 $gC_m/(m+2)$，重数为 $3(M-1)=3m$，这就证明了[中性隙定理](#sec-2)。证毕。

<a name="sec-8"></a>

## 8. 结论

电荷隙和第一中性激发能都由同一交换积分决定首项，却有不同的尺寸依赖。对电荷隙，累计占据数给出了适用于任意多体态的下界，径向自旋纹理在极限中达到这个下界的首项。二阶差中的 $g\sqrt{2/m}$ 是两个带电扇区的均匀静电能之和。扣除相应的静电能和关于电子数的仿射项后，稀释极限下每单位电荷的代价为 $g\sqrt{\pi/32}$。这些能量界尚未确定有限磁通下带电基态的具体结构，也未确定电荷隙中 $m^{-1}$ 项的系数。

在 $N=M$ 时，整个铁磁基态多重态的激发能均为零。对充分大的 $m$，第一正能级恰有 $3m$ 个态。总自旋比最大值少 $r$ 时，极限轨道重数由 $r$ 个非常数球谐标号组成的无序多重集计数。能量相加的规律适用于激发能乘以 $m/g$ 后的固定有界能窗，有限磁通下同一组能级仍可发生劈裂。以上结论均以零塞曼劈裂和投影到最低朗道能级的库仑相互作用为前提。
