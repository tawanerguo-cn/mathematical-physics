# 低温自由能的两组独立核对

[低温自由能问题](../../低温自由能选题.md)中有两个容易影响首项的因子。第一，固定磁化时，每条允许的总自旋耦合路径只贡献一个态。第二，若单波色散为 $q^{\mathsf T}Dq/2$，二维一支理想玻色气体给出的自由能改变量为 $-\pi T^2/(12\sqrt{\det D})$，粒子数受限时系数还会变化。

这里分别检查表示的计数、小自旋模型的热迹和理想玻色气体的归一化。三轨道 Fock 空间只用于数维数。以下计算没有求三带 Hubbard 模型的正温热迹，也没有估计多波相互作用和高能态对其自由能的贡献。

## 合并自旋时哪些重数必须保留

每盒按粒子数 $N$ 和总自旋 $S$ 存储不可约表示的份数 $a_{N,S}$。合并两个盒时粒子数相加，每对自旋 $S_1,S_2$ 在 $|S_1-S_2|$ 至 $S_1+S_2$ 间按步长 1 逐个出现，两盒的份数相乘。这样保留了通向同一总自旋的不同耦合路径。最后固定 $N$，磁化为 $m$ 的维数与全空间维数分别为
$$
 d_{N,m}=\sum_{S\ge |m|}a_{N,S},\qquad
 d_N=\sum_S (2S+1)a_{N,S}.
$$
这里 $m$ 取允许的整数或半整数。只有全空间的和在最后乘一次 $2S+1$。

[counts.csv](counts.csv) 从单盒递归到 $B=4,16,64$ 盒。`two_m` 是非负的 $2m$，负权由自旋反演给出。`reduced` 为 $S=m$ 时的份数，`cg_weight` 为合并后的 $d_{N,m}$。`direct_weight` 由下列独立计数得到，两种算法在 468 行上给出完全相同的整数。脚本还分别核对了 $d_N$。

* **三轨道单胞。** 每个胞的局域 Fock 空间按 $N=0,\dots,6$ 分解。$N=0,1,2,3$ 分别给出一个单态、三个双重态、六个单态加三个三重态、八个双重态加一个四重态。其余由粒子空穴对称得到。取 $N=3B,3B\pm1$，直接从 $3B$ 个轨道选择两种自旋的占据，得
$$
 d_{N,m}=\binom{3B}{N/2+m}\binom{3B}{N/2-m},
 \qquad d_N=\binom{6B}N .
$$
  [排斥侧的固定磁化](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/009-Lieb-lattice-superconductivity/%E8%B6%85%E6%B5%81%E5%88%9A%E5%BA%A6%E4%B8%8E%E9%9D%99%E6%80%81%E6%A8%AA%E5%90%91%E5%93%8D%E5%BA%94.md)对应 $N=3B,\ m=\ell-B/2$。
* **每盒一个三重态。** 每盒两个自旋只保留 $S=1$，故 $N=2B$。独立计数取 $(x^{-1}+1+x)^B$ 中 $x^m$ 的系数，且 $d_N=3^B$。四盒中 $S=0,1,2,3,4$ 的份数依次为 $3,6,6,3,1$。于是 $m=0$ 时有 19 个态，全空间有 81 个态。若只保留最大总自旋，最后乘方向数也只得到 9。这里的差异来自丢掉了耦合路径。

### 八自旋热迹

四个盒各有两个自旋 $1/2$，令 $P^-_{ij}=1/4-\mathbf S_i\cdot\mathbf S_j$。取
$$
 H=\sum_{a=1}^4 P^-_{2a-1,2a}+g\sum_{i<j}P^-_{ij},\qquad g=0,\ 1/8 .
$$
合并时每个盒的单态带权 $e^{-\beta}$，三重态带权 1。第二项由总自旋给出能量 $g[20-S(S+1)]/2$。将约化重数换成这些热权之和，便可按上式分别算固定磁化与全空间的热迹。独立算法在全部九个 $S^z$ 空间按位翻转反向自旋构造矩阵，再直接对角化。最大矩阵为 $70\times70$。

[heat.csv](heat.csv) 取 $\beta=0,0.7,4,16$，`all` 表示全空间。80 次比较的最大绝对差为 $1.28\times10^{-13}$。例如 $\beta=16$ 时，$g=0$ 的全热迹为 $81.0000122$，$g=1/8$ 时为 $9.0070699$。两者分别趋向独立三重态乘积的维数和全对称态的维数。

## 非对角色散的周期盒

取 $s=\sqrt{\det D}$、$A=1/(2\pi s)$，用 $R=L\sqrt{T/s}$ 表示边长。样本一采用[刚度主文第 4.1 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/009-Lieb-lattice-superconductivity/%E8%B6%85%E6%B5%81%E5%88%9A%E5%BA%A6%E4%B8%8E%E9%9D%99%E6%80%81%E6%A8%AA%E5%90%91%E5%93%8D%E5%BA%94.md)中 $r=0.8$ 的首阶矩阵 $D_0$ 作测试输入，样本二另取不等对角元。两者为
$$
 D_0\simeq\begin{pmatrix}0.17522515&-0.02661852\\-0.02661852&0.17522515\end{pmatrix},
 \qquad D_1=\begin{pmatrix}1.8&0.7\\0.7&0.6\end{pmatrix}.
$$
代码通过椭圆积分算 $D_0$。真实的 $\mathsf D_{\rm mag}(U)$ 还含高阶修正。

对于 $n\in\mathbb Z^2\setminus\{0\}$，令 $x_n=2\pi^2 n^{\mathsf T}(D/s)n/R^2$。取无量纲参数 $\lambda\ge0$，周期盒的对数配分函数除以 $L^2T$ 为
$$
 P_R(\lambda)=-\frac1{sR^2}\sum_{n\ne0}\log(1-e^{-x_n-\lambda}).
$$
取连续极限时，先把对数展开，再对 $q$ 作二维高斯积分。第 $k$ 项中 $\int e^{-k q^{\mathsf T}Dq/(2T)}d^2q/(2\pi)^2=T/(2\pi ks)$，所以
$$
 P_\infty(\lambda)= A\operatorname{Li}_2(e^{-\lambda}),
 \qquad P_\infty(0)=\frac{\pi}{12s}.
$$
这是正的压力系数，自由能中带负号。[periodic.csv](periodic.csv) 直接对有正负号的两个整数坐标求和。$\lambda=0$ 时得到下表。对 $\lambda=0.03,0.5,2$，表中同样去掉了零模。若把这一个模补回，$R=256$ 时三组正 $\lambda$ 在两矩阵上的相对误差均低于 $10^{-11}$。

| $D$ | $R=16$ | $R=64$ | $R=256$ | 连续极限 |
|---|---:|---:|---:|---:|
| $D_0$ | 1.39462809 | 1.50039742 | 1.51067213 | 1.51161767 |
| $D_1$ | 0.31467354 | 0.33831751 | 0.34062143 | 0.34083377 |

## 用粒子数上限独立检验交叉函数

令非零模总占据数至多为 $K$，$\rho=K/(L^2T)$。在[中性低能谱的计数](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/009-Lieb-lattice-superconductivity/%E4%B8%AD%E6%80%A7%E9%9A%99%E4%B8%8E%E5%A4%9A%E6%B3%A2%E8%83%BD%E7%BA%A7.md)中，自旋波的总个数至多为 $K=\min(\ell,L^2-\ell)$。这里将理想气体的占据规则延伸到所有能量，单独核对这一气体的预测。对于 $0<\rho<\infty$，由驻点方程 $\rho=-A\log(1-e^{-\lambda_*})$ 得
$$
 \lambda_*=-\log(1-e^{-\rho/A}),\qquad
 \Phi(\rho)=\inf_{\lambda\ge0}\{\rho\lambda+P_\infty(\lambda)\}
 = A\left[\frac{\pi^2}{6}-\operatorname{Li}_2(e^{-\rho/A})\right].
$$
当 $\rho=0$ 时下确界由 $\lambda\to\infty$ 得到，$\Phi(0)=0$。当 $\rho\to\infty$ 时恢复 $P_\infty(0)$。

有限盒计算不使用 $\lambda_*$。在生成函数中引入一个零模，把任意少于 $K$ 的占据数唯一补足到 $K$。对生成函数取对数导数，得到
$$
 \sum_{K\ge0}Z_{\le K}z^K=\frac1{1-z}\prod_{n\ne0}\frac1{1-z e^{-x_n}},
 \qquad
 K Z_{\le K}=\sum_{k=1}^K\left(1+\sum_{n\ne0}e^{-k x_n}\right) Z_{\le K-k},
 \quad Z_{\le0}=1 .
$$
程序在对数尺度逐项递推，$R=8$ 时另逐模相乘几何级数，核对全部 $0\le K\le64$ 的结果。[crossover.csv](crossover.csv) 中 `finite` 为 $\log Z_{\le K}/(sR^2)$，`limit` 为 $\Phi(\rho)$。固定 $K/R^2=0,1/32,1/4,1$ 分别对应 $\rho/A=0,\pi/16,\pi/2,2\pi$。两矩阵和四种密度上，最大绝对差除以 $A$ 随 $R=8,16,32,64$ 依次为 $0.37127,0.12548,0.03871,0.01111$。这些数反映有限盒与连续极限的差。

### 截断与复算

周期和取 $x_n\le42$，递推取 $kx_n\le42$。若 $c=2\pi^2\lambda_{\min}(D/s)$，则 $x_n\ge c|n|^2/R^2$。遗漏的项满足 $e^{-k x_n}\le e^{-31.5}e^{-k x_n/4}$。用 $\sum_{j\in\mathbb Z}e^{-a j^2}\le1+\sqrt{\pi/a}$ 可得对数配分函数除以 $sR^2$ 后的截断误差上界
$$
 \frac{e^{-31.5}}{s}\left(\frac{4\sqrt{\pi/c}}R\zeta(3/2)+\frac{4\pi}c\zeta(2)\right)<2.2\times10^{-13}
$$
对两组矩阵和 $R\ge8$ 成立。递推中，完整生成函数等于截断生成函数乘以遗漏项的指数。遗漏因子展开后的系数非负。截断生成函数保留了补足粒子数的零模，故其系数随 $K$ 不减。于是完整配分函数与截断配分函数之比至多为遗漏因子在 $z=1$ 的值，同一截断界仍适用。此界不包含浮点舍入误差。

在本目录用 [check.py](check.py) 复算。本次使用 Python 3.12.12、NumPy 2.4.1、SciPy 1.17.0。第一条命令只读核对四张表，第二条重新生成并回读。整数和文字逐项精确匹配，浮点数用绝对容差 $2\times10^{-11}$ 和相对容差 $2\times10^{-12}$ 取较宽者。

~~~powershell
python -B .\check.py
python -B .\check.py --write
~~~
