# 多电荷 Slater 态的数值核对

取[多体实现](../../复核/任意有理纹理的多体实现.md)中的四个固定形状，电荷数为 $k=2,3,4$。在 $m=128$ 的球面上，轴对称双电荷态的直接项为 $0.329965$，已接近经典静电能 $0.347658$。此时交换修正仍有 $-0.187211$，两项相加只得到 $0.142755$。下面各行都取 $m=128$。

| 形状 | $k$ | $kM-D_m$ | 直接项 | 交换修正 | 两项之和 | 经典静电能 |
|---|---:|---:|---:|---:|---:|---:|
| axial2 | 2 | 0.045026 | 0.329965 | −0.187211 | 0.142755 | 0.347658 |
| skew2 | 2 | 0.061876 | 0.686556 | −0.246661 | 0.439894 | 0.729308 |
| skew3 | 3 | 0.175436 | 1.951825 | −0.653941 | 1.297884 | 2.134655 |
| axial4 | 4 | 0.337603 | 3.809321 | −1.226584 | 2.582736 | 4.192084 |

每一行都只算给定行列式的期望。这里的静电能已扣掉均匀项 $k^2$。[同号电荷的束缚判据](../../多电荷与束缚选题.md)保留该项，做二阶差时还要加回 $2^2-2\cdot 1^2=2$。这组样本不能确定多体最低能量或束缚判据的符号。

## 复算

在本目录运行 [multiple.py](multiple.py)，需要 Python 3.10 以上版本和 NumPy。默认只读复算和比对两张表，数值绝对容差为 $10^{-10}$。显式添加 `--write` 才会重建两表并回读。

```powershell
python -X utf8 -B .\multiple.py
```

- [slater.csv](slater.csv) 覆盖 $m=2,3,4,6,8,16,32,64,128$ 中 $m\ge k$ 的 33 组样本。
- [continuum.csv](continuum.csv) 保存各形状的雅可比积分、平均自旋的长度和两组网格所得的经典静电能。

## 从轨道旋量到缺电子密度

令 $t=x_3$，$\varphi$ 是方位角，$u=\sqrt{(1+t)/2}$，$v=e^{-i\varphi}\sqrt{(1-t)/2}$。这里的 $(u,v)$ 已取过复共轭。表中各形状的旋量都写作 $A=(u^k,F)^{\mathsf T}$。两分量没有公共射影零点，因为 $u=0$ 时 $F=v^k$。

| 形状 | $F$ |
|---|---|
| axial2，axial4 | $v^k$ |
| skew2 | $v^2+(1+2i)u^2/5$ |
| skew3 | $v^3+(1+2i)u^2v/6+u^3/4$ |

写 $A=\sum_r A_r u^{k-r}v^r$。把 $\operatorname{Sym}^{m-k}\mathbb C^2$ 的第 $j$ 个归一化基矢映到
$$
 \sum_{r=0}^k\sqrt{\frac{\binom{m-k}j}{\binom m{j+r}}}\,
       |j+r\rangle\otimes A_r .
$$
用 QR 分解取这些列的正交基，填满后得到秩 $M-k$ 的投影 $\Pi$，其中 $M=m+1$。令 $G_m$ 是 $\Pi$ 在相干轨道上的 $2\times2$ 矩阵，$\rho_m=M(1-\operatorname{tr}G_m)$。脚本将 $\Pi$ 的各条对角带分别转换成方位角的 Fourier 分量，再还原 $G_m$。在 $M$ 个 Gauss–Legendre 节点、$2m+1$ 个等距方位角和两个极点上逐项核对
$$
 G_m=\left(1-\frac{\rho_m}{M}\right)\frac{AA^\dagger}{A^\dagger A},
 \qquad \rho_m\ge0,\qquad \int \rho_m\,d\sigma=k,\qquad
 d\sigma=\frac{d\Omega}{4\pi}.
$$
其中总量还用 $H=I-\operatorname{tr}_{\rm spin}\Pi$ 的迹核对。自旋矩阵的最大逐项误差小于 $2\times10^{-15}$，积分所得总量与 $k$ 相差小于 $4.1\times10^{-14}$。

令 $w=A^\dagger\boldsymbol\sigma A/(A^\dagger A)$。无符号面积雅可比为
$$
 J_w=\frac{|\det(\partial_u A,\partial_v A)|^2}{k^2(A^\dagger A)^2}.
$$
脚本另在 221 个点直接对 $w$ 求导，核对 $w\cdot(\partial_t w\times\partial_\varphi w)=J_w$。源球在 $(t,\varphi)$ 下的有向面积元是 $-dt\wedge d\varphi$，因此场的拓扑次数为 $-k$。以 skew2 为例，$J_w$ 只有南北两极两个零点，却随赤道上的方位角变化，转动坐标也不能使它轴对称。

`rho_sample_error` 是上述有限网格上 $|\rho_m-J_w|$ 的最大值，不给出全球误差上界。`p_m` 和 `p` 分别为 $2|\langle\mathbf S\rangle|/M$ 和 $|\int w\,d\sigma|$。

## 库仑能的两种计算

按[Slater 能量分解](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E7%A8%80%E9%87%8A%E7%94%B5%E8%8D%B7%E7%9A%84%E8%83%BD%E9%87%8F.md)，定义
$$
 C_m=\frac{M}{\sqrt{2m}}{\rm B}(m+1,\tfrac12),\qquad
 W_m=H_m(N)/g-\frac12\big(\sqrt{2/m}\,N^2-C_mN\big).
$$
表中 `scaled_energy` 等于
$$
 \sqrt{2m}\left(\langle W_m\rangle-\frac{kC_m}{4}\right)
 =\underbrace{\iint\frac{(\rho_m(x)-k)(\rho_m(y)-k)}{|x-y|}
       \,d\sigma(x)d\sigma(y)}_{\text{直接项}}
   +\underbrace{\sqrt{2m}\left(X_m^{\rm ex}-\frac{kC_m}{4}\right)}_{\text{交换修正}}.
$$

直接项按球谐阶数 $\ell=1,\ldots,m$ 求和。每阶先对 $\rho_m$ 的第 $q$ 个 Fourier 分量按 $dt/2$ 积分，权为 $\sqrt{(\ell-q)!/(\ell+q)!}\,P_\ell^q(t)$，再把所得复数的模平方按 $q=0,\ldots,\ell$ 相加，$q>0$ 的项计两次。两因子相乘后是次数至多 $2m$ 的多项式，高斯求积已足够。改用 $J_w$ 时，经典积分的两组网格分别用 128 和 192 个纬度节点，257 和 385 个方位角，分别截到 $\ell=80,128$。两次结果之差小于 $5\times10^{-14}$，这项比较只反映两次求积的一致性。

另一路按轨道 Casimir 算符 $\mathcal L B=\sum_i[J_i,[J_i,B]]$ 分解 $H$ 和 $\Pi$。记 $H_\ell,\Pi_\ell$ 为本征值 $L_\ell=\ell(\ell+1)$ 的投影分量。利用相干态重叠核 $M[(1+x\cdot y)/2]^m$ 的球谐本征值，同一阶的直接项等于
$$
 \frac M{2\ell+1}\left(\prod_{j=1}^{\ell}\frac{M-j}{M+j}\right)
        \|H_\ell\|_{\rm HS}^2 .
$$
两路逐阶最大差小于 $7.7\times10^{-13}$。再复用[单电荷脚本](../conformal/conformal.py)的单波能量 $E_\ell/g$，计算
$$
 X_m^{\rm ex}=\frac12\sum_\ell(E_\ell/g)\|\Pi_\ell\|_{\rm HS}^2,
 \qquad D_m=\sum_\ell L_\ell\|\Pi_\ell\|_{\rm HS}^2
           =\sum_i\|[J_i,\Pi]\|_{\rm HS}^2.
$$
表中 `exchange` 及 `lower`、`upper` 给出 $X_m^{\rm ex}$ 及[多体实现第 4 节](../../复核/任意有理纹理的多体实现.md)的双侧界。用三个角动量矩阵直接取交换子，算得的 $D_m$ 与按阶求和相差小于 $6.2\times10^{-12}$。

[单电荷恒等式](../conformal/README.md)不能直接推广成 $kM-D_m=\|H\|_{\rm HS}^2$。例如 axial2 在 $m=k=2$ 时只有一个占据态 $(|0,\uparrow\rangle+|2,\downarrow\rangle)/\sqrt2$。其轨道角动量均值为零，故 $D_m=2\langle\mathbf J^2\rangle=4$。此时 $kM-D_m=2$，而 $H=\operatorname{diag}(1/2,1,1/2)$ 给出 `hole_HS2` 为 $3/2$。

对 $m\le8$ 的 17 个样本，分别将 $\Pi$ 和 $I-\Pi$ 代入 [check.py](../check.py) 构造的原始两体库仑矩阵元，用 Wick 收缩独立计算直接项和交换项。两种电荷符号共 34 次比较，放大后的总能量最大绝对差小于 $3.9\times10^{-14}$。

## 累计轨道投影的差分矩阵

另按[累计轨道投影的角动量分布](../../复核/累计轨道投影的角动量分布.md)核对每个尺寸的全部阶数。记 $b_i$ 为第 $\ell$ 阶实归一对角球张量的第 $i$ 个对角元，$0\le i<m$，$1\le\ell\le m$。脚本以差分与累加分别构造
$$
 U_{i\ell}=\sqrt{\frac{(i+1)(m-i)}{L_\ell}}(b_i-b_{i+1})
 =\sqrt{\frac{L_\ell}{(i+1)(m-i)}}\sum_{j=0}^i b_j .
$$
两种构造的最大差小于 $4.8\times10^{-14}$。核对 $U^{\mathsf T}U=I$，再独立对角化 $\mathcal L$ 在第一条上对角带的限制，所得基与 $U$ 的列逐一相符，允许每列差一个符号。取 $T_{ii}=(M-2i-2)/M$，核对 $U^{\mathsf T}TU$ 的全部矩阵元。除相邻项外其余为零，且
$$
 \big|(U^{\mathsf T}TU)_{\ell-1,\ell}\big|
 =\frac1M\sqrt{\frac{(\ell^2-1)(M^2-\ell^2)}{4\ell^2-1}},
 \qquad 2\le\ell\le m .
$$
正交性、基底重叠绝对值与三对角矩阵这三项核对的最大逐项误差均小于 $1.6\times10^{-13}$。
