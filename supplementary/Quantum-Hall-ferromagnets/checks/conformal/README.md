# 共形变形的能量与磁化核对

取[单电荷纹理第 7 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E5%8D%95%E7%94%B5%E8%8D%B7%E7%9A%84%E7%90%83%E9%9D%A2%E8%87%AA%E6%97%8B%E7%BA%B9%E7%90%86.md)的 Slater 行列式。以 $r=0.8$ 为例，极限静电能为 $0.598550$。在 $m=1024$ 时，直接项已经达到 $0.596022$，扣除 $C_m/4$ 后的交换项仍贡献 $-0.038326$，故[静电尺度](../../静电尺度选题.md)上的总能量为 $0.557697$。这里及下表的两项都已乘 $\sqrt{2m}$。

| $m$ | $2\langle S^z\rangle/M$ | 直接项 | 交换修正 | $\mathcal E_m$ |
|---:|---:|---:|---:|---:|
| 16 | 0.627009 | 0.464951 | −0.250996 | 0.213956 |
| 64 | 0.631680 | 0.559989 | −0.145446 | 0.414543 |
| 256 | 0.632008 | 0.588536 | −0.075829 | 0.512707 |
| 1024 | 0.632029 | 0.596022 | −0.038326 | 0.557697 |
| 极限 | 0.632031 | 0.598550 | 0 | 0.598550 |

这些数值检验试探族的归一化、能量分解和对应的经典变分问题。有限球上算的是 $S^z$ 的期望值，试探态一般含多个磁化扇区。这里不据此推断固定 $S^z$ 的最低能量，也不检验全多体空间的下界。

## 复算

在本目录用 Python 3.10 以上版本和 NumPy 运行 [conformal.py](conformal.py)。默认逐项重算并比对下列三张表，不写文件。只有显式加 `--write` 才会重建这三张表。复用上一级 [check.py](../check.py) 的两体矩阵元、单线程设置和 CSV 比较，绝对容差为 $10^{-10}$。

```powershell
python -B .\conformal.py
```

- [slater.csv](slater.csv) 保存 $m=2^j$、$0\le j\le10$，$\lambda=1,1/2,1/4,1/9$ 的 44 个样本。`direct`、`exchange_shift`、`scaled_energy` 是上表最后三列。`half_H1`、`lower_H1`、`upper_H1` 是放大和扣除前的连通项及其两个界。
- [continuum.csv](continuum.csv) 保存 12 个形变参数下两种积分所得的 $C$ 和 $dC/dp$。
- [magnetization.csv](magnetization.csv) 保存 9 个场强下的驻点、磁化、静电能及 $C-hp$。

## 缺电子密度和磁化

令 $M=m+1$，$N=m$，$z=(1-x_3)/2$，$t=x_3$，$\lambda=(1-r)/(1+r)$。第 7 节式 (19) 的两个占据振幅为 $\sqrt{t_k}$ 和 $-\sqrt{1-t_k}$，其中
$$
 t_k=\frac{\lambda(m-k)}{\lambda(m-k)+k+1},\qquad
 t_{-1}=1,\quad t_m=0,\quad h_k=t_{k-1}-t_k .
$$
因此用球面概率测度计的缺电子密度和归一化自旋分别为
$$
 \rho_m(t)=M\sum_{k=0}^{m}h_k\binom{m}{k}z^k(1-z)^{m-k},
 \qquad p_m=\frac{m-2\sum_{k=0}^{m-1}t_k}{M}.
$$
写 $d_\lambda(s)=\lambda(1-s)+s$。精确地有
$$
 M h_k=\frac{\lambda}{d_\lambda(k/M)d_\lambda((k+1)/M)} .
$$
固定 $0\le r<1$，二项分布的均值和方差给出 $\rho_m(t)=J(t)+O_r(1/m)$，其中 $J(t)=(1-r^2)/(1-rt)^2$。表中 `rho_sample_error` 只记录两极和 $m+1$ 个高斯节点上的最大偏差。

把占据投影夹在相干轨道之间，得到自旋矩阵 $(1-\rho_m/M)(I+n\cdot\boldsymbol\sigma)/2$，其中
$$
 n(x)=\frac{(-\sqrt{1-r^2}\,x_1,-\sqrt{1-r^2}\,x_2,r-t)}{1-rt}.
$$
这是因为相邻两轨道的相干振幅比与 $\sqrt{(1-t_k)/t_k}$ 相乘后，轨道指标恰好消去。小球面上直接用复相干态检验了自旋矩阵，包括两个极点和三个不同的方位角。记 $\langle f\rangle=\frac12\int_{-1}^1 f(t)\,dt$，则
$$
 \langle t\rho_m\rangle=\frac{M}{m+2}p_m,\qquad
 p=\langle n_3\rangle=\langle tJ\rangle
   =\frac1r-\frac{1-r^2}{r^2}\operatorname{atanh}r ,
 \qquad p(0)=0 .
$$
第一式用第 $k$ 个轨道的平均高度 $(m-2k)/(m+2)$ 即得。$p_m$ 也正是 $n_3(1-2z)$ 在 $[0,1]$ 上分 $M$ 等份的梯形求积值。

## 直接项与交换项的独立计算

依[稀释电荷第 3 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E7%A8%80%E9%87%8A%E7%94%B5%E8%8D%B7%E7%9A%84%E8%83%BD%E9%87%8F.md)，设占据投影为 $\Pi$，$X_m=\langle\Pi,\mathscr H_1\Pi\rangle_{\rm HS}/2$，则
$$
 \mathcal E_m=\sum_{\ell=1}^{m}\langle \rho_m P_\ell\rangle^2
                  +\sqrt{2m}\,(X_m-C_m/4).
$$
球谐加法公式对两个方位角取平均只留下 $P_\ell(t)P_\ell(t')$。这里没有额外的 $2\ell+1$ 或 $1/2$。脚本用 $m+1$ 点 Gauss–Legendre 求积，足以积分次数至多 $2m$ 的乘积。另把轨道矩阵按 $\mathcal L B=\sum_i[J_i,[J_i,B]]$ 分解。若 $v_\ell$ 是其对角带上本征值 $\ell(\ell+1)$ 的实单位本征向量，则同一个矩等于
$$
 \frac{M}{2\ell+1}\,v_\ell(0)\sum_k v_\ell(k)h_k .
$$
这里 $v_\ell(0)$ 来自北极轨道投影，旋转到高度 $t$ 后其轴对称分量乘 $P_\ell(t)$。两路在全部样本及全部 $\ell$ 上的最大绝对差小于 $2.3\times10^{-12}$。

交换项只需对角带和两条相邻带。记 $L_\ell=\ell(\ell+1)$，$w_\ell$ 为 $\Pi$ 的四个自旋分块在第 $\ell$ 个轨道角动量分量上的 Hilbert–Schmidt 范数平方之和。用[单自旋波式 (4)](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E5%8D%95%E8%87%AA%E6%97%8B%E6%B3%A2.md)的能量 $E_\ell$ 计算 $X_m=\sum_\ell w_\ell E_\ell/(2g)$。对 $m=1,2,4,8$，另从未反对称化的两体库仑矩阵元直接计算 Hartree 和 Fock 两个收缩，再减去均匀项。四种形变下同时检验了 $\Pi$ 与 $I-\Pi$，共 32 次比较，$\mathcal E_m$ 的最大绝对差小于 $5.0\times10^{-14}$。

### 角动量交换子的有限尺寸恒等式

对这个族有一个精确的简化，
$$
 \boxed{D=\sum_i\|[J_i,\Pi]\|_{\rm HS}^2
   =\sum_\ell L_\ell w_\ell
   =M-\sum_{k=0}^{m} h_k^2 .}
$$
事实上，令 $F_k=k t_{k-1}$。直接通分得到
$$
 t_{k-1}t_k-\lambda(1-t_{k-1})(1-t_k)=F_{k+1}-F_k,\qquad 0\le k\le m .
$$
两端的 $F_0,F_{m+1}$ 都是零。故第 7 节的 $E_-=\lambda\sum_{k=0}^{m-1}(1-t_k)(1-t_{k+1})$ 恰为 $\sum_{k=0}^{m}t_{k-1}t_k$。将其代入 $D=m+2E_--2\sum_{k=0}^{m-1}t_k^2$ 并展开 $\sum h_k^2$ 即得。脚本还在小球面上显式构造三个 $J_i$ 和 $\Pi$，直接取交换子的范数。

### 交换修正为何趋零

单波公式中的概率 $p_{\ell,k}$ 满足 $(k+1)(m-k)p_{\ell,k+1}=[L_\ell-k(k+1)]p_{\ell,k}$。分别乘 $1$ 和 $k$ 再求和，可得
$$
 \mathbb E k=\frac{L_\ell}{m+2},\qquad
 \mathbb E[k(k-1)]=\frac{L_\ell(L_\ell-2)}{(m+2)(m+3)} .
$$
由 $k/2-3k(k-1)/16\le1-4^{-k}\binom{2k}k\le k/2$ 得到脚本所用的两个界
$$
 0\le \frac{C_m D}{4(m+2)}-X_m
 \le\frac{3C_m}{32(m+2)(m+3)}
       \sum_\ell L_\ell(L_\ell-2)w_\ell .
$$
二项式的上界可由相邻比得到，下界只需检查 $k\le3$，此后多项式已非正。

固定 $\lambda>0$ 时，末尾的和至多为 $\|\mathcal L\Pi\|_{\rm HS}^2=O_\lambda(M)$。具体地，令 $Z=(m/2-J_z)/M$。两个对角分块是 $Z/d_\lambda(Z)$ 和 $\lambda(1-Z-1/M)/d_\lambda(Z+1/M)$，非对角分块之一为 $-\sqrt{\lambda}(J_-/M)d_\lambda(Z+1/M)^{-1}$。$J_i/M$ 经一次、两次角动量对易后算符范数仍有界，分母下界为 $\min(1,\lambda)$，对逆矩阵用 $[A,B^{-1}]=-B^{-1}[A,B]B^{-1}$ 即得所需估计。结合 $D=M-\sum h_k^2$，有 $X_m=C_m/4+O_\lambda(1/m)$。当 $r=0$ 时脚本还核对了 $\mathcal E_m=-\sqrt{2m}\,C_m/(4M)$。

## 极限静电能和场强

令 $f=J-1$。第一路积分将 $C(p)=\sum_{\ell\ge1}\langle fP_\ell\rangle^2$ 截至 $\ell=112$。第二路直接用单位球弦长核。固定 $x$，令 $u=|x-y|/2$，$c=1-2u^2$。均匀 $y$ 的径向概率元 $2u\,du$ 与核 $1/(2u)$ 相消。此时 $y_3=ct+\sqrt{(1-t^2)(1-c^2)}\cos\phi$。对 $\phi$ 先积分得到
$$
 \begin{aligned}
 A&=1-rct,\qquad B^2=r^2(1-t^2)(1-c^2),\\
 V(t)&=\int_0^1\left[\frac{(1-r^2)A}{(A^2-B^2)^{3/2}}-1\right]du,\\
 C(p)&=\langle f V\rangle,\qquad
 \frac{dC}{dp}=\frac{2\langle (\partial_r J)V\rangle}
 {\langle(1-t^2)/(1-rt)^2\rangle}.
 \end{aligned}
$$
导数上的因子 2 来自对称的两个电荷因子。两路对每个积分变量都用 192 点 Gauss–Legendre 求积。在表中形变及场强对应的驻点上，静电能的两路差小于 $1.1\times10^{-12}$，斜率差小于 $1.5\times10^{-11}$。这些差值度量两次计算的一致性，不是严格的截断误差上界。

对每个正场强，脚本在 $0\le r\le0.96$ 内二分求解第一路的 $dC/dp=h$，用第二路回代检验，再与步长 $0.005$ 的 193 个网格点比较 $C-hp$。零场取 $r=0$。例如 $h=1,4,16$ 得到的磁化依次为 $0.385508,0.694431,0.866725$。网格上斜率严格递增，这项抽查只覆盖所列区间，不能替代连续变分问题的凸性和端点分析。
