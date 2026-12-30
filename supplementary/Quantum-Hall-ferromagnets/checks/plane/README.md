# 电子空穴变换和球面到平面的库仑矩阵元

在磁通 $m=1,2,3,4$ 的球面上，原电子哈密顿量扣去公共能量后，与电子空穴模型的 **68 840 个矩阵元**逐项相合，最大绝对误差小于 $8\times10^{-15}$。在平面上，一个中性对的吸引势下确界为 $-\sqrt{\pi/2}$，恰好抵消两份自能。这里核对[平面束缚问题](../../平面束缚本征态选题.md)中的符号和能量单位，有限矩阵计算不能判定多个净电荷的束缚。

在本目录用 Python 3.10 及以上版本和 NumPy 运行 [plane.py](plane.py)。默认只读复算三表，逐项比较的绝对容差为 $10^{-10}$。加 `--write` 才会重建并回读三表。

```powershell
python -X utf8 -B .\plane.py
```

## 球面上逐项变换

令 $M=m+1$，向下电子和向上空穴分别有 $a,b$ 个，故原电子数 $N=M+a-b$。以 $g$ 为能量单位，记 $V_{ij,kl}$ 为未反对称化的两个电子的轨道矩阵元。空穴用共轭轨道，三种粒子对的矩阵元依次为
$$
 V^{ee}_{ij,kl}=V_{ij,kl},\qquad
 V^{hh}_{ij,kl}=\overline{V_{ij,kl}},\qquad
 V^{eh}_{ij,kl}=-V_{il,kj}.
$$
取 $A_n=4^{-n}\binom{2n}{n}$，$C_m=1/(\sqrt{2m}\,A_{m+1})$，$D_m=M\sqrt{2/m}$。按[球面能量基准](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/007-Quantum-Hall-ferromagnets/%E5%9B%BA%E5%AE%9A%E7%89%A9%E7%90%86%E5%8A%88%E8%A3%82%E4%B8%8B%E7%9A%84%E5%90%8C%E5%8F%B7%E7%94%B5%E8%8D%B7%E6%9D%9F%E7%BC%9A.md)的式 (5)，核对
$$
 \frac{H_m(N)}g-\frac{M(D_m-C_m)}2
 -(N-M)(D_m-C_m/2)
 =\frac{a+b}{2}C_m+\sum_{\alpha<\beta}V^{s_\alpha s_\beta}_{\alpha\beta},
$$
其中 $s_\alpha$ 为粒子种类，同类粒子各自反对称化。若计入 Zeeman 项，$S^z=(M-a-b)/2$，扣去满带的 Zeeman 能后还需加 $\tau(a+b)/2$。

[sphere.csv](sphere.csv) 覆盖 $0\le a,b\le M$ 的全部 86 个扇区。左边用 [check.py](../check.py) 从弦长势求 $V$，再按原电子占据数计算矩阵。行列式中先排向下电子，再排向上电子。将空穴按轨道序号递增排列，作用于满带时先移去序号最大的电子，因此空穴集合 $B$ 带来的基变换符号为 $(-1)^{\sum_{j\in B}j}$。右边由两种粒子各自的单体矩阵 $D_{ik}=c_i^\dagger c_k$ 构造，同种粒子用 $D_{ik}D_{jl}-\delta_{kj}D_{il}$，异种用张量积。计算前将轨道 $j$ 乘以 $e^{0.37\,\mathrm i j^2}$，使漏掉空穴共轭时也能检出误差。

## 固定轨道的平面极限

在球面上取归一化旋量 $(u,v),(u',v')$，令 $y=|uv'-vu'|^2$。相对角动量 $r$ 的最高权多项式为 $(uv'-vu')^r(uu')^{m-r}$。记 $s=m-r$。在固定 $y$ 下对两点共同旋转取平均，$|uu'|^{2s}$ 的平均与 $\sum_{k=0}^s\binom{s}{k}^2(1-y)^k$ 成正比。将两组各 $s$ 个旋量投影到全对称张量时，交换两组中各 $k$ 个位置就给出这一项。于是对 $x>-1$，
$$
 I_s(x)=\sum_{k=0}^s\binom{s}{k}^2\mathrm B(x+1,k+1)
       =\frac{\Gamma(x+1)\Gamma(x+2s+2)}{\Gamma(x+s+2)^2}.
$$
末式用范德蒙德求和。弦长势为 $1/\sqrt{2my}$，故在该角动量上的值为
$$
 v_{m,r}=\frac{I_s(r-1/2)}{\sqrt{2m}\,I_s(r)}
        =\frac{A_r A_{2m-r+1}}{\sqrt{2m}\,A_{m+1}^2}
 \ \longrightarrow\ v_r=\frac{\Gamma(r+1/2)}{2r!}.
$$
在平面上用 $d^2z/\pi$ 和 $\phi_j(z)=e^{-|z|^2/2}\bar z^j/\sqrt{j!}$。令 $u_{\rm rel}=(z-w)/\sqrt2$，势为 $1/(2|u_{\rm rel}|)$。用 $|\phi_r(u_{\rm rel})|^2$ 积分也得到 $v_r$。程序从相对次数 $r$ 开始，在球面上用总角动量降低算符，在平面上用质心产生算符，生成 $i+j=k+l$ 的各组矩阵。小球面上总次数不超过 $m$ 的所有组均与弦长积分核对，误差见 `pair_block_error`。

[limits.csv](limits.csv) 给出 8 个固定矩阵元在 6 个球面上的值，以及两种方法算出的平面值。第二种方法把库仑势作 Fourier 变换，取动量模长 $p$，单位为 $\ell_B^{-1}$。令 $x=p^2/2$，$n=\min(i,k)$，$d=|i-k|$，则
$$
 F_{ik}(p)=\sqrt{\frac{n!}{(n+d)!}}\,x^{d/2} L_n^{(d)}(x),\qquad
 V_{ij,kl}=\int_0^\infty e^{-p^2}F_{ik}(p)F_{jl}(p)\,dp
 \quad(i+j=k+l).
$$
例如 $V_{00,00}=\sqrt\pi/2$，$V_{01,01}=3\sqrt\pi/8$，$V_{01,10}=\sqrt\pi/8$。后两项相减给出同号费米子最低允许相对次数 $r=1$ 的值 $\sqrt\pi/4$。到 $m=4096$ 时，表中 8 个球面值与对应平面值的最大差约为 $2.03\times10^{-4}$。

## 中性对的势能下确界

按[中性对的连续谱](../../复核/平面中性电子空穴对的连续谱.md)式 (4)，吸引势的下界为 $-C_\infty=-\int_0^\infty e^{-p^2/2}dp=-\sqrt{\pi/2}$。可以用一列归一化波函数直接逼近它。对 $0\le t<1$ 取
$$
 \psi_t(z,w)=\sqrt{1-t^2}\sum_{j\ge0} t^j\phi_j(z)\overline{\phi_j(w)}
 =\sqrt{1-t^2}\exp\!\left(-\frac{|z|^2+|w|^2}2+t\bar z w\right).
$$
在 $|\psi_t|^2$ 下，$u_{\rm rel}$ 的边缘密度为 $(1+t)e^{-(1+t)|u_{\rm rel}|^2}$。因此
$$
 \left\langle-\frac1{\sqrt2|z-w|}\right\rangle_{\psi_t}
 =-\frac{\sqrt{\pi(1+t)}}2
 \ \longrightarrow\ -C_\infty .
$$
加回自能与 Zeeman 项后谱底为 $\tau$。$t=1$ 时级数没有有限范数。

[neutral.csv](neutral.csv) 将上式与前 $L=96$ 项重新归一化后的势能比较。截断计算使用矩阵 $-V_{ij,ji}$，由 $2L$ 点 Gauss–Hermite 求积得到。去掉高斯权后，被积函数延拓为次数至多 $4L-4$ 的偶多项式，求积阶数足够。截断前后纯态的迹距离为 $t^L$，吸引势的谱在 $[-C_\infty,0]$ 内，所以期望误差至多 $C_\infty t^L$。程序核对这一界时另留 $10^{-12}$ 的浮点容差。
