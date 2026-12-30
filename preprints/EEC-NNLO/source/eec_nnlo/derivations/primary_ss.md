# 初级辐射平方的双次级测量 · 含整个正虚度区间

沿用 [保持次级动量的减除](primary_sub.md) 的 \(P^2\)、四体树 \(\mathcal B\) 和 [一圈干涉](abrr_virt.md) 的 \(\mathcal H\)。这里的 S 专指次级夸克或反夸克。实图中的胶子在初级线上，两探测器均测量次级对，因而次级系统始终是两体。本页不含 [次级辐射平方](ab_secondary.md) 或同味交换。剥离 \(a^3 C_F^2 T_F n_f\)。只算 \(0<z<1\)。

## 相空间

令 \(t=x_3,\ v=x_4,\ K=t+v,\ h=|t-v|/K\)，交换对称使 \(0<h<1\) 并产生 \(dt\,dv=K\,dK\,dh\)。定义
\[
 u=\frac{zK^2(1-h^2)}4,\quad r=\sqrt{1-z+zh^2},\quad
 K_m=\frac2{1+r},\quad K=K_m\xi,\quad
 S=(1-\xi)\left(1-\frac{1-r}{1+r}\xi\right).
\]
\(\xi\in(0,1)\)。在固定夹角时 \(0<u<(1-\sqrt{1-z})/(1+\sqrt{1-z})\)，两根合并的点对应 \(h=0\)。先用带测量的四体相空间消去 u。测量和 Jacobian 给出
\[
 J\,d\xi\,dh\,d\omega=\frac{KK_m}{2}(u/z)^2\,d\xi\,dh\,
 \frac{dc}2\frac{d\alpha}{2\pi}.
\]
这里 \(c\) 是映射后初级夸克在反冲系的极角余弦，\(\alpha\) 为次级方位。次级静止方向相对于母粒子速度有 \(\cos\theta_*=h/r\)。实际用 \(c=\tanh(\tau\operatorname{arctanh}r)/r\)，\(-1<\tau<1\)，按导数补偿初级传播子峰。

令 \(x=s_{15}/S,\ y=s_{25}/S\)，\(\rho=x+y,\ \beta=x/\rho\)，逆天线方位为 \(\phi\)。减除映射 K 四矢量不变，故对两个测量有同一个 J。全部三阶开区间表达式是
\[
 C^{P}_{SS}(z)=\frac32 B_{SS}(z)
 +\int J\,d\xi\,dh\,d\omega\left\{\frac{\mathcal H}{16}
 +\int_0^1 d\rho\,d\beta\int\frac{d\phi}{2\pi}
 \frac{\rho}{32}\left[S P^2-2\mathcal A(x,y;0)\mathcal B\right]\right\}.
\]
第一项用 [nlo_ss.md](nlo_ss.md) 的闭式，并和直接带 J 的树级数值积分核对。取 \(\beta=b/2\) 只算半域时，初级交换给 2，正好消掉 \(d\beta=db/2\) 的系数。未对任何腿强加额外分离切。

固定 u 时，初级胶子的软共线抵消在 primary_sub.md 已证明。对 u 趋零，这个 SS 测量与其他测量有本质差别。\(z\) 远离两个端点时两个次级方向不可能同时属于同一共线簇。进一步，在任何事件上 \(x_3x_4=u/z\)，故对支集在内部的测量至少多一次 u。质量为 \(\sqrt u\) 的母粒子在软并共线区域的奇性只有对数型，费米子劈裂端点本身无软 eikonal 极点。具体地，先在固定 u 取衰变方位的平均，正的操作记 \(T_{34}\)。归一化次级张量满足 \(0\le G(n)\le3\mathbf1/2\)。对内部有界权，测量后的密度绝对值可界为常数乘 u 倍的同动量包容衰变权。初级单未分辨已由天线与形状因子合并，剩下的母线软共线幂次是 \(dE/E\) 和 \(d\theta^2/(\theta^2+u/E^2)\)，多重共线可另选两条不变量与一个有界比值，给同样的对数次数界。虚图可有额外对数。由此在 \(du/u\) 下该测量对 u 零点可积，母粒子未切开时没有这一对。此论证用于内部支集和幂次判断，未给出每个拆分后张量单项的绝对界或浮点误差界。对 \(P\) 的其余测量，这个能量抑制不成立。

## 消去两个方位角

src/primary_ss.py 保留两个方位，配对 \(\phi,\phi+\pi\) 降方差。src/primary_ss_reduce.py 用以下代数消去它们。记 \(K^\mu=p_3+p_4,\ E=K/2,\ k=rE,\ n=(p_3-p_4)/\sqrt u\)，\(e^\mu=(k,0,0,E)/\sqrt u,\ m=h/r\)。对任意初级腿 \(i,j\)，
\[
 \langle(n\cdot p_i)(n\cdot p_j)\rangle_\alpha=
 \frac{1-m^2}{2}\left(\frac{p_i\cdot K\,p_j\cdot K}u-p_i\cdot p_j\right)
 +\frac{3m^2-1}{2}(e\cdot p_i)(e\cdot p_j).
\]
对实图张量表逐项应用。减除树的方位依赖只是 \(\cos\alpha\) 的二次多项式，用 \(\pi/4,3\pi/4\) 两点。虚干涉在完成自旋和后也是次级方向的二次型，用三个均匀方位。两种核的这一性质都来自次级两体矢量迹。

令 \(t=\cos\phi\)，唯一依赖 t 的两个独立传播子为 \((p_1+K)^2=A+bt\) 和 \((Q-p_1)^2=C-bt\)。每种至多平方。Wick 表分子中三次内积、二次投影均至多给五次多项式，乘以两个传播子的平方后总次数不超过九。故十个 Chebyshev 节点对清除分母的分子给出精确离散余弦展开。对每个模利用
\[
 \left\langle \frac{\cos(j\phi)}{A+b\cos\phi}\right\rangle=
 \frac{1}{D}\left(\frac{-b}{A+D}\right)^j,\qquad D=\sqrt{A^2-b^2},
\]
二次极点用 \(-\partial_A\)。乘积分母由 \(L=A+bt,\ R=C-bt\) 满足
\[
 \frac1{L^2R^2}=\frac{L^{-2}+R^{-2}}{(A+C)^2}
 +2\frac{L^{-1}+R^{-1}}{(A+C)^3}.
\]
因此实图只余五个连续变量，虚图只余三个。所有平方根取正实值。tests/test_primary_ss.py 检查 15 个内部相点与密集直接方位积分，差除以 \(\max(1,|X|)\) 均小于 \(7\times10^{-13}\)。

## 计算精度

results/primary_ss.json 使用每角 12 套独立 scrambled Sobol，实图 \(2^{15}\) 点，虚图 \(2^{12}\) 点。results/primary_ss_reduce.json 对解析方位核使用另 10 套，实图 \(2^{13}\)，虚图 \(2^{11}\)。两表末列均使用解析树，宽度是组间标准误。九点差最大为 1.86 个合成标准误。半角前者 \(-0.7045673\pm0.0001874\)，后者 \(-0.7043005\pm0.0002761\)。这两条路径共用树张量与 BDK 虚图。未计入深 Gram 消去和极小扇区的双精度系统误差。检查原始扰动和多精度样例见 primary_sub.md。积分尚未全部求成闭式。
