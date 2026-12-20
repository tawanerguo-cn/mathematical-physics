# FAf 裸五体的 GS 与 SS 测量

取 \(Q_{\rm tot}^2=1\)、每单位 \(z=(1-\cos\chi)/2\)、Born 归一，提出 \(a^3 C_F C_A T_F n_f\)，\(a=\alpha_s/(2\pi)\)。用 [电荷偶树](../src/v20na_direct.py)，归一和五体迹见 [abrr](abrr.md)。记初级对 \(P=q+\bar q\)、次级对 \(K=p_3+p_4\)、\(N=p_3-p_4\)，另有实胶子 g。记
\[
 D=P^2,\quad X=2P\cdot K,\quad Y=2P\cdot g,\quad s=K^2,\quad
 t=2g\cdot K,\quad H=2P\cdot N,\quad G=2g\cdot N.
\]
裸实图乘 \(s^\nu t^\delta\)，先取 \(\delta\) 的负幂与常数，再取 \(\nu\) 的负幂与常数。GS 含 \(g3,g4\) 两对，SS 是 \(34\) 一对。以下全在四维，未加任何匹配或减项。

[半角计算](../results/v20nags_half.json) 的最后一组有限和给出

|测量| \(\delta^{-1}\nu^0\) | \(\delta^0\nu^{-1}\) | 常数 | 前一组与末组常数之差的绝对值 |
|---|---:|---:|---:|---:|
|GS|0|1.58137949|−7.582320|0.000104|
|SS|−0.36000444|0|2.321008|0.000014|

两个常数合计约 \(-5.2613\)。换阶变化、留数偏差均为诊断，未取得严格尾界。

## 先积初级两体

[球面程序](../src/v20nags.py) 取 \(A=2q\cdot K,\ u=2q\cdot g,\ C=2q\cdot N\)，另三量分别为 \(X-A,Y-u,H-C\)。将 \(A,u\) 固定，C 只剩平面反射的两支。置
\[
 L=XYt-Dt^2-sY^2,\quad M=X^2-4Ds,\quad B=XY-2Dt,\quad U=u-Y/2,\quad V=A-X/2,\quad J=tX-2sY .
\]
在 P 静系，\(U,V\) 的三维空间系数 Gram 矩阵为
\(\frac14\left(\begin{smallmatrix}Y^2&B\\B&M\end{smallmatrix}\right)\)。
把 \(C-H/2\) 投到这两维并用单位向量的定长约束，得到
\[
  2LC=\mathcal P\pm\sqrt{\mathcal V},\qquad
  \mathcal P=HL+(HJ-MG)U+(HtY+BG)V,
\]
\[
  \mathcal V=(4sL-t^2H^2+2JHG-MG^2)
  (DL-MU^2+2BUV-Y^2V^2).
\]
树的多项式部分及除以 \(t^2-G^2\) 的部分都至多含 \(C^3\)。故只需 \(1,\mathcal P,\mathcal P^2+\mathcal V,\mathcal P^3+3\mathcal P\mathcal V\)，另除相应的 \(2L\) 幂。

余下角积分的分母为 \(u,Y-u,s+A,s+X-A,s+t+A+u,s+t+X+Y-A-u\)。用 [三方向递推](v20ab.md) 约到十个标量函数，光状端点按单位极角作有限部。原 FAf 树在 \(q\parallel g\) 无对数留数，因为这一并腿只能给 \(C_F^2 T_F n_f\)。两端和两种顺序须先用同一截断，线性有限部可逐项使用。

记 \(E=X+2s+t,\ y=Y+t,\ k=t/y,\ Z=H+G,\ j=G/t\)。定义
\[
  \mu_a=(E-ky)/2,\quad \mu_b=(E+y)/2,\quad
  a=s(1-y),\quad b=s+ky,\quad c_+=[s+(1-y)b]/2,\quad c_-=2\mu_a\mu_b-c_+,
\]
\[
  A_0=[s+k(1-E)]/(1-k),\quad B_0=(E-s-k)/(1-k),\qquad
  f_i(q)=\sum_{m\ge0}(1-q)^m/(2m+2i+1).
\]
十个函数的顺序如下。名称沿用 [精确分子表](../results/v20nags_sphere.json.gz)。

* const 为 1。L1713、L1714、L1729、L1730 分别为
\(\ln[(A_0-ky)^2/a],\ln[B_0^2/a],\ln[A_0^2/b],\ln[(B_0+y)^2/b]\)。
* S13、S29 为 \(f_0(a/\mu_a^2)/\mu_a,\ f_0(b/\mu_b^2)/\mu_b\)。程序把前两项 Taylor 和移入 const，再评估 \(f_2\)，从系数中消去静止极限的假极点。
* J131291、J131301 为 \(f_0(ab/c_\pm^2)/c_\pm\)，依次取同向、反向。J131292 为
\[
  \frac{\mu_b}{c_+ b}+\frac{\mu_a-\mu_b a/c_+}{c_+^2} f_1(ab/c_+^2).
\]

表中每行是 \([(i,h,l,\text{name}),P,Q]\)，表示 \(H^h G^l P/(Q(t^2-G^2)^i)\) 乘该标量函数。多项式项按 X、Y、s、t 指数及有理系数分子和分母存储。

## 次级测量的分片

[自旋换基](../src/v20nags_proj.py) 代入 \(H=Z-G\)，按 \(j^2-1\) 做除法。每个标量函数的系数都成为
\[
 A(Z,j)+\frac{B(Z,j)}{1-j^2},\quad A=a_0+a_1 Z^2+a_2 Zj+a_3j^2,\quad
 B=b_0+b_1 Z^2+b_2 Zj+b_3Z^3j .
\]
令 \(R=\sqrt{E^2-4s},\ Z_c=E-2s/k\)。在 K 静系对次级方向取均匀球面，Z、j 的空间系数长度为 R、1，内积为 \(Z_c\)。十个系数都满足有理函数恒等式
\(B(Z_c,1)=B(-Z_c,-1)=0\)，程序逐个检验。写
\[
 M(v)=b_1(v+Z_c)+b_2+b_3(v^2+v Z_c+Z_c^2),\qquad B(v,1)=(v-Z_c) M(v).
\]
这会将环上表观发散的倒数化成符号函数。下列两个投影在 [环程序](../src/v20nags_ring.py) 中实现。

五体测度已含 \(1/32\) 的树，另乘归一两体角平均和 \(ds\,dD\,dE\,dy=ds\,dE\,dk\,y\,dy\)。取
\[
 E=T(1+\gamma),\quad s=T^2\gamma,\quad k=TW,\quad
 y=h y_*,\quad y_*=(1-T)(1-T\gamma)/(1-k),\quad \gamma<W<1.
\]
这里 \(T,\gamma,h\) 都在零一之间。测量分组后的公式均另乘 \(s^\nu(ky)^\delta\)。

### SS

令 \(0<x<1/(1+\sqrt{1-z}),\ \bar x=(1-x)/(1-zx),\ \gamma=zx\bar x\)。两能量为 \(Tx,T\bar x\)，取 \(Z=T(\bar x-x)\ge0\)，交换已计入。对固定 Z 有
\(\langle j\rangle=Z_c Z/R^2,\quad
 \langle j^2\rangle=\langle j\rangle^2+(R^2-Z^2)(R^2-Z_c^2)/(2R^4)\)。
利用 \(\langle(1\mp j)^{-1}\rangle=R/|Z\mp Z_c|\)，将系数换为
\[
 \langle A\rangle+\frac R2[\operatorname{sgn}(Z-Z_c) M(Z)+\operatorname{sgn}(-Z-Z_c) M(-Z)] .
\]
因此 W 分成 \((\gamma,zx),(z\bar x,1),(zx,z\bar x)\) 三段。每段取仿射 q 坐标，长度记作 \(\Delta W\)。相乘的测量和测度为
\[
 dT\,dx\,dq\,dh\quad
 \frac{T^5(x\bar x)^2}{1-zx}\Delta W\,y y_* .
\]
特别地，最后一段的 \(\langle A\rangle+RZ(b_1+b_3Z_c)\) 在小 x 时有大数相消。[整数代换](../src/v20nags_poly.py) 先清到同一分母，乘入 \(\bar x-x\) 并合并分子，再转为节点表。

### GS

令 \(r=(E+Z)/2,\ r_*=k/z,\ j=2r/r_*-1\)。角条件在次级方向球面留下一个圆周，其上
\[
 K_0=zE+(1-2z)k,\quad J_0=4z(1-z)[k(E-k)-s],\quad
 N_0^2=K_0^2-J_0,\qquad
 r=\frac{s}{N_0^2}(K_0+\sqrt{J_0}\cos\varphi).
\]
定义 \(\mu_i=\langle r^i\rangle,\ i=0,\ldots,4\)。只用 \(\cos^2,\cos^4\) 的 \(1/2,3/8\) 两个矩。写 \(B(2r-E,2r/r_*-1)=\sum_{l=0}^4 B_l r^l\)，\(Q=k^2-zEk+zs\)。由 \(\langle(1-r/r_*)^{-1}\rangle=kN_0/|Q|\)，带 \(r^2\) 的系数为
\[
 \langle r^2 A\rangle-\frac{r_*^2}{4}
 \sum_{l=0}^4 B_l\sum_{i=0}^l r_*^{l-i}\mu_i
 +\frac{r_*^2}{2z}\operatorname{sgn}(Q)N_0 M(2r_*-E).
\]
令 \(\gamma=wv,\ W=w+z(1-w)(1-v)\)，则 \(N_0=T[(1-z)w+zv]\)。映射的 Jacobian 与角 delta 中的分母约去，测量和测度合计为
\(dT\,dw\,dv\,dh\ T^2(1-\gamma)y^2 y_*\)。

置 \(p=w/(1-w),\ q=v/(1-v),\ e=1-z\)。Q 的符号等于
\[
 e(1+q)^2p^2+z[e+(1-2z)q]p-z^2q
\]
的符号。以唯一正根 \(p_c\) 分片，\(w_c=p_c/(1+p_c)\)。取 \(v=l(2-l)\)，则 \(w_c\) 在 \(l=0,1\) 都是一阶消失，半角时 \(p_c=2q/(1+\sqrt{1+8q(1+q)^2})\)。正区 \(w=w_c+(1-w_c)d\)，按 \((l,d)=(r_0,r_0 u),(r_0u,r_0)\) 分两图。负区 \(w=w_c u,\ l=r_0\)。这里 \(r_0,u\) 各在零一之间。

## 留数、有限和与复算

在开角上，FAf 的孤立 \(gq\)、\(gQ\) 并腿只有可积干涉。两条次级腿合并产生 \(ds/s\)，软胶子产生 \(dy/y\)。GS 的能量权消去软胶子极，SS 的角条件使两条次级腿合并时至少有一条腿的能量趋零。三共线 \(g34\) 在两张测量中均包含被测对，固定开角排除了三条硬腿同时共线。若 \(q34\) 三共线而胶子保持分离，合并的硬夸克分支颜色为 \(C_F T_F n_f\)，乘三体为 FFf。双软 \(34\) 的 GS 或 SS 各带至少一阶软权。于是 GS 只有次级质量单极，SS 只有软胶子单极。

GS 的留数是 [四体树](v4b.md) 的双胶子探测对 \(G_A\) 乘 \(2\times2/3\)。2 选出分裂母腿，\(2/3\) 是归一分裂核积分。[独立四体求值](../src/v20nags_pole.py) 先积未测初级球面，半角为 \(1.58137833214\)。SS 留数由 [色偶极](v11col.md) 给出，四体 \(D_q\) 的 SS 权乘
\[
 2\left[\frac12\sum_{i=1,2\,;\,j=3,4}\ln s_{ij}-\ln D-\ln s\right].
\]
这是因为无质量偶极的方向积分有限部给 \(2\ln z_{ij}\)，各腿的能量对数随色关联逐腿相消。[直接方位矩](../src/v20nags_soft.py) 得 \(-0.36000327\)，[完整软项](../results/v20nasoft.json) 给 \(-0.360003364\)。这些参考量没有用于调整五体求和。

一个可按轴计算的收敛级数如下。对 GS 先令 \(\delta=0\) 并记 \(\eta=\nu\)，对 SS 取 \(\nu=0,\eta=\delta\)。记 x 为变换后的 Mellin 轴坐标，GS 用 \(r_0\)，SS 用 h。调节量为 \(x^{m\eta}U^\eta\)。把密度乘雅可比和 x 后记作 F。余下三个方向统记为 v。

先把 v 限制在 \([\epsilon,1-\epsilon]^3\)，x 的上端取 \(b=1-\epsilon\)，只把 \(x=0\) 的奇异端留在区间内。对固定的正 \(\eta\)，在 x 轴上的正弦平方节点、v 的三个 Gauss 节点组上取
\(F(x,v) U(x,v)^\eta\)。若 x 轴归一到 \([0,1]\) 的 Lagrange 基为 \(L_j(u)=\sum_l c_{jl}u^l\)，该轴的权是
\[
 b^{m\eta}\sum_l\frac{c_{jl}}{l+m\eta}.
\]
其它三轴用普通 Gauss 权。令此有限和为 \(I_{n,\epsilon}(\eta)\)。固定 \(\epsilon,\eta>0\) 时，合并后的 F 在 \(x=0\) 有有限极限，除解析项外最多剩正幂乘一次对数。这里 \(\ln x\) 的零阶系数会消失，GS 的质量面上若另有对数留数，来源只能是初级腿与 K 的共线极，在四体 \(G_A\) 中这两个留数均为零。SS 的软面有固定的正 s 和紧内区方向。其余端点已由 \(\epsilon\) 隔开。因此插值在 x 上一致收敛，正幂对数可用任意小于该幂的 Hölder 指数估计，三轴 Gauss 权为正。对基阶 \(n_0\) 取
\[
 I_\epsilon(\eta)=I_{n_0,\epsilon}(\eta)
 +\sum_{j=0}^\infty\left[I_{2^{j+1}n_0,\epsilon}(\eta)-I_{2^jn_0,\epsilon}(\eta)\right].
\]
同样对 \(\epsilon_j=2^{-j-2}\) 作初值加相邻差，得到 \(I(\eta)\)。这一步的收敛来自正调节下的绝对可积性。前述两次级数按写出的次序取极限。

也可直接对 \(\eta\) 取极点与常数。严格的逐次极限可用 \(\eta_j=2^{-j}\) 作初值加相邻差，分别作用在
\[
 2\eta_j[I(\eta_j)-I(2\eta_j)],\qquad
 2I(2\eta_j)-I(\eta_j).
\]
原积分的亚纯延拓可由上述代数和对数投影逐角点得到。取 \(1-v=(1-l)^2\) 后 \(p_c\) 在两个端点有收敛的幂展开。单线和双线母函数在 \(\chi=1\) 可去，在 \(\chi=0\) 只有一次对数。对正分母及对数自变量按 [四体图册的扇区法](v20ab_hps.md) 共同单项化，各轴幂为整数加 \(\eta\) 的非负整数倍。逐项减掉 Taylor 首项即可延拓，表观幂极须用相同的调节量和坐标合并。由于完整积分在原点只有单极，最后一层的相邻差为 \(O(2^{-j})\)。

[半角实算](../src/v20nags_sum.py) 直接在全区间有限和的权上展开 \(\eta\)。轴坐标取 \(u=x/[\beta+(1-\beta)x]\) 后再取 \(u^2/[u^2+(1-u)^2]\)，质量写作 \(x^m U\)，GS 为 \(m=4\)，SS 为 \(m=2\)。在 [半角节点](v20ab_half.md) 上，留数、常数的有限和为
\[
 \sum_j F_j c_{j0}/m,\qquad
 \sum_j F_j\left[\sum_{l>0}c_{jl}/l+c_{j0}\ln(U_j)/m\right].
\]
其余三轴用幂映射后的 Gauss 多项式矩。各图的角对数直接在节点上计算。未显式提出的次领先对数及多轴重叠边界会影响收敛速度。表中最后两组分别为每轴 26、28 阶，\(\beta=0.94,1\)，非 Mellin 轴幂为 1.9、2。上述逐次极限不要求把三层指标同步增长。程序采用同步截断，未由逐次极限推断这组数值的尾界。

[五个分支的直接检查](../results/v20nags_check.json) 从原始张量重做主球面和次级环的角求积。每支一个内点，与化简和相比最大 \(|a-b|/(1+|b|)\) 为 \(8.68\,10^{-11}\)。这项检查覆盖角函数和分支，使用同一外层相空间。独立的两个极点检验另覆盖了外层相空间的权重。

在项目目录将 build/lib、src 加入 PYTHONPATH，并把 OPENBLAS_NUM_THREADS 和 OMP_NUM_THREADS 设为 1。前两步重建精确分子，随后生成可重建的半角节点表及结果。从 Python 调用 v20nags_sum.spectrum(z,n) 可在其它开角生成分子表并返回两组留数和有限和，z 建议用简短十进制或有理数字符串。分子表按角缓存。另在 1/4 和 3/4 对每个分支的十个自旋投影逐一与直接圆周平均对照，[两组检查](../results/v20nags_angles.json) 最大归一化差为 5.68×10⁻¹¹。再用[完整节点表](../results/v20nags_angles_full.json)与有理系数直接特化作同样的比较，最大归一化差为 (4.34\times10^{-15}\)。

### 两个非半角的留数和有限和

在 [1/4](../results/v20nags_1_4.json)、[3/4](../results/v20nags_3_4.json) 分别取每轴 18 和 26 阶，径向尺度依次为 0.94 和 1，各轴幂均为 2。GS 的留数来自 \(\nu^{-1}\)，SS 的留数来自 \(\delta^{-1}\)。留数差为五体 26 阶减去单独计算的双胶子 96 阶或四夸克软流 48 阶参考值。

|z|测量|18 阶常数|26 阶常数|26 阶留数|留数差|
|---|---|---:|---:|---:|---:|
|1/4|GS|−28.601362|−28.599620|4.95022559|−0.00000304|
|1/4|SS|2.068355|2.068550|0.11696605|0.00000024|
|3/4|GS|0.407646|0.409821|0.15623853|0.00000810|
|3/4|SS|2.116395|2.116433|−0.45697058|−0.00000190|

26 阶两项常数之和在这两个角分别为 −26.53107、2.52625。两档之间分别变化 0.00194 和 0.00221。第二个角的 GS 项换阶变化最大，尚不能把最后几位当作稳定数值。

### 复算

~~~powershell
python src/v20nags.py
python src/v20nags_proj.py
python src/v20nags_tables.py ss gs
python src/v20nags_poly.py s0 s1 s2 g0 g1
python tests/v20nags_check.py
python tests/v20nags_angles.py
python src/v20nags_half.py
python src/v20nags_half.py 1/4 3/4
python tests/v20nags_angles.py --tables
~~~


