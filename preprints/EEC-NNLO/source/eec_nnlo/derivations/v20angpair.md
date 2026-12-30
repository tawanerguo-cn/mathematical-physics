# 单对面有限部及其与四维双差的匹配

采用 [三图分解](v20angbulk.md) 和 [两种单面](v20angtri.md) 的约定。角图、根和全事件的参考三角形在取面之前确定。测量作用于每项保留的系统。这里的 H5 指 \(H_5=[R_*-{\cal A}]_0\)，非单态色序为 \(F^3,F^2N,FN^2,F^2 f,FN f\)，\(b=-\epsilon\)。以下公式对开区间 \(dz\) 及 C 权 \(6z(1-z)\) 给出同一方案。接触项不在本节范围内。

## 后续计算只需加一次四维双差

把 [原角反项](v20ang.md) 中的纯三体项记为 \({\cal A}_h\)。具体说，把原式中的四体裸树换为对应的三体投影，就得到 \({\cal A}_h\)。令 \(R_+=[b^0]R+b[b^1]R\)，只保留指定的两个系数。将插入记为
\[
 {\cal I}[R]=[b^0]\frac{k}{b^2}
 \left\{(2d_q+2d_g)G_{R_+}+4d_q Q_{R_+}\right\}.
\]
\(R\) 表示四个输入行 \(G_F,G_A,D_q,E_0\)，两组输入的极点相同，先分别截取 \(R_+\) 再作差与先作差再截取等价。记四体原始裸树为 \(B_4\)，三体投影为 \(B_{4*}\)。则
\[
 K=J_2-[{\cal A}_h]_0+{\cal I}[B_{4*}],
 \qquad
 \boxed{H_5-{\cal B}={\cal Q}_{\rm pair,0}
              +{\cal Q}_{\rm tri,0}+K-{\cal I}[B_4]} .
\]
\({\cal B}\) 是 [三图的四维双差](v20angtri.md)，没有维数导数。单态在右边这四项中均为零。若已纳入三体和四体匹配，此处只加 \(H_5\)，切勿再加 \(J_2\) 或 \({\cal A}\)。

### K 的全角 GPL

[生成器](../src/v20angpairgpl.py) 在投影前作有限多项式乘法。令 \(T=T_0+bT_1\) 为三体树，H、A、B 为三边对数。对 \(J\) 取 [双角系数表](../results/v19jets.json) 中 q、g、qq、qg 四行，分别乘
\[
 2e^{2b(H+A-B)},\quad e^{2b(A+B-H)},\quad
 e^{2bH},\quad 2 e^{2bA}.
\]
利用了测量积分中的 \(A\leftrightarrow B\)。从中减去 [hard 行](../results/v20angdirect.json) 的后三阶。恢复 \(B_{4*}\) 用同一表的 insG、insD 两阶，分别乘
\[
 k\{F(2 e^{bH}+2bq)+N(e^{bA}+e^{bB}-e^{bH}+bg)\},
 \quad k f b p ,
\]
其中 \(Y=e^{2\gamma_E b}\Gamma(1+b)^2/[e^{2\gamma_E b}\Gamma(1+2b)]\)，
\[
 (q,g,p)=\frac{Y}{1+2b}
 \left(\frac{b-3}2,-2+\frac{1+b}{2(3+2b)},1-\frac1{3+2b}\right)
 +\frac{2(Y-1)}{b}(1,1,0).
\]
对 \(J\) 与 \(b^2{\cal A}_h\) 的系数多项式之差除以 \(b^2\)，恢复项除以 \(b^3\)。统一乘
\[
 (T_0+bT_1) k e^{b(H+A+B)}
\]
后取常数。J 与 \({\cal A}_h\) 的双极在恢复项之前已相消。以 \(T_0,T_1\) 为基，两个多项式分别有 158、67 个非零单项式。沿用 [三体 GPL 积分](v20hard.md) 对所有排列求和，得到 [328 个有理系数的表](../results/v20angpairgpl.json.gz)。表在 \(u=\sqrt z/(1+\sqrt{1-z})\) 下使用已有的五字母积分器。`enclose(z,digits)` 只为 K 给出 Arb 包围。C 权另在 Dalitz 变量积分，得到 [字母 0、1、2 的 GPL 常数](../results/v20angpairgpl_cm.json)。

[三共线单面](v20angtri.md) 乘硬函数也能消去参数导数。设 [一阶显式基](../results/v17check.json) 为 \(T,Q,H_1,G_1\)，即树、树的 \(\epsilon\) 变化、树乘 H 和树乘 \(A+B\) 的投影。标量系数 \((v_0,v_1)\) 对每个 q 乘
\[
 \left(Tv_0,\ T v_1+(-Q+3H_1+G_1)v_0\right),
\]
对 g 把括号换成 \(-Q-H_1+3G_1\)。第一个分量是单极，第二个是常数。该替换由上述幂次的对数和电荷共轭直接得到。C 权的四个基值为
\[
 4\pi^2-33,\quad 2\pi^2-21,\quad 54-48\zeta(3),\quad
 225/2-120\zeta(3).
\]
[求值程序](../src/v20angpairgpl_eval.py) 对单极也显式使用这些基和 NLO 有限匹配。\({\cal Q}_{\rm pair,-1}={\cal A}_{-1}-J_1-{\cal Q}_{\rm tri,-1}\)。对 K 加回三共线、扣除四体原始插入后，与原来 Cauchy 系数提取的 [九角与 C 权数值](../results/v20angpairgpl_check.json) 比较，\(|\Delta|/(1+|x|)\) 最大为 \(9.29\,10^{-13}\) 与 \(1.69\,10^{-10}\)。两途径共享原始四体网格和三共线普适数值，这个比较只检验硬展开、解析投影及匹配符号。

## 单对面的零阶和一次阶

令 \(t=d_{03}, d_{13}=h=1+t-2\sqrt t\cos\theta\)，保留的其它边均为一。腿 4 与 p 合并，\(p=1,0,3\) 分别对应 A、B、C。用
\[
 (\nu,m,a)=(2,1,6),\ (1,2,6),\ (1,2,3).
\]
\(\nu\) 计入 A 的另一个单面，两者交换两对并交换两个根后相等。a 已除去单面留数中十种标号。记 \(\rho\) 为原五体参考三角形的权，w 为腿 3 到根 0 的归一权，\(E=\prod_0^4 e_i\)。对保留的每一项先在原能量上计算 \(\rho,w\)，再在该项保留系统 I 上算总质量平方 \(H_I\) 和测量 \(M_I\)。在环 \(\mathbb R[b]/b^2\) 中，整个面为
\[
 P(t;b)=a\,\rho w\,\frac{t E^2}{e_p e_4}
 \sum_I\frac{M_I}{H_I^3}
 \left[1+b\{\log(4E^2\sin^2\theta)-1-5\log H_I\}\right]\,{\cal P}_I(b).
\]
\(P_0,P_1\) 表示这两个系数。负一来自 \(k^3/(1+b)\)，归一方位密度的一次项为 \(2\log(2\sin\theta)\)。内方位已经在 \(2+2b\) 维取迹，只余外方位。于是
\[
 \binom{{\cal Q}_{\rm pair,-1}}{{\cal Q}_{\rm pair,0}}
 =\sum_p\nu\int d^4\log e\,\frac{d\theta}{\pi}
 \int_0^2\frac{dt}{t}
 \begin{pmatrix}1&0\\m\log t&1\end{pmatrix}
 \left[\binom{P_0(t)}{P_1(t)}-
 \mathbf1_{t<1}\binom{P_0(0)}{P_1(0)}\right].
\]
四个能量指任意选定一条为一后的四个独立比值。A、B、C 三面端点之和的积分为 \(2(J_0,J_1)\)，便于独立核对。

### 局部核

令 \(x=e_p/(e_p+e_4),y=1-x\)，\(q(x)=2/(1-x)-2+(1+b)(1-x)\)，\(P_q=F(q(x)+q(y))/2\)，\(P_g=N[1/(xy)-2+xy]+f[1-2xy(1-b)]\)，\(d(r)=\exp(-e^{-\gamma_E}r)/r\)。下列树用所属系统裸不变量，均已含自身的标号平均，四体树的母腿类型须保留到乘劈裂核之后。

* 合并后保留四腿，取 \(4P_i B_4\)。若只保留一条女儿，取 \(-4 C_i d(r)B_4\)，r 为被移去女儿与保留女儿的能量比。两种移去法相加。
* 移去一条外腿 l 时，定义
\[
 W=\sum_{ij} c_{ij}\frac{s_{ij}}{s_{il}s_{jl}}
 \exp[-e^{-\gamma_E}(s_{il}+s_{jl})/s_{ij}].
\]
\(c_{q\bar q}=2F-N,\ c_{qg}=N\)。记 \(\Delta(v)\) 为在所有含母腿 i 的项中只将指数内 \(s_{jl}\) 除以 v 后 W 的增量。两女儿合并后保留时，乘三体树的系数在母腿为胶子时为
\[
 -P_g\{W+(\Delta(x)+\Delta(y))/2\}.
\]
母腿为夸克时为
\[
 -\tfrac12\sum_{v=x,y}q(v)
 [FW+(F-N/2)\Delta(v)+(N/2)\Delta(1-v)].
\]
若同时只保留一条女儿，则 D、O 合计给 \(d(r)[C_i W+N\Delta(r)/2]\)。每个系统均用自己的能量。
* 两女儿均移去时给
\[
 -P_g W(P)+N\sum_r d(r)W(e_{\rm kept}).
\]
这里 W 的唯一发射能量分别为 \(P=e_p+e_4\) 或相应单女儿能量，测量只用其它三腿。

[实现](../src/v20angpair.hpp) 逐项以二元数相乘，未作 b 差商。四体 \(gg\) 用原消幂分子，四夸克用 [自动生成](../src/v20angpair_gen.py) 的 D、E 核。对原始五体迹已有 [未积分验证](../results/v20angface.json)，再按同一参考坐标将完整新实现与原先未积分 AP 算法比较，见 [六个事例](../results/v20angpair_check.json)。

### t 等于零的精确取法

[端点生成器](../src/v20angpairaxis.py) 为上述程序生成一个额外分支。令 \(s_{03}/H_I=t r\)。在归一四体边 \(a,b',c,d,e,f'\) 中，若零边是 \(b',c,d,e\) 之一，则将分母中唯一的该边换成 r，消去外面的 t，分子照常取零。如果是 \(f'\)，只保留有该极点的项，同时按
\[
 \lim_{t\to0}\frac{(b'e-cd)^2}{t}
       =\frac{4\cos^2\theta\,(\prod_{i\in I} E_i)^2}{H_I^4}
\]
计算自旋项。这里 \(E_i\) 为合并后的相应能量。零边为 a 时留数消失。同味干涉 E 的简单极点在对称和中消失。对于三腿保留系统，若 0、3 仍都在，测量趋向两喷注极限使该项为零。若 l 是 0 或 3，则 \(tW\) 只余连到另一个共线腿的项。该偶极子的有理部分换成 \(1/e_l^2\)，指数照常取极限。所有 Q_pair 正式计算均按此分支取端点。

## 每个开角只需五个连续变量

把一对探测器 \(i,j\) 写回原来的女儿标签。若合并腿上有探测器，按女儿能量拆成两项。对同一保留系统取
\[
 Y=\sum_{k\in I}e_k d_{ik},\quad
 Z=\sum_{k\in I,\ k\ne i}e_k d_{jk},\qquad
 H_0=\sum_{k<l\in I\setminus i}e_k e_l d_{kl},\quad g=d_{ij}.
\]
在 \(g>0\) 的支撑上
\[
 z=\frac{g(H_0+e_iY)}{Y(Z+e_ig)},\quad
 e_i^*=\frac{zYZ-gH_0}{(1-z)Yg},\quad
 \frac{dz}{d\log e_i}=(1-z)\frac{e_i g}{Z+e_i g}.
\]
无正根便丢弃该项。代入 EEC 权和雅可比，最后只剩
\[
 \boxed{M_{ij}\ \longmapsto\ \frac{e_j g}{2(1-z)z^2Y}}.
\]
所有量，包括原图的三角形权，均在这个根上求值。这样不会把改变交比的测量角流提前作用于图。两条探测器同向时只给接触项。朝向可任选，另一条参考腿固定为一。余三个能量、t 及 \(\theta\) 共五个变量。[根算法](../src/v20angpairroot.cpp) 对内点和端点均生效。[18 个同点测试](../results/v20angpairroot.json) 将原来每对标签的 z 代入求根，撤去雅可比，乘 \(6z(1-z)\) 后逐项重建完整 C 权。两种朝向、三张图、两内点和零端点，能量比最大误差 \(2.28\,10^{-13}\)，色向量的归一误差最多 \(7.82\,10^{-15}\)。这检验局部测量和归一，不给出五维求积的误差上界。

[接口](../src/v20angpairmatch.py) 的 `unit(z,nodes)` 是上述五维密度。三个能量用 \(q/(1-q)\)，方位为 \(\pi q\)，t 拆成 \(q^2\) 与 \(1+q\)。`block` 只是有限阶采样，低阶不能视为点值估计。另有先测矩再重建的级数，适用于希望规避能量根分段跳跃的场合。给定固定 z，取
\[
 K_{\lambda,z}(v)=
 \frac{v^{\lambda z}(1-v)^{\lambda(1-z)}}
 {\mathrm B(1+\lambda z,1+\lambda(1-z))}.
\]
定义 `weighted_block(z,n,power=λ)` 为 [六维窗内求和](../src/v20angpairmatch.py)，\(\lambda z,\lambda(1-z)\ge1\)。\(\lambda=2,z=1/2\) 正好是 C 权。其它有限 \(\lambda\) 算的是加权矩。对固定权按 [全角级数的分盒论证](v20angbulk.md) 在六维取前 \(2^n\) 个 Halton 点，窗宽 \(2^{-3-\sqrt{n+1}}\)，记结果为 \(S_n\)。先求
\(S_1+\sum_{n\ge1}(S_{n+1}-S_n)\)，再令 \(\lambda\to\infty\)，后一步是 Beta 近似恒等算子。前一步能逐块取极限，因为末端只有有限幂次及对数的增长，紧窗内的 Lipschitz 常数至多为窗宽倒数的固定次幂。第二步在连续点重建密度，在分布意义下对开区间紧支撑测试函数成立。两次极限的精度不同，不能把一个有限宽度的矩当作精确点值。

## C 权复核及方差来源

固定前三条腿按照 \(1,x,xy\) 六种排序。根据三角形权，用
\[
 U_3=\sqrt{2}\min(e_0/\sqrt h,e_1/\sqrt t,e_2/\sqrt{th}),
 \qquad U_4=\begin{cases}\sqrt2 e_p&p=0,1\\U_3&p=3\end{cases}
\]
分别作额外两腿的上界。对每个 t 在积分前写 \(e_3=rU_3,e_4=sU_4\)，端点也用自己的上界。将单面对数积分在
\[
 \tau=\min(1,e_1/e_0,e_2/e_0)^2,\qquad L=\log\tau
\]
处分开。第一段 \(0<t<\tau\) 对 \(P(t)-P(0)\) 积，第二段至 2 只积 \(P(t)\)。两段都先加上 \(m\ln t\) 的三角矩阵作用，最后补上
\[
 (L P_0(0),\ L P_1(0)+mL^2 P_0(0)/2).
\]
这个分割与计数 \(\nu\) 一起实现在 [单面对数积分](../src/v20angpairq.py)。

[原采样](../results/v20angpairq_C.json) 中，A 图的一种排序、种子 49057，第 1811 个零起点节点给控制后单个副本贡献约 \(-1782\)。此处 \(e_0=1\)，\(x\) 极小，t 为 x 同阶，第三条角腿正好在 \(e_3\sim\sqrt x\) 处。把 \(x=q^{1.8}\) 换成 \(q^{3.2}\) 能更好地覆盖该区。验证时对所有 \(e_0=1\) 的排序都用新变换，从头取六个独立的扰码，不删除个别节点。对各图各排序取 2048 点。保留 [原始分图副本](../results/v20angpairq_resolved.json)，结果见 [汇总](../results/v20angpairmatch.json)。

|三色五味非单态，C 权|六副本均值|副本样本标准差|
|---|---:|---:|
|单对面单极|−1366.119|17.149|
|单对面有限部|8943.301|417.614|
|用单极作控制后的有限部|8905.877|146.498|
|\(H_5-{\cal B}\)|9758.819|146.498|

单极的独立投影为 \(-1363.918\)。控制量是 \(17(\widehat Q_{-1}-Q_{-1})\)，系数沿用 [试算](../results/v20angpairq_pilot.json) 预先固定的取值。最后一行在控制后加 \(852.942\)。表中的副本差衡量求积波动，未涵盖已输入的三共线普适数、原始四体树积分误差和机器舍入，也没有包含 B。尤其这不是已闭合的物理三阶 C 参数系数。

## 复现

在项目根目录设置 PYTHONPATH 包含 build/lib 和 src。前两条生成单面头文件并运行独立 AP 的对照。若只需读入已有的六副本并重组，执行最后两条即可。

~~~bash
python src/v20angpair_gen.py
python src/v20angpair.py
python -c "from v20angpairq import build; build(False); build(True)"
python -c "from v20angpairroot import build; build()"
python src/v20angpairroot.py
python src/v20angpairgpl.py
python src/v20angpairgpl_eval.py
python src/v20angpairq_run.py
python src/v20angpairmatch.py
python tests/v20angpair_test.py
~~~

副本脚本默认接续已有结果。独立重跑可用 `verify(11,seeds,'独立标签',resolve=True)`。调用 `match(z,pair,control=0)` 时 pair 的五行两列对应单对面单极和有限部。开放角上 `enclose` 的严格精度只针对 K。


