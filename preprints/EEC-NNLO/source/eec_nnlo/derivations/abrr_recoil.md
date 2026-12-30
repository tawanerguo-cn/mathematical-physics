# 初级发射的反冲角减除与按探测器拆分的三阶极点

[主推导](abrr.md)中 \(P\) 的 PP、PG 投影不观测次级对内部结构。这里把剩余积分从五维降到四维，再在固定三个能量变量时解析分离全部反冲角极点。另由两个软区直接求出 \(C_F^2 f\) 双实贡献的三阶极点。角积分的有限项没有包含外层能量积分的 Laurent 展开。

## 1. 四维参数积分

令 \(a,b\) 是探测到的外腿，\(c\) 是未测量的无质量外腿。取 PP 为 \(1,2,5\)，PG 为 \(1,5,2\)，PG 另乘 2。令 \(x=x_a,y=x_b\)，对 \(M=q-p_a-p_b\) 取静止系。定义
\[
\begin{aligned}
 y&=y_0(1-x)/(1-zx),&m=M^2&=(1-x)(1-y_0),&
 \rho&=2M\cdot p_c/m,&s&=m(1-\rho),\\
 A&=2M\cdot p_a=x-zxy,&B&=2M\cdot p_b=y-zxy,&
 Z&=z_{ab}^{*}=\frac{zm}{(1-zx)(1-zy)},&t&=z_{ac}^{*}.
\end{aligned}
\]
星号仅在本节表示 \(M\) 静止系。方位参数 \(C\) 取方向余弦，符号由横向轴的选择固定，密度为 \(f_{D-1}(C)\)。有
\[
 U=s_{ac}=\rho At,\quad
 V=s_{bc}=h+w C,\quad h=\rho B(t+Z-2tZ),\quad
 w=2\rho B\sqrt{t(1-t)Z(1-Z)}.
\]
以 \(\langle g\rangle_C\) 表示初级张量 \(-g\) 投影的方位均值。去掉 \(a^3C_F^2 f\)，每种排序贡献为
\[
 \mathcal N_D b_D(z)\int_{(0,1)^4}\!dx\,dy_0\,d\rho\,dt\,
 \frac{1-x}{1-zx}(xy\rho)^{D-3}m^{(D-2)/2}s^{-\epsilon}
 \frac{xy}{2}\frac{2(D-2)}{s(D-1)}
 b_D(t)\langle g\rangle_C .
\]
这里 \(m^{(D-2)/2}\) 来自将 \(p_c\) 在 \(M\) 静止系中按 \(\sqrt m\) 缩放。

[abrr_recoil.py](../src/abrr_recoil.py) 在[整数迹表](../results/abrr_tensor.json)上作代数变换。对每个图对，分子关于 \(V\) 至多三次。所有依赖方位的分母均为 \(V^\alpha(d-V)^\beta,\ \alpha+\beta\le2\)。PP 时 \(d=B+s\)，PG 时 \(d=1-\rho m-U\)。逐项发现 \(\alpha=2\) 时分子常数项为零。部分分式后非平凡积分只有 \(1/V,1/(d-V),1/(d-V)^2\)。取 \(L>|w|\)，偶矩展开得
\[
 \langle(L+w C)^{-j}\rangle_C
 =L^{-j}\,{}_2F_1\left(\frac j2,\frac{j+1}2\,;\,\frac{D-2}2\,;\,\frac{w^2}{L^2}\right).
\]
对 \(V\) 有 \(h^2-w^2=(\rho B)^2(t-Z)^2\)。令 \(\eta=(\rho B)^2(t-Z)^2/h^2\)，当 \(\eta\) 很小时使用
\[
 h\langle V^{-1}\rangle_C =
 \frac{\Gamma(1-\epsilon)\Gamma(1/2+\epsilon)}{\sqrt\pi}
 \eta^{-1/2-\epsilon}(1-\eta)^\epsilon+
 \frac{2\epsilon}{1+2\epsilon}{}_2F_1(1/2,1\,;\,3/2+\epsilon\,;\,\eta).
\]
这避免了将 \(1-\eta\) 舍入为 1。半整数退化参数需取极限，程序对非奇异的原始自变量使用第一式。

## 2. 固定能量的角极点

在能量变量内部 \(s>0\)，初级的 \(K\) 传播方向不再有额外的共线极点。PP 的两个潜在奇点是 \(U=0,V=0\)，PG 只有 \(V=0\)。定义 \(C_V=\lim_{V\to0}Vg\)。在该极限 \(p_c\parallel p_b,\ x_c=\rho m/(1-zx)\)，合并后母腿的夸克子腿分数为 \(r=y/(y+x_c)\)（PP）或 \(r=x_c/(y+x_c)\)（PG）。对有序夸克劈裂做自旋求和，
\[
 C_V=2\left[\frac{1+r^2}{1-r}-\epsilon(1-r)\right]
 G(1-x,1-y-x_c,s,zx(y+x_c)).
\]
\(G\) 是合并后 \(\gamma^*\to q\bar q K\) 的自旋和，无 \(K\) 传播子，
\[
 G(a,b,s,W)=(D-2)\left[
 \frac{2(D-2)(a+b)^2(ab-s)}{a^2 b^2}
 +8\left(\frac{(1+s)W+s}{ab}-1\right)\right].
\]
PP 的 \(C_U\) 由交换 \(x,y\) 得到，PG 的 \(C_U=0\)。在两处同时减去对应角核，差在固定外层能量时可积。未平均前的次领先项至多为相对横动量的一次逆幂，球面角积分收敛。

对归一化球面旋转到任一参考腿，得到
\[
 \left\langle\frac1{z^*_{ic}}\right\rangle_{\Omega_c}
 =\frac{B(-\epsilon,1-\epsilon)}{B(1-\epsilon,1-\epsilon)}
 =2-\frac1\epsilon.
\]
故以 \(R_D=(C_U/A+C_V/B)/\rho\)，有精确等式
\[
 \langle g\rangle_{\Omega_c}=
 (2-\epsilon^{-1})R_D+
 \int_0^1 b_D(t)dt\left[\langle g\rangle_C-
 \frac{C_U}{\rho At}-C_V\langle V^{-1}\rangle_C\right].
\]
有限项为最后一个积分取 \(D=4\)，再加 \(2R_4+2\partial_D R_D|_{4}\)。此处 \(R_D\) 是至多三次的 \(D\) 多项式，故程序用两个纯虚步长精确提取导数。余下的 \(D=4\) 方位平均在 \(t=Z\) 两侧分别求积。角积分之外尚有相空间因子与能量重叠发散，不能把上式有限项直接代入四维能量积分。

[反冲角数值记录](../results/abrr_recoil.json)在 \(D=4,4.3,6\) 的内部点对比 72 点 Gauss–Jacobi 积分，最大相对差 \(2.34\times10^{-15}\)。\(D=6\) 用 8 个独立随机化 Sobol 序列，每序列 \(2^{13}\) 点，九个角点的 PP、PG 与[实验室坐标积分](../results/abrr_primary_D6.json)相比，最大差为两者标准误平方和开根号的 1.785 倍。两程序共用同一张量系数表，检验的是方位投影与相空间变换。[角极点记录](../results/abrr_strip.json)另在六个内部点比较 \(D=5.35\) 的完整与减除积分，最大相对差 \(7.14\times10^{-10}\)。取 \(\epsilon=-2^{-17},-2^{-16}\)，显式扣除解析 \(1/\epsilon\) 再两点线性外推，与直接有限公式的最大相对差 \(1.17\times10^{-10}\)。

## 3. 直接由两个软区获得最高极点

以下仅在开区间按光滑测试函数取极限。记 \(A_P\) 是三体 LO 的 12 对贡献，\(A_G\) 是 15、25 对之和，均去掉 \(C_F\)，即 \(A_P+A_G=A/C_F\)。对三条已分辨硬腿，双实 \(P\) 的三重对数有且仅有下列两类来源。纯两次硬共线至多给两个对数，两个辐射系统同时软时剩下两硬腿，开区间测试函数使其至少少一个能量对数。

1. \(K\) 是硬腿，次级对共线产生谱积分 \(\frac23\int_0^1 ds\,s^{-1-\epsilon}=-2/(3\epsilon)\)。初级胶子 \(5\) 同时软且共线到 1 或 2，产生 \(2/\epsilon^2\)。因为 \(K\) 与初级费米子成固定角，两个极限的最高极点可独立相乘，给 \(-4/(3\epsilon^3)\)。原三体胶子探测器的权重由次级对合并后提供，计入 PS。
2. \(5\) 是硬腿，\(K\) 同时软且近初级费米子的方向。令 \(E=K^0,\ r=s/E^2,\ c=(1-\cos\theta_{1K})/2\)。小角时 \(p_1\cdot K\) 正比于 \(E(c+r/4)\)。软电流由 \(p_i/(p_i\cdot K)\) 给出，质量修正 \(s/(2p_i\cdot K)\) 在该区至多为 \(O(E)\)。因此，除去在奇点连续的因子，角、能量与质量三个积分的最高留数来自
\[
 I_m=\int_0^1 dE\,E^{-1-4\epsilon}
 \int_0^1 dr\int_0^1 dc\,
 \frac{r^{-1-\epsilon}c^{-\epsilon}}{c+r}.
\]
把 \(r/4\) 改为 \(r\) 只改变次级留数，可用常数缩放 \(r\) 并截掉远离零的区间证明。为与无质量 \(I_0=\int dE\,E^{-1-2\epsilon}\int dc\,c^{-1-\epsilon}=1/(2\epsilon^2)\) 比较，把 \((c,r)\) 方形按大者为径向变量分开。小者与大者之比记 \(t\)，两区角项之和为
\[
 \frac{t^{-1-\epsilon}+t^{-\epsilon}}{1+t}=t^{-1-\epsilon}.
\]
故 \(I_m=(-1/(4\epsilon))(-1/(2\epsilon))(-1/\epsilon)\)，相对 \(I_0\) 多出 \(-1/(4\epsilon)\)。再乘谱系数 \(2/3\) 与两个初级方向的 \(2/\epsilon^2\)，得 \(-1/(3\epsilon^3)\)。此区的胶子探测器保留为 PG。

对 \(S\) 平方，次级三体的包容树相空间有 \(2/\epsilon^2\)，其总虚度积分给 \(\frac23\int_0^1 du\,u^{-1-2\epsilon}=-1/(3\epsilon)\)，见[次级比值](abvp.md)。在最高极点中 5 为软腿，故硬辐射的测量由 34 两腿的能量和给出。各列为 \(a^3 C_F^2 f/\epsilon^3\) 的系数。

|平方|PP|PG|SS|PS|GS|
|---|---|---|---|---|---|
|\(P\)|\(-5A_P/3\)|\(-A_G/3\)|0|\(-4A_G/3\)|0|
|\(S\)|\(-2A_P/3\)|0|0|\(-2A_G/3\)|0|

四阶极点为零。三阶总和为 \(-7A/(3 C_F)\)，与[三硬腿一般极点](ibp_poles.md)的对应颜色一致。[九个角点](../results/abrr_leading.json)由 LO 能量积分计算，各项之和再与 LO 闭式比较，未用一般极点表反求分配。两种裸平方的二阶、单阶和有限项仍需要额外的未分辨积分，不能由该表推断。

## 4. 固定能量的反冲角有限项闭式

进一步可以精确消去第 2 节中剩余的 \(t\) 积分。这里给出按任意内部能量点构造的有限代数运算，程序用有理数输入避免域扩张。取
\[
 \Delta(t)=(d-h)^2-w^2=a t^2+b t+c,\qquad d-h=h_0+h_1 t.
\]
\(c=h_0^2,\ h_0>0,\ h_0+h_1>0\)。由 \(\Delta=(h_0+h_1t)^2-\eta_0 t(1-t)\)，\(\eta_0=4(\rho B)^2Z(1-Z)>0\)，判别式是 \(\eta_0[\eta_0-4h_0(h_0+h_1)]<0\)。否则在内部区间存在 \(d-V=0\)，与 \(s>0\) 处相应传播子严格为正矛盾。

具体构造见 [abrr_euler.py](../src/abrr_euler.py)。在第 1 节的整数表上固定 \(D=4\)，分母中 \(V^{-1}\) 的角均值为 \((\rho B |t-Z|)^{-1}\)，\((d-V)^{-1},(d-V)^{-2}\) 的角均值分别为 \(\Delta^{-1/2}, (d-h)\Delta^{-3/2}\)。余下幂次按 \(\langle C^2\rangle=1/2\) 和零奇矩展开。第 2 节减除之后的方括号于是为
\[
 R_a(t)+\operatorname{sgn}(t-Z) R_b(t)+R_c(t)/\sqrt{\Delta(t)} .
\]
三个 \(R\) 均为有理式。\(R_b\) 是原 \(1/|t-Z|\) 的系数减去 \(C_V/(\rho B)\) 后除以 \(t-Z\)，因此在 \(Z\) 处正则。另一个可去奇点 \(t=0\) 需要在完整的左侧表达式中消除。

令 \(\xi=(\sqrt\Delta-h_0)/t\)，则
\[
 t=\frac{2h_0\xi-b}{a-\xi^2},\qquad
 \sqrt\Delta=h_0+\xi t,\qquad
 \frac{dt}{d\xi}=\frac{2\sqrt\Delta}{a-\xi^2}.
\]
三个界点依次为 \(\xi_0=b/(2h_0),\xi_Z=(\sqrt{\Delta(Z)}-h_0)/Z,\xi_1=h_1\)。负判别式保证变换严格递增。对 \(\sigma=-1,+1\) 取
\[
 F_\sigma(\xi)=\frac{2[(R_a+\sigma R_b)(h_0+\xi t)+R_c]}{a-\xi^2}.
\]
约分后 \(F_\sigma\) 分母的因子至多二次，因为原 \(t\) 的极点仅来自线性传播子、\(\Delta\) 和变换本身，且 \(\sqrt{\Delta}\) 经此变换是分子至多二次的有理式。做多项式除法及部分分式，写作 \(F_\sigma=\sum q_j \xi^j+\sum c_{\alpha k}(\xi-\alpha)^{-k}\)。对相应区间 \([l,r]\) 定义
\[
 {\cal L}(F_\sigma;l,r)=
 \sum_j q_j\frac{r^{j+1}-l^{j+1}}{j+1}
 +\sum_\alpha c_{\alpha1}\log\frac{r-\alpha}{l-\alpha}
 +\sum_{\alpha,k\ge2} c_{\alpha k}
 \frac{(r-\alpha)^{1-k}-(l-\alpha)^{1-k}}{1-k}.
\]
各区间上没有极点。实极点取正实比值对数，复共轭极点成对取主支。最终的角平均有限项为
\[
 \boxed{2(R_4+\partial_D R_D|_4)+{\cal L}(F_-;\xi_0,\xi_Z)+{\cal L}(F_+;\xi_Z,\xi_1)}.
\]
系数 \(c_{\alpha k}\) 由去掉极点因子后的有限阶 Taylor 系数给出，无需选择主积分边界。这里保留的 \(R_4\) 是第 2 节的留数函数，与 \(R_a,R_b,R_c\) 无关。

[六个有理输入的精确被积有理式和界点](../results/abrr_euler.json)中字符串变量 u 表示 \(\xi\)。例如 \((x,y_0,\rho,z)=(0.45,0.53,0.88,0.14)\)，PP 的极点系数和有限项分别约为 \(-836.3841561,2361.536219\)，PG 单排列对应 \(-275.2001136,32898.32452\)。六点上 40 与 80 位计算的最大相对差低于 \(2.6\times10^{-26}\)，相对第 2 节独立浮点 Gauss 求积最大差 \(1.14\times10^{-14}\)。目前只证明固定内部能量点时这一角平均至有限项仅含代数函数和对数。能量边界处若出现额外极点，还需要更高阶角展开或先局域匹配。
