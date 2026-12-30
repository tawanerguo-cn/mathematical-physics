# 初级线的零虚度匹配与 \(C_F^2 T_F n_f\) 组合

本文采用 [统一约定](conventions.md)，令 \(Q^2=\mu^2=1,\ b=2/3,\ f=T_Fn_f\)。只在开放角区或双端消失的光滑权上讨论。颜色系数已提出。推导按切割归类，与文献中将整个有限天线交给三体的划分不同。标记 \(P\) 为初级线发射的实胶子平方及相应虚图，\(K\) 为产生次级夸克对的胶子，\(g\) 为另一条胶子，\(u=K^2\)。在本文的 PP、PS 中，实胶子 g 属于初级系统。

## 一、切割恒等式与剩余积分

将 [次级矢量流](ab_secondary.md) 称为 V，将[同味交换单泡](exch.md)称为 X。另取 [P 的双次级项](primary_ss.md) \(P_{SS}\)，它包含 SS 测量下的实图减天线图、四体有限干涉和三半倍 Born。\(P_{\rm fin}\) 只收 PP、PS 下的三半倍 Born 和四体有限干涉，含下面分给它的无质量反项。设 \(A=A_0\) 为去色 LO，
\[
 F(u)=\frac{u}{b}\,\frac{dP_{RR-\mathrm{sub},PP+PS}}{du}-\mathcal M(u),\qquad
 \mathcal M(u)=\mathcal L\big[T M(u/S)\big] .
\]
\(\mathcal L\) 是 [ibp_vv.md](ibp_vv.md) 式中的三体测量积分，在本页去掉 \(C_F\)。\(T\) 为无质量三体树，\(S=s_{q\bar q}\)。第一项含初级 g 的局部天线减除，见 [primary_fixed.md](primary_fixed.md)。第二项是 K 整体未分辨时的天线，见第二节。按此划分得到
\[
 \boxed{[C_F^2f]C=V-2X+P_{SS}+P_{\rm fin}+D_3-\frac{10}{9}F_0
                 +b\int_0^1\frac{du}{u}\,[F(u)-F_0] .}
\]
\[
 F_0=2\left(B_{FF}+2 B_X-H_0-\frac32 A\right).
\]
\(B_{FF}\) 和 \(B_X\) 分别是 nlo.components 第一个分量与 nlo.identical。\(H_0\) 是下文无质量三体的有限干涉角积分。此式给出按末态多重度和质量切割重组的有限积分路线。末项写作 \(R\)。对双端消失的权已运行局域求积，给出三个矩。对逐角密度随后用[全事件变换](angle_flow.md)完成九点数值计算，尚缺均匀误差控制和所有内部边界的严格估计。本文不据此声称逐角解析求解已经完成。

### 味数和标记

\(V\) 与 P 的实图来自 \(|S_{\rm sec}|^2+|P|^2\) 的 Abelian 投影。次级腿交换后奇的项不贡献。颜色分解和交换项的因子详见 [abrr.md](abrr.md)、[abrr_virt.md](abrr_virt.md) 和 X 页。余下有味迹的四体 \(q\bar qgg\) Abelian 虚图中，裸的外胶子自能无尺度。三胶子顶角上的夸克圈归到 \(C_A\)。两胶子从矢量流闭圈直接产生的振幅因电荷共轭为零。连接另一条电流圈的三胶子结构是另列的 singlet。故四体 \(q\bar qgg\) 在这里以耦合反项进入，内胶子的单泡真实两圈干涉由重整化后的原始三体 VV 保留。

在 \(u=0\)，K 是有标记的无质量第二条胶子。两条 Abelian 胶子的有标号实积分是 NLO 两胶子实项的两倍。对每一条分别减相同的积分天线 \(I\)，于是有限余量是 NLO 实项减 \(I\) 后的两倍。NLO 去掉同味项给 \(B_{FF}+2 B_X\)，其三体部分是 \(H_0+3 A/2\)。这就给出上面的 \(F_0\)，不是从质量切片数据外推。局域四体事件还有独立检验，见 [primary_local.md](primary_local.md)。

## 二、整体 K 未分辨的解析减除

固定实胶子 g，令 \(P'=q-g,\ s=P'^2\)，在 \(P'\) 的静止系用两个无质量映射夸克替代初级夸克和 K。保持反夸克方向，例如
\[
 \tilde p_2=\frac{s\,p_2}{2P'\cdot p_2},\qquad
 \tilde p_1=P'-\tilde p_2 .
\]
在 K 软或与 1、2 共线时都有正确的合并极限。随 g 的测量用 \(W(\tilde p_1,\tilde p_2,g)\)。若取 \(x\le y\) 半域，应同时平均保持夸克和保持反夸克的两种映射。映射 Born 方向均匀，真实两体方向的雅可比由旋转不变性固定。设 \(m=u/s,\ A_i=(p_i+K)^2/s,\ c=1+m\)。剥掉 K 的割泡谱密度，使用 [bubbles.md](bubbles.md) 的初级树张量平均，得到
\[
 M(m)=\int_m^1 da\int_{m/a}^{c-a} dh
 \left[(ah-m)(a^{-2}+h^{-2})+\frac{2c(c-a-h)}{ah}\right],\quad 0<m<1.
\]
这里 \(a,h=A_1,A_2\)。\(m\ge1\) 时取零。K 的两个探测器都包含在反项对 K 的包容处理内，反项上的外部测量只见映射夸克和 g。实图仍用完全可分辨的次级腿。先对 h 积分，带对数的部分为 \((a-2c+2c^2/a)\ln[a(c-a)/m]\)。利用 \(a\leftrightarrow c-a\) 对称，余下一次二重对数积分给
\[
 M(m)=5(1-m^2)+(3m^2+4m+3)\ln m+
 (1+m)^2\left(\ln^2m-4\ln m\ln(1+m)-4\operatorname{Li}_2(-m)-\frac{\pi^2}{3}\right).
\]
直接二维积分对四个质量比的最大绝对差 \(6.2\times10^{-15}\)。质量切片中的原函数见 src/primary_slice.py 的 primitive，测试逐点检验 \(m P'(m)=M(m)\)。在固定内部角，
\[
 \frac{u}{b}\frac{dP_{RR-\mathrm{sub},PP+PS}}{du}
 \sim A\ln^2u+(3A-2\mathcal L[T\ln S])\ln u+
 F_0+\mathcal L[T(\ln^2S-3\ln S+5-\pi^2/3)] .
\]
此预测没有用于拟合任何系数。三体积分中 \(S\to0\) 要保留移动上限，实际计算使用完整 M。不能把此处的 \(u\to0\) 和角端点的极限交换。

## 三、CDR 中保留所有发散项

以 \(Y=s_{qg}, Z=s_{\bar qg}, S=1-Y-Z\)，记 \(w=\ln S,\ l=\ln(YZ)\)，三体树及相空间为 \(T_\epsilon\)。\(V_1\) 是完整三体一圈干涉的 \(C_F^2\) 系数。以下所有三体式临时以同一三体相空间为公共因子，最后才展开。初级 g 未分辨天线和形状因子 \(I,F_q\) 见 [primary_sub.md](primary_sub.md)。特别地
\[
 I=S^{-\epsilon}\left[\frac2{\epsilon^2}+\frac3\epsilon+\frac{19}2-\frac{7\pi^2}6+
 \epsilon\left(\frac{109}4-\frac{7\pi^2}4-\frac{50}3\zeta_3\right)\right]+O(\epsilon^2).
\]
第二节的整体反项按 d 维割泡、当前维数下的三体产生、以及四体同类树的全部相空间定义。直接使用 [hep-ph/0505111v3](https://arxiv.org/abs/hep-ph/0505111v3) 式 (5.39)，及 [hep-ph/0403057v2](https://arxiv.org/abs/hep-ph/0403057v2) 式 (4.49) 的异味直项。取 \( (N-1/N)n_f=4 C_F f\) 后为
\[
 I_B= S^{-2\epsilon}\left[-\frac1{3\epsilon^3}-\frac{14}{9\epsilon^2}
 +\frac{-407/54+11\pi^2/18}{\epsilon}
 -\frac{11753}{324}+\frac{77\pi^2}{27}+\frac{134}9\zeta_3\right]+O(\epsilon).
\]
四维 M 只用于有限差值。\(I_B\) 的极点和常数不可直接由四维 M 积分得到。

把相空间内 K 共线残余看作 \(G_\epsilon(u)\)。固定 K 未分辨反项和 g 未分辨天线已分开。未割开质量为零的贡献，按
\[
 \rho_\epsilon u^{-1-\epsilon}G_\epsilon(u)
 +\frac b\epsilon\delta(u)G_\epsilon(0)
 \longrightarrow b\left[\frac1u\right]_+G_0(u)-\frac{10}9\delta(u)G_0(0)
\]
分配，其中 \(\rho_\epsilon=b(1+5\epsilon/3+\cdots)\)。须在 d 维先组合；\(G_\epsilon\) 的高阶项在这对项中消去。零质量实余项是有标号 \(R_{\gamma\gamma}-2IT_\epsilon\)。另一组有限插入边界是 \(V_1+IT_\epsilon\)，因 \(V_1=F_q(S) T_\epsilon+H_{0,\epsilon}\)。本式中的 \(G_\epsilon(0)\) 等于这两项之和。裸无质量四体反项恰为 \(b R_{\gamma\gamma}/\epsilon\)。总三体 VV 采用 [ibp_vv.md](ibp_vv.md) 的 UV 重整化表达式。先剥掉已记入 V 的 \(T_\epsilon/(2\epsilon)\)，再扣除给 \(G_\epsilon(0)\) 的份额。剩余为
\[
 D_3=\lim_{\epsilon\to0}\mathcal L_\epsilon\left\{
 VV_{FFf}-\frac{T_\epsilon}{2\epsilon}+I_B T_\epsilon+
 \frac{b}{\epsilon}(I T_\epsilon-V_1)\right\}.
\]
这里 \(\mathcal L_\epsilon\) 与 \(T_\epsilon\) 合用时仅含一次三体相空间。此分配避免重复计入耦合反项。

设 \(q_F=-2/\epsilon^2+(2w-3)/\epsilon,\ h_\epsilon=V_1-q_F T_\epsilon\)。UV 后的 VV 在本色上为 \(b h_\epsilon/\epsilon\) 的极点部分加上
\[
 \left[-\frac7{3\epsilon^3}+\frac{2w-22/9}{\epsilon^2}
 +\frac{-10w/9+\pi^2/6+46/27}{\epsilon}\right]T_\epsilon .
\]
四重极点缺席。\(h_\epsilon\) 的单极点与 \(-bV_1/\epsilon\) 对消，其余三个幂逐项相加为零。src/primary_match.py 的 proof 直接调用第一轮原始 VV 算符生成式，不使用数值拟合。有限部中的 \(h_1\) 同时消去。用
\(H=h_0-(-8+7\pi^2/6+3w-w^2)T\) 化简为
\[
 D_3=C^{\rm Catani}_{20+11}+
 \mathcal L\left[
 T\left(\frac{\pi^2 w}{6}+\frac{146 w}{27}+\frac{8 l}{3}-\frac{7\pi^2}{18}
        +\frac{37\zeta_3}9-\frac{5867}{324}\right)-\frac{lH}3\right].
\]
第一项只取 E20、E11 的 \(-8\) 倍投影，**不含 ER**。\(H_0=\mathcal L[H]\)。三体复算在三个相点对未化简算符作高精度 Laurent 系数比较，除以树的最大差 \(8.83\times10^{-44}\)。这是对同一原始振幅的代数检验，另用全角矩和不同分解作物理检验。不能由这一相消推论其他颜色的相消。

## 四、四体有限干涉的零虚度积分

[BDK 干涉](abrr_virt.md) 去掉两条线的完整形状因子后记作 \(\mathcal H\)，在辐射胶子趋于实壳时满足 \(\langle\mathcal H\rangle/\langle\mathcal B\rangle\to H/T\)。\(P_{\rm fin}\) 中的三半倍 Born 是 \(3(B_{f,PP}+B_{f,PS})/2\)。其余部分使用 [bubbles.md](bubbles.md) 的 \(t,r,A,D,U,V,J\) 变量，此处 V 仅为该页的运动学变量。定义 \(L_0=H/T\)，代码 transition 的输入顺序为 \(S,Y,Z\)。

* PP 取 \(r=1-\lambda,\ u=A\lambda\)。令 \(N(\lambda)=r^2 u\langle\mathcal H\rangle/16,\ N_0=b\,T\,L_0\)，T 和 \(L_0\) 在 \(S=U,Y=A,Z=V\) 评估。权 \(J\,dt\)。次级二体角的二次型用 \(\cos\theta^*=1/\sqrt3,\ \phi=\pi/4,3\pi/4\) 两点平均，反射奇项为零。
* PS 取 \(u=Ar\lambda\)，\(N(\lambda)=u\langle\mathcal H\rangle_\phi/16\)，\(N_0=b\,3[r^2+(1-r)^2]T L_0/2\)，三体输入改为 \(S=V,Y=A,Z=U\)。权 \(4Jr\,dt\,dr\)。四个相差 \(\pi/2\) 的方位角平均消去共线极限的二倍角极化项。方位角基点在首个 \(\pi/4\) 区间积分，用反射恢复全圆。有限质量时仍保留所有自旋响应。

两类均使用
\[
 \int_0^1\frac{N(\lambda)-N_0}{\lambda}\,d\lambda+
 (\ln u_* -5/3)N_0,\qquad u_*=A,\ Ar .
\]
令 \(a=s^{3/2},\ \lambda=fa/(1-a+fa)\) 时用阻尼 \(1-a\) 乘 \(N_0\)，加回 \(\ln f/(1-f)\) 乘 \(N_0\)。第二方案用 \(\lambda=\sqrt f\,s^2/(1-s^2+\sqrt f\,s^2)\)，阻尼 \(f/(f+\lambda)\)，加回 \(\ln[f/(1+f)]N_0\)。两种恒等式均由直接积分得到，f 是正数采样参数。具体运动学由 src/primary_h.py 的 phase 构造，使用互补两体的正能分解。

PP 采用 56、96、136 阶求积。PS 用 12 组独立随机化的 \(2^{13}\) 点和另一组 \(2^{12}\) 点。九角的两套 PS 相差至多 1.39 个合并标准误，Born 对照与精确 NLO 的差至多 1.53 个估计标准误。固定 \(u=0.075\) 又和前页完全不同的测量坐标比较，PP 最大绝对差 \(2.33\times10^{-8}\)，PS 最大 1.88 个标准误。此处与第一轮相同，没有宣称全部 Gram 退化或端区浮点误差都受控。复算见 README 第二轮命令。
