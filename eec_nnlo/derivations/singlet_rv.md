# 矢量单态的四体虚项和逐角度有限组合

沿用 [振幅约定](amplitudes.md)，剥离 \(\kappa\)，测度 \(d\Pi_4=dx_1\,dx_2\,du\,d\Omega/(4\pi)\)。五个开区间贡献在 src/singlet.py 汇合。

## 1. 两种 primitive

用 [Bern、Dixon、Kosower，hep-ph/9708239v1](https://arxiv.org/abs/hep-ph/9708239v1) pp. 8–9 式 (2.10–11)、§2 式 (2.15–16) 及 pp. 63–65 式 (12.3–8)。按其顺序取 \((1_q,4_{\bar Q},3_Q,2_{\bar q})\)，号码为项目外腿号码。记 \(X=\delta_{1\bar4}\delta_{3\bar2},Y=\delta_{1\bar2}\delta_{3\bar4}\)，树级颜色 \(X-Y/N\)，圈级 \(NX A_1+Y A_2\)。树与 Y 内积为零。固定不同电流，逐对交换夸克与反夸克后，所有不含三条跨线胶子的项被消去，剩余色张量只能为 \(d^{abc}d^{abc}\)。所以以 N 的最高幂计算它的标量系数就足够。具体地，\(A_1\) 中取按 helicity 排列的 \(A^{++},A^{+-}\)，味圈乘树的项投影为零。亚领先色贡献补齐到 \(N^2-4\)。这一步只对该阶 S 成立。DR 或 HV 的单圈有限方案转换和 UV 反项均正比于未相关的树干涉，在此投影中消失。

令 \(T_f,T_h\) 是两个电流的树振幅除以 i，\(F_f,F_h\) 取式 (12.5),(12.8) 的有限函数。src/singlet_rv.py 读入 [MCFM 10.3.1](https://mcfm.fnal.gov/OverviewofMCFM.html) 的 src/Wbb/fpp.f 与 fpm.f。校验 SHA-256 后只取固定形式算术赋值。对所有时间样比值，\(L_0,L_1,Ls_{-1}\) 等取附录 II 的实值。三质量三角形用式 (II.9)–(II.13)，所有正不变量时为负，另以独立 Feynman 参数积分抽查。纯虚部在实树干涉与宇称和中消失。

以三个正交方向的入射轻子求和，并将两入射 helicity 都计入。每个方向的轻子张量空间部分为 \(2(\delta_{ij}-n_i n_j)\)，三轴和为 \(4\delta_{ij}\)。树级振幅的整体 2 与颜色分解再给 2，故 \((-g_{\mu\nu}/8)\sum J_f^\mu J_h^{\nu *}\) 对应 \(16/(8\cdot4)=1/2\) 乘所有自旋和。借助宇称固定第一个 quark 为正 helicity，剩余因子是 1。记该缩并为 \(\langle T_f,T_h\rangle\)。其值与独立 Clifford 结果 \(G_s\) 相同，见 tests/test_singlet_fixed.py。换电流时按 (2.10) 循环移动两位。若交换后第一个 quark 为负，做宇称并反转轻子标号。

## 2. 绝对系数和有限部

记 \({\cal D}f=f_{13}-f_{14}-f_{23}+f_{24}, \ell={\cal D}\ln s\)，\(\mathcal P\) 为独立的 \(1\leftrightarrow2,3\leftrightarrow4\) 两个交换的平均。四体树干涉有 \(C_F T_F N_\gamma/2\)，圈系数 \(g_s^2 c_\Gamma/a\to1/2\)，再乘 N，除以 \(\kappa\) 后的最高幂系数为 \(1/16\)。将 (12.4) 的 V 展开，两个电流均有
\[
 V=-2/\epsilon^2+(\ln s_{14}+\ln s_{23}+\text{常数})/\epsilon
 -\tfrac12(\ln^2s_{14}+\ln^2s_{23})+\cdots .
\]
省略的实项只依赖单线内部不变量或常数。由于 \(G_s\) 对每对交换反对称，投影后得到
\[
 -\frac{G_s\ell}{16\epsilon}+
 \underbrace{\frac{G_s}{32}{\cal D}\ln^2s+
 \frac{1}{16}{\cal P}\operatorname{Re}
 (\langle F_f,T_h\rangle+\langle T_f,F_h\rangle)}_{\mathcal V_4}.
\]
上式留数以完整 d 维 Born 投影和公共测度理解。它在取极限前与 RR 反项相消。有限项 \(\mathcal V_4\) 使用四维外态。以 Catani \(I^{(1)}\) 表示时，其有限部分已有 \(G_s({\cal D}\ln^2s-3\ell)/32\)，此时只补 \(3G_s\ell/32\) 和 F 的投影。直接使用 \(\mathcal V_4\) 时不再加 \(I^{(1)}\)。

核验包括三个正交方向换轴、两条线交换、树迹、独立三角形积分及不同电流的单极点。未在所有 helicity 上对照第二套独立的一圈四夸克振幅库。

## 3. 两种测量

包容与光滑矩使用 [singlet_eik.md](singlet_eik.md) 的全局映射。加到 \(\mathcal V_4\) 的插入是 \(G_s [22\ell/3-{\cal D}(\ln^2z+2\mathrm{Li}_2(1-z))]/32\)。五体使用真实 eikonal 和缩放后的四体 Born。四体与五体的样本彼此独立。

固定夹角采用保持实测对的映射，\(P=q-p_i-p_j\)。在 \(\mathcal V_4\) 上加
\(G_s[-2\ell\ln P^2-{\cal D}(\ln^2z_P+2\mathrm{Li}_2(1-z_P))]/32\)，
\(z_{P,ab}=P^2s_{ab}/[4(P\cdot p_a)(P\cdot p_b)]\)。
输入 \(x_i=t,\ x_j=(1-t)y/(1-zt)\)，\(0<t,y<1\)，两腿测量权为 \((x_i x_j)^2(1-t)/[2(1-zt)]\)，余对两角按球面均匀。五体多出 \(x=2P\cdot k/P^2\in(0,1)\)、方向及权 \(P^2x/2\)。soft 用映射后四条腿构造。实测同线、跨线及 qg 三类重数 2、4、4，最后一类因实测胶子能量已入权而不需软减除。涉及胶子探测时以反夸克作为三体分解的单独无质量腿。此组合见 src/singlet_fixed.py。qqgg 三类重数 1、4、1，见 [盒图](singlet_box.md)。

五体矩阵元有独立的 spinor、Wick 有理式和第二份不变量代码，检查见 [reference_rr.md](reference_rr.md)、results/singlet_eik_angles.json 及 results/singlet_fixed_tests.json。固定非退化四体点的抵消有解析证明。未给出所有边角特别是 \(P^2\to0\) 同时出现其他软共线极限时的统一逐扇区误差界。当前把单态整体作为有明确积分域和分支的减除表示与数值候选结果，四、五体积分还未求成闭式。

## 4. 合并核验

results/singlet.csv 中误差仅是独立 Sobol scramble 间的标准误，未包括有限样本对尖峰的不敏感性、伪极点或共同振幅输入误差。RR 每点 12 组各 \(2^{17}\)，四夸克 RV 每点 8 组各 \(2^{12}\)。盒图采样细节见对应文档。九角独立 RR 对照使用不同 Wick 核和参数化，最大差约 1.3 个合并标准误。两种映射的单独分量不能混加。

包容对照从 results/amplitude_inclusive_poles.json 提取 \(N_\gamma N\) 的系数，文献项均补了 \(N-1/N\) 公因子。四夸克和四夸克胶子项分别为 1.78559877343525 与 −1.67750086081262，必须相加再比较。程序的全局减除后样本之和为 \(0.106423\pm0.003770\)，与 \(0.10809791262263\) 相容。另有 qqgg 的 \(-0.0430385\pm0.0010578\) 对 \(-0.0431449\)。全部开区间切割的 C 参数矩见 results/singlet_moments.json。H45_beta 仅含四、五体，九个权重分别为 \(6z(1-z)9\binom8k z^k(1-z)^{8-k}\)。

src/singlet_self.py 直接把各事件权改为 \(\sum x_i^2/4\)，用独立批次计算四、五体自关联。二、三体取解析自关联。得到 \(V_{0,S}=-0.317774\pm0.001131\)。再减去每事件包容权的 1/3，用已经发表的四、五体包容和解析加回 1/3，得到 \(-0.3183293\pm0.0002885\)。后者是控制变量结果，不能同时把同一包容和视为独立验证。见 results/singlet_self.json。与单粒子包容谱 Mellin 矩的独立对照见 results/moments_sia.json。results/amplitude_sum.json 的空值只指两个和三个部分子的解析计算本身未确定这个常数。
