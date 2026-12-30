# 矢量 singlet 四夸克道的局域软减除

以 \(\tilde p_1,\dots,\tilde p_4\) 为给定的四体点，标号 \(q,\bar q,Q,\bar Q\)，\(Q_{\rm cm}^2=q_{\rm tot}^2=1\)，下文 \(q=q_{\rm tot}\)。沿用 [amplitudes.md](amplitudes.md) 的 CDR 和 \(\kappa=N_\gamma d^{abc}d^{abc}/N_c\)，[singlet_born.md](singlet_born.md) 的 \(G_s^{(d)}=-g_{\mu\nu}\sum J_{12}^\mu J_{34}^{\nu *}/8\)。四体相空间简记
\[
 d\Pi_4=dx_1\,dx_2\,du\,d\Omega/(4\pi),\qquad
 d\Phi_4/\Phi_2=d\Pi_4/(16\pi^2)^2\quad(d=4),
 \quad u=s_{34}.
\]
只投影对每对内的 \(q\leftrightarrow\bar q\) 对称的 EEC。以开区间的光滑测试函数 \(f\) 表示
\[
 W_n[f]=\sum_{i<j}\frac{x_ix_j}2 f(z_{ij}).
\]
以下等式为固定非退化四体点的局域恒等式。另需同一方案的四夸克一圈有限余项，才可组合此 RR 与 RV 的完整结果。

## 颜色关联与归一化

四体色矢量为 \({\cal C}=\sum_a t^a\otimes t^a\)。对任意跨线二指标函数定义
\[
 {\cal D}f=f_{13}-f_{14}-f_{23}+f_{24},\qquad
 \ell={\cal D}\ln\tilde s = \ln\frac{\tilde s_{13}\tilde s_{24}}{\tilde s_{14}\tilde s_{23}}={\cal D}\ln\tilde z .
\]
因为 \(G_s^{(d)}\) 对每个单对反对称，在有标号积分中先按两种交换投影，每个单线上或外腿自身的关联色项均消失。跨线的
\(\langle{\cal C}|{\bf T}_1\cdot{\bf T}_3|{\cal C}\rangle\)
为两份 \(\mathrm{tr}(t^at^bt^c)\) 乘积，等于 \((d^2-f_{\rm adj}^2)/16\)。
把 3 换成 4 时反夸克色荷带一个负号，次序反转，得 \(-(d^2+f_{\rm adj}^2)/16\)。
故 \(13-14\) 的半差为 \(d^2/16\)，其它两项相反。这里
\(d^2=d^{abc}d^{abc}\)，\(f_{\rm adj}^2=f^{abc}f^{abc}\)。跨线关联总和留下 \(d^2{\cal D}/16\)。这一操作对应四种交换相关的相空间点取平均，未投影前的单个有标号事件不能套用此简化。

异味的共轭和同味直项按 [singlet_born.md](singlet_born.md) 合并为 \(N_\gamma\)。不再手动加一份共轭。四体公共系数取四维极限时为
\[
 \frac{(8\pi^2)^2}{(16\pi^2)^2}\,
 \frac{8N_\gamma}{4N_c}\,\frac{d^2}{16}=\frac{\kappa}{32}.
\]
乘 \(a^3\) 的下列积分式均保留该因子。若尚未消极点，须把上式及 \(d\Pi_4\,G_s\) 一起替换成相同的 d 维公共密度，包括 \(1/(1-\epsilon)\)、\(G_s^{(d)}\)、相空间和两次强耦合的维数因子。

## 五体树与单软极限

src/singlet_eik_tree.py 显式构造两条开费米线。电流 \(J_{a;b}^{\mu\rho}\) 的第一个指标 \(a=1,2\) 表示电磁流所在的费米线，第二个 \(b=1,2\) 表示实胶子 \(k\) 辐射线。代码用各线 quark 的零基下标 0,2。设非电流线的末态动量和为 \(P\)，连接两线的虚胶子动量为 \(h=P+\mathbf 1_{b\ne a}k\)。电流线上顶点的外流动量为 \(-q,h\)，另一线为 \(-h\)，在辐射线增加 \(k\)。对每线外流顶点 \((\alpha_j,k_j)\) 的每个排列求和，使用
\[
 \bar u_i\gamma^{\alpha_1}
  \prod_{j=1}^{m-1}
   \left[\frac{\gamma\cdot(p_i+\sum_{r=1}^j k_r)}
   {(p_i+\sum_{r=1}^j k_r)^2}\gamma^{\alpha_{j+1}}\right]v_{\bar i}.
\]
两条链由 \(g_{\alpha\beta}/h^2\) 连接。实胶子辐射在电流线上时有 6 个排列，否则 \(2\times2\) 个。自旋和用 \((\gamma\cdot p)\gamma^0\) 的两个非零本征值与本征矢构造。对称色投影会杀掉三胶子顶点的反对称色张量。若两侧实胶子在同一条线上，缝合后另一线为一电流加两个 gluon 的环，逆向抵消。若两侧在不同线上，两条线上各有三个 gluon 插入，对称色迹在所有排列中同为 \(d^{abc}/4\)。于是完整的该投影五体树干涉核为
\[
 G_5=\frac{(-g_{\mu\nu})(-g_{\rho\sigma})}{8}
 \operatorname{Re}\sum_{\rm spins}\left(
 J_{1;1}^{\mu\rho}J_{2;2}^{\nu\sigma *}
 +J_{1;2}^{\mu\rho}J_{2;1}^{\nu\sigma *}\right).
\]
每种电流分别满足光子和实胶子的 Ward 恒等式。用 [Catani 和 Grazzini，hep-ph/9908523v1](https://arxiv.org/abs/hep-ph/9908523v1) 第 20–21 页式 (82)–(89) 的 eikonal current，沿任一条线取软极限即以
\(p_i^\rho/(p_i\cdot k)-p_{\bar i}^\rho/(p_{\bar i}\cdot k)\) 乘四体电流。两种跨线干涉遂给
\[
 G_5\longrightarrow {\cal S}(p,k)G_s(\tilde p),\qquad
 {\cal S}(p,k)=-2{\cal D}\!\left[\frac{p_i\cdot p_j}{(p_i\cdot k)(p_j\cdot k)}\right].
\]
这里的 2 来自两个跨线辐射位置。若 \(k\) 与某个硬腿以小夹角 \(\theta\) 共线，单个 dipole 中 \(1/\theta^2\) 的系数不依赖另一腿，故在 \({\cal D}\) 组合中抵消。非软共线时，同一干涉乘积只有一侧可以含该腿的共线辐射，故最多 \(1/\theta\)。带角测度后局部可积。

## 全局软映射和精确 Jacobian

采用 [Somogyi、Trócsányi 和 Del Duca，hep-ph/0609042v1](https://arxiv.org/abs/hep-ph/0609042v1) 第 13–14 页式 (5.19)–(5.29) 的 soft map，令
\[
 k=\tfrac{x}{2}(1,\hat n),\quad x=2q\cdot k\in(0,1),\quad
 \lambda=\sqrt{1-x},\quad
 p_i=\lambda\Lambda[(q-k)/\lambda\leftarrow q]\tilde p_i.
\]
\(\Lambda\) 为沿 \(\hat n\) 的纯 boost，其双曲余弦和正弦为
\((1-x/2)/\lambda,-x/(2\lambda)\)。逆映射先 boost 回去再除 \(\lambda\)。正能保持，\(\sum_i p_i=q-k\)。
\(\Lambda^{-1}k=k/\lambda\) 直接给
\[
 p_i\cdot k=\tilde p_i\cdot k,\qquad s_{ij}=\lambda^2\tilde s_{ij}.
\]
质量维数 \(4(d-2)-d=4-6\epsilon\) 给出
\[
 d\Phi_5=d\Phi_4(\tilde p;q)\frac{d^{d-1}k}{(2\pi)^{d-1}2E_k}
          (1-x)^{2-3\epsilon}.
\]
反项用**实五体动量**的 \({\cal S}(p,k)\) 乘映射后的 \(G_s^{(d)}(\tilde p) W_4[f]\)。这使 eikonal 分子再提供 \(1-x\)。在四维，局部减除后的 RR 为
\[
 \frac{\kappa}{32}\int d\Pi_4\int_0^1 dx\,\frac{x(1-x)^2}{2}
 \int\frac{d\Omega_{\hat n}}{4\pi}
 \left[G_5(p,k)W_5[f]-{\cal S}(p,k)G_s(\tilde p)W_4[f]\right].
\]
相空间前的 \(x/2\) 来自 \(8\pi^2[dk]\)。\(W_5-W_4=O(x)\)，包括探测器命中实胶子的所有项。对固定非共线方向方括号为 \(O(1/x)\)，乘测度后为 \(O(1)\)。对固定硬点的软共线交叠，投影去掉了角度二次极点，剩余至多线性。其它硬腿同时退化时须另检验。这里没有由数值扫描推断所有多未分辨边界均已处理。

## 固定四体下 \(\epsilon\) 依赖的积分与有限项

取 \(S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}\)，\(L_R=\ln(\mu^2/Q^2)\)，\(z=\tilde z_{ij}\)。
令 \(\hat n_i\) 为映射后四体腿的方向。角核为
\[
 A(z,\epsilon)=\frac{(4\pi)^\epsilon e^{\gamma_E\epsilon}}{4\pi}
 \int d\Omega_{d-2}\frac{1-\hat n_i\cdot\hat n_j}
 {(1-\hat n_i\cdot\hat n)(1-\hat n_j\cdot\hat n)}.
\]
前因子已经包括 \(E_k=x/2\) 变换、\((2\pi)^{1-d}\) 和裸耦合的 \(S_\epsilon^{-1}\) 对四维值的比。用 [Somogyi，1101.3557v2](https://arxiv.org/abs/1101.3557v2) 第 12 页式 (49),(50) 的 \(j=k=1\)，Euler 变换后
\[
 A(z,\epsilon)=-\frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}
 {\epsilon\Gamma(1-2\epsilon)}
 z^{-\epsilon}\,{}_2F_1(-\epsilon,-\epsilon;1-\epsilon;1-z).
\]
独立数值路径先 Feynman 合并两分母，记 \(r^2=1-4zv(1-v)\)。剩余单平方分母的极角平均按偶次幂展开，\(2m\) 阶角矩为 \((1/2)_m/((3-2\epsilon)/2)_m\)，从而得到
\[
 A=\frac{(4\pi)^\epsilon e^{\gamma_E\epsilon}}{4\pi}
 \frac{2\pi^{(3-2\epsilon)/2}}{\Gamma((3-2\epsilon)/2)}2z
 \int_0^1dv\,{}_2F_1(1,3/2;3/2-\epsilon;r^2).
\]
在 \(\epsilon=-1/3,-1/2\) 均收敛，测试中以 \(v=u^6/2\) 覆盖对称半区间。

径向部分在 \(\operatorname{Re}\epsilon<0\) 为
\(\int_0^1x^{-1-2\epsilon}(1-x)^{3-3\epsilon}dx=B(-2\epsilon,4-3\epsilon)\)。
记 \(K_{\rm RR},K_{\rm RV}\) 为乘公共的 d 维 Born 密度和 \(W_4\) 的系数，则
\[
 \begin{aligned}
 K_{\rm RR}&=-4e^{\epsilon L_R}B(-2\epsilon,4-3\epsilon)\,{\cal D}A(\tilde z,\epsilon),\\
 K_{\rm RV}^{I}&=2e^{\epsilon L_R}
 \frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}\cos(\pi\epsilon)
 \left(\frac{1}{\epsilon^2}+\frac{3}{2\epsilon}\right)
 {\cal D}(\tilde s^{-\epsilon}).
 \end{aligned}
\]
第二行来自 [Catani，hep-ph/9802439v1](https://arxiv.org/abs/hep-ph/9802439v1) 第 5–6 页式 (12)–(15) 的 \(I^{(1)}+I^{(1)\dagger}\)，四条腿的 \(\gamma_q/C_F=3/2\)，时间样相位取实部。这里选定 **完整的** \(I^{(1)}\) 作为 RV 扣除算符。若四体一圈余项只扣负次幂，须先转换有限差。

因为 \({\cal D}1=0\)，每个角核通用的 \(1/\epsilon\) 项消失。由超几何展开 \(1+\epsilon^2\operatorname{Li}_2(1-z)+O(\epsilon^3)\) 以及 \(B=-1/(2\epsilon)-11/6+O(\epsilon)\) 得
\[
 \begin{aligned}
 K_{\rm RR}&=\frac{2\ell}{\epsilon}
   +\left(\frac{22}{3}+2L_R\right)\ell
   -{\cal D}\big[\ln^2\tilde z+2\operatorname{Li}_2(1-\tilde z)\big]+O(\epsilon),\\
 K_{\rm RV}^{I}&=-\frac{2\ell}{\epsilon}
   -(3+2L_R)\ell+{\cal D}\ln^2\tilde s+O(\epsilon),\\
 K_{\rm RR}+K_{\rm RV}^{I}
   &=\frac{13}{3}\ell+
   {\cal D}\big[\ln^2\tilde s-\ln^2\tilde z-2\operatorname{Li}_2(1-\tilde z)\big]+O(\epsilon).
 \end{aligned}
\]
因此 RR 在固定四体的单极点为 \(+\kappa G_s\ell/16\)，RV 的为相反数。该投影没有残留的双极点，三、四重极点在这个单软插入中根本不出现。共同 \(d\) 维密度的 \(O(\epsilon)\) 修正乘两项之和消掉，故最后一行才可用四维 \(G_s\)。当分开报告某个切割的有限贡献时，不能忘记公共密度的 \(O(\epsilon)\) 修正。与 \(L_R\) 无关是该电荷结构首次出现的尺度检验。这里的有限项专属于上述映射及 Catani 方案。

## 实际核验与积分

运行下列命令。

~~~sh
python tests/test_singlet_eik.py -v
OPENBLAS_NUM_THREADS=1 python src/singlet_eik_slice.py
OPENBLAS_NUM_THREADS=1 python src/singlet_eik_moment.py --power 11
~~~

results/singlet_eik.json 记录七组检查。四体 spinor 干涉与独立 Wick 迹在 10 点最大相对差 \(4.89\times10^{-15}\)。五体树在 10 点的单对换位及整对交换最大相对差 \(1.54\times10^{-14}\)。30 点映射的最大绝对误差 \(2.23\times10^{-16}\) 以内。角积分的两个表示在 6 组 \(z,\epsilon\) 下差异小于 \(3\times10^{-48}\)。以 80 位工作精度对 \(\epsilon=\pm10^{-15}\) 的亚纯延拓取偶部和奇部，六个四体点的极点及常数与解析展开差异小于 \(10^{-27}\)，另用 \(G_s^{(4-2\epsilon)}\) 检查共同的维数修正。

固定示例取四条腿空间向量 \((1,2,2),(-3,1,1/2),(1/2,-2,5/4)\) 及三者负和，令能量为各自长度，整体归一化至总能量 1。\(G_s=1.75210526118196\)。去掉共同密度后 RR 和 RV 的残数依次为 \(-0.483523984804956,+0.483523984804956\)，两算符的有限和为 \(-0.574458603804523\)。在 \(\hat n=(2,3,6)/7\) 的扫描中，Ward 残差上限 \(5\times10^{-16}\)，下表末列为乘 \(x(1-x)^2/2\) 后的 real 减除密度，使用 \(f(z)=6z(1-z)\)。

| \(x\) | \(G_5/({\cal S}G_s)\) | 加权减除密度 |
|---:|---:|---:|
| \(10^{-2}\) |0.9675807072|157.302648|
| \(10^{-4}\) |0.9996652303|167.182454|
| \(10^{-6}\) |0.9999966512|167.287131|
| \(10^{-8}\) |0.9999999665|167.288182|

对四条腿分别在 \(x=0.18\) 扫描共线夹角至 \(10^{-5}\)，\(\theta G_5\) 各自趋于有限值。固定此四体点的确定性三维条件积分在 results/singlet_eik_slice.json。将角测度用 \(d_i=(1-\hat n_i\cdot\hat n)/2\) 和 \(d_i^{-2}/\sum_jd_j^{-2}\) 分成四份，每份代 \(d_i=u^2\)，\(x,u\) 用 \(m\) 点 Gauss–Legendre，方位角用含相反方向的 \(2m\) 个等距中点。该条件积分未乘 \(\kappa/32\)，未作四体积分。

另用 8 个独立 scramble 的 Sobol 序列，每个最多 2048 个事件。令 \(x_1,x_2\in(0,1)\) 及 \(\max(0,1-x_1-x_2)<u<(1-x_1)(1-x_2)\)，\(u\) 按线性插值取样，Jacobian 是区间宽度。用四体中余对静止系的均匀方向和 \(x,\hat n\) 补齐八个变量。results/singlet_eik_moment.json 包含子网格、每批值和最大绝对权重。相空间体积估计 \(0.0833410\pm0.0000125\)，可对照 \(1/12\)。对相同的 C 参数权重，去掉 \(\kappa\) 后，减除后的 RR 估计为 \(-0.0256\pm0.0338\)，四体插入估计为 \(0.00936\pm0.00363\)，同事件求和为 \(-0.0163\pm0.0327\)。误差取各 scramble 平均值的样本标准差除以 \(\sqrt8\)。个别事件权重很大，此试算连符号也不能可靠判定。上述量仅验证该方案的程序可以在真实五体上执行，仍缺 RV 有限余项及其它切割，不能作物理 singlet 系数。

固定四体点下，不带 \(\kappa/32\) 的条件 RR 减除值在 \(m=5,8,12,16\) 分别为 \(-6.11281,-6.14835,-6.15159,-6.15255\)，最后一层的归一化角体积为 \(0.99999931\)。同一组点的两插入算符加权值为 \(-0.917898\)。这仅比较实际求积的收敛。

作为 importance sampling 的检查，另以 src/singlet_eik_rr.py 从两对不变质量 \(a=\sqrt{s_{12}},b=\sqrt{s_{34}}\) 直接抽样，使用逐级二体衰变。线性映射单位正方形到 \(a+b<1\) 的两个原像给密度 2，故质量 Jacobian 是
\(2ab\sqrt{[1-(a+b)^2][1-(a-b)^2]}\)，再对两条极轴和相对方位角作均匀采样。令 \(x=u^2\)，软角按下面的四方向混合密度采样。用 12 次独立 scramble，每次 2048 点，得**单独**的 RR 减除贡献，包容权重 1 为 \(-0.22566\pm0.02616\)，C 参数矩为 \(-0.07498\pm0.00745\)。这个小样本只供和加速程序核对。包容权重为截面事件 1，不遗漏也不另加 EEC 接触项。文件为 results/singlet_eik_rr.json，运行命令为

~~~sh
OPENBLAS_NUM_THREADS=1 python src/singlet_eik_rr.py --power 11 --shifts 12
~~~

### 与一圈余项对接

其它模块可以在相同映射下将这一基准计算的 \(I^{(1)}\) 项替换为完整的一圈 RV。例如 src/singlet_rv.py 采用含 \(G_s{\cal D}\ln^2\tilde s/32\) 的 RV4D，不能再叠加上面的 \(K_{\rm RV}^{I}\)。该文件以相应有限余项承担余下的有限常数，其 integrated4D 与上式 \(K_{\rm RR}\) 的有限系数同一约定。此替换时应使用 **RR 减除值** 加 matched。上文的 MC 试算中带有两插入算符的子和不应再加一次 matched。

## 保持实测对不变的局部 recoil

要求固定实测 \(z\) 时，可把四条费米腿中的实测两条保持不动。设未测两条腿总动量为 \(P=q-\tilde p_i-\tilde p_j\)， \(M^2=P^2>0\)。在 \(P\) 静系令 \(k=M x(1,\hat n)/2\)，只对两条未测腿做上文的全局缩放及 boost。对未测两条腿 \(\tilde p\) 与 \(k\) 的内积保持不变。实测腿既不改变动量也不改变测量。使用 **映射四体** 方向定义本次的 eikonal，\(d\Phi_2(P-k)/d\Phi_2(P)=(1-x)^{-\epsilon}\)，且分子没有额外的 \(1-x\)。
因此在未测腿的静系
\[
 z^P_{ab}=\frac{P^2\tilde s_{ab}}{4(P\cdot\tilde p_a)(P\cdot\tilde p_b)},
 \qquad {\cal D}\ln z^P=\ell .
\]
径向积分改为 \(B(-2\epsilon,1-\epsilon)=-1/(2\epsilon)+O(\epsilon)\)。可得
\[
 K_{\rm RR}^P=-4(\mu^2/P^2)^\epsilon B(-2\epsilon,1-\epsilon){\cal D}A(z^P,\epsilon)
 =\frac{2\ell}{\epsilon}+2\ell\ln(\mu^2/P^2)
 -{\cal D}[\ln^2 z^P+2\operatorname{Li}_2(1-z^P)]+O(\epsilon).
\]
在 \(Q=\mu=1\) 时，第二项的符号为 \(-2\ell\ln P^2\)。该映射下 **不可** 同时保留全局映射的 \(22\ell/3\)。RR 局部项的 gluon 相空间为 \(P^2 x\,dx\,d\Omega_{\hat n}/(8\pi)\)。实测一条夸克及胶子时，胶子能量因子补上一个 \(x\)，无需单软反项。这一说法适用于开区间和 IRC 安全的测量，对自相关的 delta 分布须另外处理。

固定 \(P^2>0\) 和非共线硬点时，所有 \(p_a\cdot k=\tilde p_a\cdot k\)，真实树和反项因而在完全一致的角度上可能有共线奇性。二次角极点如前消失。其余硬传播子在固定点附近离壳，软展开系数对 \(\theta\to0\) 至多按 \(1/\theta\) 增长，减掉共同 \(1/x^2\) 项后至多为 \(O(1/(x\theta))\)，乘 \(x\,dx\,\theta d\theta\) 可积。该论证没有假定 \(P^2\) 一致远离零来求全积分的误差界。程序独立扫描六组实测对、四条硬腿和 \(\theta=x=10^{-2},10^{-3},10^{-4}\)，报告在 results/singlet_eik_pair.json。精确 \(\epsilon\) 表达的极点与有限项同上述展开比较，误差小于 \(10^{-20}\)。最初直接以 binary64 算 \(1-z^P\)，在高精度比对中出现 \(1.82\times10^{-16}\) 的运算差，现已在相减前提升到 mpmath 工作精度，保留 data/singlet_eik_pair_precision.log。

## 五体精确不变量式与独立的九点 RR 核验

src/singlet_eik_wick.py 从头枚举上述两类跨线辐射的 \(6^2+4^2=52\) 个图乘积。每个有两份长度 8 的 gamma 迹，正好是四个动量与四个矢量顶点交错。把第一迹中的四个 Lorentz 指标按出现次序定为 \(8,9,10,11\)，第二迹由相对排列指定。用 [singlet_born.py](../src/singlet_born.py) 的 Wick 递推，收缩两条迹间的 4 对指标，每个闭合度规链给 4。产生 22 种相对次序的四次不变量核，每个剩 25 或 33 项。第一次实现遇到同一对哑指标已经一同闭合的情况，第二次处理该对时应跳过已经消失的标签。最小重现及检查分别见 data/singlet_eik_wick_debug.log 与 data/singlet_eik_wick.log。

定义 \(p[m]=\sum_{i=1}^5 m_i p_i\)，其中 \(m_i\) 是整数掩码第 \(i-1\) 位。把传播子中的负动量先用动量守恒化为负的子集和，负号计入该图的 \(\sigma\)。results/singlet_eik_wick.json 中记录每个图的 \(\sigma\)、八个动量掩码 \(m\)、排列及六个传播子掩码 \(d\)。kernels 中的整数 \(c\) 与四对动量下标 \((i,j)\) 为分子项。精确有理式按下式读取
\[
 G_5=\frac{1}{8}\sum_{\text{图乘积}}\frac{\sigma}{\prod_{h=1}^{6}p[d_h]^2}
   \sum_{\text{配对项}}c\prod_{(i,j)}2p[m_i]\cdot p[m_j].
\]
前因子来自 \(4^2/(8\cdot 2^4)\)，两个极化和的负号相乘。src/singlet_eik_wick.hpp 是相同数据展开的 C++ 程序。六十个固定种子点与独立的显式 spinor 计算最大相对差 \(1.63\times10^{-12}\) 以内。这里的四维迹用于已局域减除的有限部分。

独立相空间实现见 src/singlet_eik_angles.cpp。调用该有理式，直接在 \(P\) 静系构造十个不变量，避开实测四矢量的两次 boost。令 \(t=x_A\)，\(\bar y=(1-t)/(1-zt)\)，\(y=x_B=\bar y(1-g^2)\)，\(S=zty\)，\(U=t-S,\ V=y-S\)。于是
\[
 P^2=(1-t)g^2,\quad z^P_{AB}=P^2 S/(UV),\qquad
 2M E_A^P=U,\qquad 2M E_B^P=V .
\]
未测四体两腿的方向为 \(\hat C,-\hat C\)，能量均为 \(M/2\)。\(\hat C\) 按 \(\{\pm\hat A,\pm\hat B\}\) 四个中心等权选一个，距所选中心的 \(d=(1-\cos\theta)/2=u^2\)，方位角均匀。故相对标准球面平均的密度为 \(\rho=\frac18\sum_{i=1}^4 d_i^{-1/2}\)。胶子方向 \(K\) 用同一方法以 \(\hat A,\hat B,\hat C,-\hat C\) 为中心。每层乘 \(1/\rho\)，令 \(x=1-\lambda^2\) 聚集到未测两夸克接近共线的区域。无重要性抽样时单一标号对的密度为
\[
 dt\,dy\,\frac{(ty)^2}{2}\,\frac{d\Omega_C}{4\pi}\,
 dx\,\frac{P^2 x}{64}\frac{d\Omega_K}{4\pi}.
\]
积分掉 7 个参数即给 \(\int_0^1dt\,t^2(1-t)^4/[3072(1-zt)^3]\)，用于相空间常数检验。

令 \(a=(1-\hat C\cdot\hat K)/2,\ b=1-a\)，则 \(s_{Ck}=x P^2 a,\ s_{Dk}=x P^2 b\)。\(s_{Ak}=xU(1-\hat A\cdot\hat K)/2\)，\(s_{Bk}\) 同理。未测腿 \(C\) 的能量比 \(E'_C/E_C=a+\lambda^2 b\)，乘这个比值后的空间单位向量为
\[
 \lambda\hat C+\left[\frac{(1-\lambda)^2}{2}\hat C\cdot\hat K-\frac{x}{2}\right]\hat K.
\]
\(D\) 用 \(-\hat C\) 替换。由单位向量差平方计算夹角，得到全套不变量。实测同线、异线、夸克与胶子三组重数为 \(2,4,4\)，最后一组把实测的 \(B\) 解释为胶子，余下 \(K\) 解释为未测反夸克，不加减除。

results/singlet_eik_angles.json 的 8 次独立 scramble 每次 \(2^{15}\) 个点，从种子 235690 起。与主程序 results/singlet_fixed_r.json 的 \(12\times2^{17}\) 结果相比，三组和的九点最大标准化偏差 \(1.292\)，各单组最大 \(1.813\)。偏差分母为两种方法的标准误平方和的平方根。纯相空间常数最大相差 2.56 个样本标准误。各 \(z\) 使用同一组种子，跨角度误差相关。两个实现共享物理投影与局部减除定义，检验了求值程序、相空间和抽样。单独的 RR 依赖减除方案。对已有结果作并列核对时，必须使用同一 recoil 规则。results/singlet_eik_spinor.json 另记录 24 个固定角点上显式构造五体动量、回 \(q\) 静系重算 spinor 与纯不变量法最大相对差 \(1.47\times10^{-11}\) 以内。

~~~sh
python tests/test_singlet_eik_pair.py -v
python src/singlet_eik_wick.py
python tests/test_singlet_eik_angles.py -v
OPENBLAS_NUM_THREADS=1 python src/singlet_eik_angles.py --power 15 --shifts 8
~~~

最后一条需要主程序 results/singlet_fixed_r.json 作对照。每个点均有检查点，加 --resume 可在参数和种子不变时仅补齐缺少的角度。
