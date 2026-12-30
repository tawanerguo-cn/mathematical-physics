# 新减除方案下的最高味数颜色

采用 [已匹配三体](v20hard.md) 的 Born 归一化，\(a=\alpha_s(Q)/(2\pi)\)、\(\mu=Q\)、\(dz\)、\(b=-\epsilon\)。以下剥去 \(a^3C_F f^2\)，其中 \(f=T_F n_f\)。取 \(d=2/3,\ c=5/3\)，用 \(A\) 表示剥去 \(C_F\) 的开角树。对 \(0<z<1\)，[求值器](../src/v20hardff.py) 实现
\[
\begin{aligned}
 H_3(z)&=k_3 A(z),\qquad k_3=\frac{680}{81}-\frac{8\pi^2}{27},\\
 H_4(z)&=\frac89\left[M(z)-cL(z)-D_X A(z)\right],\qquad
 D_X=\frac{145}{18}-\zeta_2,\\
 H_5(z)&=0,\qquad C_{ff}(z)=H_3(z)+H_4(z).
\end{aligned}
\]
\(L,M\) 是四体胶子虚度的两个对数矩，具体定义见下文。全色 \(C_{ff}\) 早已有[泡链解](bubbles.md)，[第四轮](v4f.md)检验过裸 RV、UV 的 Laurent 展开，[第十三轮](v13scheme.md)比较了最小连通方案和积分天线。这里求出新投影下四体有限项，给出局域积分和多对数两种实现，并在同一方案下逐项核对。

## 哪些切口存在

矢量流非单态的两个独立味迹各需两个强顶点，另需两个顶点接上初级线。总计六个，故只有同一根胶子传播子上的串联夸克泡。切开其中之一得到 \(q\bar q Q\bar Q\)，另一泡可位于振幅或共轭振幅一侧。交换同味线会少一次独立味求和。五体树 \(q\bar q Q\bar Qg\) 至多有一次次级味和，两个不同的次级对需要六体末态。由此五体 RR、本色的五体投影及从五体移入四体的插入都严格为零。未切的开角三体外胶子上裸泡无尺度，三体只留耦合二阶反项。两体末态归到端点。

令 \(u=s_{34}/Q^2\) 为次级对虚度。固定四体相点的直接树 \(T_D\) 已剥 \(a^2 C_F f\)，其 [CDR 自旋迹](v4f.md) 必须保留。两侧干涉和耦合一次反项分别乘
\[
 \frac{2d}{b}K_b u^b,\qquad -\frac{2d}{b},
\quad f_b=6e^{-\gamma_E b}\Gamma(1-b)\,\mathrm B(2+b,2+b),
\quad K_b=f_b\cos(\pi b).
\]
在四维逐相点相加得到 \(2d(\log u-c)T_D\)。[硬点检验](../tests/v20hardff_check.py) 直接用四维迹，分别比较 [通用四体程序](../src/v20virt.cpp) 的两种次级腿次序及六组初次级指派之和。12 个相点的最大 \(|\Delta|/(1+|\mathrm{ref}|)\) 低于 \(4.32\times10^{-33}\)。双胶子部分恒为零。

## 三体投影和有限项的来源

唯一需要投影的是次级对的共线面。令 \(x\) 为共线分数，\(X=x(1-x)\)。按本轮的法向区间 \(0<u<X\)，劈裂核为 \(1-2X/(1+b)\)，测度给出 \(k_b X^b u^{b-1}du\)，其中 \(k_b=e^{-\gamma_E b}/\Gamma(1+b)\)。定义
\[
 L_m(b)=\int_0^1 X^{mb}\left(1-\frac{2X}{1+b}\right)dx
 =\mathrm B(1+mb,1+mb)\left(1-\frac{1+mb}{(1+b)(3+2mb)}\right).
\]
对裸 RV 和 UV 分别积 \(u\)。设 \(A_b\) 是含相空间的全维角树，则移入三体的贡献为 \(A_b P_b\)，
\[
\begin{aligned}
 b^2P_b^{\rm RV}&=d k_b K_b L_3(b)
 =\frac49-\frac{92}{27}b+\left(\frac{1804}{81}-\frac{52}9\zeta_2\right)b^2+O(b^3),\\
 b^2P_b^{\rm UV}&=-2d k_b L_2(b)
 =-\frac89+\frac{92}{27}b+\left(-\frac{1124}{81}+4\zeta_2\right)b^2+O(b^3),\\
 P_b&=-\frac4{9b^2}+k_3+O(b).
\end{aligned}
\]
[符号检验](../results/v20hardff_check.json) 从 Beta 函数展开并与 [v20virt 分项](../results/v20virt.json) 对照。soft、overlap、rr3 均为零，collinear 与 rv3 一致。三体 \(VV=d^2 A_b/b^2\) 与 \(A_bP_b\) 相加后只剩 \(k_3 A\)，包括 \(A_b\) 正次幂贡献在内的所有极点均消去。

## 直接得到四体余项

以 \(\mathcal D(u,z)\) 表示四维直接树测量除去 \(d\,du/u\) 的密度。衰变自旋积分给 \(\mathcal D(0,z)=A(z)\)。在 \(v=0\) 附近定义
\[
 \int_0^1 u^{v-1}\mathcal D(u,z)\,du
 =\frac{A(z)}{v}+L(z)+vM(z)+O(v^2).
\]
采用与三体投影相同的上界，四维有限积分为
\[
 H_4=2d^2\int_0^1\frac{du}{u}(\log u-c)
 \left[\mathcal D(u,z)-A(z)\frac1d\int_{X>u}(1-2X)\,dx\right].
\]
由 \(3\mathrm B(3+v,1+v)=d^{-1}\int_0^1(1-2X)X^v dx\) 求导，
\(\langle\log X\rangle=-13/6,\ \langle\log^2X\rangle=80/9-2\zeta_2\)。
把方括号拆成 \(\mathcal D-A\) 与补区间 \(X<u<1\)，后者积分等于
\(-A\langle\log^2 X/2-c\log X\rangle=-A D_X\)，即页首的四体式。

[局域求积核](../src/v20hardff_quad.cpp) 直接使用 [PP、PS、SS 的坐标](v4f.md)。对 PP、PS 令 \(u=u_*\lambda\)，在同一相点减去 \(\lambda=0\) 处的自旋投影。剩余边界为原函数 \(J(v)=\log^2 v/2-c\log v\) 的差。PP 用 \(J(1-t)-D_X\)，PS 用 \(J((1-t)r)-J(r(1-r))\) 并保留四种混合配对的能量权。SS 两个探测器都在次级对上，固定非零角度时没有共线投影。

全角解析求值沿用三个已约化的函数表。

* [PP](../results/ibp_pp.json) 中 \(Q_0,Q_1,Q_2=(A,-L,M)_{\rm PP}\)。其四体项为 \(8(Q_2+cQ_1-D_XQ_0)/9\)。
* [PS](../results/ps_hpl.json) 三行为 \((U_0,U_1,U_2)=(A,L-cA,M-cL+c^2 A/2)_{\rm PS}\)。四体项为 \(8[U_2-(c^2/2+D_X)U_0]/9\)。令 \(y=\sqrt{z/(1-z)}\)，将原参数 \(-iy\) 的 \(0,\pm1\) 字母变为实路径上 \(y\) 的 \(0,\pm i\)。所有词的尾字母非零，直接用 [GPL 区间递推](v20vv.md)。由 \(G(1;-iy)+G(-1;-iy)=-\log(1-z)\) 可逐项验证 \(Q_0+U_0=A\)。
* [SS](../data/nlo_ss_coeffs.json) 的 C 行全属四体项。使用 [对数和至多三重多对数的闭式](nlo_ss.md)，保留全部能量和方向相关。

## 未投影裸量的交叉检查

令 \(Q_b(v)=(\sin\pi v/\pi)\int_0^1 u^{v-1}\mathcal D_b(u,z)\,du\) 为全维谱积分。直接乘两个泡得到
\[
 b^2(VV,UV_4,RV_{\rm bare})
 =d^2\big(A_b,-2f_b Q_b(b),f_b^2 Q_b(2b)\big).
\]
取 \(A_b=A+bA_1+b^2A_2\)，\(Q_b(v)=A_b+v(L+bL_1)+v^2(M-\zeta_2 A)+\cdots\)。对独立的 \(A_1,A_2,L_1\) 作形式展开，\(VV+A_bP_b\) 和 \(RV_{\rm bare}+UV_4-A_bP_b\) 分别给出页首两项。这同时检查时间样相位和两倍干涉，数值核对时没有用总谱反推裸 RV 或 UV。

[九角记录](../results/v20hardff_raw.json) 含所有配对的原始三项、投影、直接有限积分及解析解。[重算程序](../tests/v20hardff_raw.py) 以每半区 64 个 Gauss 节点、五次变量代换重新积分裸 RV 和产生 UV 的全维树，并用独立三体超几何式计算 \(A_b\)。下表是九角各配对中的最大绝对差上界，网格差仅反映数值稳定性。

|比较|最大绝对差|
|---|---:|
|裸 RV 和 UV 分别与谱积分给出的负幂| \(1.33\times10^{-10}\) |
|减去投影后剩余极点| \(1.29\times10^{-12}\) |
|裸量减投影与四维局域积分| \(4.80\times10^{-11}\) |
|四维局域积分与全角解析式| \(5.50\times10^{-9}\) |
|同一局域积分 40 与 64 个节点| \(3.54\times10^{-7}\) |
|三体树乘 \(k_3\) 与独立的匹配后 GPL| \(5.40\times10^{-35}\) |
|三体加四体与旧最高味数总谱| \(3.55\times10^{-32}\) |

例如 \(z=1/2\) 的 \(H_3,H_4,H_5\) 为 \(19.9057075612441,\ 46.8429717170193,\ 0\)，合计 \(66.7486792782634\)。多对数路径复用旧泡链的解析基，直接积分路径与裸量路径共用四体自旋迹。最后一行主要检查组装和精度。

## 加号、接触项与矩

采用全区间加号约定，三体小角与背端的分子是 \(3k_3/4\)、\(-k_3(\ell+3/2)\)。四体的相应分子为
\[
\begin{aligned}
 P_0(\ell)&=\frac{29\pi^2}{90}+\frac{94093}{27000}
              -\frac{8867}{2700}\ell+\frac{23}{90}\ell^2,\\
 P_1(\ell)&=\frac{8\zeta_3}{9}+\frac{16\pi^2}{27}+\frac{97}9
              +\left(\frac{742}{81}-\frac{20\pi^2}{27}\right)\ell
              +\frac{22}{27}\ell^2-\frac49\ell^3 .
\end{aligned}
\]
分别令 \(\ell=\log z,\log(1-z)\)，将分子除以 \(z,1-z\)。开角值减去两个普通奇异函数得到可积余项，再按相应端点加号补回。总分布另加 \(V_0\delta(z)+V_1\delta(1-z)\)。两项取自 [端点计算](v20end.md)，其数值与旧 [最高味数分布](../results/nf2_distribution.json) 一致。函数 distribution() 给出符号系数。未对接触项作额外的三、四体分摊。

记 \(M_0,M_1,C\) 分别为开角分布按 \(1-z,z,6z(1-z)\) 取的有限部或普通积分，具体调节量与 [三体矩](v20hard.md) 相同。[结果表](../results/v20hardff_moments.json) 中三体矩为 \(k_3(23/48,11/4+\pi^2/6,4\pi^2-33)\)，四体矩为
\[
\begin{aligned}
 M_0^{(4)}&=\frac{964049}{1215000}-\frac{1757\pi^2}{16200}+\frac{362\zeta_3}{45},\\
 M_1^{(4)}&=-\frac{440}{81}-\frac{323\pi^2}{243}+\frac{4\zeta_3}{27}+\frac{8\pi^4}{135},\\
 C^{(4)}&=-\frac{34440151}{132300}-\frac{2122\pi^2}{81}
             +\frac{13592\pi^4}{4725}+\frac{3115124\zeta_3}{11025}.
\end{aligned}
\]
[矩程序](../src/v20hardff_moments.py) 从 [正向谱积分](../results/moments_v0.json) 的 \(A,L,M\) 推出 \(M_0^{(4)}\)，再与新正向匹配的接触项比较。\(C^{(4)}\) 用 [PP](../results/ibp_moments.json) 及 [PS、SS 原始矩](../results/moments_exact.json) 分别计算。\(M_1^{(4)}\) 的解析目标来自 \(R_3/2-V_1-M_1^{(3)}\)，其中 \(R_3\) 为总率三次系数。另在 \(\log[z/(1-z)]\) 上直接积四体角函数，前两个权分别减去 \(P_0/z\)、\(P_1/(1-z)\)。这条路径没有输入总率或接触项。截到 \([-80,80]\)、步长 \(1/2\)，三个值与上述目标的绝对差分别低于 \(1.50\times10^{-16},4.50\times10^{-16},1.26\times10^{-14}\)。角积分的离散和截断误差未作严格界定。

对其余色列 \(i\)，四体与五体之和所需的两个有限部为
\[
 M_{j,i}^{(4+5)}=R_{3,i}/2 - V_{j,i} - M_{j,i}^{(3)},\qquad j=0,1 .
\]
表中 H45 保存这些目标。七列 \(M_1\) 均固定，\(M_0\) 在 Fff 与单态固定，其余五列保留 [尚未求出的 \(W_i\)](v20end.md) 所贡献的 \(+W_i/48\)。给出的常数部分不能当作已知完整值。两条守恒关系不约束 \(C\) 权，新表只列有精确谱积分输入的 Fff。这些目标也不把其他色列的四体与五体分开。

## 复算

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20hardff.py 0.01 0.5 0.99
python tests/v20hardff_raw.py 64 40
python tests/v20hardff_check.py --with-quad
python src/v20hardff_moments.py
~~~

其中第二条 Python 命令用 g++ 编译自己的局域核，第三条的 --with-quad 需要 [四体独立程序](../src/v20virt_build.py) 已生成 build/v20virt/quad.exe。去掉该选项仍可完成符号及九角裸量极点检查。
