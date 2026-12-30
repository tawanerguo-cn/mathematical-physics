# 独立数值校验、局域天线减除和已发表图表

三种证据分别存放。`reference_nf2_*` 直接来自 EERAD3 2.0 的味数平方项。`reference_ns_pilot_*` 是同一程序的非 singlet 全颜色小统计量试算。`reference_1603_*`、`reference_1708_*` 和 `reference_2403_*` 是外部图像读数或拟合的诊断。最后一组没有足够的电荷信息，也没有原始 Monte Carlo 积分文件，未用于确定解析常数。

## 1. EERAD3 的约定和实际通道

固定 [SciPost Phys. Codebases 59-r2.0](https://scipost.org/SciPostPhysCodeb.59-r2.0) 对应的 [GitLab commit 36ebb482](https://gitlab.com/eerad-team/releases/-/tree/36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9)。[使用手册 2503.20610v1](https://arxiv.org/abs/2503.20610v1) PDF 第 4 页式 (6)、第 9 页表 2、第 14 页 §5.5 说明实际分布系数按 Born 宽度及 \(a=\alpha_s/(2\pi)\) 展开，原始直方图保存箱积分。未运行 `eerad3hist` 重新归一化。所有下述源文件路径相对于该提交的 `src/`。

| 项目 | 代码中的选择 | 本项目读取 |
|---|---|---|
| 过程和尺度 | `process=1, njets=3`，`core/init.f` 及 `Zqq/sigZQ.f` | 无质量 \(Zqq\) 的无极化、全取向积分非 singlet 部分。Born 归一化后与电磁矢量非 singlet 相同。\(Q=\mu=1\) |
| 耦合及颜色 | `as=2π, cflo=4/3, cn=3, tr=5/2` | \(a=1\) 仅作提取系数，\(N_c=3,n_f=5,T_F=1/2\) |
| LO | `LO, colour_layer=0` | 保留 \(C_F\) |
| NLO | `V, R, colour_layer=3` | 只取 \(C_F T_F n_f\)，结果除以 \(10/3\) |
| NNLO | `VV, RV, colour_layer=6` | 只取 \(C_F(T_F n_f)^2\)，结果除以 \(25/3\)。`core/init.f` 也禁用此颜色的 RR |
| NNLO 全色试算 | `VV, RV, RR, colour_layer=0` | 保留所有已实现颜色，不扣除先前单独计算的味数项 |

`Zqq/sigZQ.f` 的 `sig3ZQ` 调用了包含 `G20` 的振幅，但 `icol=7` 的加法被注释。四、五体分解也未使用独立电荷和，未见矢量流诱导 \(ggg\) 独立通道。不能据此校准 \((\sum_f e_f)^2/\sum_f e_f^2\) 部分。`nloop=-1,-2` 选择单独的修正，低阶项不会混入。对最高味数，初级味迹已由 Born 抵消，五体树级至多再有一次味求和。同味交换失去一个独立的味迹，归入较低味数。

`src/reference_eec.f90` 对 \(i<j\) 写入每对
\[
 w_{ij}=4 E_i E_j z_{ij}(1-z_{ij})/Q^2,\qquad
 z_{ij}=\tfrac14|\hat{\boldsymbol p}_i-\hat{\boldsymbol p}_j|^2,\quad
 1-z_{ij}=\tfrac14|\hat{\boldsymbol p}_i+\hat{\boldsymbol p}_j|^2 .
\]
这样有序对的因子 2 已经包括，另乘 \(2z(1-z)\) 使端点项消失。每个次级夸克对真实事件有 1 个 PP、4 个 PS、1 个 SS。三体映射后为 1 个 PP、2 个主腿和母胶子的配对。程序的 `var` 取 \(\sum w_{ij}\)，在 `fillhists` 内除去该权重再写各对贡献。缓存上一次 `ecuts_ana` 是必要的，某些天线已将测量映射为三体，但 `bino` 的参数仍为 4。每个事件还写 \(k=0,\ldots,4\) 五个独立累加器，统计量彼此相关。它们直接给
\[
 I_k[X]=\int_0^1 2z^{k+1}(1-z)\,X(z)\,dz,\qquad
 \langle C_{\rm par}\rangle_X=3 I_0[X].
\]
50 个等宽箱的中心、边界和箱平均分别保存在 `z_mid,z_lo,z_hi,*_avg`，被平均的是 \(2z(1-z) X(z)\)。不得拿中心处的 \(X(z)\) 直接比较。`*_moment` 未除箱宽。所有量无量纲。

## 2. 最高味数在代码中的有限组合

这是对公开天线程序有限被积函数的代数提取。程序已经合并重整化和积分减除项，三体部分不等同于裸 VV。独立维数极点推导见 [bubbles.md](bubbles.md)。下文对任意无端点贡献的红外安全测量 \(J_n\) 写公式。设 \(y_{ij}=2p_i\cdot p_j\)，\(Q^2=1\)。`Zqq/sigZQ.f` 及 `core/phaseee.f` 给出有标号相空间
\[
 dP_3=128\pi^3d\Phi_3=dy_{13}dy_{23},\qquad
 dP_4=2048\pi^5d\Phi_4=dA\,dB\,du\,\frac{d\Omega_{34}}{4\pi}.
\]
三体域为正单纯形 \(y_{13}+y_{23}<1\)。四体 \(u=y_{34}>0,\ A=y_{234},\ B=y_{134}\)，\(0<A,B<1,\ \max(0,A+B-1)<u<AB\)，衰变立体角为整个球面。这里 \(y_{ijk}=y_{ij}+y_{ik}+y_{jk}\)。全部能量为正。`acceptcuts4` 和 `fillcommon4pee` 用最小不变量把四体分成六个区域，求和恢复全域。另旋转衰变方位 \(\pi/2\) 与原事件平均，权重有 \(1/2\)。不要再引入相同粒子统计因子。

令 \(T=[(1-y_{13})^2+(1-y_{23})^2]/(y_{13}y_{23})\)、\(L=\ln y_{13}, M=\ln y_{23}\)。从 `sig3ZQ` 和 `Zqq/vvirtZQ.f` 的 `FR,F20,F11` 分别得到
\[
 B_f^{(3)}=\int dP_3\,T J_3\,[-2+(L+M)/3],
\]
\[
 C_{ff}^{(3)}=\int dP_3\,2T J_3
 \bigg[\frac{182}{81}-\frac49\zeta_2-\frac23(L+M)+\frac19(L^2+M^2)\bigg].
\]
\(B_f,C_{ff}\) 已剥离表中颜色。在 `vvirtZQ.f` 原版约第 322、3717、6270 行，`GYZ1(0),HZ1(0)` 依次为 \(L,M\)，两个零对应对数平方的一半。单一排序的三项分别为
\[
 \frac{F_R}{T}=\frac{182}{81}+\frac{\zeta_2}6-\frac{13(L+M)}{27}-\frac{LM}{18}+\frac{L^2+M^2}{36},
\]
\[
 \frac{F_{20}}T=-\frac{17\zeta_2}{18}-\frac{5(L+M)}{27}+\frac{LM}{36}+\frac{5(L^2+M^2)}{72},
\qquad
 \frac{F_{11}}T=\frac{\zeta_2}3+\frac{LM}{36}+\frac{L^2+M^2}{72}.
\]
混合对数严格相消，两个排序相加产生整体系数 2。`src/reference_source.py` 从固定哈希的 Fortran 文件提取这三项并验证，见 `results/reference_source.json`。

四体标号 \(1=q,2=\bar q,3=q',4=\bar q'\)。先写出 `core/ants.f` 的 `B40`、`E30`。定义 \(h=y_{12},c=y_{13},d=y_{14},e=y_{23},f=y_{24},g=de-cf\)，有
\[
\begin{split}
 u^2B_4^0={}&\frac{hu(2h+B+A)-2h(cf+de)+(c-d-e+f)g}{BA}\\
 &+\frac{2hcd+hu(c+d)+(c-d)g+u(ce+df)}{B^2}
 +\frac{2hef+hu(e+f)-(e-f)g+u(ce+df)}{A^2},\\
 E_i={}&E_3^0(i,3,4)=\frac{(y_{i3}^2+y_{i4}^2)/u+y_{i3}+y_{i4}}{y_{i34}^2}.
\end{split}
\]
与谱密度路线的约定 \(X=c-d,Y=e-f\) 比较，`reference_source.py` 先校验上述紧凑式同原程序严格相等，再用 `check_trace.py` 的 Dirac 迹符号化简，得到
\[
 u B_4^0=F-H_{rr}/u=\tfrac23G .
\]
这个等式在整个四体域成立，含相关衰变角。它在两路线间核对了四体归一化和自旋依赖。

令 \(\mathcal M_i\) 把 \(i,3,4\) 所在天线映为两条无质量动量，另一初级腿不动。定义
\[
 \mathcal K[J]=B_4^0J_4-\tfrac12\big[E_1(TJ_3)_{\mathcal M_1}+E_2(TJ_3)_{\mathcal M_2}\big].
\]
`Zqq/aversub0ZQ.f` 的 `B40s` 对每条天线显式有 \(1/2\)。`Zqq/aversub2ZQ.f` 的 `VS1bcNF2` 中原系数为
\[
 -10/9+\tfrac23\ln(u/y_{i34})-2\beta_f\ln y_{i34}
 =-10/9+\tfrac23\ln u,\qquad \beta_f=-1/3.
\]
此时没有 \(1/2\)。`sig4ZQ` 的真实项则是 \(2\,{\tt ee5} B_4^0\)。两边合并得到
\[
 B_f^{(4)}=\int dP_4\,\mathcal K[J],\qquad
 C_{ff}^{(4)}=\int dP_4\,(-20/9+\tfrac43\ln u)\mathcal K[J].
\]
因此四体乘子只作用于整套已局域相减的四体项。绝不能将其用于整个 NLO 角分布。三体积分项和四体积分项均按上述同一方案相加。

映射由 `core/kinematics.f` 的 `pmap4to3old,DAK` 给出。对顺序 \((a,j,b)=(1,3,4),(3,4,2)\)，记 \(P=y_{aj},R=y_{jb},D=y_{ab}\)，令
\[
 r=R/(P+R),\quad \rho=\sqrt{1+4r(1-r)PR/[(P+R+D)D]},
\]
\[
 x=\tfrac12[1+\rho+R(1+\rho-2r)/(P+D)],\quad
 t=\tfrac12[1-\rho+P(1-\rho-2r)/(R+D)].
\]
替换成 \(p'_a=xp_a+rp_j+tp_b,\ p'_b=p_a+p_j+p_b-p'_a\)，依次对应 \((1',g),(g,2')\)。两者平方为零，局部守恒。单独一个方位有 \(\cos 2\phi\) 自旋关联，平均旋转 \(\pi/2\) 后 \(1/u\) 项抵消。对光滑测量余项可有 \(u^{-1/2}\ln u\)，相对 \(du\) 可积。`src/reference_local.py` 用 75 位十进制精度对三条路径测试 \(10^{-3}\) 至 \(10^{-15}\)，检查四动量、壳条件、置换和局域相消。`results/reference_local.csv` 的三条路径末端在扣除 NNLO 对数乘子前的幂分别约为 \(-0.499997,-0.499991,-0.500000\)。这是单共线极限检验，没有穷尽多重软共线或一般颜色的极点抵消。硬箱边界需要积分意义的 IRC 安全性，未假设逐事件每箱都连续。

## 3. 蒙特卡洛精度、截断和外部数值

使用 `data/reference_eerad/` 中的 `.card`、`.log` 与原始 `.dat`。`core/eerad3lib.f` 的 `ghiman` 在 `istat=2,3,≥11` 分别累加每次生产迭代的总和与平方、计算误差、写入文件。若同一箱第 \(j\) 次迭代的贡献为 \(x_j\)，所用估计是
\[
 \bar x=\sum_j x_j/n,\qquad
 \delta\bar x=\sqrt{\frac{\sum_j x_j^2/n-\bar x^2}{n-1}}.
\]
这是源程序内按迭代计算的统计误差。日志里 VEGAS 的加权积分摘要和直方图的简单算术平均可能不同。不同粒子数独立种子按方差相加，同一事件多个箱、多个矩和天线项高度相关，未用独立箱假设传播到矩。脚本先对简单求和与单独 \(I_0\) 累加做回归。未估计全协方差，也没有把截断效应或有限浮点精度纳入 `*_err`。

`reference_lo_comparison.csv` 和 `reference_nf_comparison.csv` 分别与已知解析式做同箱平均。Gauss–Legendre 取 12 和 22 点，物理端箱按距离作四次换元，使用 27 位工作精度和双精度节点。两个阶数的最大求积变化依次为 \(6.7\times10^{-8},1.3\times10^{-6}\)，最大绝对统计偏差为 \(2.65,2.54\) 个标准误。这里的 LO 保留 \(C_F\)，NLO 只检验 \(B_f\)。这也独立测试了程序对 PP、PS 和 SS 的合并测量。

四体 `acceptcuts4` 要求所有 \(y_{ij}\ge y_0\)，三体 `p3generic` 亦对 \(y_{23}\) 设下界。手册表 2 写 \(y_0\ge 10^{-8}\)，实际 `core/init.f` 接受区间 \([10^{-12},10^{-4}]\)。\(10^{-9},10^{-10}\) 属于超出手册范围的稳定性试验。`reference_nf2_cut.csv` 的结果节选如下。

| \(y_0\) | \(I_0[C_{ff}]\) | \(3C_F(T_F n_f)^2 I_0[C_{ff}]\) |
|---|---:|---:|
| \(10^{-6}\) | \(45.0226(152)\) | \(1125.57(38)\) |
| \(10^{-7}\) | \(45.3117(148)\) | \(1132.79(37)\) |
| \(10^{-8}\) | \(45.3928(167)\) | \(1134.82(42)\) |
| \(10^{-9}\) | \(45.4478(218)\) | \(1136.20(54)\) |
| \(10^{-10}\) | \(45.4851(333)\) | \(1137.13(83)\) |
| \(10^{-8}\) 另一 RV 种子、未加速 | \(45.3833(162)\) | \(1134.58(41)\) |

`reference_nf2_bins.csv` 和 `reference_nf2_moments.csv` 采用扫描中最小的截断，`reference_nf2_y8_*` 另保留符合手册范围、未加速 RV 的独立结果。两次 \(10^{-8}\) 共用 VV，不能视为完全独立。\(I_0\) 的截断偏差在 \(10^{-8}\) 仍清晰可见。\(10^{-10}\) 的统计误差较大，不能据此声称已严格外推到零。以项目内 `results/moments_exact.json` 的独立剥色结果 \(136.4144619395994/3\) 比较，\(10^{-10}\) 差 \(0.01365\)，约 \(0.41\) 个标准误。采用 `bubbles_bins.csv` 时，50 箱的绝对差除以 EERAD3 标准误的最大值约为 \(2.75\)。此数值只用于诊断，未给每箱赋予独立高斯分布。

[0903.4658v2](https://arxiv.org/abs/0903.4658v2) 文内第 13 页表 2 第三列给 \(n_f^2\) 对 \(\langle C_{\rm par}\rangle\) 的贡献 \(1123.5\pm0.5\)。同文第 5–6 页说明第一矩用不变量截断 \(\delta_0=10^{-6}\)，另有事件形状截断，相关系统误差估计为 6%，并未计入该表。必须把这一差异与上面的截断扫描一并报告。两版程序的技术参数和观测量切口并非完全相同。

全色非 singlet 试算采用 \(y_0=10^{-6}\)。三体 VV、四体 RV、五体 RR 各自 \(I_0\) 为 \(983.7\pm2.3,-139.9\pm57.3,225.3\pm127.4\)，和为 \(1069.2\pm139.7\)。这组数据只能用于验证程序覆盖三组有限余项的流程。RR 仅 4 个生产迭代，独立低统计 VV 种子的中心值 \(955.1\pm5.3\) 也偏离较大。有限样本给出的误差不稳，角箱噪声普遍很大，不能以此作精密拟合。若需继续，优先加大五体统计量并检查三体端点消减误差，保留各自独立的种子。

## 4. 已发表图像与拟合

以下只有图形坐标、刻度和 PDF 路径读数，没有获得作者的原始抽样与协方差。数字化文件保留计算中间位数以便复算，实际精度低于输出的小数位数。

- [1708.04093v2](https://arxiv.org/abs/1708.04093v2) 第 2 节式 (2.1)–(2.6) 以及 PDF 第 5 页图 1。仅取 `FO_0p118.pdf` 的 LO、NLO、NNLO 中央固定阶曲线。图为 \(d\Sigma/d\chi\)，单位 \({\rm rad}^{-1}\)，覆盖 100 个 \(1.8^\circ\) 的等宽角度箱。这里 \(\chi=\pi-\theta_{ij}\)，故本项目 \(z=(1+\cos\chi)/2\)。设三个曲线高度为 \(L,N,T\)，令 \(s=\Delta\chi/\Delta z\) 其中 \(\Delta\chi=\pi/100\)，\(a=.118/(2\pi)\)。在 \(Q=\mu,\ n_f=5\) 下得
\[
 \bar A=sL/a,\quad \bar B=s(N-L)/a^2,\quad \bar C=s(T-N)/a^3,\quad C=\bar C+2\bar B+5.636921636439109\,\bar A .
\]
  `reference_1708_digitized.csv` 给出的系数都是 **未加权 \(dz\) 密度的箱平均**。95 箱可全由图直接恢复 \(C\)，96 箱可恢复 \(\bar C\)。最后一箱的 LO 被截断，另列 `C_Fig1_using_known_lower_orders` 用已知 \(A,B\) 修正。图下半部分 \(N/T\) 比值独立读出后和上图相除最大绝对差为 \(6.8\times10^{-5}\)。`Cbar_readout_sensitivity` 模拟上下两线各偏差 0.005 PDF 点对 \(\bar C\) 的影响，不是积分统计误差。图中所给色带是尺度变化，未当成 Monte Carlo 误差。用 8 点 Gauss–Legendre 同箱独立积分，\(A,B\) 绝对相对误差的中位数为 \(4.2\times10^{-5},1.83\times10^{-3}\)。电荷分解未说明。
- [1603.08927v1](https://arxiv.org/abs/1603.08927v1) 式 (5)、(11)，PDF 第 4 页图 4、6，另核对 [PRL 正式版](https://doi.org/10.1103/PhysRevLett.117.152004) 的 \(\sin^2\chi\) 纵轴。其横轴的实际朝向由 LO 决定。图中左端 LO 大，匹配 \(z\to1\)，因而对图坐标 \(x\) 取 \(z=(1-x)/2\)。这和式 (11) 使用互补角的书面定义有符号差异，不能机械沿用。若按该方向理解，\(\sin^2\chi\,d\Sigma/dx=2z(1-z)\,d\Sigma/dz\)。`reference_1603_digitized.csv` 的 `Fig6_weighted_C` 是第 6 图 49 个可见箱的直接读取，`Fig6_error_bar` 是原图上下误差线半宽。首箱超出上边框，保留 NaN。第 4 图的 LO 与解析积分之比的中位数 \(0.995731\)，图 4 的 \((\mathrm{NNLO}-\mathrm{NLO})/a^3\) 与图 6 之比的中位数 \(0.995655\)，存在未解释的小整体偏差。另列 `Fig4_diff_rescaled` 仅供诊断，以经验 LO 比值作除数，首箱约 \(2024\)，不赋统计误差。图 4 的两个 LO 点因矢量线段简化未直接读出。按此法估计 \(C_{\rm par}\) 三阶系数约 \(3021\)，明显偏离 [2009.00281v3](https://arxiv.org/abs/2009.00281v3) PDF 第 9 页表 1 的 Born 归一化 \(3525(3)\)。不依此图确认纯电磁结果、味数或电荷内容，更不把该偏差作为已确定的物理修正。
- [2403.04077v2](https://arxiv.org/abs/2403.04077v2) 式 (9)、(67) 和第 20 页式 (70) 是 \(\sigma_{\rm tot}\)、\(\alpha_s/\pi\) 约定。文章描述约百点的表格，检索到的 arXiv 来源中未见该表。`reference_fit.py` 只在整箱包含于 \([.01,.98]\) 时使用其拟合，以项目 `endpoints.py` 的 \(d_k\) 恢复背对背项，换算
\[
 C_{\rm est}=8\left[\mathcal C_{\rm fin}^{\rm fit}+
 \sum_{k=0}^5 d_k \frac{\ln^k(1-z)}{1-z}\right]+r_1B+(r_2-r_1^2)A .
\]
  这里 \(d_k\) 按该文约定，\(A,B\) 按本项目约定，\(r_1=2,r_2=5.636921636439109\)。`reference_2403_fit_diagnostic.csv` 是加权箱比较，`reference_1708_digitized.csv` 中的 `C_AF_fit` 则按其未加权箱比较。后者有共同定义域的 \(C\) 与拟合之绝对相对差中位数约 6.1%。拟合和数字化可能共享同一原始 Monte Carlo 计算，不能计为两个独立检验。
- 已核对 [1606.03453v2](https://arxiv.org/abs/1606.03453v2) 的 CoLoRFulNNLO 相关资料，另查 [2603.19162v2](https://arxiv.org/abs/2603.19162v2) PDF 第 2 页及 [2612.07378v1](https://arxiv.org/abs/2612.07378v1) 第 1 页对两点普通 EEC 进展的陈述。后者仍将一般 QCD 全角 NNLO 列为数值结果。检索未获得全颜色、已独立给出矢量 singlet 的全角解析 \(C(z)\) 或相应分箱表。此判断限于实际检索的公开来源。

## 5. 复算

在 `eec_nnlo/` 下操作。保留原始随机种子、运行卡、标准输出与直方图。普通离线复算只需 Python、NumPy、mpmath、SymPy，重新提取图形还要 PyMuPDF。创建本地程序用 GNU Make、gfortran 14.2.0、`-O3 -fno-automatic`，串行编译。`reference_run.sh` 给出各次种子及命令行覆盖的迭代、样本数。原环境缺少 Fortran 前端，脚本包含 Debian 13 x86-64 下在本地目录展开并校验匹配 GCC 14 开发包的备选。没有修改系统编译器。EERAD3 原程序按 GPL 发布，复算时下载固定提交，并在新建目录内构建。

~~~bash
python src/reference_reduce.py --validate
python src/reference_local.py
python tests/test_reference.py

# 新建临时构建目录，重放小样本
bash src/reference_run.sh smoke
python src/reference_source.py

# 全量重放。源码和抽样命令均列在脚本中
bash src/reference_run.sh all

# 图形来源
mkdir -p refs/reference
curl -fsSL https://arxiv.org/src/1603.08927 -o refs/reference_1603.08927.tar.gz
curl -fsSL https://arxiv.org/src/1708.04093 -o refs/reference/1708.04093.tar.gz
python src/reference_figure.py
python src/reference_fit.py
python src/reference_1708.py
~~~

`src/reference_prepare.py` 在原代码之外安装 EEC 测量，并将数值输出从 5 位有效数字增至 15 位。`--fast` 还依据第 2 节等式简化第六颜色的 VV，跳过同色 RV 中无用的盒函数预计算。独立重建后用相同种子重复 `smoke` 的 10 个表，所有中心值逐项重现。比较优化前后的代码，RV 直方图和矩逐项一致，VV 箱中心最大相对差 \(4.2\times10^{-8}\)，与原程序 `1./6.` 等默认单精度字面量相容。未改动原程序其余颜色的振幅。原始生产任务逐条执行，`all` 是同一组合的复跑入口，未额外重复一次全量生产。重放只与随附记录比较，不覆盖记录。不同编译器、浮点平台及积分网格可能导致不同随机轨迹。

## 6. 独立调用 Fortran 两圈有限余项，逐色投影三体角度

另一个检验直接链接原始 `vvirtZQ.f` 与 `hplog.f,tdhpl.f`，跳过 EERAD3 的直方图和重要性抽样，单独调用 `tjme20,tjme11,tjmeRR`。最后一个 R 表示三体积分减除后的有限修正，并非五体 RR。先固定 \(z\) 消掉测量 delta，做一维确定性积分。这里比较的是同一个天线方案的两套求值器，不能作为独立重算两圈振幅的证据。

[hep-ph/0112081v1](https://arxiv.org/abs/hep-ph/0112081v1) PDF 第 13 页式 (4.17) 的颜色排列为 \(A,\ldots,F\)，另有 \(G_{20}\)。本节六项分别剥去
\[
 (N-1/N)\times(N^2,1,N^{-2},Nn_f,n_f/N,n_f^2)
\]
并对 singlet 单独剥去 \(\kappa=N_\gamma (N-1/N)(N-4/N)\)。原式 \(G_{20}\) 的颜色权重是 \(N_\gamma(4/N-N)\)，因此在这个约定下应反号。此处显式调用了原程序返回但未加入 `sig3ZQ` 的 \(G_{20}\)，与蒙特卡洛参考样本的电荷范围不同。

对 \(t=x_i\)，设 \(D=1-zt,\ v=(1-t)/D\)，三项不变量为 \((ztv,(1-z)t/D,1-t)\)。当 \(t\) 和 \(v\) 交换时相空间测量权重保持不变，可只积到 \(T=1/(1+\sqrt{1-z})\)。对三项不变量的所有六个排列取前两项作函数变量 \(y,w\)，即覆盖三个测量对和两种振幅排序。对于一个剥色函数 \(H\)，积分为
\[
 \int_0^T dt\,\frac{t^2 v^2}{2D}\,\frac14\sum_{\rm perm}H(y,w).
\]
系数 \(1/4=2/8\)，其中 2 来自区间折叠，\(1/8\) 来自 \(C_F/4=(N-1/N)/8\)。普通角度密度没有再乘 \(2z(1-z)\)。

`src/reference_vv.py` 以 \(r=-\ln(t/T)\) 换元，对分界 \(0,0.2,1,4,8,14\) 的各段实施 12、20、32 节点 Gauss–Legendre，剩下无穷尾用 5 节点 Gauss–Laguerre。加权核的主导对数至多四次，尾部配合 \(dt=t\,|dr|\) 适用此法。最初尝试 \(t=T x^4\) 的单区间求积，在 \(z=.01,n=72\) 处部分置换达到双精度近端点边界，2dHPL 返回非有限值。改用对数分段后所有采样均为有限实数。\(n=20\) 到 \(32\) 的最大绝对变化为 \(2.77\times10^{-11}\)，并非严格误差上界。

原始常数包含默认实精度字面量，如 `1./6.`。除原编译设置外，单独对 `vvirtZQ.f` 加 `-fdefault-real-8 -fdefault-double-8`，不动 HPL 库，比较 `results/amplitude_qqg_angles.json` 的独立级数法。输出 `results/reference_vv.csv` 共 63 行，`r8_32_F20,F11,FR` 分列有限项。下表为每类九点内最大差。

| 颜色层 | 默认字面量相对差 | 双精度字面量相对差 | 双精度字面量绝对差 |
|---|---:|---:|---:|
| A | \(1.39\,10^{-7}\) | \(4.46\,10^{-16}\) | \(1.12\,10^{-12}\) |
| B | \(2.01\,10^{-8}\) | \(5.17\,10^{-15}\) | \(1.38\,10^{-12}\) |
| C | \(2.00\,10^{-13}\) | \(2.00\,10^{-13}\) | \(1.52\,10^{-12}\) |
| D | \(8.62\,10^{-9}\) | \(1.61\,10^{-16}\) | \(6.83\,10^{-13}\) |
| E | \(1.97\,10^{-7}\) | \(1.19\,10^{-14}\) | \(6.41\,10^{-13}\) |
| F | \(3.95\,10^{-8}\) | \(2.71\,10^{-16}\) | \(1.72\,10^{-13}\) |
| S | \(4.31\,10^{-7}\) | \(3.47\,10^{-15}\) | \(1.75\,10^{-14}\) |

从项目根目录 `eec_nnlo/` 用 `bash src/reference_run.sh vv` 重新下载或校验所需源码，编译、投影并与现有级数结果比对。该命令不会触发蒙特卡洛生产。原程序没有在总截面中使用 G，故只有这一单独的投影校验覆盖三体 \(q\bar qg\) singlet。

## 7. 全颜色三体矩的确定性复核

`src/reference_vv_mom.py` 直接把三体 Dalitz 三角形分为不变量大小次序不同的六区。在任一区，
\[
 (y_{\max},y_{\rm mid},y_{\min})=\frac{(1,p,pq)}{1+p+pq},
 \quad 0<p,q<1,\qquad
 dP_3=\frac{p\,dp\,dq}{(1+p+pq)^3}.
\]
设 \(s_i=y_{jk}\) 为第 \(i\) 条腿的对边不变量，则 \(x_i=1-s_i\)。用
\(z_{jk}=s_i x_i/(x_1x_2x_3)\)，
\(s_i(1-z_{jk})=s_1s_2s_3 x_i/(x_1x_2x_3)\)
避免端点相减。每个分区包含两个振幅排序，K 因子和测量之和只依赖无序的三条边，因此无截断时可将六个排列的和再乘 2。若施加 `p3generic` 的 \(y_{23}\ge\delta\)，则按 \(y_{23}\) 在三条边的排名分别积分。最大边自动满足条件，中间边要求 \(p\ge\delta/[1-\delta(1+q)]\)，最小边要求
\[
 q\ge 2\delta/(1-\delta),\qquad p\ge \delta/[q(1-\delta)-\delta].
\]
对每个排名保留其余两条边的交换和振幅次序的交换。两个积分均对负对数变量作 Gauss–Legendre 求积，有无穷尾时接 4 节点 Gauss–Laguerre。`results/reference_vv_moments.csv` 保存节点数、尾部分界、五个矩和七个颜色系数，\(C_{ff}^{(3)}=8F\)。这是确定性积分，无蒙特卡洛统计误差，变更阶数和分界只量化部分数值敏感度。

- 去掉技术截断，双精度字面量，\(N_c=3,n_f=5\) 非 singlet 三体 \(I_0=987.60969\)，尾部分界由 7 改到 8 的变化约 \(1.1\times10^{-5}\)。剥色 \(I_0[C_{ff}^{(3)}]\simeq28.62687\)。
- 与全色试算匹配，保留原版字面量和 \(y_{23}\ge10^{-6}\)，\(I_0=985.15527\)。主试算的 \(983.73\pm2.32\) 与此相容。低统计另一次 \(955.12\pm5.29\) 则显示小样本统计误差不能充分反映实际波动。
- `results/reference_vv_singlet.csv` 另用 \(G_{20}\) 复核三体矢量 singlet。每个事件的 \(2z\) 加权测量等于 \(\sum_{i<j}y_{ij}=1\)，开区间不加权为 \(1-\sum_i x_i^2/4\)，自关联直接为 \(\sum_i x_i^2/4\)。原始积分给出剥 \(\kappa\) 的包容值 \(-0.78586586988\)，与 `amplitude_qqg_dalitz.json` 引用的包容结果相差 \(1.36\times10^{-9}\)，自关联约为 \(-0.294165662\)。这个交叉检查仅针对 \(q\bar qg\) 末态。
