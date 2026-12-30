# 非 singlet 四体 RV 的闭夸克圈横向顶角

## 1. 结果与边界

按 [项目约定](conventions.md) 在 $Q=\mu=1$、CDR、$d=4-2\epsilon$、$0<z<1$ 工作，提取
$(\alpha_s/(2\pi))^3 C_F C_A T_F n_f$，以 Born 归一化，微分变量为 $z$。
取 $1=q,2=\bar q,3=g(k),4=g(l)$。电流接初级线，闭夸克圈修正三胶子顶角及同一离壳腿的真空极化，外腿无尺度自能置零。
记 $A_\epsilon$ 为三体树的 $d$ 维颜色剥离结果（含相空间及 $\overline{\rm MS}$ 维数因子），$A_j=[\epsilon^j] A_\epsilon$。
本图组的裸系数为
$$
 C^{\rm bare}_{\rm vert}
 =\frac{A_0}{6\epsilon}
 +\underbrace{P(z)+M(z)+S(z)+\frac{19}{18}A_0}_{\text{减去 }A_\epsilon/(6\epsilon)\text{ 后的有限项}}
 +\frac{A_1}{6}+O(\epsilon).
$$
$P,M,S$ 是 PP、PS、SS 在 $f^\nu$ 调节下的 Mellin 有限部，$f=s_{34}$。
$P,S$ 只需对数、二对数和三对数，$M$ 还使用至多权三的 GPL。本项单独含红外极点。没有计入作用于整个四体树的耦合反项、其余四体通道、五体树或三体虚项。配对时须整体匹配所用减除方案，不能把它直接加到已含积分减除项的 VV 或 EERAD3 的有限余项。

[求值器](../src/ca3.py) 的 `components(z)` 依次返回 $P,M,S,A_0/6$ 与上式括号，`laurent(z)` 返回裸 $1/\epsilon,\epsilon^0$ 系数。[九点裸系数](../results/ca3_laurent.json) 在 $z=1/2$ 为
$0.606430074027250/\epsilon+13.28433577342425$。$A_1$ 取自项目已有的 [超几何解析解](ibp_pp.md) 及其参数导数。

## 2. 横向张量与系数

设 $r=k-l$，$J$ 是 [初级离壳辐射流](ibp_pp.md)（胶子动量 $k+l$）。定义
$$
 V_{\rho\mu\nu}=g_{\mu\nu}r_\rho+g_{\nu\rho}(k+2l)_\mu-g_{\rho\mu}(2k+l)_\nu,
\quad E_{\mu\nu}=g_{\mu\nu}-2l_\mu k_\nu/f,\quad W_{\mu\nu}=J\cdot r\, E_{\mu\nu}/f .
$$
树的 $t^3t^4$ 与 $t^4t^3$ 系数分别为 $D_{34}-J V/f$ 和 $D_{43}+J V/f$，其中 $D$ 是固定色序下电流三个插入位置的和。
反转费米子圈给色因子 $T_F[t^3,t^4]$。圈顶角的两条实胶子 Ward 收缩均由费米子传播子之差化成两点函数，与离壳腿泡相消。可取两胶子极化都正交 $k,l$，则剩下的矢量由 $k,l$ 张成，$J\cdot(k+l)=0$，只剩 $J\cdot r$ 乘极化内积。恢复任意物理规范即 $W$。

以下独立做 $d$ 维投影。令 $D_0=L^2,D_1=(L+k)^2,D_2=(L-l)^2$，取外投影 $r,e,e$，$e^2=-1$。树 $rVe e=f$。
三角分子是 $\operatorname{tr}[\not r(\not L+\not k)\not e\not L\not e(\not L-\not l)]$。分子含 $D_1,D_2$ 的项约掉相应腿后无尺度。其余项用
$(e\cdot L)^2\to-(D_0+D_0^2/f)/(d-2)$，迹除以 4 给出
$$
 -D_0^2-fD_0+4(D_0+f/2)(D_0+D_0^2/f)/(d-2).
$$
约去 $D_0$，对 $1/(D_1D_2)$ 用张量泡矩 $\langle D_0\rangle=-f/2$、$\langle D_0^2\rangle=df^2/[4(d-1)]$。这些矩也可在 $k+l$ 静止系用两体割的方向平均得到，无尺度项为零。
相对树三胶子图、提出 $a_s T_F n_f e^{\gamma_E\epsilon} I_2/2$ 后，三角与真空极化分别为
$$
 2-\frac4{(d-1)(d-2)},\qquad -\frac{2(d-2)}{d-1}.
$$
这里 $a_s=\alpha_s/(2\pi)$，$I_2=(-f-i0)^{-\epsilon}\Gamma(1+\epsilon)\Gamma^2(1-\epsilon)/
[\epsilon(1-2\epsilon)\Gamma(1-2\epsilon)]$。和为 $2(d-4)/[(d-1)(d-2)]$，恰好消去泡极点。由于树的交换子系数为负，圈实部为
$$
 a_s T_F n_f[t^3,t^4] k_\epsilon f^{-\epsilon} W,\quad
 k_\epsilon=\frac{2e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\Gamma^2(1-\epsilon)\cos(\pi\epsilon)}
 {(d-1)(d-2)(1-2\epsilon)\Gamma(1-2\epsilon)}
 =\tfrac13(1+11\epsilon/3)+O(\epsilon^2).
$$
与 [Bern、Dixon、Kosower，hep-ph/9708239v1](https://arxiv.org/abs/hep-ph/9708239v1) PDF 第 12 页式 (2.13)、第 43 页式 (8.2) 对照，按该文排列 $(1,2,3,4)=(q,g,g,\bar q)$，费米子圈只留下负的标量原始振幅项，异螺旋度为零，同螺旋度为反对称有理式。这里只用作四维结构交叉检查。

记两树色序与 $W$ 的自旋和实干涉（不含因子 2）为 $L_1,L_2$。颜色迹为 $\pm C_F C_A/2$，再乘干涉 2、相同胶子 $1/2!$、Born 迹逆 $1/[2(d-2)]$ 及 $(8\pi^2)^2/(16\pi^2)^2$，得
$k_\epsilon f^{-\epsilon}(L_1-L_2)/[16(d-2)]$，相空间的维数因子另计。交换两胶子可合并为单色序核 $H=L_1/48$（四维），须同时求和全部测量对。

## 3. 共线局部项

开区间内需减除 $k\parallel l$。单个初级与胶子共线时，只有干涉的树侧带分裂奇点，行为至多 $1/\sqrt{s}$。在单软胶子极限，$J\cdot(k-l)$ 因守恒而随软能量消失，$W$ 无软极点。两硬喷注外的双未分辨边界在固定内角必须有软粒子受测，带相应能量抑制。下文逐对给出的角平均中，减去 $f=0$ 后所有剩余边界可积。

取光锥分数 $t,1-t$，横向 $|p_\perp|^2=t(1-t)f$，单位向量 $n$。在共同轴规范下 $E_{ij}=-\delta_{ij}+2n_i n_j$，领先阶 $JV_{ij}E_{ij}=J\cdot r [d-4+1/(t(1-t))]$。对横向 $d-2$ 维球面平均，
$$
 \langle L_1-L_2\rangle=-\frac8{(d-2) f}[1+(d-4)t(1-t)]|J|^2+O(f^{-1/2}),
 \qquad |J|^2=4(d-2)F_\epsilon.
$$
$F_\epsilon$ 为无质量三体核。测量对求和在此极限还原三体测量，SS 仅支持 $z=0$。切口额外测度为 $e^{\gamma_E\epsilon}df\,f^{-\epsilon}[t(1-t)]^{-\epsilon}dt/\Gamma(1-\epsilon)$。加上圈的 $f^{-\epsilon}$，
$$
 -\frac{2k_\epsilon}{d-2}\frac{e^{\gamma_E\epsilon}}{\Gamma(1-\epsilon)}
 \int_0^1[t(1-t)]^{-\epsilon}[1-2\epsilon t(1-t)]dt
 =-\tfrac13(1+19\epsilon/3)+O(\epsilon^2).
$$
$df\,f^{-1-2\epsilon}$ 的留数为 $-1/(2\epsilon)$。故得 §1 的局部项。另用四维核乘 $f^\nu$，保留 Laurent 常数项，这时局部极点为 $-A_0/(3\nu)$。两种调节的差只取决于上述局部系数，不能丢掉乘极点的 $O(\epsilon)$ 项。

## 4. 单序有理核及程序对照

设 $(a,b,c,d',h,f)=(s_{12},s_{13},s_{14},s_{23},s_{24},s_{34})$，总和 1。
取 $B=b+c,G=d'+h,U=B+f,V=G+f,X=b/B,Y=h/G,R=1-af/(BG)$。
记
$$
 A=B(Uf-2V),\quad D=G(Vf-2U),\quad K=2BG+(B+G)f,
 \quad C=-BUf-GVf-4BG-2(B+G)f.
$$
[独立 Clifford 迹](../data/ca3_trace.py) 逐项收缩树图，证明
$$
 H=\frac{(X-R)(AX+K)+Y(CX+K-DR)+DY^2}{6XYUVf^2}.
$$
该脚本也核验了本项目 EERAD3 源包。按 `src/Zqq/sigZQ.f` 第 564、594–617 行与 `virtZQ.f` 第 1315 行，单色序贡献为 `LNF/16`。所核验的 `virtZQ.f` 哈希见 [解析脚本](../src/ca3_spin.py)。其中第 34288 行有 `7**s12`。保留源码不变，解析至内存后仅将该处改读为 `7*s12`，结果与独立迹完全相同。未经改读的原式与迹之差严格为
$$
 \frac{(7^a-7a)c(d')^2f}{6bhU^2V^2}.
$$
例如 $b\to0$ 时取 $a=tA_0',d'=(1-t)A_0', c=tC', f=(1-t)C', h=1-A_0'-C'$，此项一般有非零 $1/b$ 留数。它破坏了本来可积的单腿共线行为。该结论限本地哈希匹配的函数及上述调用，其他版本或文献分箱是否受影响须另行核查。

## 5. 实测对与 PP、SS 积分

取实测对能量分数 $x,y$，$u=1-zx,V_x=1-x,Y_*=V_x/u,g=zxy,m=1-x-y+g$。正能区域
$0<x<1,0<y<Y_*$，每个无序对有 $dx\,dy\,(xy)^2/2$ 乘剩余两体方向的归一化球平均。来自 $\delta(z-s/(xy))=xy\delta(s-zxy)$ 及能量权重。PP 为 12，PS 为 13、14、23、24，SS 为 34。

**PP** 取 $a=g,f=m,U=1-y,V=1-x$。$X$ 均匀，条件方位角平均 $\langle Y\rangle=R+(1-2R)X,\ \langle Y^{-1}\rangle=1/|X-R|$。分子零点消去绝对值奇点，得
$$
 \langle H\rangle_{PP}=\frac{(A+D)(1-2R)+C-2K\ln R}{6UV f^2}.
$$
令 $y=Y_*(1-t)$，$f=V_xt$，$1/R=1+qt$，$q=zV_x/(1-z)$。设 $I(t)$ 为含 Jacobian 的被积式，$p=\lim_{t\to0}tI(t)$ 正好等于 $-1/3$ 倍三体 PP 密度。积分取
$\int_0^1(I-p/t)dt+p\ln V_x$。部分分式只需 $0,-1/q,-(1-z)x/V_x$，最高二阶；例如 $Q=\ln[u/(1-z)]$ 时
$$
 \int_0^1\frac{\ln(1+qt)}{t+(1-z)x/V_x}dt
 =Q^2/2-\ln u\ln x+\operatorname{Li}_2(z)-\operatorname{Li}_2(zx).
$$
再以 $u$ 分部积分，最高新矩为 $S_{1,2}(z)=\int_0^z \ln^2(1-t)dt/(2t)$，其三对数表达见求值器。

**SS** 取 $f=g,a=m,L=x+y,\Delta=\sqrt{L^2-4g},V=L-U$。$U$ 在 $(L\pm\Delta)/2$ 间均匀，$h=b+y-U$，
$\langle 1/b\rangle=\Delta/|(x-g)U-g(1-y)|$，$1/h$ 由交换 $x,y$ 和 $U,V$ 得到。分式分解后仅余符号函数乘简单极点。积分得
$$
 6g^2\langle H\rangle_{SS}=4g-2(gL-4g+2L)\mathcal J+T(x,y)+T(y,x),\quad
 \mathcal J=\frac1\Delta\ln\frac{L+\Delta}{L-\Delta},
$$
$$
 T(x,y)=\frac{g(1-y)}y\ln\frac{(x-g)^2}{g(1-y)^2}
 +(2-g/x)\ln\frac{[x(L-g)-g]^2}{g(x-g)^2}
 -(2-gL/(xy))\ln\frac{xy-g}{(x-g)^2}.
$$
$T$ 固定 $y$ 积去 $x$ 后只需 $1-zy$ 的 Laurent 单项式乘单对数。含 $\mathcal J$ 部分按 [SS 的 Hermite 约化](nlo_ss.md) 令 $r=\Delta/L, k=2/(1+r),\delta=(1-r^2)/4$，先积 $0<L<k$。除整体 $1/(12z^{5/2})$，$dr/\sqrt{r^2-1+z}$ 的系数为
$r\delta k^4-2(\delta k^4/4-4\delta k^3/3+k^2)\ln[(1+r)/(1-r)]$。
[精确代数脚本](../data/ca3_derive.py) 给出两种实测对全部约化系数，运行不依赖拟合或数值积分。

## 6. PS 方位角、共线有限部与解析积分

合并初级腿 1 的相邻对 13 和非相邻对 14，初级腿 2 用整体反序给相同答案。取 $L,\Delta,\mathcal J$ 同 §5，$n=y-g,\rho=g/n,t=f/n,\eta=gm/[n(x-g)]$，$t$ 在 $(0,1)$ 均匀。
两种情形都有 $V=1-x$。13 固定 $b=g,h=m$，14 固定 $c=g,d'=m$，后者有 $b=U-g-f,h=n-f$。
未测球上
$$
 \alpha=gV/n,\quad \beta=L-\alpha,\quad B'=2g-\alpha L,\quad
 \bar U=\alpha+(L-2\alpha)t,\qquad
 U=\bar U+2(x-g)\sqrt{\eta(1-\eta)t(1-t)}\cos\phi .
$$
这是未测两体静止系中以实测胶子为极轴的参数化。于是
$$
 \langle U^{-1}\rangle=1/D(t),\qquad D^2(t)=\alpha^2+2B't+\Delta^2t^2,
 \qquad \langle (U-g-f)^{-1}\rangle=1/[(x-g)|t-\eta|].
$$
$U-g-f$ 极点的系数含因子 $t-\eta$。先对 $U$ 做部分分式，得到两项之和的角平均
$$
 6n^2\langle H_{13}+H_{14}\rangle=R(t)+\mathrm{sgn}(t-\eta)S(t)+Q(t)/D(t).
$$
$R,S,Q$ 对基 $(1/t^2,1/t,1/(t-1),1/(t+\rho),1)$ 的三组有理系数依次见 [数据表](../data/ca3_poles.json)，按行标记 $2,1,p,r,0$。符号脚本由 §4 独立核重建整张表，检验
$$
 R_2-S_2+Q_2/\alpha=0,\qquad R_p+S_p+Q_p/\beta=0.
$$
除去 $t=0$ 的对数发散外，两端都有限。记
$P_t=R_1-S_1+Q_1/\alpha-B'Q_2/\alpha^3$，
则 $\int_0^{Y_*}(xy)^2P_t\,dy/(12n^2)$ 严格等于 $-1/3$ 倍三体单个 $qg$ 密度。此处的 $n^{-2}$ 由 $f^{-2}$ 产生，$dt$ 是归一化角测度，不带额外 $n$。

取两端相同截断的常数项，$R$ 的积分为 $R_0-R_2$，$S$ 含符号后依次乘
$$
 (2/\eta-1,-2\ln\eta,-2\ln(1-\eta),\ln[\rho(1+\rho)/(\rho+\eta)^2],0),
$$
其中 $S_0=0$。$Q$ 对应
$$
 J_1=\frac1\alpha\ln\frac{\alpha^2}{g},\quad
 J_2=\frac{-\beta+B'/\alpha-B' J_1}{\alpha^2},\quad
 J_p=-\frac1\beta\ln\frac{\beta^2}{g},\quad
 J_r=-\frac{\ln y}{\rho(1-y)},\quad J_0=\mathcal J.
$$
可用 $1/t$、$1/(t+\rho)$ 代换及 $(D/t)'$ 直接验证。加上 $P_t\ln n$，乘 $(xy)^2/(12 n^2)$，再积 $x,y$，即单初级腿部分。[早期积分路径](../src/ca3_check.py) 直接算到这一步。

平方根项与 $m=0$ 处的表观极点可合并，取出
$$
 \frac{xy}{12z}\left[(L+2)\mathcal J-
 \frac{(2-L)\mathcal J+\ln g}{m}\right],
 \qquad -\frac{xy}{6 z m}\ln(V/n).
$$
前式的分子在 $m=0$ 消失。后式对 $y$ 的积分为 $-xY_*^2(\zeta_2-1)/(6zV)$。
余下项对 $y$ 是至多一次多项式乘单对数，对数的参数只有常数和线性因子 $y,1-y,1-zy,m,y+x(1-z)/u$。逐个积去再转到 $u$，只需 §5 的初等对数矩。结果连同后式为 `regular(z)`。脚本中 $F=\ln(1-z),Z=\ln z,Li=\operatorname{Li}_2(z),Z2=\zeta_2$。

### 平方根部分的 GPL 解

前式对称，令 $h_*=|x-y|/L$，折叠后 $dxdy=L\,dL\,dh_*$，
$r=\sqrt{1-z+zh_*^2}$，$w=(1-r)/(1+r)$，$L=(1+w)s$。于是 $0<s<1$，
$g=ws^2,m=(1-s)(1-ws)$。写 $\mathcal L=-\ln w$，中括号化成
$$
 \mathcal L\frac{1+w-2w/(1-ws)}{1-w}
 -\frac{2\ln s}{(1-s)(1-ws)}.
$$
乘 $w(1+w)^2 s^3/(12z^2)$ 后积 $s$，新函数只有
$\mathcal D=\operatorname{Li}_2(w)-\mathcal L\ln(1-w)$。
单初级腿平方根答案为
$$
 \frac1{12 z^{5/2}}\int_{\sqrt{1-z}}^1
 \frac{dr}{\sqrt{r^2-1+z}}\,\left(R_0+R_L\mathcal L+R_D\mathcal D\right),
$$
$$
 R_0=2/w+5/2-2w-5w^2/2+2\zeta_2(w+w^2),\quad
 R_L=2/w+3+23w/12+7w^2/6+w^3/4,\quad
 R_D=-2/w-2/w^2.
$$
$w\to0$ 时 $\mathcal D=w(1+\mathcal L)+O(w^2\mathcal L)$，表观 $1/w$ 正好消失。为给出有限 GPL 多项式，设 $q=\sqrt z,c=\sqrt{1-z},p=r+\sqrt{r^2-c^2},t=(1+q-p)/(2q)$，反向积分，终点为 $T=(1+q-c)/(2q)$。令
$$
 p_0=(1+q)/(2q),\quad p_\pm=p_0\pm ic/(2q),\quad
 w=\frac{-t(t-1)}{(t-1/q)(t-1-1/q)},\quad
 1-w=\frac{(t-p_+)(t-p_-)}{(t-1/q)(t-1-1/q)} .
$$
纯基 $F=(1,\mathcal L,\mathcal D)^T$ 的微分为
$d\mathcal L=-d\ln w,\ d\mathcal D=-\mathcal L d\ln(1-w)$，仅有七个字母 $0,1,1/q,1+1/q,p_0,p_\pm$。在 $t=0$ 的常数向量为 $(1,\ln[(1+q)/z],0)$，$\mathcal L$ 另含 $-\ln t$。
[GPL 求值器](../src/ca3_gpl.py) 用部分分式和从高权向低权的分部积分确定有理行 $P$ 与常数行 $Q_a$，
$$
 -\frac{R F}{t-p_0}\,dt=d(PF)+\sum_a Q_a F\,d\ln(t-a).
$$
右端首项取上端值减下端常数项。其余项递推前缀添加字母 $a$，起点取切向基点常数，故恰为权不超过三的有限 GPL 组合。代码将基扩一行，按此微分式直接用收敛对数幂级数及 Taylor 分段求值，无相空间求积。下端 $P$ 有负次幂，取常数项前必须与 $F$ 相应正次项相乘。$p_\pm$ 成共轭对，物理支虚部相消。$M=2(\text{regular}+\text{平方根部分})$。

## 7. 复算、精度和局限

从项目根运行，下列命令均已执行。已有的 `amplitude_gpl.partial_factory` 用作有理分式工具，已有 `ibp_three.tree_epsilon` 用于 $A_1$，未使用拟合边界。

```bash
export PYTHONPATH=build/lib:src OPENBLAS_NUM_THREADS=1
python data/ca3_trace.py
python data/ca3_derive.py
python tests/ca3_verify.py --report
python tests/ca3_dim.py
```

- [验证数据](../results/ca3_checks.json) 的 24 个实事件用复 Dirac 矩阵直接计算三个 Ward 收缩，最大归一化偏差 $4.85\times10^{-16}$；与改读后的对称核最大归一化偏差 $3.06\times10^{-14}$。
- 用 28 与 55 位求值检验九个指定点的稳定性。直接积分在 110 位精度下分别对 $x,1-y/Y_*$ 用 47、79 点 tanh-sinh。79 点每维的结果与解析式在三种实测对及极点上的最大绝对差 $1.65\times10^{-12}$。这是实测偏差，未作区间证明。两条路径共用未测球的角平均，直接积分未调用最后两维的解析解或 GPL。
- [维数投影检验](../tests/ca3_dim.py) 检查两项投影及局部展开，另用已有三体数表复算有限项。未与外部独立的 $O(\epsilon)$ 圈振幅库比对。四维程序对照不能独立检验 $19/18$。这项有理顶角的裸 Laurent 系数不决定整个 $C_F C_A T_F n_f$，也没有用完整颜色项的端点或矩作为约束。

## 8. 原始 LNF 异常项的截断依赖

为量化 §4 发现的程序差异，对该项单独施加所有 $s_{ij}>\lambda$，不假设其他版本或文献数值使用这种截断。令 $P$ 为共线母粒子，$A,C$ 是母粒子与另两条腿各自的不变量，$H'=1-A-C$ 为两条旁观腿的不变量。$b\to0$ 取 $P=1+3$，旁观腿 2、4，$h\to0$ 取 $P=2+4$，旁观腿 1、3。$t$ 为母粒子中的初级腿能量分数。代入 §4 得
$$
 (R_b,R_h)=\frac{7^{tA}-7tA}{6H'[1-t(A+C)]^2}
 \left(t(1-t)^3 A^2,\ t^2(1-t)^2 AC\right).
$$
这是原式减独立迹的两个留数。两对同时共线只在端点有支撑。对于内角，测量还原三体形式，故 $\ln(1/\lambda)$ 的系数为
$$
 \int_0^1dx\,\frac{(xY_*)^2}{2u}\int_0^1dt\,
 \frac12\sum_{\pi\in S_3}(R_b+R_h)\big(\pi(zxY_*,1-Y_*,1-x),t\big).
$$
六个排列求和除二等价于三种实测对，每对的两个方向由 $x\leftrightarrow Y_*$ 映射。该系数在 $z=1/2$ 为 $-0.0004970306421181$，在 $z=0.99$ 为 $-0.2045409111454$。运行 `python tests/ca3_shift.py` 可重现 [九点诊断](../results/ca3_shift.json) 及三个局部趋近例。数字只描述给定原始函数与独立迹之差，不是完整程序或某个已发表分箱的误差估计。
