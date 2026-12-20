# 五体 PP 测量中的初级发射干涉

## 1. 约定与已完成的图对

本节沿用 [总约定](conventions.md)、[CDR 五体振幅](cdrq5.md) 和 [mi3](mi3.md) 的 Born 归一化。下列结果只涉及 \(q_1\bar q_2 Q_3\bar Q_4 g_5\) 的直接项，含同味的直接贡献。图对本身随规范而变，有红外极点。物理颜色系数还要补齐未算的图对、其他测量、虚修正、交换项及重整化。

|项目|约定|
|---|---|
|因子|取 \(C_F C_A T_F n_f\) 的系数，\(a^3=(\alpha_s/(2\pi))^3\)，改成 \((\alpha_s/(4\pi))^3\) 乘 8|
|整体|除以 \(\sigma_0\)，\(Q^2=1,\ \mu=Q\)，裸切割，无 UV 或 IR 减除。总截面转换只对完整的各阶相加后使用|
|测量|仅 \(12,21\) 两个有序项，权重合成 \(xy/2\)，\(x=x_1,y=x_2\)。按 \(dz,\ z=(1-\cos\chi)/2\)，相对 \(d\cos\chi\) 的绝对 Jacobian 为 2。背对背对应 \(1-z\to0\)|
|维数与极化|\(D=4-2\epsilon=2h+2\)，\({\rm tr}\,\mathbf1=4\)，电流和胶子均用 \(-g\)，内线取 Feynman 规范|
|迹及重数|[cdrq5.py](../src/cdrq5.py) 的原始带符号迹乘 weights 的第二列并除以 128，已包括非对角的 2，无额外镜像重数|

按 cdrq5.DIA 从零起编号。两侧的 \(S_L,S_R,T_1,T_2,T_3\) 分别记作 \(a\) 侧 6 至 10，\(b\) 侧 11 至 15。第一个 [系数表](../results/v4r_angles.json) 为 \(A_1,B_3\) 分别与两侧十项的干涉，20 对共 154 行。第二个 [系数表](../results/v4r_more.json) 为 \(B_1,A_3\) 分别与两侧十项的干涉，另有 \(A_1 B_1,A_3 B_3\)，22 对共 970 行。每行的两个整数列为按 \(\epsilon\) 升幂排列的有理函数分子与分母。计算 \(A_3,B_3\) 时把 1、2 的动量互换，同时变换分母，得到同一套公式。程序在有理函数域逐行验证了反射对应关系。

与 mi3 第 7 节 PPa 重叠的是 \(A_3 B_3\) 及 \(A_3,B_3\) 各与 \(T_{1b},T_{2b},T_{3b}\) 的干涉，共 7 对。与 [55 对衰变图](cdr_decay5.md) 不重叠。直接合并 55 对和本节 42 对时无需再加 PPa 的 FAf 部分。按 FAf 权重非零计，55 对中有 49 对，合计 \(49+42=91\) 对，未含 \(A_2,B_2\) 与两侧 \(S,T\) 的 20 对及 7 个 \(A_i B_j\) 干涉。索引和九点去重结果见 [汇总](../results/v4r_summary.json)。

## 2. 固定两条探测方向后的两次角平均

令 \(R=zxy,\ M=p_3+p_4+p_5,\ m=M^2=1-x-y+R,\ U=1-y,\ V=1-x\)，
\(A=x-R,\ B=y-R,\ E=mR/A,\ C=B-E\)。在 \(M\) 静止系，\(t=2M\cdot p_5/m\) 服从 \({\rm Beta}(2h,h)\)，\(u=s_{15}/(At)\) 服从 \({\rm Beta}(h,h)\)。记
\[
 L=Cu+E(1-u)+2\sqrt{CEu(1-u)}\,c,\qquad X=s_{15}=Atu,\quad Y=s_{25}=tL .
\]
这是由探测器夹角半角正弦平方 \(E/B\) 直接得到的，\(c\) 是 \(2h\) 维的方位方向余弦，偶矩为 \((1/2)_n/(h)_n\)，奇矩为零。

在 \(K=p_3+p_4\) 静止系，\(s=K^2=m(1-t)\)，\(k=s_{35}/(mt)\) 服从 \({\rm Beta}(h,h)\)。给定 \(k\)，对 \(i=1,2\) 记 \(H_i=(A-X,B-Y)_i\)，
\(F_i=H_i-2(1-t)(Au,L)_i\)。于是
\[
 s_{i3,i4}=\frac{H_i\pm d_i}{2},\quad
 d_i=(2k-1)F_i+2\sqrt{k(1-k)}\,\eta_i,\qquad
 G_{ij}=H_iH_j-2s\,s_{ij}-F_i F_j .
\]
这里 \(s_{ii}=0\)。\(\eta\) 的 \(2r\) 阶矩为所有 \(G\) 配对积的和除以 \(2^r(h)_r\)，奇矩消失。这来自 \(p_5\) 垂直方向上的 \(D-2\) 维旋转平均。所有 \(s_{35}^{-1},s_{45}^{-1}\) 都吸收到 \(k\) 的 Beta 移位中。用 [投影程序](../src/v4r_project.py) 按此顺序展开原始迹，保留 \(h\) 依赖。两类中至多剩下一个 \(s_{134}=U[1-t+\alpha t(1-u)]\)，其中 \(\alpha=A/U\)。除它以外的角依赖只有 \(t^j u^r(1-t)^s\)，此处及下节的上标 \(s\) 改作整数移位。无 \(s_{134}\) 的角矩为
\[
 \frac{B(2h+j,h+s)B(h+r,h)}{B(2h,h)B(h,h)} .
\]

## 3. 含 \(s_{134}\) 的角矩 IBP

写 \(\xi=1-\alpha,\ F=1-t(\xi+\alpha u)\)，定义对上述归一化 Beta 测度的
\(I_{jr}^{s}=\langle t^j u^r(1-t)^s/F\rangle\)。从 \(a=tu,\ \beta=(1-t)/(1-a)\) 得到独立的 \({\rm Beta}(h,2h)\) 和 \({\rm Beta}(h,h)\)，且 \(F=(1-a)[1-\xi(1-\beta)]\)。若 \(j\ge r\)，展开 \(t^{j-r}=[1-(1-a)\beta]^{j-r}\) 给出
\[
 I_{jr}^{s}=\sum_{g=0}^{j-r}(-1)^g {j-r\choose g}
 \frac{ B(h+r,2h+s+g-1)B(h,h+s+g)}{B(h,2h)B(h,h)}\,L_{s+g}(\alpha),
\quad L_d={}_2F_1(1,h;2h+d;\xi).
\]
若 \(j<r,\ r>0\)，用
\[
 \alpha I_{jr}^{s}=I_{j-1,r-1}^{s}-\xi I_{j,r-1}^{s}
 -\frac{B(2h+j-1,h+s)B(h+r-1,h)}{B(2h,h)B(h,h)} .
\]
负幂剩下 \(r=0\) 时，用 \(A_0=2h+j,\ B_0=h+s\) 和 \(W=t^{A_0-1}(1-t)^{B_0-1}[u(1-u)]^{h-1}\)。对
\(\partial_t[\alpha t(1-t)uW/F]-\partial_u[(\xi+\alpha u)(1-t)uW/F]\) 积分。\(F^{-2}\) 项相消，由 \(tu=(1-F-\xi t)/\alpha\) 消去分子中的 \(u\)，得到
\[
 j I_{j-1,0}^{s}=[A_0+B_0-h-1+\xi(A_0-h)]I_{j,0}^{s}
 -\xi(A_0+B_0-1)I_{j+1,0}^{s}
 -(2h-1)\frac{B(A_0-1,B_0)}{B(2h,h)}.
\]
在足够大 \(h\) 下分部积分无边界项，然后亚纯延拓。仅 \(s=-1\) 用到 \(I_{-1,0}^s\)。设 \(I_{0,0}^{-1}=N L_{-1}\)，\(I_{-1,0}^{-1}=NP\)，\(\ell=2h-1,\ c_0=3h-3\)。固定 \(u\) 后对 \(t\) 的 Gauss 函数应用一阶连续关系，等价于对 \(t\) 作 IBP，给出
\[
 (\alpha\partial_\alpha+\ell)P=c_0 L_{-1},\quad
 P=c_0\alpha^{-\ell}\int_0^\alpha r^{\ell-1}L_{-1}(r)\,dr .
\]
实 \(h>2\) 时原积分在 \(\alpha=0\) 有界，确定齐次解常数为零。精确有理运算见 [v4r_more.py](../src/v4r_more.py)。

## 4. 能量单纯形与全角度函数

原始能量权为 \((xy)^{2h}m^{2h-1}\,dx\,dy\)，\(0<y<1,\ 0<x<(1-y)/(1-zy)\)。置
\[
 w=\frac{1-y}{1-zy},\quad x=w\alpha,\quad y=\frac{1-w}{1-zw},\quad
 U=\frac{(1-z)w}{1-zw},\quad A=U\alpha,\quad m=U(1-\alpha),\quad
 C=1-w,\quad E=\frac{zw(1-\alpha)(1-w)}{1-zw}.
\]
Jacobian 为 \((1-z)w/(1-zw)^2\)。第一张表行索引为 \(l,j,i,b,d,n,v\)，取 \(W=4h+i+b-n,\ f=1\)。第二张为 \(l,j,i,b,d,W_0,v,f\)，取 \(W=4h+W_0\)。令 \(a=2h+i,\ B=2h+b,\ D_0=2h+d\)。每行的贡献为有理函数乘
\[
 {\cal N}\ z^l(1-z)^{2h+j} G,\quad
 {\cal N}=\frac{[e^{\gamma_E\epsilon}\Gamma(h)/\Gamma(2h)]^3}{2h}
 \frac{B(2h,h)}{B(h,h)}[z(1-z)]^{h-1},
\]
\[
 G=\int_0^1 dw\frac{w^{W-1}(1-w)^{D_0-1}}{(1-zw)^W}
 \int_0^1 d\alpha\frac{\alpha^{a-1}(1-\alpha)^{B-1} f(\alpha)}{(1-w\alpha)^v}.
\]
这里 \(f\in\{1,L_{-2},L_{-1},L_0,P\}\)，\(v=0,1\)。对 \(v=0\)，内积分记 \(M_0\)，则 \(G=M_0 B(W,D_0){}_2F_1(W,W;W+D_0;z)\)。下面给出 \(v=1\) 的显式收敛级数，避免在 \(\epsilon=0\) 附近直接对发散的实积分求积。

把内积分记为 \(H_f(w)=\sum_{n\ge0}M_n^f w^n\)，并定义 \(K_f(T)=\int_0^1 w^{T-1}(1-w)^{D_0-1}H_f(w)\,dw\)。于是
\[
 G=\sum_{n\ge0}\frac{(W)_n}{n!}z^n K_f(W+n).
\]
对 \(\alpha\) 分部积分，并使用
\(\alpha(1-\alpha)L_s'=(h+s-1+h\alpha)L_s-(2h+s-1)\)，得到
\(w(1-w)H_f'=(1-C_f+A_f w)H_f+(C_f-1)M_0^f+Q_f\)。

| \(f\) | \(A_f\) | \(C_f\) | \(Q_f\) |
|---|---|---|---|
| 1 | \(a\) | \(a+B\) | 0 |
| \(L_s\) | \(a+h+s-1\) | \(a+B-h\) | \(-(2h+s-1)w H_1\) |
| \(P\) | \(a-\ell\) | \(a+B-\ell\) | \(c_0[(w-1)H_{L_{-1}}+M_0^{L_{-1}}]\) |

再对 \(w\) 分部积分，记 \(\langle F\rangle_T=\int w^{T-1}(1-w)^{D_0-1}F\,dw\)，有
\[
 (T+D_0-A_f)K_f(T+1)=(T+1-C_f)K_f(T)
 +(C_f-1)M_0^f B(T,D_0)+\langle Q_f\rangle_T.
\]
这是一个三角递推。将 \(z^n(W)_n/n!\) 乘至右侧逐项求和即为相同函数的微分系统，\(n\) 对应 \(\theta=z\partial_z\)。计算直接使用递推和下列边界。大 \(n\) 时递推系数有理，齐次比趋于 1，来自下级的源项至多幂次增长，故每个 \(0<z<1\) 的级数绝对收敛。所有正实幂均取实对数，\(\epsilon\) 的解析延拓从收敛域开始。

### 4.1 第一张表的边界

只有 \(T=a+B-1\) 的起始项含新的常数。置 \(x=w\alpha,\ p=w(1-\alpha),\ q=1-w\)，该项为单纯形 Dirichlet 权 \((a,B,D_0)\) 下带 \(1/[(1-x)(1-q)]\) 的积分 \(J\)。用 \(x=1-(1-x),\ q=1-(1-q),\ p=(1-x)+(1-q)-1\) 消去所有整数移位，单分母积分均为 Beta 乘积。等参数 \(a=B=D_0=2h\) 时，利用
\[
 \frac{1}{(1-x)(1-q)}=\frac{(1-x)^{-1}+(1-q)^{-1}}{1+p}
\]
及对称性，可把边界写成 \(\sum_{n\ge0}K_1(4h+n)/2^n\)。该级数的 \(K_1(4h)=B(2h,2h)B(2h,4h-1)\)。见 [v4r_eval.py](../src/v4r_eval.py)。

### 4.2 第二张表的边界

[v4r_all.py](../src/v4r_all.py) 固定 \(a=2h,\ B=2h-3,\ D_0=2h+2,\ T_0=4h-6\)。所有上移用 \(1-\alpha\) 二项式、\(\alpha^i/(1-w\alpha)=w^{-i}[(1-w\alpha)^{-1}-\sum_{r=0}^{i-1}(w\alpha)^r]\) 和 \(1-w\) 线性展开处理。边界 \(K_f(T_0)\) 只需 \(M_0^f\) 的被积式再乘 \(B(T_0,D_0){}_2F_1(1,T_0;T_0+D_0;\alpha)\)。

将 \(\alpha\) 区间平分，每一半以最近端点为原点。用 \(F(u,v;r)={}_2F_1(1,u;v;r)\)，\(\delta=v-u-1\) 表示另一端的延拓
\[
 F(u,v;1-r)=\frac{v-1}{\delta}F(u,1-\delta;r)+
 \frac{\Gamma(v)\Gamma(-\delta)}{\Gamma(u)}r^\delta(1-r)^{1-v}.
\]
当指数差为整数时须取连续极限。对 \(P\) 的左半边，把 \(L_{-1}\) 的每个 \(\alpha^\rho\) 乘 \(c_0/(\ell+\rho)\)。右半边由 \(P(1)=c_0 M_0^{L_{-1}}(\ell,1)\) 和其一阶方程生成。每个 \(r^{p+n-1}\) 的积分为 \(2^{-p-n}/(p+n)\)，从而边界几何收敛且可亚纯延拓。

## 5. 极点、数值和复现

原始表行可直接定出极点上界。\(a>0\) 且所有含 \(L_{-2}\) 的行有 \(a\ge4\)（此处在 \(h=1\) 计），故 \(\alpha\to0\) 幂次可积。\(P\) 的左端奇支有 \(\ell+\delta=3h-3=c_0\)，表面极点消去。\(L_{-2}\) 至多有一个参数极点，其余 \(L\) 在内部正则。右端 \(D_0\ge4\) 保证 \(w\) 积分在 \(\alpha=1\) 至少连续可微两次，\(B\le0\) 至多产生一个 Mellin 极点。把有理函数极点阶数逐行加上这两个指示量，程序验证最高为三阶。所有 Laurent 系数因此是上述亚纯级数的确定系数。数表用两套复圆采样作 Cauchy 提取，截断长度与精度见文件。数值变化用于稳定性诊断，不作严格误差界。

- [第一组](../results/v4r_pp.json) 和 [第二组](../results/v4r_pp_more.json) 九点、所有单对及分组之 \(|\Delta|/(1+|v|)\) 最大分别为 \(5.33\,10^{-22}\) 和 \(8.59\,10^{-22}\)。在 \(z=1/2\)，42 对总和从 \(\epsilon^{-3}\) 到常数依次为 \((-0.19322883380743,-2.2990564271853,-13.392948178962,-51.129912527730)\)。
- [第一组检查](../results/v4r_check.json) 在 \(D=7,8,10\) 对未投影迹直接做角求积，缩放差小于 \(8.1\,10^{-14}\)。另用 \(y,\alpha\) 坐标在 \(D=8\) 对投影后的能量积分做九点 Gauss 求积，相对差小于 \(1.2\,10^{-14}\)。与 mi3 的三个重叠项比较九点，恢复颜色和重数后最大相对差 \(2.15\,10^{-25}\)。
- [第二组检查](../results/v4r_more_check.json) 原始角积分在 \(D=10\) 对 \(1-t,1-u\) 做两区 Duffy 变换，缩放差小于 \(7.3\,10^{-15}\)。能量积分在 \(D=9.5\) 作九点独立求积，相对差小于 \(1.9\,10^{-13}\)。为避开整数指数差，另在 \(\epsilon=-2-10^{-21}\) 对照 mi3 中 \(D=8,z=1/2\) 的四个重叠项，相对差小于 \(1.88\,10^{-20}\)。原核角检验和能量检验分别覆盖两层积分，后者沿用已投影系数。
- 加上既有 55 对后的裸系数精度受旧表限制。表中保留保护位，仍缺少其余图对。没有执行物理极点抵消或端点分布重建。

从项目根目录，沿用项目的 PYTHONPATH 及已有 cdrq5_kernel.json、mi3_extra_check.json、cdr_decay_pp.json，按顺序运行

    python src/v4r_project.py
    python src/v4r_more.py
    python src/v4r_eval.py
    python src/v4r_all.py
    python src/v4r_check.py
    python src/v4r_more_check.py
    python src/v4r_summary.py
    python tests/v4r_test.py

## 6. 双轴子族 \(A_1 B_3\)

在前面 42 对以外，另求出了 \(A_1 B_3\) 的全维递推。计入这一对后 FAf 非零权覆盖 \(92/118\)，余 26 对。汇总中的 all43 和 all43_including_decay55 包括此项，all42 和 including_decay55 保留前节的小计。

先在 \(K\) 静止系做无条件 \(D-1\) 维 Wick 平均，再处理
\(u=s_{15}/(At),\ v=s_{25}/(Bt)\)。分子如含 \(u\) 或 \(v\)，约去后用第 2 节单轴公式，交换时同步交换两条探测腿。这解释了 [22 行索引表](../results/v4r_ab.json) 中末位为零的行。其余行用双无质量方向角矩
\[
 \left\langle\frac{1}{uv}\right\rangle
 =\frac{B(h-1,h-1)}{B(h,h)}\,{}_2F_1(1,1;h;1-Z),\qquad
 Z=\frac{mR}{AB}=\frac{zw(1-\alpha)}{1-zw\alpha}.
\]
可先按 \(1/(uv)=\int_0^1 dr/[ru+(1-r)v]^2\) 合并，在合成轴方向展开偶矩，得
\(4\int_0^1 dr\,{}_2F_1(1,3/2;h+1/2;1-4r(1-r)Z)\)。置 \(2r-1=q\)，在 \(Z=1\) 附近对 \(1-Z\) 展开，逐阶积分 \(q^{2k}(1-q^2)^n\)，剩余 Gauss 求和给出上式。\(t\) 独立，按 Beta 函数移位。投影见 [v4r_ab.py](../src/v4r_ab.py)。

末位为一的行仍取第一张表的 \(W=a+B-1\)，在 \(G\) 被积式中额外乘
\[
 \frac{1-zw}{1-zw\alpha} {}_2F_1(1,1;h;1-Z).
\]
令 \(t_0=2-h,\ y=zw,\ p=W-1\)。按第 4.2 节连接公式，其奇支直接使用第一张表的 \(G\)，同时令 \(B\mapsto B-t_0,\ W\mapsto W-t_0\)，乘 \(z^{-t_0}\Gamma(h)\Gamma(t_0)\)。常数 \(J\) 的非整数移位直接用第 4.2 节的半区间算法。正则支的系数是 \((1-h)/t_0\)。把原有的 \((1-y)^{-W}\) 一起包括在内，正则支写成
\[
 g(y,\alpha)=\frac{(1-y)^{-p}}{1-y\alpha},\qquad
 f(y,\alpha)=g(y,\alpha){}_2F_1(1,1;1+t_0;Z).
\]
记 \(f_n=[y^n]f,\ g_n=[y^n]g,\ p_n=(p)_n/n!\)，则 \(f_0=g_0=1\)，由 Gauss 一阶关系得到
\[
 (n+t_0) f_n=(n+p) f_{n-1}+t_0 g_n,\quad
 g_n=\alpha g_{n-1}+p_n,\quad
 (1-\alpha)\partial_\alpha f_n=t_0(f_n-g_n).
\]
以 \(M[\phi]=\int_0^1\alpha^{a-1}(1-\alpha)^{B-1}\phi\,d\alpha\) 记角外能量矩。由 \((1-y)^{-p}H_1(y)\) 的一阶方程，
\[
 (n+a+B-1)M[g_n]=(n+a+p-1)M[g_{n-1}]+(a+B-1)p_n B(a,B).
\]
令 \(K[\phi,T]=\int_0^1w^{T-1}(1-w)^{D_0-1} M[\phi/(1-w\alpha)]\,dw\)。对 \(T=W+n\)，
\[
 K[g_n,T]=K[g_{n-1},T-1]-M[g_{n-1}]B(T-1,D_0)+p_n K[1,T].
\]
复用第 4 节递推计算 \(K[f_n,T+1]\)，其中 \(A_f=a,\ C_f=a+B-t_0\)，源项取 \(t_0(M[g_n]-H_{g_n})\)。因此前一阶的 \(T\) 上移后即可用 \(f_n\) 的关系。最终正则支为 \(\sum z^n K[f_n,W+n]\)。两支的 Beta 极点最多增加一阶，表中相应系数至多二阶。

[双轴 Laurent 表](../results/v4r_pp_ab.json) 在 \(z=1/2\) 得 \((0.04771753675024,0.61456319958039,3.9909457688017,17.534675173657)\)。双精度设置最大缩放变化 \(9.87\,10^{-23}\)。[独立检验](../results/v4r_ab_check.json) 在 \(D=10\) 用 \(1/(uv)=(1/u+1/v)/(u+v)\) 分轴对原始迹直接作两点求积，相对差小于 \(1.6\,10^{-15}\)。\(D=9.5\) 九点能量积分相对差小于 \(3.9\,10^{-15}\)。复现时先在汇总之前运行

    python src/v4r_ab.py
    python src/v4r_ab_eval.py
    python src/v4r_ab_check.py

## 7. 余下 26 对的统一角矩与亚纯级数

第 6 节后尚无 Laurent 数表的 26 对是 \(A_2,B_2\) 与两侧 \(S,T\) 的 20 对及
\(A_1B_2,A_2B_1,A_2B_2,A_2B_3,A_3B_1,A_3B_2\)。本节把这些图全部化为有明确系数、边界和支路的收敛级数，完成单项扇区的极点上界分析。已提取最高候选 \(\epsilon^{-5}\) 留数，尚未完成 \(\epsilon^{-4}\) 至常数的全量求和。前面 43 对的数表和 [分组汇总](../results/v4r_summary.json) 均不含本节 26 对。

### 7.1 任意张量秩的双轴公式

沿用第 2 节 \(M\) 静止系。设 \(\mathbf n\) 为胶子方向，\(\mathbf n_1,\mathbf n_2\) 为两探测方向，\(G=\mathbf n_1\cdot\mathbf n_2=1-2Z\)。记 \(u=(1-\mathbf n_1\cdot\mathbf n)/2,\ v=(1-\mathbf n_2\cdot\mathbf n)/2\)。保留两方向后，S 干涉只做第 2 节的 \(k,\eta\) 平均，纯初级发射做第 6 节的无条件 Wick 平均。四个余下的角向分母按轴成对
\[
 D_{1+}=Atu,\quad D_{1-}=U(1-t)+At(1-u),\quad
 D_{2+}=Btv,\quad D_{2-}=V(1-t)+Bt(1-v).
\]
若同一轴两者并存，因 \(D_{1+}+D_{1-}=\Delta_1=U-mt\)，
\(D_{2+}+D_{2-}=\Delta_2=V-mt\)，可用
\(1/(D_{i+}D_{i-})=(1/D_{i+}+1/D_{i-})/\Delta_i\) 先拆开。26 对均恰好剩下每轴一个分母。它们的 Feynman 合并给出
\[
 \frac{1}{D_{1e} D_{2f}}=\int_0^1\frac{d\lambda}{(H_0-\mathbf g\cdot\mathbf n)^2},
\quad a_1=\lambda At/2,\quad a_2=(1-\lambda)Bt/2,\quad
 \mathbf g=e a_1\mathbf n_1+f a_2\mathbf n_2 ,
\]
\[
 H_0=a_1+a_2+(1-t)\left[\mathbf1_{e=-1}\lambda U+\mathbf1_{f=-1}(1-\lambda)V\right].
\]

展开 \(u^p v^q\)。对每个方向余弦单项，取 \(k\) 对外部向量彼此 Wick 收缩，剩下 \(j\) 个向量各与 \(\mathbf g\) 收缩。由
\(\langle n^{i_1}\cdots n^{i_{2r}}\rangle=\sum_{\rm pairings}\prod\delta^{i_s i_t}/[2^r(h+1/2)_r]\)，对剩余任意数目的 \(\mathbf g\) 自配对重求和得
\[
 \frac{(2)_j\,\mathcal T_{kj}}{2^{k+j}(h+1/2)_{k+j}H_0^{2+j}}\,
 {}_2F_1\left(1+\frac j2,\frac{3+j}{2};h+\frac12+k+j;\frac{\mathbf g^2}{H_0^2}\right).
\]
\(\mathcal T_{kj}\) 包含每种外部配对和未配对向量与 \(\mathbf g\) 的点积。相空间内部 \(H_0>|\mathbf g|\)。取 Euler 参数 \(\rho\) 服从
\({\rm Beta}((3+j)/2,h-1+k+j/2)\)，则 \(H_0^{-2-j}\) 及 Gauss 函数可合并写成 \(\langle (H_0^2-\rho\mathbf g^2)^{-1-j/2}\rangle_\rho\)。该角矩公式允许任意秩，适用于能化为这两条线性角分母的测量族。这里实际覆盖范围为 PP。

[张量系数](../results/v4r_sector.json) 由 [v4r_sector.py](../src/v4r_sector.py) 生成，9295 行，33 种图对与符号组合。parents 四数 \(n,v_0,r,s\) 给出 \(U,V,\Delta_1,\Delta_2\) 的分母幂次。对 axes 中每个 \((e,f)\) 求和。一行索引 \(a,b,c,M,\tau,\gamma,k,j,l,o\) 对应
\[
 \frac{A^a B^b R^c m^M t^\tau(1-t)^\gamma(ea_1)^l(fa_2)^{j-l}G^o}
 {U^n V^{v_0}\Delta_1^r\Delta_2^s}
 (H_0^2-\rho\mathbf g^2)^{-1-j/2}.
\]
行有理系数已含上述 Wick 系数、颜色、自旋、符号和重数。再乘第 4 节的 \(\mathcal N\)、原始能量权和归一化 \(t,\rho\) 测度，积分 \(\lambda\in[0,1]\)。[直接角检验](../results/v4r_sector_check.json) 在固定 \(x,y,z,t\) 下用原始迹做两次独立角求积，覆盖 \(D=9.5,10\) 共 52 个数，最大 \(|\Delta|/(1+|v|)<4.78\,10^{-15}\)。

### 7.2 五维正多项式扇区

取四组射影坐标 \((X,P,Q),(T,S),(L,N),(H,J)\)。每组最大者固定为 1，余下五个变量在单位立方体内。共 24 张基本图。记 \(\kappa=1-z\)，
\[
 D=X+P+Q,\quad Z_0=\kappa(X+P)+Q,\quad R_0=\kappa X+P+Q,\qquad
 x=X/D,\quad y=Q/Z_0,\quad t=T/(T+S),\quad\lambda=L/(L+N),\quad \rho=H/(H+J).
\]
本小节 \(D\) 仅代表坐标和。于是 \(A=\kappa X/Z_0,\ B=QR_0/(D Z_0),\ m=\kappa P/Z_0,\ Z=zP/R_0\)。写
\[
 U'=X+P,\quad V'=P+Q,\quad D_1=X(T+S)+PS,\quad
 D_2=QR_0(T+S)+\kappa PSD ,
\]
\[
 a'=L\kappa XDT,\quad b'=NQR_0T,\quad
 m'=S[(1-e)L\kappa U'D+(1-f)NV'Z_0] .
\]
\(H_0\) 的分母为 \(2(T+S)(L+N)DZ_0\)，分子为 \(a'+b'+m'\)。Euler 分母的分子为
\[
 \mathcal F=J(a'+b'+m')^2+
 H\left[m'^2+2m'(a'+b')+4a'NQT
 \begin{cases}zP,&e=f,\\Z_0,&e\ne f.\end{cases}\right]
\]
因此 \(\mathcal F\) 在固定 \(0<z<1\) 时有非负系数。所有可能消失的复合分母均在 \(U',V',D_1,D_2,\mathcal F\) 中。计入 Jacobian 后各因子的幂次由 [v4r_series.py](../src/v4r_series.py) 的 power_table 精确给出。单项式与余下单位多项式以外的整体系数为
\[
 \mathcal N\,
 \frac{4 e^l f^{j-l}z^c\kappa^{2h+a+M+l-n-r}}
 {B(2h,h)B((3+j)/2,h-1+k+j/2)}
\]
乘行有理系数，并保留有符号分子 \((Z_0-zP)^o\)。

对上述五个正多项式的单项式支撑逐个处理。去掉分量上被较小单项式支配的指数，若余下不止一个，选择两指数之差有异号的坐标 \(i,j\)。将单位立方体按 \(x_j\le x_i\) 与反向分成两块。第一块用 \(x_j=y_i y_j,\ x_i=y_i\)，第二块交换。每一步均为整数单项式替换。具体生成树见 [v4r_fan.py](../src/v4r_fan.py) 和 [扇区路径](../results/v4r_fan.json)，每个路径按两位数字切分。符号 \(++,+-,-+,--\) 分别给出 292、220、214、326 个终扇区。直接用所有指数重验，每个多项式的逐分量最小指数均在支撑内，因此抽出公因式后常数项严格正。此处只对实际生成的支撑作终止声明。

### 7.3 亚纯延拓、留数与完成度

一行在一个终扇区上化成
\[
 \int_{[0,1]^5} \prod_i y_i^{s_i(h)-1}\,Y(\mathbf y)\prod_\nu P_\nu(\mathbf y)^{r_\nu(h)}\,d^5 y .
\]
\(Y\) 为有符号多项式，其余 \(P_\nu\) 系数非负且常数项正。设 \(M_\nu=(P_\nu(0)+P_\nu(\mathbf1))/2,\ U_\nu=1-P_\nu/M_\nu\)。有 \(\sup|U_\nu|<1\)。取 \(Q_0=Y\)，递推
\[
 Q_n=-\frac1n\sum_{j=1}^n Q_{n-j}\sum_\nu r_\nu U_\nu^j.
\]
则扇区的精确值为
\[
 \prod_\nu M_\nu^{r_\nu}\sum_{n\ge0}
 \left[\sum_{\mathbf p\ge0}\frac{[\mathbf y^{\mathbf p}]Q_n}{\prod_i(s_i+p_i)}\right] .
\]
内和有限，必须先将同阶单项式相加。该递推来自 \(\prod_\nu(1-\eta U_\nu)^{r_\nu}\) 的对数导数。对固定 \(z\)，\(\eta\) 的解析圆盘半径大于 1，且在实立方体的一个复邻域仍成立。级数在任意固定有限阶导数范数内几何收敛。将各端点有限个 Taylor 项相减后，Mellin 积分为这些范数上的连续泛函加显式有理极点。这同时给出收敛域以外的亚纯延拓和沿小 \(\epsilon\) 圆提取系数的依据。靠近端点 \(z=0,1\) 时没有统一的收敛速度保证。

[指数枚举](../results/v4r_orders.json) 覆盖 2732744 个图行和扇区组合。每个 \(s_i\) 对 \(h\) 的斜率非负，零斜率者的截距均为正。\(h=1\) 时最低指标为 \(-2\)，所以单坐标至多需要二阶边界导数来提取留数。把行有理函数的极点和 Euler 归一化的零点合并，只有 156 个候选五阶极点，均为 \(k=0,j=2\) 且五个 \(s_i\) 同时取非正整数。其五阶留数为在 \(h=1\) 提取平滑分子中 \(\mathbf y^{-\mathbf s}\) 的 Taylor 系数，除以 \(\prod_i(-\partial_hs_i)\)，再乘整体因子。[v4r_pole.py](../src/v4r_pole.py) 在 \(\mathbb Q(z)\) 对这些有限阶 Taylor 多项式精确运算，[156 项各自为零](../results/v4r_pole.json)。故余下 26 对至多有四阶极点。尚未提取四阶到有限项的全体数值，也未证明它们与其他通道的极点消去。

[坐标检验](../results/v4r_map_check.json) 覆盖 33 种组合乘 24 张基本图，在 \(h=15/4,z=4/7\) 直接重算测度和 Feynman 分母，792 次最大相对差 \(9.55\,10^{-15}\)。同时对一个扇区精确运行了 \(Q_0\) 至 \(Q_3\) 的有理积分，记录仅作算法回归。该短截断不足以估计总和，余下的计算瓶颈是数百万项的求和与端点相消。脚本顺序如下。

    python src/v4r_sector.py
    python src/v4r_fan.py
    python src/v4r_orders.py
    python src/v4r_pole.py
    python src/v4r_sector_check.py
    python src/v4r_map_check.py
    python tests/v4r_test.py
