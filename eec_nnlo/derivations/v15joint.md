# 一软一共线的分数端点与双软面的共同层

接 [v14mixed](v14mixed.md) 和 [v14soft](v14soft.md)。Born、CDR、\(a_s=\alpha_s/(2\pi),\,Q^2=\mu^2=1,\, b=-\epsilon,\,k=e^{-\gamma_E b}/\Gamma(1+b)\)。先对光滑测量取共同三体极限。本文算出两个顺序主部在指定分区下拼接时需要加回的过渡项。该项可和已扣去同一顺序模型的余项配合使用。若其余部分直接采用联合主部，不可再加一次。

## 一、两条支撑墙和两种共同分母

硬腿 0 劈裂成软腿 a 与硬腿 p，光锥分数 \(x,1-x\)，质量平方 u。再添一条宽角软腿 \(s=wn\)，\(2n^0=1\)。三硬边 \(H_{ij}\)，\(A_i=2p_i\cdot n,\ m=\min A_i\)，下标 0 指未裂母腿。取
\[
 x=\rho wm,\qquad u=\tau w^2 m A_0,\qquad w\to0^+,
\]
固定正 \(\rho,\tau\)，远离 1，角方向及硬三体在非退化紧集。此时 \(s_{as}\sim xwA_0,\ s_{ps}\sim w A_0\)，误差中的横向项相对为 \(O(\sqrt w)\)。对每个硬胶子指派 g 及硬偶极 \(d=ij\)，记
\[
 E=\frac{F T_g c_{ij}}3\frac{H_{ij}}{A_iA_j},\quad
 C=C_0,\qquad P=\frac N2\,{\bf1}_{0\in d},
\]
\(F=C_F,N=C_A\)。\(T_g\) 用 [全维硬树](v9soft.md)。以 \(xuw^2\) 乘 \(\sum_{S_5}/12\) 的裸核，并剥 E。各项主部如下。

|来源|主部|
|---|---|
|RR| \(C\) |
|\(ap\) 合并，硬旁观| \(C-P\) |
|\(ap\) 合并，s 旁观| \(P\,\rho/(\rho+\tau)\ {\bf1}_{\tau<1}\) |
|\(as\) 合并，p 旁观| \(P\,\tau/(\rho+\tau)\ {\bf1}_{\rho<1}\) |

树可先让两软能量同比缩放再在 [双软流](v9soft.md) 中取 \(a\parallel p\)。此顺序对树成立的理由是，以 \(w,\sqrt{u/x}\) 为独立局部坐标，\(x/w\) 固定。含两硬腿的质量有正下界，含一硬腿的质量除 w 后非零，例外只有 \(s_{ap}=u\)。纯软边除 \(w^2\) 非零。清去这些单项式后系数光滑，w 方向的过强极点由双软全迹恒等式消失，角方向的二重极点由 [共线消项](v8overlap.md) 消失。双软 \(L_s\) 中 \(1/s_{ap}\) 系数在差中为零，因为 \(s_{as}/s_{ps}\to x,\ s_{aj}/H_{0j}\to x\) 在主阶相同。剩余独立项用 \(\sum_{j\ne0}c_{0j}=2C\)。自旋无迹项不含该软分数极点。

反项必须保留两个同阶变量。合并 ap 并取硬旁观时 \(y=O(w^2)\)，映射后 \(\alpha\sim wm\)，因而必进入，色边和给 \(C-P\)。其余两项的三体不变量相同，皆为 \(wA_0\) 的主部。其剩余四体都是原硬三体加一条方向 n、能量参数 w 的软腿，故 \(\alpha\sim wm\)。在 ap 合并时偶极分数与 y 分别为 \(\rho wm,\tau wm\)，在 as 合并时两者交换。两种映射的软分母均为分数加 y 的主阶，必须保留和 \((\rho+\tau)wm\)。两者的 \(1/s_{\rm pair}\) 不同，分别产生表中的分子。相应色边为 [再软投影](v11col.md) 的 \(N{\bf1}_{0\in d}\)。补偿核在四维至多为对数平方，与 \(1/w\) 相比消失。小正 b 时保留的补偿分支至多 \(w^{-2b}\)，取 \(0<b<1/2\) 足够。其余软对合并若旁观非 p，映射软方向一般远离 p，因而仅为通常双软阶。若合并 s 和硬腿而保留 a 的共线增强，则 \(y=O(w)\) 大于映射最小边 \(O(w^2)\)，被支撑排除。证明不覆盖新的映射共线方向或墙上点。

[在壳检验](../src/v15joint.py) 固定单个方位，直接算二进制 128 位五体迹、四体色边、补偿及 Hessian。三种测量同 v14soft，在四种门限组合各取 \(w=10^{-4},10^{-6},10^{-8}\)。[最小 w 的各项](../results/v15joint.json) 缩放误差低于 \(4.74\,10^{-4}\)，相减后低于 \(1.29\,10^{-4}\)，分母是 \(1+|\text{主部}|+\max_{\rm 色}|RR_{\rm 主部}|\)。存档顺序 a、p、两硬旁观、s。预测由色多项式取系数，F 剥在外。

## 二、顺序拼接之差在正 b 的精确积分

令 \(I_v={\bf1}_{v>1}\)。减后联合主部除 EP 为
\[
 J=\frac{\rho I_\tau+\tau I_\rho}{\rho+\tau}.
\]
沿 \(u/x\ll w A_0\) 退成混合面 \(I_\tau\)，沿 \(u/x\gg w A_0\) 退成双软面 \(I_\rho\)。指定顺序拼接为 \(\rho>\tau\) 取前者，反之取后者。联合减拼接的差为正，
\[
 \delta=\frac{\min(\rho,\tau)}{\rho+\tau}{\bf1}_{(\rho-1)(\tau-1)<0}.
\]
延拓 \(\rho,\tau\in(0,\infty),0<w<1\)。设 \(v=\min/\max\)，大变量在 \([1,1/v]\) 上，得到
\[
 \Delta(b)=\int (\rho\tau)^b\delta\,d\ln\rho\,d\ln\tau
 =\frac1b\int_0^1\frac{v^{-b}-v^b}{1+v}dv
 =\frac{\pi b/\sin(\pi b)-1}{b^2}
 =\zeta_2+\frac74\zeta_4 b^2+O(b^4).
\]
最后一步由 Euler 反射。固定方向的软能量积分是 \(1/(5b)\)，因为 \(d\ln x\,d\ln u\) 带 \((xu)^b\)，软测度另带 \(w^{2b}\)。**此延拓上界和分区必须与扣除项相同。** 在 x 或 u 使用另一固定上界会改变有限项。

## 三、方向端点恢复与开角投影

仅 \(d=0j\) 有贡献。用 [方向坐标](v14direction.md) \(t=A_0/A_j=e^l,\ a=H_{0k}/H,\ c=H_{jk}/H,\ H=H_{0j}\)，第三硬腿记 k。置 \(B=a+ct-2\sqrt{act}\cos\phi,\ D_t=1+t+B\)。\(A_0=t/D_t,\ m=\min(1,t,B)/D_t\)。由 [Sudakov 壳测度](v9soft.md)，软分量为 \(w/(HD_t),wt/(HD_t)\)，相乘再乘 H 给 \(w^2t/(HD_t^2)\)。乘上 \((xu)^b\) 后剥去上述比值及径向，定向几何因子为
\[
 G_{0j}=\int_{-\infty}^{\infty}dl\,
 \left\langle\left[\frac{t^2\min(1,t,B)^2}{HD_t^5}\right]^b\right\rangle_b,\qquad
 dP_b=\frac{\Gamma(1+b)\sin^{2b}\phi}{\sqrt\pi\Gamma(1/2+b)}d\phi,\quad 0<\phi<\pi.
\]
两端的指数分别为 \(b(4l+L_a),b(-3l+L_c)\)，\(L_a=-\ln H-5\ln(1+a)\)，\(L_c\) 同理。在 0 分开扣去这两支。剩余从 b 一次开始，故角权只需零阶。按 v14direction 的 \({\cal M},{\cal L}\) 得
\[
 G_{0j}=\frac{e^{bL_a}}{4b}+\frac{e^{bL_c}}{3b}+b(2{\cal M}-3{\cal L})+O(b^2).
\]
余项在无穷远指数衰减。在 \(B=0\) 邻域只有二维对数奇性。程序另用单个二对数直接积最近腿的方位。定义
\[
 R(a,c)=\int_c^\infty\frac{ds}s\left\langle\min(0,\ln|\sqrt a-\sqrt s\,e^{i\phi}|^2)\right\rangle_0.
\]
则 \({\cal M}=R(a,c)+R(c,a)-{\cal L}\)。当 \(\sqrt a+\sqrt s<1\) 用 \(\ln\max(a,s)\)，当 \(|\sqrt a-\sqrt s|\ge1\) 用零。其它情况令 \(\phi_*\) 为模长等于一的正角，\(q=\sqrt{\min(a,s)/\max(a,s)}\)。按余弦级数积该弧，平均为 \([\phi_*\ln\max(a,s)-2\Im{\rm Li}_2(qe^{i\phi_*})]/\pi\)。取主支。剩余为有界实一维积分。硬边退化时这些积分至多生对数幂，可逐项与固定开角的三体权配对。

按事件平均，s 有 5 种选择，a 有 4 种，p 有 3 种，已含两端。乘裸核与物理平均的 \(12/120\)，再乘 \(1/3\) 和 \(P=N/2\) 得 N，g 的三种位置对应被裂开硬腿的三种选择。设 \(G_d=G_{ij}+G_{ji}\)，T 为 v9dipole 的全维三体投影，H、A、B' 依次为夸克对及两条夸克胶子边，则本次定义的匹配差为
\[
 \boxed{\frac{F N k^2\Delta(b)}{5b}\,
 T[(2F-N)G_H+N(G_A+G_{B'})].}
\]
这里 k 回指维数归一常数。只产生 FFA 和 FAA，二极分别是 \(7\zeta_2 T|_0(2,1)/30\)。不应据此改变 v12 已知极点和。该差与尚未积完的顺序拼接配套，不能视作独立物理极点。

[九角程序](../src/v15joint_integral.py) 依 v9dipole 测量根，并在硬边相等、平方根三角形退化处分段。按 b 从负二到常数保存。[结果](../results/v15joint_integral.json) 两档网格最大缩放变化 \(8.03\,10^{-12}\) 以内，二极比 v13 三体投影偏差低于 \(6.3\,10^{-15}\)。五个构型的 \({\cal M}\) 与直接平均差小于 \(1.1\,10^{-11}\)。[附加测试](../tests/v15joint_test.py) 用复 b 半径 .022 的 24 个点对未展开方向式直接分弧求积，保留 \(|l|\le34\)，外面用解析尾项。两构型两方向之和至所需阶与公式绝对差小于 \(1.50\,10^{-10}\)。初版仅用二次聚点时最大差 \(6.64\,10^{-4}\)，改用四次聚点。这些是诊断，未给严格误差界。还需在软方向趋向硬腿时与三共线相交面同步扣除，并积分共同分区内其余项。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v15joint.py && python src/v15joint_integral.py
python tests/v15joint_test.py
~~~
