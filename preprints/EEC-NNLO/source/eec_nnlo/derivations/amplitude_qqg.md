# 三体有限天线和矢量 singlet 的全角解

沿用 [约定](conventions.md) 和 [矩阵元归一化](amplitudes.md)。本节包含三个层次。

1. \(q\bar qg\) 的纯矢量 singlet 二圈乘树级项在四维有限。它是一个物理 cut，可与 [三胶子项](amplitude_ggg.md) 相加。还缺四、五体 singlet。
2. \(q\bar qg\) 非 singlet 三体项采用 EERAD3 的有限天线组合。它含积分减除项，单列数值依赖减除方案。配套的四体、五体必须使用相容的减除和约定。只保留三体结果不能预测物理分布。
3. 以上三体角积分可化为至多权五、仅含一个角变量的固定字母 GPL 和。下面给出有限生成式，代码实际执行了部分分式、三角递推和边界求值。没有给每个颜色写出逐字展开的庞大表达式。

## 物理输入和绝对权重

单位取 \(Q^2=1\)，\((x,y,w)=(s_{12},s_{13},s_{23})\)，\(x+y+w=1\)；这里的 \(w\) 是下列文献的 Dalitz 变量 \(z\)，项目里的 \(z\) 始终为 EEC 角度。

- [Garland 等，hep-ph/0112081v1](https://arxiv.org/abs/hep-ph/0112081v1) 印刷页 11–12 (4.16–17)，pp. 30–35 (4.24–25)，以及附录 B，用于定义 \(T_{\rm Born}=y/w+w/y+2x/(yw)\)、颜色和 \(G_{20}\)。代码读取源码 3jme.tex 的 (4.24) 并按 SHA-256 校验。该文的 \(V=N^2-1\)。对 \(G_{20}\)，展开 \(T_{\rm Born}\) 后得到 678 个单项，逐项与 EERAD3 的同名项完全一致。
- [Garland 等，hep-ph/0206067v2](https://arxiv.org/abs/hep-ph/0206067v2) pp. 20–21 (3.20) 与附件 Omega2.out，独立从两个螺旋度序的 \(\alpha_2,\beta_2,\gamma_2\) 组装上述 singlet，方法见下文。
- 非 singlet 直接用 [EERAD3 源码](https://gitlab.com/eerad-team/releases/-/tree/36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9) 的 src/Zqq/vvirtZQ.f 中 tjme20、tjme11、tjmeRR 三个表以及 sigZQ.f 的 sig3ZQ 组合。这里的 RR 后缀标记三体有限修正，与五体 double real 不同。对每个 \(j=A,\ldots,F\)，记 \(L_j=j_{20}+j_{11}+j_R\)。直接读取已经减除、重整化的有限表达式，不再添加 Catani 算符或耦合反项。代码按有理数解析整数和分式字面量，\(\zeta_2=\pi^2/6,\zeta_4=\pi^4/90\)。常数 \(\zeta_3\) 单独保留。原版程序虽计算 \(G_{20}\)，在 sig3ZQ 中的电荷加和已注释掉，本节另按电磁流单独处理。

设 \(m=(N^2,1,1/N^2,Nn_f,n_f/N,n_f^2)\)。Born 和三体相空间给出的 Dalitz 密度为
\[
\left.\frac{1}{\sigma_0}\frac{d\sigma^{(3)}}{dy\,dw}\right|_{q\bar qg}
=\frac{N-1/N}{8}\sum_{j=A}^{F}m_j[L_j(y,w)+L_j(w,y)]
-\frac{\kappa}{8}[G_{20}(y,w)+G_{20}(w,y)] .
\]
这里省去 \(a^3\)。第二项负号来自 (4.17) 的 \(4/N-N\)。\(\kappa=(N-1/N)(N-4/N)(\sum e_f)^2/\sum e_f^2\)。因矢量流到单胶子、双胶子夸克圈振幅为零，在 singlet 电荷结构中不存在低圈源，该项无 Catani 或 UV 极点。其它颜色仍需区分输入和验证。本工作没有从裸振幅独立重算 EERAD3 的积分减除极点。

记 \(L_S=-G_{20}\)。设 \(J=A,\ldots,F,S\)，将对应色权剥离后所得角系数记为 \(H_J\)。对一对给定探测器，
\[
 b=1-zt,\qquad (x,y,w)=\left(\frac{zt(1-t)}b,\frac{(1-z)t}b,1-t\right),\qquad
 T=\frac{1}{1+\sqrt{1-z}} .
\]
无序对能量和测量约束的乘积为 \(t^2(1-t)^2/(2b^3)\)。三对及两种振幅排序等价于六种参数排列。完整被积式在交换 \(t\leftrightarrow(1-t)/b\) 后含 Jacobian 不变。因此
\[
 H_J(z)=\sum_{\pi\in S_3}\int_0^T dt \frac{t^2(1-t)^2}{8b^3}L_J(X_{\pi1},X_{\pi2}),\qquad X=(x,y,w).
\]
这一步使用固定角度的能量约束，无额外粒子对倍数。定义项目的 \(C^{\rm ant}_{3,\rm NS}=(N-1/N)\sum_j m_j H_j\) 及 \(C_{3,S}^{q\bar qg}=\kappa H_S\)。转换到用户指定的六维基，按 \(C_F^3,C_F^2 C_A,C_F C_A^2,C_F^2T_Fn_f,C_FC_A T_Fn_f,C_F(T_Fn_f)^2\) 排序，剥色系数是
\[
 (8H_C,\;-4H_B-8H_C,\;2(H_A+H_B+H_C),\;-8H_E,\;4(H_D+H_E),\;8H_F).
\]
例如 \(z=1/2,\ N=3,n_f=5\)，非 singlet 的三体有限天线为 \(1370.256731677236\)，\(q\bar qg\) singlet 为 \(-0.076703456009673\)。见 results/amplitude_qqg_color.csv。这里的 \(A\) 到 \(F\) 均为三阶色标签，与一、二阶 EEC 函数 \(A(z),B(z)\) 无关。

## 两套振幅输入的精确比较

对 singlet，先在 Omega2.out 中取出 \((4/N-N)N_{F,V}\)，再用 (3.20) 的
\[
 W(y,w)=8\left[\frac{(1-y)x}{yw}\alpha_2+\frac{1-y}{y}\beta_2-\gamma_2\right]_{\rm singlet\ stripped}.
\]
两篇参考文献采用不同的非对称中间表示。例如 \(y=0.2,w=0.3\) 时，\(W=4.7778717808\)、\(G_{20}=11.4055535023\)。比较的对象必须是 \(D(y,w)+D(w,y)\)，其中 \(D=W-G_{20}\)。

定义 \(F(y,w)\) 为纯 GPL 乘积列向量。基为 \(G(h;w)G(g;y)\)，\(h\) 字母为 \(0,1\)，\(g\) 字母为 \(0,1,1-w,-w\)，并补齐微分过程需要的低权词。HPL 输入换成 \(H(h;w)=(-1)^{\#1}G(h;w)\)。\(G\) 的核为 \(dt/(t-p)\)，纯零词用切向正则化。对 \(g\) 用
\[
 dG(a_1,\ldots,a_n;y)=\sum_{i=1}^n G(a_1,\ldots,\widehat a_i,\ldots,a_n;y)
 d\log\frac{a_{i-1}-a_i}{a_i-a_{i+1}},\quad a_0=y,\quad a_{n+1}=0 .
\]
恒等相等的邻点给零对数微分，这是平行移动相等字母时的极限。因而
\[
 dF=\sum_k M_k\,d\log p_k\, F,\qquad p=(y,w,x,1-y,1-w,1-x,1+w).
\]
\(M_k\) 都是按总权降低一的整数矩阵。

对 \((F(y,w),F(w,y))\) 构造分块对角联络，再补字母 \(1+y\)。取切向路径 \(y=s^2,w=s\)，\(s\downarrow0\)。对第一块，非零字母和自变量的最小尺度比至少为 \(1/s\)，所以切向常数项仅有空词 1。对第二块的 \(G(g;s)\)，字母 \(-s^2\) 小于积分上限，不能直接按第一块处理。若出现 \(1\) 或 \(1-s^2\)，至少有一幂抑制且最多乘对数幂。余下字母 \((0,B)=(0,-s^2)\) 的切向常数由以下恒等式确定，令 \(L=1/s\)。
\[
\begin{aligned}
 G(B;s)&=\ln(1+L),\\
 G(0,B;s)&=-\mathrm{Li}_2(-L)=\tfrac12\ln^2 L+\zeta_2+o(1),\\
 G(0,0,B;s)&=-\mathrm{Li}_3(-L)=\tfrac16\ln^3 L+\zeta_2\ln L+o(1),\\
 G(0,B,B;s)&=\tfrac12\int_{1/(1+L)}^1 (1/q+1/(1-q))\ln^2q\,dq=\tfrac16\ln^3 L+\zeta_3+o(1).
\end{aligned}
\]
最后一行用 \(q=1/(1+t/s^2)\)。shuffle 后，当前基内非常数词中仅 \((0,B),(B,0)\) 给 \((1,-1)\zeta_2\)，\((0,B,B),(B,0,B),(B,B,0)\) 给 \((1,-2,1)\zeta_3\)。额外纯零词因子只引入对数，切向常数为零。

将两块的空词列和后两种 zeta 列分开，左乘任意最多四个留数矩阵。更长的乘积因权重为零而消失。这些列张成所有可能的解值。对两套输入之差，乘共同分母 \(18[ywx(1-y)(1-w)(y+w)]^3\)，按 \(y,w,\pi^2,\zeta_3\) 展开得到 467 个整数行。每行都湮灭上述全部列即证明了交换对称化的解析恒等式。src/amplitude_qqg_helicity.py 实测去重后每层列数为 3、14、47、200、437，327367 个整数乘积为零。见 results/amplitude_qqg_helicity.json。两套输入来自同一研究组，检查针对螺旋度组合和公式读取，没有独立计算两圈 Feynman 图。

## 消除相空间积分

以下对每个排列、每个颜色分别进行。把含 \(dt\) 的积分核写成 \(R(t)F(t)dt\)，其中 \(R\) 由上述表中 \(y,w,x,1-y,1-w,1-x\) 的整数次幂及数值系数生成。原始 HPL 表经整理后 \(C_{11}\) 的单项含 \(w^k/y^3\)。先按每个词将 \(k=1,2,3\) 合并成 \(w(1-w)^2/y^3\)，12 个词都满足这一规则。其余表直接乘上测量的 \(t^2\) 后，六个排列中全部有理项在 \(t=0\) 正则。因而固定开区间角度时，端点至多有对数幂，可使用四维有限表达式。

最后一个字母 \(1+w\) 可以精确去掉。按每个有理幂次、\(\pi^2,\zeta_3\) 幂次分组，记 \(R\) 的数值行向量为 \(r\)。src/amplitude_angle.py 中 exact_projection 穷举整数化后所有
\[
 r M_{j_1}\cdots M_{j_d} M_{1+w}=0,\qquad 0\le d\le3 .
\]
检查覆盖 A–F、S 的每个合并表。故仅就本观测量的投影和求值，任意出现该字母的矩阵积都为零。对未投影的单个 GPL 不使用这一简化。

设 \(\lambda=(0,1,1/z,1+i\sqrt{1/z-1},1-i\sqrt{1/z-1})\)。将余下 6 个 \(p_k\) 在 \(t\) 上因式分解即得
\[
 \partial_tF=A F,\qquad A=\sum_a\frac{A_a}{t-\lambda_a},\quad
 A_a=\sum_k\operatorname{ord}_{\lambda_a}(p_k)M_k .
\]
构造 \(P(t),Q_a\) 使
\[
 R=P'+P A+\sum_a\frac{Q_a}{t-\lambda_a},\qquad P(0)=0,\quad Q_0=0.
\]
从最高权的列开始，对当前有理行的该列作部分分式。简单极点残数赋给 \(Q_a\)，其余多项式、重极点项逐项取原函数并减去原点值，存入相应的 \(P_i\)。更新所有低权列 \(R_j\gets R_j-P_i A_{ij}\)。因每次 \(P_i(0)=0\)，更新保持原点正则，因此没有 \(Q_0\)。分式系数生成用局部二项展开。它们在下节的变量 \(u\) 上均为有理函数，系数可含 \(i,\pi^2,\zeta_3\)。

每个排列相应的全角解析式为
\[
\boxed{\displaystyle
 \left[P(T)+\sum_{n=1}^5(-1)^{n-1}\sum_{a_1\ne0,\,a_2,\ldots,a_n}
 G(\lambda_{a_n},\ldots,\lambda_{a_1};T)Q_{a_1} A_{a_2}\cdots A_{a_n}\right]F(T).}
\]
验证只需把方括号视为 \(S(T)\)，对上限求导得 \(S'+SA=R\)。从而 \((SF)'=RF\) 且 \(SF\to0\) 于原点，最后一个 GPL 字母始终非零。矩阵三角性保证长度大于五的项消失。此公式给出有限的代数生成规则，不含待定积分。对 [三胶子](amplitude_ggg.md) 也可先将原有 \(P\) 减去 \(P(0)\)，并令 \(Q_a\to Q_a+P(0)A_a\) 再套用上式。

## 只含角变量的固定字母表达式

取
\[
 u=\frac{\sqrt z}{1+\sqrt{1-z}},\qquad
 z=\frac{4u^2}{(1+u^2)^2},\quad T=\frac{1+u^2}{2},\quad
 X(T)=\left(u^2,\frac{1-u^2}{2},\frac{1-u^2}{2}\right).
\]
物理分支为 \(0<u<1\)，基点 \(u_*=1/\sqrt3\) 对应 \(x=y=w=1/3\)。此时 \(\lambda_2=T^2/u^2,\lambda_{3,4}=1\pm i(1-u^2)/(2u)\)。直接分解 \(\lambda\) 各项及 \(T\) 之间的非零差，全部零点、极点只来自
\[
 \mathcal L=\{0,1,-1,i,-i\}.
\]
因此上式的全部变字母 GPL 可以转为定字母 GPL。令列向量 \(V\) 包含空词以及长度 1 到 5、末字母非零的每个 \(G(\lambda_{a_n},\ldots,\lambda_{a_1};T)\)，总计 3125 项。用前述删字母公式构造 \(B_p\)。若删掉最后字母会产生末零词，其系数因前后邻点均为 0 而自动消失。精确生成的 \(dV=\sum B_p d\log(u-p)V\) 有 25032 个非零系数。对 \(F(X(T))\) 则将各 \(p_k\) 代入 \(X(T)\)，保留前六项，给出同一字母集上的 \(B_p\)。此处省略第七项始终在前节证明的投影意义下成立。

对上面任一列向量 \(Y\)，定义相应的 \(B_p\)，再代入
\[
 Y(u)=\sum_{n=0}^{d}\;\sum_{p_1,\ldots,p_n\in\mathcal L}
 B_{p_1}\cdots B_{p_n}Y(u_*)\,
 G(p_1-u_*,\ldots,p_n-u_*;u-u_*).
\]
\(d=5\) 对应 \(V\)，\(d=4\) 对应 \(F\)。空词为 1。\(V(u_*)\) 是字母 \(0,1,4/3,1\pm i/\sqrt3\)、上限 \(2/3\) 的常数 GPL，\(F(u_*)\) 在对称 Dalitz 点取值。两组边界均直接由原定义确定。所有实积分路径内无极点，复根按共轭成对。代入方框公式即可只用角变量求值；乘积也可以 shuffle 到单词和，总权至多五。src/amplitude_angle.py 的 evaluate、ggg_angle 实现了这一转换并在九点逐色求值。results/amplitude_angle.json 保存字母差的留数表、基数、对照结果。

## 数值求值、精度和失败案例

直接算固定字母形式在小角有大数相消。以 longdouble 计算，\(z=0.01\) 的 8 个通道中，固定字母结果对稳定式最大绝对差 \(2.23\times10^{-6}\)，在 \(z=0.5\) 均低于 \(10^{-11}\)。这些是不同解析组织下的同输入比较。实际数表使用 src/amplitude_qqg.py 中的稳定等价形式，直接求方括号的 Taylor 系数。令 \(A=A_0/t+\sum_{k\ge0}A_{[k]}t^k\)，\(S=\sum_{n\ge1}S_nt^n\)，则
\[
 S_n(nI+A_0)=R_{n-1}-\sum_{j=1}^{n-1}S_j A_{[n-1-j]} .
\]
逐权回代即可。到达 \(t=1/2\) 后按距离下一个极点不超过一半的步长延拓。\(F\) 的每个 GPL 则固定其最终字母，直接按首字母微分方程在原点保留对数幂，再分段求值。该方法不对角相空间作数值求积。

- results/amplitude_qqg_angles.json 记录各色 56、92 项重复求值。用 mpmath 的 40 位工作精度、96 项对 S 在 0.01、0.5、0.99 复算，相对 longdouble 的绝对差不超过 \(1.1\times10^{-15}\)，见 results/amplitude_qqg_mp.json。这并非 40 位有效数字保证。
- 对相同振幅独立按 \(t=Tu^3\) 作 42 点 Gaussian 求积，见 results/amplitude_qqg_projection.json。此简单变换对 NS 端点的对数幂收敛较慢。更准确的独立实现为 results/reference_vv.csv，直接调用 EERAD3 Fortran 和 tdhpl，提升实数字面量后与稳定结果的最大绝对差约 \(1.52\times10^{-12}\)。默认单精度字面量可引入约 \(10^{-7}\) 相对偏差。这些都是确定性计算。
- 独立的包容 singlet 基准来自 [JMS，2211.08446v2](https://arxiv.org/abs/2211.08446v2) 印刷页 14 (3.53) 及 three_particle_FS.inc 中的 N3LO_3P_2x0_qqbg，剥 \(\kappa\) 后为
\[
 I_{q\bar qg,S}=-15/4-2\pi^2/9+\pi^4/360+25\zeta_5/3+\zeta_3/6-\pi^2\zeta_3/3 .
\]
直接二维积分令 \(h(a)=a^3/[a^3+(1-a)^3]\)，\(y=h(a),w=(1-y)h(b)\)，Jacobian 为 \((1-y)h'(a)h'(b)\)。42² 节点与上式差 \(8.21\times10^{-10}\)。以事件权 \(xyw/[(1-x)(1-y)(1-w)]\) 得 \(z(1-z)\) 矩约 \(-0.04866129588\)，权 \(\sum(1-x)^2/4\) 得自关联常数约 \(-0.294165663\)，见 results/amplitude_qqg_dalitz.json。这些矩均直接积分。该有限三体 singlet 的自关联在 \(z=0\)，没有 \(\delta(1-z)\)。
- 最初直接对未交换的 \(2G_{20}(y,w)\) 作二维积分，非对称端点发散相消尚未发生，出现漂移。改为在同一点组成 \(G_{20}(y,w)+G_{20}(w,y)\) 后才通过。失败日志 data/amplitude_qqg_unsym_failed.log 还包含早期多乘 3/2 的矩权，不能用于物理结果。另一个压力测试 results/amplitude_qqg_moments_stress.json 在 \(1-z\ll10^{-8}\) 用 longdouble 直接算角度积分，未加权量出现灾难性相消。默认稳定求值器在距端点小于 \(10^{-4}\) 时切换 mpmath，需传十进制字符串。包容与接触项使用直接二维结果。

复算从项目根目录运行以下命令。

```bash
export OPENBLAS_NUM_THREADS=1
python src/amplitude_qqg_helicity.py
python src/amplitude_qqg_checks.py angles direct mp dalitz
python src/amplitude_angle.py
python tests/test_amplitude_qqg.py
PYTHONPATH=src python -c 'from amplitude_antenna import Cqqg_NS_antenna; from amplitude_qqg import Cqqg_singlet; print(Cqqg_NS_antenna(".5"),Cqqg_singlet(".5"))'
```

EERAD3 输入可取本地归档 refs/reference/eerad.tar.gz 或已展开的 vvirtZQ.f。另需 refs/amplitude0112081.tar.gz、refs/amplitude0206067.tar.gz；若无则按源码 URL 读取并核验摘要。\(G_{20}\) 验证、非 singlet 解析计算、三胶子解析计算分别保留其各自的数据来源。

后续已由符号积分独立求出 [三体解析矩](amplitude_qqg_moments.md)，包括 singlet 的自关联和六种 NS 三体有限项的 \(z(1-z)\) 矩。此处给出的数值 Dalitz 检验予以保留。

## 精确系数文件与固定字母高精度求值

后续将方框中全部 \(P(T),Q_a\) 以**精确有理函数**形式导出，包括三胶子版本。results/amplitude_angle_coefficients.json.gz 是 gzip 压缩的 JSON。按 S、A、B、C、D、E、F、ggg 的次序分别有 2168、1312、3578、3440、424、932、86、62 个非零系数记录，合计 12002 个，去重后为 4961 个有理函数。系数带 \(\pi^2\) 和 \(\zeta_3\) 的幂次独立存放。每条系数存储为

\[
 [ [a,b,c,d],n,R,I ]\quad\longleftrightarrow\quad
 \frac{\sum_j (R_j+i I_j)u^j}{n\,u^a (u-1)^b(u+1)^c(1+u^2)^d}.
\]

分子升幂展开，空列表表示零。最大次数 36。每个通道都在 basis 给出列顺序，\(q\bar qg\) 里每个词对为 \((h,g)\)，字母编号 0、1、2、3 分别代表 \(0,1,1-w,-w\)。三胶子中词为 \((L_x,L_y,L_w,D_{xy},D_{yw},D_{wx})\) 单项式的下标列表。permutations 中的键是从零开始的 \(X=(x,y,w)\) 排列，ggg 已包含全部螺旋度和循环排列。每个键下四行依次是 \(P(T),Q_1,Q_2,Q_3\)，其中 \(Q_1\) 对应 \(\lambda_1=1\)，\(Q_2\) 对应 \(1/z\)，\(Q_3\) 对应正虚部的根。\(Q_4=\overline{Q_3}\)，\(Q_0=0\)。行内记录 \([j,m,n,k]\) 表示把第 \(k\) 个有理函数乘 \((\pi^2)^m\zeta_3^n\) 加到第 \(j\) 列。

生成时先把极点差写成 \(u,u\!\pm\!1,u\!\pm\!i\) 的整数次幂乘有理数及 \(i\) 的幂。部分分式和三角消元使用这些 Laurent 单项式。最后统一分母、按 \(u\) 展开并消公因子。程序精确检查了原点没有未消去的极点、\(P(T),Q_1,Q_2\) 为实以及两复根系数共轭。没有数值拟合或 PSLQ。

数值上，普通 longdouble 的大数相消在只用精确系数后依然存在，原因还包括不同 GPL 项相减。增加 GNU binary128 求值器后，固定字母结果在九点、八个通道共 72 项中，对稳定计算的最大绝对差为 \(2.15\times10^{-14}\)，最大虚部为 \(1.62\times10^{-22}\)。三胶子与任意精度计算最大差 \(3.09\times10^{-22}\)。\(q\bar qg\) singlet 在 0.01、0.5、0.99 对 mpmath 40 位工作的 96 项稳定级数，实部差为 \(1.32\times10^{-22},2.25\times10^{-30},5.01\times10^{-27}\) 以下。结果随端点接近可能再次损失精度，以上限于验证过的点。

从项目根目录运行

```bash
python src/amplitude_exact.py
python src/amplitude_exact_checks.py
python src/amplitude_quad.py
python src/amplitude_quad.py 0.37
```

第一步重新生成系数，第二步读入文件用 longdouble 作全表对照，第三步用 g++、libquadmath、mpmath 和 142 项级数生成 results/amplitude_quad.json。最后一条计算留出点并写入 results/amplitude_quad_extra.json。运行 python tests/test_amplitude_exact.py 可复核系数文件、九点精度和 0.37 留出点。推导和求值中的字母均指上述三体有限项，不能由此推断完整四、五体的函数空间。
