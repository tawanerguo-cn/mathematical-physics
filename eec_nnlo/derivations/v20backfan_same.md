# 同侧三腿的高斯积分和高阶极点

本页接续[斜率 3 的两侧分配](v20backfan_split.md)第 5 节。先对两种取向的源迹求和，把两种取向都当成大 v 取向。交换测量腿产生的额外权重仍按该文第 4 节独立计算。结果属于 RR，尚未做镜像补偿。

## 一　横向高斯积分

沿用 \(k=3,2\) 对应首幂、次幂，\(h=1+b,\ \eta=b\theta\)。将正幂的三点边展开成两点边，按三条旁观腿的置换合并。[分组源](../results/v20backfan_samegroup.jsonl.gz)含 541 组共 233229 行。每组 A 是角分母掩码，E 是除单项式和 \(T=1+\sum v_i\) 外的能量分母掩码。每行 \((k,c,j,m,n,w,q)\) 代表 \(\eta^j q(b)\)，其中 q 是升幂系数。m 是六条边 \(01,02,03,12,13,23\) 的分子次数，n 的前三项是原有三个 \(v_i\) 的整数幂，余下是角分母幂 \(d_I\)，w 是 E 和 T 的整数幂。

每个角分母配一个 Schwinger 参数 \(z_I\)，另为六条边配源 \(\sigma_{ij}\)。定义
\[
 g_{ij}=\sigma_{ij}+\sum_{I\supset\{i,j\}}z_I,\qquad
 M_{ij}=\delta_{ij}(g_{0i}+\sum_{\ell\ne i} g_{i\ell}v_\ell)-g_{ij}v_j,\quad g_{ii}=0,
\]
\[
 Q=\det M,\qquad P=\det\begin{pmatrix}M&\mathbf1\\-v^T&0\end{pmatrix}.
\]
在 \(t_1+t_2+t_3=e,\ e^2=1\) 下完成平方，得到 \((v_1v_2v_3/P)^h\exp(-Q/P)\)。若角分母图没有连通四个点，则至少有一个自由平移，或约束后的指数无外尺度。引入独立的传播子幂后，剩余的无尺度矩为零，包括乘入多项式分子的情形。

将所有 z 和 \(\sigma\) 同时按一个公共尺度缩放，固定最后一个 \(z_I=1\)。由 \(\sum d_I-|m|=k\)，该尺度的幂为 \(k-2h\)。去掉行内因子，余积分恰为
\[
 \frac{e^{-3\gamma_E b}\Gamma(k-2h)}{2h\Gamma(h)}
 \int
 \frac{\prod_i v_i^{n_i+h+\eta}d\log v_i}{T^{k+1+2b+\eta}}
 \prod_{J\in E\cup\{15\}}V_J^{w_J}
 \prod_{I\in A}\frac{z_I^{d_I}}{\Gamma(d_I)}
 \prod_{I\ne I_{\rm last}}d\log z_I
 (-\partial_\sigma)^m[Q^{2h-k}P^{k-3h}]_{\sigma=0}.
\]
这里 \(V_J\) 是原文中的能量和，\(V_{15}=T\)。外部 Gamma 在次幂多一阶 \(b^{-1}\)。积分保留总横向约束，不把 \(e=0\) 的球面当成全域的归一化权。

## 二　公共面与极点

取 Q、P、各 \(V_J\) 和 T 的共同 Newton 扇。沿任一射线 r，记各多项式的最小次数为 \(\nu\)。剔除整数部分后，该射线上 b 和 \(\eta\) 的次数分别是
\[
 s=\sum_{i=1}^3r_i+2\nu_Q-3\nu_P-2\nu_T,\qquad
 t=\sum_{i=1}^3r_i-\nu_T .
\]
[几何表](../results/v20backfan_samegeom.jsonl.gz)列出所有可能有极点的面、适用行号和 \((s,t)\)。源导数按 Leibniz 法则递推各阶可能的最小次数，并用全部射线之和再筛一次。不相容的最低单项式不能共同贡献。最深的面为五维，没有发现 \(s=t=0\) 的入选射线。

对 d 维法锥取切片 \(x^{b D u}\)，D 是逐族固定的满秩有理矩阵，令
\(V D u=-(s+\theta t)\)，V 由该面的射线组成。取横向主元列 p，其余坐标保留。对锥的每个单纯分块 J 乘
\[
 \frac{|\det V_{J,p}|}{b^d\prod_{i\in J}(s_i+\theta t_i)} .
\]
[法向系数](../src/v20backfan_samejet.py)在所有入选射线上同时取零次幂，对源变量取 m 次系数，保留 \(b,\theta\) 的多项式。余变量的初始多项式及有理分子分母全部存档。这里采用与[原始 RR 扇区](../src/v20backweight.py)相同的齐次极点投影。每条线性极点可在一般切片上分成 d 重交点的主部，低于 d 重的项在提取 \(b^{-d}\) 时消失。较深交点的影响通过余积分的极点传入，因此只保留初始分子的 b 零次项并不充分。

[余积分程序](../src/v20backfan_samebeta.py)找到使单个多项式只含两个不同次数、其余多项式均为单项式的整方向。逐轴作 Beta 积分。剥离 \(\Gamma(1+b(s+\theta t))\) 后，整数移位用有理递推，并在除去公共的调节分母前保留完整的 \(\theta\) 多项式。五维与四维共 3773 个非零面都能这样降到零维。两套切片的逐族总和完全相同。最高调节极点另有独立关系。选取第 3 个快度间隔时，余下斜率差之积为 6。选第 2 个时为 −2。因此同侧和两侧的 \(\theta^{-3}\) 列之比为 \(-1/3\)。

## 三　结果边界和复算

[高阶表](../results/v20backfan_samereport_4.json)给出首幂至 \(b^{-4}\)、次幂至 \(b^{-5}\)。字段 same 是同侧积分，combined 是同侧与两侧之和，before_mirror 已恢复 \(5h\) 倍首幂的影响。mirror_prediction 仅用独立的 [v20backsolve](../results/v20backsolve.json) 减去已算结果，供镜像补偿将来核验，不作为积分输入。三维法向系数是下一阶的中间表。尚缺三维余积分、低余维积分、次幂的零余维有限部分以及镜像补偿。

在项目根目录使用 Python 3.12，令 PYTHONPATH 包含 build/lib 和 src，限制 BLAS 与 OpenMP 各一线程。脚本自带 875 MiB 内存上限。已有原始源表后按以下顺序复算。

~~~powershell
python src/v20backfan_samegroup.py
python src/v20backfan_samegeom.py
python src/v20backfan_samejet.py 4 5
python src/v20backfan_samebeta.py 4 5
python src/v20backfan_samereport.py 4
python src/v20backfan_samejet.py 3 3
python tests/v20backfan_same_check.py
~~~

[检查程序](../tests/v20backfan_same_check.py)通过两套逐族投影一致性、6 项跨维系数和 21 项三阶调节极点恒等式，并对两个压缩行表完整解压核验。三维法向系数已有 [9254 条面记录](../results/v20backfan_samejet_3_3_0_541.jsonl.gz)，压缩文件为 22387248 字节。三维余积分可以运行 `python src/v20backfan_samebeta.py 3 3` 接续。先看 miss 和 diff 是否为空。存在非 Beta 余积分时须另行处理，不能直接并入总表。
