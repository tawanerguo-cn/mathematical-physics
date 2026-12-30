# 四体色关联树与五体单软面

以 [四体树](v4b.md) 的标号、CDR 和 \(a=\alpha_s/(2\pi)\) 为准，\(D=4-2\epsilon,\ h=1-\epsilon,\ F=C_F,\ A=C_A,\ f=T_F n_f,\ d=F-A/2\)。各裸核固定 Born 自旋除数为 4，角测量和 \(\mathcal N_n=c_\epsilon^{n-2}/h\) 外乘。量纲以 \(Q=1\) 计，未作四维 Gram 代换。本文的 S 色列外乘 \(\kappa=N_\gamma d^{abc}d^{abc}/N_c\)。当前结果是单软的精确裸核与投影交面，物理谱还需反项、回冲、其它切割和外层积分。

## 一、直接从五体求全部偶极子

设 \(s_{i5}=\lambda y_i\)，硬腿互不退化，\(W_4\) 为四体测量。定义
\[
 {\cal C}_{ij}=-2\langle{\cal M}_4|\mathbf T_i\cdot\mathbf T_j|{\cal M}_4\rangle,\qquad
 \lim_{\lambda\to0}\lambda^2 n_5\,{\cal M}_5^{\rm sq}W_5
   = W_4\sum_{i<j\le4}\frac{s_{ij}}{y_i y_j}{\cal C}_{ij}.
\]
这里 \({\cal M}^{\rm sq}\) 依上述核归一，\(n_5\) 为可选软胶子的重数。五体 ggg 道有 \(1/3!\)，对三个胶子求和后剩 \(1/2!\)，四夸克加胶子时 \(n_5=1\)。测量等式先作用在开角的光滑测试函数上，正规测量图亦可逐角。单软胶子测量权为一阶小量。

[直接计算](../src/v11col.py) 从 rrblocks 四个五体源取得 CDR 分子，以未展开的六条硬边和 \(\epsilon\) 为自由变量。每行至多两个带软腿的二粒子分母，取两个时令其余分母和分子在 \(\lambda=0\) 求值，按 \(1/(y_i y_j)\) 分组。对所有软夸克候选，双分母行分子在此极限逐行消失。对软胶子，共有 796 行归并数据，其中 RRg 684，RRi 72，RRq 24，RRs 16。RRg 的两种表观同腿平方分母通分后均为零。交叉分母分别与下式乘 \(s_{ij}\) 后通分，所有差分子在多项式环内恒为零。

### 双胶子

用四体页中顺序 34、43 两个色序 \(M,N\)，定义
\(M_2=|M|^2_{\rm phys}/32,\ N_2=|N|^2_{\rm phys}/32\)，
有 \(M_2+N_2=G_F+2G_A\)。计算单独对角用协变迹加 \(G_A\) 中相同的鬼修正。令 \(B=F^2G_F+FAG_A\)，得到
\[
 \begin{aligned}
 {\cal C}_{12}&=2dB-FAdG_F,&{\cal C}_{34}&={\cal C}_{12}+2(A-F)B,\\
 {\cal C}_{13}&={\cal C}_{24}=AFdG_F+\tfrac12 FA^2M_2,&
 {\cal C}_{14}&={\cal C}_{23}=AFdG_F+\tfrac12 FA^2N_2 .
 \end{aligned}
\]
独立色推导用 \(\sum_a t^a X t^a=(\operatorname{tr}X-X/N_c)/2\)。在张量 \(t^a t^b,t^b t^a\) 上，\(-2\mathbf T_1\cdot\mathbf T_3\) 分别给 \(A t^a t^b,-\delta^{ab}\mathbf1/2\)。第二张量的对角元为 \(-F/2=FAd\)，交叉元为 \(AFd\)，故仅需增加 \(AF(F-d)M_2\)。12 项由迹投影得，其余由交换和颜色守恒得。

### 四夸克

直配 \(B=FfD_q\)，在次级对交换对称投影后，12、34 为 \(2dB\)，四条跨线边各为 \(AB/2\)。这对应五体 RRq 内已作的对称色投影。交换代表 \(B=Fd E_0\) 为 12 与 14 两种电流连线干涉。12、34、14、23 各自在一侧为八重态（一般取伴随表示），关联为 \(2dB\)。13、24 由守恒得 \(2(A-F)B\)。改换代表时须同时改换色边，不能仅对 \(E_0\) 做置换平均。

[S 结构](singlet_eik.md) 裸树积分的对称投影为零，带插入时 13、24 为 \(-G_s/16\)，14、23 为 \(+G_s/16\)，同线为零。所有道逐腿满足 \(\sum_{j\ne i}{\cal C}_{ij}=2C_i B\)，S 在右侧取零。

## 二、与三体交面的精确相容性

[程序](../src/v11colface.py) 将七个四体基函数各自通分，消除冗余分母。取 i、j 并成 P，k、l 为其余两腿，置 \(H=s_{Pk},J=s_{Pl},K=s_{kl},X=x(1-x),t=s_{ij}\)。取 \(s_{ik}=xH, s_{jk}=(1-x)H\)，另两边为 \(xJ+u,(1-x)J-u\) 加 \(O(t)\) 的纵向项。若有二阶分母，先验证分子在 \(t=u=0\) 连同 u 一次导数都为零，因此改变 H、J、K、x 的 \(O(t)\) 项不影响所求留数。取 \(\langle u^2\rangle=2XtJK/(hH)\) 后计算 t 倍平均，除 [三体裸树](v9soft.md) \(T_g\) 得

| 面 | 非零的基函数 | 每个函数的结果 |
|---|---|---|
|13、24|\(G_F,M_2\)|\([2/(1-x)-2+h(1-x)]/2\)|
|14、23|\(G_F,N_2\)|同上|
|34|\(G_A,M_2,N_2\)|\((1-X)^2/X\)|
|34|\(D_q\)|\(1-2X/h\)|

前两行 x 为夸克或反夸克分数。交换和 S 全部单共线留数为零。赋权 \(\sum_{ij}{\cal C}_{ij}s_{ij}^{b}, b=-\epsilon\)，记硬三腿 \(H_{ij}=s_{ij}\)，\(c_{q\bar q}=2F-A,c_{qg}=c_{\bar qg}=A\)，
\(U=\sum c_{ij}H_{ij}^b,\ V_P=\sum_{j\ne P}c_{Pj}H_{Pj}^b\)。
由上表，除去未插入的本征劈裂留数后，夸克劈裂的插入因子为
\[
 U+V_P\left[x^b-1+\frac A{2F}((1-x)^b-x^b)\right]+A t^b .
\]
胶子劈裂给
\[
 U+\tfrac12 V_P(x^b+(1-x)^b-2)+\Delta t^b,\quad
 \Delta=A\ (gg),\quad 2F-A\ (q\bar q).
\]
[第十轮混合项](v10forest.md) 中的半因子由对子腿间的 \(t^b\) 再积分得到。这里将不同质量的幂视为形式符号逐项验证，保持 \(b\ne0\) 直到极点提取。

## 三、再软重合

若 4 软，令 \(E_{ij}=H_{ij}/(s_{i4}s_{j4})\)。在同一 \(\lambda^{-2}\) 主部，七个基函数除以 \(T_g\) 后依次满足
\[
 G_F\to E_{12},\quad M_2\to E_{23},\quad N_2\to E_{13},\quad
 G_A\to(E_{13}+E_{23}-E_{12})/2 .
\]
余下三者无二次发散。将各边的幂一并保留，得到
\[
 \sum_{i<j\le4}{\cal C}_{ij}s_{ij}^b
 \ \longrightarrow\
 \frac{F T_g}{2}\sum_{i<j\le3} c_{ij} E_{ij}
 \left[U+A\big(s_{i4}^b+s_{j4}^b-H_{ij}^b\big)\right].
\]
这里保留固定软腿的 \(1/2!\)，对可选的两条软腿求和需乘二。若另一软投影在 ij 各自的单位 Sudakov 盒上延拓，
\(s_{i4}=\beta H_{ij},s_{j4}=\alpha H_{ij}\)，则
\[
 \int_0^1 d\alpha\,d\beta\,(\alpha\beta)^{b-1}
  (\alpha^b+\beta^b-1)=0 .
\]
对正 b 先作积分再延拓，关联余项在该延拓内严格积分为零。总域、能量排序、带回冲切均不可未经转换套用此结论。尤其不能据此丢弃未排序双软连通核。

## 四、接口和验证

[有理表](../results/v11col.json) 的 table 依次存分母掩码列表和分子幂、系数。最低位代表硬腿 1，幂顺序为 12、13、14、23、24、34、eps。operators 对每源按 edges 顺序给色列与四体基函数的系数，M、N 表示对角平方，E 为交换代表。single_soft 每项给两边各自的行数及作差后需清除的分母总次数，负下标表示同腿平方分母。直接使用 v11col.read() 得精确分子，用 predict(src,read()) 得每个偶极子和色列的有理和。

[独立检验](../src/v11colcheck.py) 显式构造 SU(2)、SU(3)、SU(4) 色生成元，直接作用在两色序及两种四夸克连线。物理极化与 Clifford 矩阵使用 D=4、6、8，每个群取一个独立四体点。216 个比较的最大差除以一加参考绝对值低于 \(2.39\,10^{-14}\)，[表](../results/v11colcheck.json) 每行给 \(N_c,D\) 和最大缩放差。快测核验该路径和符号交面，全五体提取须运行第一条 Python 命令。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
python src/v11col.py
python src/v11colcheck.py
python tests/v11col_test.py
~~~
