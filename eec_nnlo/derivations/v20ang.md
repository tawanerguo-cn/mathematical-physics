# 指数减除后的单角留数与三共线积分

沿用 [v19 指数减除](v19soft.md) 的 Born、CDR 和 \(b=-\epsilon\) 约定。以下求 \(R_*=R-S-D+O\) 的角反项。双角与单角有交叠，本文将它们共同积分，再减去 [v19 原双角延拓](v19angular.md) 就得到缺的单极。给定延拓的常数项也已积分。物理有限部还要加 [五体体内余差](v20angbulk.md)。

## 一次投影

以下多数分数矩都预乘了 b。用 \(F=C_F,N=C_A,f=T_F n_f\)，三体硬树含最外的 F，积分记作 \(\mathcal L\)。定义

\[
 g_j=e^{j\gamma_E b}\Gamma(1+jb),\quad k=1/g_1,\quad
 G_j=g_j/j,\quad Y=g_1^2/g_2,\quad B_0=\mathrm B(1+b,1+b).
\]
设 \(c_i=2C_i\)，母腿 i 的分支 \((j,k',p,w)\) 分别为 \((q,g,p_q,F)\)、\((g,g,p_g,N)\)、\((q,\bar q,p_f,f)\)。\(x\) 是左女儿分数，\(X=x(1-x)\)。\(p_q=2/(1-x)-2+(1+b)(1-x)\)，\(p_g=1/X-2+X\)，\(p_f=1-2X/(1+b)\)。记
\[
 p_{mn}=b\int_0^1 x^{mb}(1-x)^{nb}p(x)\,dx,
\quad P_i=\sum w p_{22},\qquad d_i=P_i-c_iG_2.
\]
单对投影取 \(u=s_{ab}/X<1\)，合并后其余运动学量固定。若 b 腿由指数软流从 a 腿产生，改用 \(u=s_{ab}/r<1\)，\(r=E_b/E_a\)。不变量在所属硬系统的质量下归一化。前者的角法向积分为 \(k X^{2b}/b\)，后者加能量积分给 \(kG_2/b^2\)。若两条均为双软流中的辐射，合并对视作一个软胶子。此时仍按两条实际能量定义上述法向，以三体硬质量作单位。

记 \(G=F^2G_F+FN G_A\)，\(Q=FfD_q+F(F-N/2)E_0\) 为测量后的四体裸树，\(S_c=2F+N\)，\(U=\sum c_{ij} s_{ij}^b\) 取硬三体边。单对积分之和为
\[
 \mathcal C=\frac{k}{b^2}\big[(2d_q+2d_g)G+4d_q Q\big]
 +\mathcal L\!\left[\frac{k^2g_1^2}{b^4}
 \{(2S_cG_2+2NG_3-P_g)U-J\}\right].
\]
这里 \(J\) 是 [v19 第五节](v19soft.md) 的 J 乘 b，使用本文的 \(p_{mn}\)。显式地，令 \(s_{q\bar q},s_{qg},s_{\bar qg}\) 的对数为 \(H,A,B\)，
\[
 V=(2F-N)e^{bH}+\tfrac N2(e^{bA}+e^{bB}),\quad W=N(e^{bA}+e^{bB}),
\]
\[
 J=(2P_q+P_g)U+2V[F(q_{32}-q_{22})+N(q_{23}-q_{32})/2]
 + W[N(g_{32}-g_{22})+f(p^f_{32}-p^f_{22})].
\]
此式中带两位下标的 g 表示胶子核矩。

各来源可在保留分数时核对。

* R 给四体母腿的 \(P_i\)，S 中移去对内一腿给 \(c_i G_2\)。S 中移去对外一腿，女儿互为端点的偶极子指数平坦，其余偶极子先积软腿给 J。两女儿到外部边的颜色分配是 [四体色关联公式](v11col.md)。
* D 一软一硬并腿只有独立项，恰被 O 中最后发射的软腿与硬腿合并消去。两条软腿合并时 D 给 \(P_g U\)，O 给 \(2NG_2 U\)。
* O 的首发射 a 与硬腿 i 合并时，外部偶极子 \(ij\) 的次级替换为 \(aj\)，指数积分把 \(s_{ij}^b\) 换成 \(r^b s_{ij}^b\)，内偶极子 \(ia\) 在单面上平坦。故两端之和为 \([2(S_c-N)G_2+2NG_3]U\)。

[独立检验](../src/v20angface.py) 保留五个能量、所有旁观方向和未积分的指数。直接对标号平均后的原迹乘 \(10s_{01}\)，在 \(2+2b\) 维相对横向空间取正负坐标轴平均。极限只有二次自旋张量，故该平均在极限上精确。两种分数及 \(b=0,1/2\) 的 [十二组比较](../results/v20angface.json) 中，距离从 .016 缩到 .001，R、S、D、O 和差的分组最大相对误差都随距离平方缩小，末点不超过 \(8.7\cdot10^{-6}\)。各组以整色向量的最大绝对值归一。

## 两次投影的交叠

以下各量均代表乘上 \(b^4\)、提去 \(\mathcal L\) 后的数。两不交对直接扣
\[
 K_{\rm dis}=-k^2 d_q(d_q+2d_g).
\]
同一母腿的三共线部分取三共线主部减去上节各单面在其中的限制。各项允许各自选取齐次的外上界 M，单面的外上界必须用同一项的 \(M|_{\rm pair}\)。在保留硬系中用平面距离平方 \(\tau_{ij}\)，令 \(s_{ij}=e_i e_j \tau_{ij}\)，其中 \(e_i\) 是相对保留母腿的光锥能量。外部三角形未并入这个尺度。下面逐项给出上界、单面扣除和积分。

1. R 取 \(M=s_{123}\)，三条能量之和为一。用 [v10 全迹](v10exact.md) 每个母腿的积分 \(\mathcal T_i\)。内对来自女儿 j 或 \(k'\) 再裂，内角上界仍是本节第一段的 u，外层 \(M|_{\rm pair}=X\tau_{jk'}\)。因此
\[
 R_i=\mathcal T_i-k^2\sum w p_{11}(P_j+P_{k'}).
\]
这里 \(p_{11}\) 是外层质量截断，内角上界给 \(p_{22}\)。

2. S 的外偶极。女儿能量 \(x,y=1-x\)，另有软辐射 l 的能量 r，先看 j 端。平坦切向因子是 \(\exp(-c r/x)\)，\(c=e^{-\gamma_E}\)。取 \(M=X\tau_{jk'}+r\tau_{jl}\)。两角平面可独立平移，联合体积给 \(Y\)，能量幂 \(r^b\) 积出 \(x^bG_1/b\)。内角若是 \(jk'\)，上界 \(\tau_{jk'}<1\)，留下 \(r\tau_{jl}<1\)。若是 \(jl\)，上界 \(x^2\tau_{jl}<1\)，留下 \(X\tau_{jk'}<1\)。两种顺序逐项相减得
\[
 S_i^{\rm ext}=k^2\sum w\Big\{
 \frac{c_i+c_j-c_{k'}}2[Y G_1p_{21}-G_1p_{32}-G_2p_{11}]
 + (j\leftrightarrow k',\ p_{mn}\leftrightarrow p_{nm})\Big\}.
\]

3. S 的内部偶极取 \(M=X\tau_{jk'}\)。令 \(j,k'\) 在横向平面的 0 和单位矢量 n，l 的坐标为 \(\ell\)，剥去两女儿的实际距离。先积 r 给 \(G_2/b\)，角积分恰为
\[
 \int \frac{\Gamma(1+b)d^{2+2b}\ell}{\pi^{1+b}}
 \frac{[|\ell|^2/y+|\ell-n|^2/x]^{-2b}}
 {|\ell|^2|\ell-n|^2}=X^b\,\mathrm B(b,b).
\]
反演 \(\ell\mapsto\ell/|\ell|^2\) 后平移 n，所有原点距离幂消失。置新半径平方为 t 即得 \(\int t^{b-1}(1/y+t/x)^{-2b}dt\)。联合角积分贡献 \(Y G_2p_{11}\)，两处端点扣除各贡献 \(G_2p_{11}\)。所以
\[
 S_i^{\rm int}=k^2\sum w\,\frac{c_j+c_{k'}-c_i}2 G_2(Y-2)p_{11}.
\]

4. D、O 中硬腿能量为一，两次辐射能量为 t 和 r。独立发射取 \(M=t\tau_{ia}+r\tau_{il}\)，同时计入 O 独立项的两个顺序、D 的半因子和 O 的负相关项。O 外偶极次发自 a，改用 \(M=t\tau_{ia}+r\tau_{al}\)。O 内偶极取 \(M=t\tau_{ia}\)，上面的反演式改用 \(x=1,y=t\)，此时分数和无须为一。依次得到
\[
 I_i=k^2 c_i(c_i/2-N)(Y G_1^2-2G_1G_2),\qquad
 O_i^{\rm ext}=k^2 c_i N G_1[(Y-1)G_2-G_3],\qquad
 O_i^{\rm int}=k^2 c_i N G_1 G_2(Y-2).
\]
连通双软取和独立项相同的外截断，仅两辐射互并时有单角，先对发射总能量做指数积分。沿用 [双软角平均](v9soft.md) 得
\[
 D_i^{\rm corr}=k^2c_i\left[
 B_0^2\frac{G_2}2 b^2(N\bar L/2+f\bar K)-G_1P_g\right].
\]

综上，记 \(K_i=R_i-S_i^{\rm ext}-S_i^{\rm int}+I_i+O_i^{\rm ext}+O_i^{\rm int}-D_i^{\rm corr}\)。所选角反项为
\[
 \boxed{\mathcal A=\mathcal C+\mathcal L[(K_{\rm dis}+2K_q+K_g)/b^4]}.
\]
上述步骤严格给出一个可复算的积分延拓。不同 M 在纯角交点以外会修改有限部分。本文用两条已有极点路线逐色比较以核对负幂。下文的全积分公式直接从 \(R_*\) 作伸缩差，它不要求把各个 M 在五体事件上逐点提升成同一个映射。

## 对照、边界和接口

[直接计算](../src/v20angdirect.py) 的 [结果](../results/v20angdirect.json) 中 pair 已把四体单项换成旧投影
\[
 G_*=\mathcal L[k(U+2F(q_{11}-2)+N(g_{11}-2))/b^2],\qquad
 Q_*=\mathcal L[kf p^f_{11}/b^2].
\]
hard 为 pair、disjoint 和 \(2K_q+K_g\) 之和。恢复 \(\mathcal A\) 只需给 hard 加 \(\frac{k}{b^2}[(2d_q+2d_g)(G-G_*)+4d_q(Q-Q_*)]\)。两者都是有限四体差，故取单极只需这两差的零阶，取常数需要一次项。RR_minus_I4prime 及函数 rr3() 则完全移除了四体项且加回 D−O，方便与实虚切配对。此处
\[
 I_4'=\frac{k}{b^2}\big[g_1^2 W_4+(2d_q+2d_g)G+4d_q Q\big].
\]
表中前三体核各按 \(b^{-4}\) 至 \(b^0\) 排列。insG、insD 是 \(k(2d_q+2d_g)/b\)、\(4kd_q/b\) 的零次和一次系数。

[换算程序](../src/v20ang.py) 从 [v15](v15forest.md) 的积分反项独立算同一单极。保留旧 \(d^o_i\) 与旧软插入 \(S^o_w\)。设 \(D^o\) 为旧双面积分，\(J^{19}\) 为 v19 两类双角。已知旧式给出的各极点时，
\[
 R_* - J^{19} \doteq
 D^o-D+O-g_1^2 S^o_w-J^{19}
 +\frac{k}b[(2d_q^o+2d_g^o)(G-G_*)+4d_q^o(Q-Q_*)].
\]
这里省去的 \((1-g_1^2)(kW_4/b^2-S^o_w)\) 从常数才开始，\(d_i/b-d_i^o=O(b)\)。故 [v20ang.json](../results/v20ang.json) 的 hard 加 flags 应等于 [直接计算](../results/v20angdirect.json) 的 hard 至单极。五色、四个负幂在独立 H、A、B 下的 20 个差严格为零。常数不等，不能把旧常数与本文体内余差交叉搭配。

[开角求值](../src/v20angpoints.py) 用三体超几何投影。对 \(M_m=\mathcal L[\exp(mbH)]\) 用 \((4M_1-M_2-3M_0)/2\) 和 \(M_2-2M_1+M_0\) 表示乘 \(bH,b^2H^2\) 的矩至二阶。另两边相同。单极还用 [NLO 匹配](v17check.md) 的有限差
\[
 (\widetilde G_F,\widetilde G_A,\widetilde D_q,\widetilde E_0)=
 (B_{FF}+2X-\mathcal L J_F,\ B_{FA}-X-\mathcal L J_A,\ B_{Ff}-\mathcal L J_f,\ -2X)
\]
独立核对。上式的 \(J\) 已含四维树，\(\mathcal L\) 此处只对它积分。[九角及 C 权](../results/v20angpoints.json) 的 pole_nlo 为 \(\mathcal A\) 的双、单极，less_flags_pole_nlo 是扣 v19 双角项后的完整单极，integrated 用直接四体网格算 \(\mathcal A\) 至常数，less_flags 按相同网格扣 v19 双角后只列单极及常数。这里均未加回 D、S−O 和五体体内余差。色序为 FFF、FFA、FAA、FFf、FAf，单态在本角反项中无源。四体网格变化和独立 NLO 比较均为诊断。

~~~bash
python src/v20ang.py
python src/v20angdirect.py
python src/v20angface.py
python src/v20angpoints.py
python tests/v20ang_test.py
~~~
