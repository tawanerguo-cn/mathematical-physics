# 四体实虚核的局部合并与全维三体投影

用 [项目约定](conventions.md)，并用 \(b=-\epsilon,\ F=C_F,\ N=C_A,\ f=T_F n_f,\ \beta=(11N-4f)/3,\ Z=\zeta_2\)。[符号程序](../src/v20virt.py) 给出六色全部三体投影至常数项。[结果](../results/v20virt.json) 在抽掉全维三体相空间与 \(F T(b)\) 后记录 \(b^4\) 乘各项的展开。\(h_F,h_A\) 是有限干涉除树，H,A,B 是三条硬边的对数。物理合并只取[匹配三体](v20hard.md)一次，再加本节四体有限差和 v20 的五体有限差。四体的 S 由单独的单态方案处理。

## 合并与投影

在每个确定的四体点向重整化 RV 加
\[
 I'_4B_4=\frac{g_1}{b^2}\sum_{ij}{\cal C}_{ij} s_{ij}^b+
 \frac{k}{b^2}[D_G G+D_E(D+E)].
\]
这里 \(g_j=e^{j\gamma_E b}\Gamma(1+jb), k=1/g_1\)。\(G,D,E\) 是完整带色树的双胶、四夸克直接、交换三部分。边权取 [v11col](v11col.md) 的完整色关联。设 \(x\) 是分数，\(y=1-x,\ X=xy\)，
\[
 p_q=2/y-2+(1+b)y,\quad p_g=1/X-2+X,\quad p_f=1-2X/(1+b),\qquad
 [p]_{ij}=b\int_0^1 x^{ib}y^{jb}p\,dx .
\]
记 \(q,g,p\) 为三个核的 22 矩，
\(d_q=F(q-g_2),\ d_g=N(g-g_2)+fp,\ D_G=2d_q+2d_g,\ D_E=4d_q\)。
\(D_G,D_E\) 的一次系数分别是 \(-3F-\beta,\ -6F\)。故由色守恒和 [v5](v5cp.md) 的裸干涉极点，加 \(\beta B_4/b\) 的 UV 项后，双极、单极分别被上式抵消。直接四夸克需做[次级电荷平均](v5dp.md)。二次系数用
\[
 q_v=13/2-6Z,\quad g_v=67/9-6Z,\quad p_v=-23/9,
\quad [b^2]d_q=Fq_v,\quad [b^2]d_g=Ng_v+fp_v.
\]
在四维内部点，由旧天线核减掉原积分天线的常数，换上此插入即可。极点已匹配于全维树，故此转换只乘四维树。[C++ 实现](../src/v20virt.cpp) 按照 v5cp、v5dp 的独立比对结果保留同味交换的真实标签、圈项与树项的不同倍数，并采用修正后的 LNF。[生成器](../src/v20virt_build.py) 验证固定归档，取出圈函数和 C40，关闭小质量近似分支，不用 EERAD 的相空间生成或天线映射。

以三体相对一圈干涉 \(V\) 包含其 UV，记
\[
 U_j=(2F-N)e^{jbH}+N(e^{jbA}+e^{jbB}),\quad S=2F+N,\quad
 W_i=b^2V+b\beta/2+kD_i+g_1U_1,\quad
 \Lambda=g_1^2g_{-1}\cos(\pi b)/g_2,\quad R=g_1 g_{-1}.
\]
一圈软流取 [Catani、Grazzini 式 (26)](https://arxiv.org/pdf/hep-ph/0007142)。对每条偶极 \(ij\)，令 \(u=s_{ia}/s_{ij},v=s_{ja}/s_{ij}\)。将测量冻结在三条硬腿，取软法向变量 \(0<u,v<1\)。在该偶极的 \(k(uvs_{ij})^b\,d\log u\,d\log v\) 测度下，剥边色和 \(b^{-2}\) 的软核为
\[
 W_G+N g_1 s_{ij}^b(u^b+v^b-1)-N\Lambda R(s_{ij}uv)^b.
\]
软端与共线端均取完整四体核的极限。对一对共线取 \(s_{ab}=tX,\ 0<t<1\)，法向测度 \(k t^bX^{2b}\,d\log t\,dx\)。软投影的共线交面在 i 端用 \(v=r,\ u=rt/s_{ij},\ 0<r,t<1\)；j 端互换。此处交面的 t 上界独立于硬边和 r。若在交面也强制 u 小于一，须同步修改共线端的减项。

直接积分给出
\[
 S_v=k U_1 W_G-k N\Lambda R U_2/4,\qquad
 O_v=k S W_G+N(S-U_1)/3-k S N\Lambda R/4 .
\]
第二式来自两端各自将 \(r^{2b}\) 与 \(t^b\) 积至一。比如 \(s_{ij}^b(r^b-1)+(tr)^b\) 给 \((1-s_{ij}^b)/6\)。
定义 \(q_x,g_x,p_x\) 为 32 矩，\(q_y\) 为 23 矩，\(q_t,g_t,p_t\) 为 33 矩，
\(V_g=N(e^{bA}+e^{bB}),\ V_q=2(2F-N)e^{bH}+V_g\)。
将 [v11col](v11col.md) 的并腿公式代入并积分，得到
\[
\begin{split}
 C_v={}&k W_G(2Fq+Ng)+k W_E fp\\
 &+V_q[F(q_x-q)+N(q_y-q_x)/2]+V_g[N(g_x-g)+f(p_x-p)]\\
 &+[2FN q_t+N^2 g_t+(2F-N)f p_t]/2
 + k\Lambda(2Q_1+G_1+P_1)/2 .
\end{split}
\]
最后两项的半因子来自 \(t^{2b}\)。所以所需的完整 RV 三体补偿为 \((S_v+C_v-O_v)/b^4\)。归档中的 rv3 已含 I4' 的三体投影。加 rr3 时恰好抵消 I4' 的测量，不应再加 v19col、v20four 或 v20angpoints 的四体表。

## 分数积分

采用 [Somogyi、Trócsányi 式 (3.11)–(3.18)](https://arxiv.org/pdf/hep-ph/0609043) 的 CDR 干涉，取横向平均，gg 含相同粒子因子。令
\(D(x)=1-{}_2F_1(1,b;1+b;1-1/x)\)，\(D_y=D(1-x)\)，以及
\[
 T_b=\frac{b(3F-\beta)+b^2[N-2F+(N+4f)/(9+6b)]}{1+2b}.
\]
下列三个函数各自取 33 矩，得到 \(Q_1,G_1,P_1\)。
\[
\begin{aligned}
 F\{&p_q[-N+N D_y+(2F-N)D(x)]+b^2(N-F)(1+by)/(1+2b)\},\\
 N\{&p_g N[-1+D(x)+D_y]+b^2[N(1+b)-2f](1+2bX)/[2(1+2b)(1+b)^2(3+2b)]\},\\
 &f p_f[N-2F+N(D(x)+D_y)+T_b].
\end{aligned}
\]
这里裸劈裂已经乘 \(b^2\)，时间样公因子放在外面。另可与 [2511.09691 式 (3.9)–(3.21)](https://arxiv.org/pdf/2511.09691) 比较。定义
\[
 J_n=b\int_0^1 X^{3b-1}x^n dx,\qquad I_n=b\int_0^1 X^{3b-1}x^n D(x)dx.
\]
三核乘 X 后都是至多四次的多项式。由 \(X D'=b(D-y)\) 作一次分部积分，
\[
 (n+6b)I_{n+1}=(n+4b)I_n-b(J_n-J_{n+1}).
\]
用 Pfaff 变换，起点为
\[
 J_0-I_0=b\,\mathrm B(4b,3b)\,
 {}_3F_2(b,b,3b;1+b,7b;1).
\]
超几何函数的 n 正整数项为
\[
 \frac{3b^2}{7n(n+b)}\prod_{k=1}^{n-1}
 \frac{(1+b/k)(1+3b/k)}{1+7b/k}.
\]
到四次恰得 \(1+\frac37 b^2[Z-4b\zeta_3+(115/4)b^2\zeta_4]\)。四次项来自 \(\zeta_4+3\zeta(3,1)+9\zeta(2,1,1)+24\zeta(2,2)\)。递推和三体参数的运算全为准确有理运算。

## 核验

[三体逐项表](../results/v20virt.json) 与独立的双虚反常维数、五体 [rr3](../src/v20angdirect.py) 合并，H,A,B 保持自由，六色各自的四个负幂均严格为零。有限项中 \(h_{F,1},h_{A,1},h_{F,2},h_{A,2}\) 也严格消掉。这个检查未决定权四常数。

[实点核验](../src/v20virt_check.py) 用四倍精度重新计算整个对称化干涉。单软路径乘能量尺度平方，再与独立软投影比较。单共线在两个分数上平均四个方位，乘不变量后与上述一圈劈裂和色关联公式的四维极限比较。[数表](../results/v20virt_check.json) 从 \(10^{-2}\) 至 \(10^{-9}\)，最深处 \(|差|/(1+|预期|)\) 的最大值分别低于 \(2.1\,10^{-6},2.2\,10^{-6}\)。这是局部核查。固定一个共线方位不可直接用无自旋投影。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20virt.py
python src/v20virt_build.py
python src/v20virt_check.py
~~~

## 四体有限差的全角积分

以下采用 [四体积分程序](../src/v20virt_grid.py)，用 \(a\) 表示独立的解析调节变量，所有质量平方除以 \(Q^2\)。记四维内部核为 \(K=[b^0](\mathrm{RV}_{\rm ren}+I'_4B_4)\)。取全对称正函数
\[
 R_4=\frac{2}{4\sum_{i<j}s_{ij}^{-1}+
 \sum_{l}\sum_{i<j,\ i,j\ne l}s_{ij}/(s_{il}s_{jl})}.
\]
软腿为 l 时，首项 \(R_S=2/(\sum_{i<j,\ i,j\ne l}s_{ij}/(s_{il}s_{jl}))\)。
共线时分母的领先系数是 \(4+2(x/y+y/x)=2/X\)，故
\(R_C=s_{ij}X=tX^2\)。两种顺序的交面都给 \(R_O=tr^2\)。
记 \({\rm ct}_a\) 为取 Laurent 常数。应加到已匹配三体的四体差为
\[
 H_4={\rm ct}_a\left\{\int_{\Phi_4(z)}K R_4^a
 -\int_{\Phi_3(z)}(S_0 R_S^a+C_0 R_C^a-O_0 R_O^a)\right\}.
\]
括号中各法向积分的区域、方向及相同粒子因子与本页第一节一致。下标 0 指四维极限，在取极限前须先合并局域极点。式中剥去了公共 \(F\)，单态另计。此式不改变三体反项。其理由是先在全维四体核与三个法向投影中同时引入解析权。用局部坐标对齐每个面的法向变量，首项恰好给出该面的权，两次限制在交面一致。于是单差有额外的法向正幂，在交面双差对两个法向均有正幂。在有限余项中可先令任一调节变量为零。对共线面，这个论证须在横向角积分后应用，或在作差前保留完整的自旋关联。不同图与法向投影的积分域可以逐图分割，域的差保留在有限项。特别地，不能把四体图上的端点常数直接当成三体投影。

### 法向积分的常数

设 \(\bar W_i=[b^2]W_i,\ T=T(0)\)。对硬偶极 \(ij\)，颜色为 \(c_{ij}=2F-N\) 或 \(N\)，软密度为
\[
 T c_{ij}(\bar W_G+N(3Z-\log u\log v))\,
 d\log u\,d\log v\,d\phi/\pi .
\]
把 \(u,v\) 写成 \(\exp(y+w),\exp(y-w)\)，其中 \(y<-|w|\)。第三硬腿为 k，令 \(L=\log s_{ij},\ \delta=\frac12\log(s_{ik}/s_{jk})\)。由与第三硬腿的内积得到
\[
 \log R_S=L+2y+d(w-\delta,\phi),\qquad
 d(v,\phi)=\log\frac{\cosh v-\cos\phi}{\cosh v-\frac12\cos\phi}.
\]
定义 \(\langle h\rangle=\int_{\mathbb R}dv\int_0^\pi d\phi\,h/\pi\)，
\(m_j=\langle d^j\rangle,\ M_2=\langle v^2d\rangle\)。
先做 y 积分，对 \(1,-\log u\log v\) 分别得
\(e^{-2a|w|}/a,\ -e^{-2a|w|}(|w|/a^2+1/(2a^3))\)。
在余下的 \(e^{aL}(e^{ad}-1)\) 中取常数，再补回 \(d=0\) 的积分，得到
\[
 I_0=L^2/2+m_1,\qquad
 I_1=-L^4/24+M_2+(\delta^2-L^2/4)m_1-Lm_2/4-m_3/12.
\]
所以软补偿是 \(\sum T c_{ij}[(\bar W_G+3NZ)I_0+NI_1]\)。
第一矩有独立校验 \(m_1=(\operatorname{Li}_2(1/4)-Z)/2\)。证明时先对
\(\langle\log(1-c\cos\phi/\cosh v)\rangle\) 关于 c 求导，得 \(\log(1-c^2)/c\)，再由 \(c=0\) 积回。
其余三个绝对收敛的常数由 soft_universal 计算。交面每项在 \(\log r,\log t\) 上为多项式，积分后只含 a 的负幂，常数为零。

将两条子腿次序平均后的共线密度写成
\((P_0(x)+P_1(x)\log(tX))\,d\log t\,dx\)。
两系数由上文三个劈裂核及并腿公式先相加再取常数，详见函数 col。固定 x 后
\[
 {\rm ct}_a\,X^{2a}
 \left[\frac{P_0+P_1\log X}{a}-\frac{P_1}{a^2}\right]=2P_0\log X .
\]
设 \(P_0\sim D_i(\log x)/x\) 在左端成立，则
\[
 D_i(l)=T\left[C_i(\bar W_G+3NZ)+\frac{N}{2}l\sum_{j\ne i} c_{ij}\log s_{ij}\right],
 \qquad C_q=F,\quad C_g=N .
\]
右端对称。若单独用 \(x^{2a}\) 积分左端渐近项、\(y^{2a}\) 积分右端渐近项，结果都只有负幂。故共线补偿的普通积分为
\[
 2\int_0^1\left[\log X\,P_0(x)
 -\frac{\log x}{x}D_i(\log x)-\frac{\log y}{y}D_i(\log y)\right]dx .
\]
每个硬事件三种母腿全部求和，最后使用 [三体权](v20hard.md) 积分。程序按三种硬标记和三种母腿依次计算。

### 四体积分的常数

依 [v4b](v4b.md) 的第二节，把未测量的一腿在余下两体静系的球极投影记为 P，取 \(|P|<1\)，探测器在 \(\pm t\)。保留已排序能量比 \(r\in(0,1)\) 和半圈方位 \(\phi\in(0,\pi)\)。本节 \(X,Y\in(0,1)\) 改指图坐标。设
\[
 t_0=\frac{\sqrt z}{1+\sqrt{1-z}},\quad \eta=(1+t_0)/2,\quad
 \xi=\eta/t_0,\quad d_*=\min(0.78,0.85(\xi-1)).
\]
在 \(|P|<\xi t\) 区取 \(t=t_0 X\)，以离 P 最近的探测器为圆心，
\(P/t=\pm(1+\rho e^{i\phi})\)，利用共轭对称。两内圆盘分别取 \(\rho=d_*Y\)，给出图 0 和 1。至外圆或分界直线的余下区域取
\[
 \rho=d_*+(\rho_* -d_*)Y,\quad
 \rho_*=\min\left\{\sqrt{\xi^2-1+\cos^2\phi}-\cos\phi,
    -1/\cos\phi\ \text{若}\ \cos\phi<0\right\},
\]
给出图 2 和 3。图 4 取 \(|P|=\eta X,t=t_0XY\)，图 5 取
\(|P|=\eta+(1-\eta)X,t=t_0Y\)，均以原点为极点。交换两条未测量腿、排序两个探测器能量各产生因子 2。若 x,y 是探测器能量分数，\(\Delta\) 是 v4b 的根式，权为
\[
 d\log X\,d\log Y\,dr\,\frac{d\phi}{\pi}\,
 \frac{2(xy)^2x}{\Delta}\,
 \frac{2}{(1+|P|^2)^2}
 \left|\frac{\partial(m,\Re P,\Im P)}{\partial(\log X,\log Y,\phi)}\right|.
\]
K 已按测量对求和。记除微分外的权乘 K 为 H。图 0 至 4 有软端 \(X=0\)，图 0、1、4、5 有共线端 \(Y=0\)。每条共线端的完整方位圆在共线极限为均匀测度，先把相差 \(\pi/2\) 的两个方位配对抵消二阶无迹自旋张量，再减掉自旋平均的投影。实际使用 \(2m\) 个等距中点。图 2、3 没有共线端。

记 \(H_X,H_Y,H_{XY}\) 为保留相应显式对数后的首项，在程序中使用解析软、共线、交面密度和准确的极限几何。对应的 \(\ell_X,\ell_Y,\ell_{XY}\) 为
\(\log(R_4/X^4),\log(R_4/Y^2),\log(R_4/(X^4Y^2))\) 在各自面上的极限。法向积分算子为
\[
 {\cal P}_X(\ell)(\log^j X)=
 \frac{(-1)^j}{j+1}\left(\frac{\ell}{4}\right)^{j+1},\qquad
 {\cal P}_Y(\ell)(\log^j Y)=
 \frac{(-1)^j}{j+1}\left(\frac{\ell}{2}\right)^{j+1},
\]
\[
 {\cal P}_{XY}(\ell)(\log^j X\log^k Y)=
 \frac{(-1)^{j+k}j!k!\ell^{j+k+2}}{4^{j+1}2^{k+1}(j+k+2)!}.
\]
它们分别来自 \(\int_0^1 d\log X\,X^{4a}\log^j X\) 等式。每张图的有限项为
\[
\begin{aligned}
 &\int d\log X\,d\log Y\,(H-H_X-H_Y+H_{XY})\\
 &+\int d\log Y\,[{\cal P}_X(\ell_X)H_X-
 {\cal P}_X(\ell_{XY}+2\log Y)H_{XY}]\\
 &+\int d\log X\,[{\cal P}_Y(\ell_Y)H_Y-
 {\cal P}_Y(\ell_{XY}+4\log X)H_{XY}]
 +{\cal P}_{XY}(\ell_{XY})H_{XY}.
\end{aligned}
\]
无相应面的项置零。对 r 和方位积分后逐图相加，扣除上节软和共线补偿。这一表示对每个固定 \(0<z<1\) 给出至多四重的实积分，未将其化成全角的 GPL 闭式。

### 四体核验与复算

[全色粗格](../results/v20virt_0.5_6_4.json) 只检查六个区域、六色和三体补偿能够一起运行。低阶格逐项变化大，无稳定有效数字。其中 C++ 干涉用 80 位长双精度，输入不变量和投影用双精度。近退化点的伪奇点相消可能损失精度。可切换至四倍精度干涉，不会同时提高相空间几何的精度。

作为独立闭合检验，\(Fff\) 没有五体项和软补偿。四体核直接取六个排列的
\(D_q(4\log s_{34}/3-20/9)\)。[单色专用程序](../src/v20virt_fff.py) 使用同一组图、共线投影和补偿，直接计算四夸克树。在积分变量中改用幂映射
\(X=u^2,Y=v^{1.35},r=w^3\)，把图 2、3 的方位在 \(\rho_*\) 两支交点处分开。目标值由 [独立最高味幂](../results/nf2.csv) 减 [匹配三体](../results/v20hard.json) 得出，不参与被积函数。三个角度的逐图结果见 [数表](../results/v20virt_fff.json)。例如 \(z=1/2\)，三组格 \(n=10,16,24\) 的偏差为 \(+0.42720,-0.02113,-0.000855\)。这是该色的数值交叉核验，不能给出其它五色的数值误差上界。

~~~powershell
python src/v20virt_build.py --fast
python src/v20virt_grid.py .5 4 2
python src/v20virt_grid.py .5 5 3
python src/v20virt_grid.py .5 6 4
python src/v20virt_fff.py 0.25 0.5 0.75
python tests/v20virt_test.py
~~~

## 四维补偿的解析化

[补偿约化](../src/v20virt_ct.py) 给出了上节软、共线法向积分的闭式。[逐项表](../results/v20virt_ct.json) 中 G,D,v 分别代入 \(\bar W_G,\bar W_E,\sum_{j\ne i}c_{ij}\log s_{ij}\)。对两条夸克腿各取一次 q，对胶子腿取一次 g+p，最后乘 T。soft_constants 依次为 \(m_1,m_2,m_3,M_2\)。这两项是上节公式中的减项，调用 single 时已经扣除。

### 软常数

令 \(s=\cos\phi/\cosh v\)。对正整数 n，方位平均与双曲积分给
\[
 \langle s^{2n}\rangle=\frac1n,\qquad
 \langle v^2s^{2n}\rangle=\frac{\zeta_2-H_{n-1}^{(2)}}{2n},
\]
奇矩为零。第一式由两个 Beta 函数的积得到，第二式对
\(\int e^{i\lambda v}\cosh^{-2n}v\,dv
 =2^{2n-1}\mathrm B(n+i\lambda/2,n-i\lambda/2)\)
求二阶导。故对这里的函数 \(f(s)=\log^j[(1-s)/(1-s/2)]\)，可化为
\(\langle f(s)\rangle=\int_{-1}^1 f(s)\,ds/|s|\)。可先作 \(s\to rs\) 且 \(r<1\) 再令 \(r\uparrow1\)，端点至多有可积对数。作 \(t=(1-s)/(1-s/2)\)，定义
\[
 A_j(t,h)=\sum_{k=0}^j\frac{(-1)^k j!}{(j-k)!}\log^{j-k}t\operatorname{Li}_{k+1}(t/h).
\]
其导数为 \(\log^j t/(h-t)\)，\(t=h=1\) 时按极限取值。因此
\[
 m_j=A_j(1,1)-A_j(1,2)+\frac{\log^{j+1}(4/3)}{j+1}
 +(-1)^j[A_j(1,1)-A_j(3/4,1)]+A_j(4/3,2)-A_j(1,2).
\]
再由加权矩得
\[
 M_2=\frac14\left[\zeta_2\operatorname{Li}_2(1/4)-\frac74\zeta_4
 -\operatorname{Li}_{2,2}(1/4,1)\right],\qquad
 \operatorname{Li}_{2,2}(x,1)=\sum_{n>k\ge1}\frac{x^n}{n^2k^2}.
\]
四个数与二维积分比较的最大绝对差小于 \(8\times10^{-14}\)。

### 共线常数

用 \(L=\log x,M=\log y\)，先将 \(P_0\) 中的二对数变换到单位区间。夸克树核外的相关项为
\[
 F(5N-2F)Z+F(2F-N)LM+2F(F-N)\operatorname{Li}_2(x).
\]
胶子分裂的相关项为 \(NLM\) 和常数。因端点减项的有限部分为零，每个有理单项式可单独取有限部分。定义
\[
 J(n,i,j)=\mathrm{FP}\int_0^1 x^n L^iM^j\,dx .
\]
用 Beta 函数求导得到 \(n=-1,0\) 的起点和递推
\[
 (n+1)J(n,i,j)=nJ(n-1,i,j)
 +i[J(n-1,i-1,j)-J(n,i-1,j)]-jJ(n,i,j-1).
\]
在 \(n=-1,j=0\) 取零。分母 \(1/y\) 时交换 i 和 j。余下二对数的非负 n 矩用分部积分，令 \(k=n+1\)，有
\[
\begin{aligned}
 B_n&=(Z+J(n,0,1))/k,\\
 \int_0^1 x^n L\operatorname{Li}_2(x)dx&=(J(n,1,1)-B_n)/k,\\
 \int_0^1 x^n M\operatorname{Li}_2(x)dx&=
 [-Z H_k+J(n,0,2)-J(-1,0,2)-\sum_{i=1}^k J(i-1,0,1)/i]/k .
\end{aligned}
\]
唯一的带极点矩可用 \(\operatorname{Li}_2(x)+\operatorname{Li}_2(y)=Z-LM\) 分开，再用
\(\partial_x \operatorname{Li}_2(x)=-M/x\) 以及 \(\int_0^1 L\operatorname{Li}_2(x)\,dx/x=-\zeta_4\)，得到
\[
 \mathrm{FP}\int_0^1 (L+M)\operatorname{Li}_2(x)\,\frac{dx}{y}
 =-Z^2-J(-1,2,1)-J(-1,1,2)+\zeta_4+Z^2/2 .
\]
这就确定了表中的三行。三组硬运动学上与未约化一维数值积分比较，60 阶时六色最大 \(|差|/(1+|闭式|)\) 为 \(1.73\times10^{-9}\) 以内。用 python src/v20virt_ct.py 复算。


### 全角补偿表及端点矩

[生成及求值程序](../src/v20virt_gpl.py) 将硬三体上的多项式分成五组，分别是共线补偿、与 \(m_j,M_2\) 无关的软项、\(m_1\) 项、\(m_2\) 项、\(M_2-m_3/12\) 项。每组都线性依赖 \(h_F,h_A\)，故恢复 T 后直接调用 [已匹配三体的角算子](v20hard.md)。[有理系数表](../results/v20virt_gpl.json.gz) 有 20 个非空色块，1073 个有理函数。文件中的行号 \(-4,\ldots,0\) 仅用来索引这五组。求值器对 \(\operatorname{Li}_{2,2}(1/4,1)\) 的正项级数在第 n 项后加上 \(4^{-n}\) 的误差球，其余因子沿用三体 GPL 的幂级数与区间方法。三个角的结果及与直接积分的对照见 [检验表](../results/v20virt_gpl.json)。与 \(192\times60\) 阶两重积分的最大归一差为 \(5.15\times10^{-6}\) 以内。
从工程根目录执行

~~~powershell
python src/v20virt_gpl.py
python src/v20virt_moment.py
python src/v20virt_grid.py .5 4 2 --gpl
~~~

接口 enclose(z,digits=15) 按先软后共线给两行，每行六色，绝对半径小于 \(10^{-\text{digits}}\)。evaluate(z) 转为双精度。固定角的 single 加 exact_ct=True 或命令行参数 --gpl 可直接采用这两行。原有低阶试算表为独立检查保留了直接求积。

[两个有限部分矩及 C 权](../results/v20virt_moment.json) 采用 [端点对数积分](v20vv_moments.md) 的两个半区，在 \(u=1/2\) 处逐色比较直接 GPL。两侧各有 480 个状态。用 230 阶展开与 74 位工作精度，逐项验证伪高阶极点的误差球包含零。尤其 \(C_{Fff}=520(4\pi^2-33)/81\) 同样落在球内。这些值仍是从四体调节后有限项扣去的补偿，不含端点接触项。源码在 [v20virt_moment.py](../src/v20virt_moment.py)。


## 独立的 C 权积分

[五维试算](../src/v20virt_c.py) 不经固定角插值，直接在四体相空间乘
\(C_4=3\sum s_{ij}(1-s_{ij}/(E_iE_j))\)，其中 \(E_i=\sum_{j\ne i}s_{ij}\)。给所有无序对分配权重
\[
 w_{ij}=\frac{E_i/E_j+E_j/E_i}{s_{ij}},\qquad
 \omega_{ij}=w_{ij}/\sum w .
\]
硬核已经乘了六个测量对，等于全排列平均的六倍。对称性允许只保留 \(\omega_{23}\)。选择 0 为反冲腿，并额外乘 \(2s_{023}^2/(s_{023}^2+s_{123}^2)\)。这是反冲腿两种选择的单位分割。令未分裂三体的三边 \(s_{01}=h, s_{0P}=a,s_{1P}=b\) 满足 \(h+a+b=1\)，本小节的 b 是硬边。分数 \(x\in(0,1/2)\) 乘 2，\(t\in(0,1)\)，取
\[
 d=1-t+\tau xt,\qquad m=\tau t/d,\qquad y=xm,\qquad
 D=2\sqrt{m(1-x)bh}\cos\phi .
\]
四体六边按 01,02,03,12,13,23 的顺序为
\[
 ((1-y)h,\ (1-y)ax,\ (1-y)a(1-x),\
 x[b+m(1-x)h-D],\ (1-x)b+x^2mh+xD,\ ay).
\]
这是末态共线分裂与单腿反冲的逆映射。四体测度相对于
\(dh\,da\,d\log(2x)\,d\log t\,d\phi/\pi\)
的权为 \(2(1-y)a\tau x^2t/d^2\)，因为 \(dy/dt=\tau x/d^2\)。令 \(X=2x\)。软端 \(X=0\) 取 \(C_3=6hab/[(a+b)(a+h)(b+h)]\)，并按全事件中的领先能量取 \(\omega_{23}\)。共线端 \(t=0\) 取同一 \(C_3\) 和 \(\omega_{23}=1\)。交面可取任意次序。调节权在软、共线和交面的幂依次是 \(X^2,t,X^2 t\)，其中共线首项 \(R_C=\tau a x^2(1-x)t\)，交面为 \(\tau a x^2 t\)。直接沿用上节常数算法，将 4、2 改作 2、1，最后扣除 [C 权软和共线补偿](../results/v20virt_moment.json)。

直接用 \(\tau=1\) 时，六个扰码副本各 \(2^{10}\) 个 Sobol 点，每点两个正交方位。三色五味非单态的 [H4 试算](../results/v20virt_c_10.json) 为 \(-7375.74\)，副本标准差 \(5752.93\)。改取母腿能量 \(\tau=a+b\)，同时改为按 \(a+b,a/(a+b)\) 生成三体，再乘相应雅可比。[同规模重算](../results/v20virt_c_10_scaled.json) 得 \(-10171.30\)，副本标准差 \(3821.67\)。单独的 \(Fff\) 为 \(110.17\)，标准差 \(18.38\)，精确目标 \(100.97276\)。另按 \(\tau=b\) 生成的 [小样本](../results/v20virt_c_8_pair.json) 波动更大。

最大异常点来自第二种图的第五副本。该点单独给副本贡献 \(11849.619\)，对应 \(h,b\) 同时小。用四倍精度重算该副本贡献绝对值最大的五点，[与长双精度之差](../results/v20virt_c_peak.json) 均小于 \(8.4\times10^{-9}\)。此检查只改变圈函数精度。积分仍受稀有区域影响，副本标准差不代表有保证的误差界。这批结果不足以确定物理 C 权。

~~~powershell
python src/v20virt_c.py 8 6
python src/v20virt_c.py 8 6 --scaled
python src/v20virt_c.py 8 6 --pair
python src/v20virt_c.py 10 6
python src/v20virt_c.py 10 6 --scaled
python -c "from v20virt_c import sample; d=[]; sample(10,78207,scaled=True,recheck=d); print(d)"
python tests/v20virt_test.py --binary
~~~

