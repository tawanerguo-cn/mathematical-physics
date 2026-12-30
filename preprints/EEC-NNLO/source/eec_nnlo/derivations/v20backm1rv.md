# 裸四体实虚的背对背常规支

设 \(b=-\epsilon,\ h=1+b,\ y=1-z\)。这里的系数乘在 Born 归一的 \(a_s^3\,dz\,y^b\) 上，保留 \(y^0\) 的整数幂。符号 \(X,Y,t\) 均在单位区间，\(\chi\) 只调节外相空间。物理值取 \(\chi=1\)。

## 固定平衡面的测度

用[径向表示](v20backfan.md)的两条旁观腿，令 \(K=p_2+p_3\)。测量核在 \(\xi=y/z\) 的原点附近含 \(\delta(\xi-K^2/\Sigma)\)。取原点处的光滑项，先积 K，得 \(\Sigma^h\xi^{h-1}/\Gamma(h)\)。其余被积式置 \(p_2=-p_3=P\)。记
\[
 U=P^2(1/v_2+1/v_3),\quad V=v_2+v_3,\quad
 X=V/(1+V),\quad Y=U/(1+U),\quad t=v_2/V .
\]
在平衡面上 \(\Sigma=(1+U)(1+V)\)。第二个径向积分的测度为
\((UVt(1-t))^h d\log U/\Gamma(h)\)，
\(d\log v_2\,d\log v_3=d\log V\,dt/[t(1-t)]\)。连同原迹的同次幂和测量能量，\(\Sigma^{-4h-1}\Sigma^h(1+U)(1+V)(UV)^b=\Sigma^{-2h}(XY)^b\)。因此
\[
 H(\chi,b)=\frac{e^{-3\gamma_E b}\cos(\pi b)}{2h\,\Gamma(h)^2}
 \int_0^1 dX\,dY\,dt\ (1-X)^2(1-Y)^2
 [XY t(1-t)(1-X)^2(1-Y)^2]^{\chi b}\ M(S,b).
 \tag{1}
\]
这里 \(M\) 是原始四体一圈干涉。置 \(a=1-X,\ u=1-Y,\ \bar t=1-t\)，按 \(01,02,03,12,13,23\) 排列的六条边为
\[
 S=(au,aY\bar t,aYt,uXt,uX\bar t,XY).
\]
三腿质量 \(s_{012}=a\bar t+ut,\ s_{013}=at+u\bar t,\ s_{023}=Y,\ s_{123}=X\)。这些式子是[质量表](../src/v20backm1rv_core.py)的 INDEX。

记 [loop_terms](../src/v20kernel.py) 的一项为 \((c,j,r,\nu,n,w)\)，路线为 \(M_i\)，外分母掩码为 e。令 \(N=\# M_i,\ L=N-2-(n-|\nu|)/2\)。它对式 (1) 中 \(M\) 的贡献为
\[
 w b^j \frac{\prod S_i^{r_i}}{\prod_{m\in e}s_m}
 \Gamma(L-b)\int_{\Delta_{N-1}}\alpha^\nu
 \left(\sum_{i<k}\alpha_i\alpha_k s_{M_i\mathbin{\mathrm{xor}}M_k}\right)^{b-L}
 d\alpha .
 \tag{2}
\]
单纯形测度含一个单位和 delta。若直接用非齐次坐标，须把参数和补到齐次次数 \(-N\)。在一般 b 下按各端面轴取 Laurent 系数，最后才在 b 零点附近展开。

## 硬圈的 X、Y 留数

给 \(X(1-X)^2\)、\(Y(1-Y)^2\)、\(t\bar t\) 独立指数 \(s_X,s_Y,s_t\)。在 \(s_X=0\) 取留数时选 (2) 的 \(X^{-1}\) 系数，光滑因子 \((1-X)^{2s_X}\) 置 1。Y 面交换探测腿并反射 t。负幂分母及圈质量都先在 X 展开，\(\Gamma(L-b)F^{b-L}\) 对 \(F=F_0+XF_1\) 的第 k 项是
\((-F_1)^k\Gamma(L+k-b)F_0^{b-L-k}/k!\)。[硬圈程序](../src/v20backm1rv_face.py)把两面化成同一张有理表。

在 \(X=0\) 只有含腿 0 的弦非零。按掩码含不含腿 0 分成两组 A、B。设 \(\rho\) 为 A 的参数之和，组内归一参数分别为 \(a_i,b_j\)。则
\[
 F_0=\rho(1-\rho)\left(\sum_{i\in A}\lambda_i a_i+
                          \sum_{j\in B}\mu_j b_j\right).
\]
\(\lambda_i+\mu_j\) 是弦所含平行分数 \(u,Yt,Y\bar t\) 之和。先积 \(\rho\)，得
\(\mathrm B(N_A-L+b,N_B-L+b)\)，其中 \(N_A=\sum_{i\in A}(1+\nu_i)\)，B 同理。组内线性式积分等于两次重节点差商。令 \(m=N_A+N_B-2\)，每个节点按 \(1+\nu_i\) 重复，差商作用于
\[
   (-1)^m\Gamma(L-b-m)\,(x+y)^{m-L+b}\prod_i\nu_i! .
\]
这包含了 (2) 的 Gamma 因子。对重节点作导数等价于取
\(\prod_i(z-\lambda_i)^{-1-\nu_i}\) 在每个节点的留数。零弦项从实部足够大的 b 解析延拓。独立[多项式检验](../tests/v20backm1rv_diff.py)取 \(b=L+2\)，把二次型平方直接逐项作 Dirichlet 积分，69 种路线共 207 项严格一致。

剩下的分母只含
\(u,Y,t,\bar t,C=1-Y\bar t,D=1-Yt\)，非整数圈幂至多是 \(u,Yt,Y\bar t,C,D,Y,1\) 中一个的 b 次方。反射 t 后设 \(f=t^{\alpha b}\bar t^{\beta b}D^{r b}\)，取三个主积分
\[
 J=\alpha b\int f\,dt/t,\quad K=bY\int f\,dt/D,\quad T=bY\int f\,dt/C .
\]
[角方程](../src/v20backm1rv_euler.py)由 t 分部积分得到。把 \(u^{d b}Y^{e b}\) 乘入列向量后，有
\(dV=b\sum_{a=0,1,-1}M_a\,d\log(u-a)V\)，其中
\[
 M_0=dI+\begin{pmatrix}0&0&0\\-1&\beta+r&0\\-1&0&\alpha\end{pmatrix},
 \quad M_1=eI+\begin{pmatrix}0&-\alpha r&0\\0&-\alpha-\beta&0\\0&0&-\alpha-\beta\end{pmatrix},
 \quad (M_{-1})_{32}=(M_{-1})_{33}=r .
\]
第三矩阵其它元素为零。\(Y=0\) 的正规边界是
\(\Gamma(1+\alpha b)\Gamma(1+\beta b)/\Gamma(1+(\alpha+\beta)b)\) 乘 \((1,0,0)^T\)。
\(u=0\) 有三支，斜率分别为 \(d,d+\beta+r,d+\alpha\)，C 和 D 极点各产生一支。各支的零次向量由相应的 Beta 积分给定。外层有理幂乘正规 GPL 用切向有限部，另加两端 Frobenius 系数除以对应的斜率乘 b。这样保留了外层的维数极点。

余轴取同一 \(\chi b\)。两维的可能极点分母整除
\(\chi^2(\chi+1)^2(2\chi+1)(3\chi+1)\)。这是 Y 与 t 两端分别可能带一个圈幂、在 \(u,t\) 同缩时两者的测度斜率相加得到的。提取 \([b^p]\) 后，无穷远增长至多 \(\chi^{p+2}\)，因为剩余固定维数圈至多二重极。用 12 个整数 \(\chi\) 的精确有理值作[插值和多余点核对](../src/v20backm1rv_join.py)，保留单面结果除以 \(\chi b\) 后的主部。对两轴相交，剩一维 Beta 积分，单独取留数并作同样的检验。[已扣交叠的 X、Y 表](../results/v20backm1rv_hardXY.json)是
\(X+Y-XY-Xt-Yt+XYt\)，要再加 t 两个方向的单面。两个 \(XYt\) 的求值次序和三个单面推得的最高极在表中逐项相等。

## 大 \(\chi\) 条件与物理值

把外部指数写作 \(\sigma=\chi b\)。固定 \(\sigma\) 展开圈核的双极和单极，记其积分为 \(C_{-2}(\sigma),C_{-1}(\sigma)\)。测度仍含 \(1/(2h)\)，故其一阶导数也进入单极。[树源程序](../src/v20backm1rv_catani.py)读 [v11col](v11col.md) 全部七个色基，按 24 个置换求和除以四。令 \(G,Q\) 分别为双胶子和四夸克树，\(D=(2C_F+2C_A)G+4C_F Q\)。\(D'\) 只对 CDR 迹内的 b 求导。令 \(W_\lambda\) 为各边插入 \(s_{ij}^{\lambda\sigma}\) 的关联树和。下列式子省去含 \(1/2\) 的外测度，所有树在 b 零点取值，
\[
 C_{-2}=-D,\quad C_{-1}=D-D'+3C_FG+
 (6C_F-11C_A/3+4T_Fn_f/3)Q-
 \frac1{\sigma}\left.\frac{\partial W_\lambda}{\partial\lambda}\right|_0 .
\]
核对 \(W_0=D\)。令 \(H_p=[b^p]H\)，则
\[
 [\chi^{p+2}]_\infty H_p=[\sigma^{p+2}] C_{-2},\qquad
 [\chi^{p+1}]_\infty H_p=[\sigma^{p+1}] C_{-1}.
\]
高于前者的幂都为零。两个约束只涉及已知树和边对数。它们和原始圈端点分别计算，从而可以检验端点积分的归一和符号。

若 \(\chi=0,-1,-2\) 之外的候选主部全部消去，则在 \(p\le-2\) 可写成
\[
 H_p=\delta_{p,-2}[\sigma^0]C_{-2}
  +\sum_{j=1}^3\left(\frac{A_j}{\chi^j}+\frac{E_j}{(\chi+1)^j}\right)
   +\frac{S}{\chi+2}.
\]
用大 \(\chi\) 的 \(\chi^{-1}\) 项求 \(E_1\)，其余 \(E_2,E_3,S\) 由双、三面及软圈独立计算。对 \(p\le-3\) 可再用 \(\chi^{-2}\) 项独立得到 \(E_2\)，与双面结果在全部 21 项上相符。对 \(p=-5,-4\) 再做更高负幂的检查，且 \(H_p(1)\) 全色与[开角消极重建](v20backfan.md)相同。若另有 \(\chi=-1/3\) 的单极 \(R/(\chi+1/3)\)，它在第二个检验中使差值增加 \(2R/3\)，在物理值使 \(V\) 增加 \(R/4\)。因此在 \(p\le-3\) 这一项必须为零，在 \(p=-2\) 需要单独检查。

[装配程序](../src/v20backm1rv_sum.py)给出的[全色负幂](../results/v20backm1rv_sum.json)按上述条件解释。独立的 \(Fff\) 只含两点泡图。[直接积分](../src/v20backm1rv_check.py)使用 \(1-X=sv,\ 1-Y=v\) 及交换半域。先对 v 和 t 作 Euler 二维系统，再对 s 逐阶积 GPL，得
\[
 [b^{-3},b^{-2}]H_{Fff}(1)=
 \left(\frac{14}9,-\frac{401}{27}+\frac{8\pi^2}9\right).
\]
两项都与上述组合相等。[泡图表](../results/v20backm1rv_Fff.json)还含单极及有限项。

## 复算

工作目录为 eec_nnlo，环境中 PYTHONPATH 包含 build/lib 与 src，OpenBLAS 和 OpenMP 各用一线程。先备齐其它端面的 v20backr1s、v20backr1t、v20backneg 与 v20backneg_beta3 结果。按次序运行以下命令。

~~~powershell
python src/v20backm1rv_check.py
python tests/v20backm1rv_diff.py
python src/v20backm1rv_face.py 0 40
python src/v20backm1rv_face.py 40 1016 80
python src/v20backm1rv_fast.py
python src/v20backm1rv_principal.py
python src/v20backm1rv_large.py
python src/v20backm1rv_large.py --one
python src/v20backm1rv_sum.py
~~~

## 收尾时的证据边界与续算位置

[混合端面审查](v20backr1s_chi.md)与本页式 (1) 使用同一调节。令 \(1-X=\tau,\ t=\tau r/(1-Y)\) 后，\(\chi=-1/3\) 的剩余权是 \((1-Y)[Y(1-Y)r]^{-b/3}/(3b)\)。该审查出现一个与上述交叉约束冲突的中间值，未并入物理表。若 \(\chi=0\) 的测量软混合端面还有额外单极 \(R_0\)，上文第二个检验的约束会变为 \(R_0+2R/3=0\)，因此交叉检验本身不能排除两者同时存在。优先检查 \(\chi=0\) 的 49 条混合候选与 \(-1/3\) 诊断中 23 个标量项。\(b^{-5},b^{-4}\) 另有开角重建，Fff 有直接计算。其余色的 \(b^{-3},b^{-2}\) 保留为待核候选。

对 \(q=\chi+1\) 的 X 单面，令 X 缩放时位于链一端的 A 组参数为 \(X\alpha_i\)，B 组参数 \(\beta_j\) 的和固定为 1。令 \(F/X=U+\sum\alpha_i P_i+O(X)\)，须补入
\((1+X\sum\alpha_i)^{-N-|\nu|+2L-2b}\)。按整数阶作 Taylor 后积 A 组，\(U\) 的幂变为 \(b-J,\ J=L-N_A\)。各线性形式 \(P_i=\sum_{j\in B} s_{M_i\mathbin{\mathrm{xor}}M_j}(0)\beta_j\) 两两相差常数，部分分式后只留一个。于是内积为
\[
 I(J,\nu,l)=\Gamma(J-b)\int_{\Delta_{|B|-1}}\beta^\nu U^{b-J}P^{-l}.
\]
外部还要乘式 (1) 的常数、\([Y(1-Y)^2t\bar t]^{(q-1)b}/(bq)\)。[原始表](../src/v20backm1rv_colsource.py)按 40 族分块，遍历 1016 族。[降阶](../src/v20backm1rv_colreduce.py)生成 build/v20backm1rv/alpha2、alpha3、alpha4 三份 jsonl.gz。四顶点盒的 \(U=A\beta_0\beta_2+B\beta_1\beta_3+\beta_0\beta_3\)，切向量满足 \(v\cdot\partial U=P-c,\ v\cdot\partial P=\sum v_i=0\)。[盒程序](../src/v20backm1rv_colbox.py)降成 10 个普通单质量盒权及 25,488 行三角边界项。已积的[盒](../results/v20backr1t_box.json)不含这些边界，[直接泡](../results/v20backxbub_2.json)也不含三角再降出的泡。

当前未完成项为 alpha3.jsonl.gz 与 pinch4_1016.jsonl.gz 之和。[三角草稿](../src/v20backm1rv_tri.py)只检验了七种几何的构造，尚未在全表运行。读取前一份用 rawread，后一份的每行是 \([G,\mathrm{rows}]\)，其中键比前一份多一个按升幂存放的 b 分母。宜逐项流读，按 G 分批组装。三角令 \(U=xz\)，取 \(P\) 的零直线上的驻点 W。沿 \(v\cdot\partial P=0,\ \sum v_i=0\) 作分部积分，\((1,P,v\cdot\partial U)\) 张成所有仿射函数时先去张量，再用 \(\beta-W\) 降至 \(I(1,0,1)\)。还须验证标量递推、降出的泡和退化情形，不能视现有草稿为已积结果。

[断点合并](../src/v20backm1rv_checkpoint.py)已读入硬圈、软圈、负斜率双面和三面、双面一阶导数、负斜率 t 单面、盒与直接泡。设三角及其所有边界总和为 T，已含上面的 \(1/(bq)\) 和归一。[断点表](../results/v20backm1rv_checkpoint.json)的 partial 加 \([b^{-1}q^{-1}]T/2\) 即为条件性的物理 \(b^{-1}\) 系数。required 列出同一 T 应满足的低阶检验，未用这些值代替 T。Fff 无此缺项，单极已与独立泡图严格吻合。\(b^0\) 还需要固定外相空间的圈有限部在 \(\sigma^0\) 的系数。

~~~powershell
python src/v20backm1rv_colsource.py
python src/v20backm1rv_colreduce.py 2 4 3
python src/v20backm1rv_colbox.py
python src/v20backm1rv_checkpoint.py
~~~
