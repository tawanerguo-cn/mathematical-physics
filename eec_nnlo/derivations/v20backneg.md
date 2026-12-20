# 平衡四体面在 χ = −1 的双留数、三留数和单面修正

[七色总表](../results/v20backneg_full.json)给出裸 RV 的 \(m=1,n=0\) 辅助积分在 \(q=\chi+1\) 的 \(E_j=[q^{-j}]H\)，覆盖 \(j=2,3\) 及 \(b^{-5},\ldots,b^0\)。表中 rows 每行为颜色序号、\(j\)、\(b\) 幂、系数，derivative 每行为颜色序号、\(b\) 幂、下文的 \(D\)。未列项为零。已剥去外面的 \(y^b\)，未乘后续快度组合系数。

\[
 H(\chi,b)=\frac{e^{-3\gamma_E b}\cos\pi b}{2(1+b)\Gamma(1+b)^2}
 \int_0^1dX\,dY\,dt\,(1-X)^2(1-Y)^2
 [XYt(1-t)(1-X)^2(1-Y)^2]^{\chi b}\mathcal M_{\rm RV}.
\]
[不变量表](../src/v20backm1rv_core.py)取
\(s_{01}=(1-X)(1-Y),s_{23}=XY,\ (s_{02},s_{03})=(1-X)Y(1-t,t),\
(s_{12},s_{13})=(1-Y)X(t,1-t)\)。

## 调节参数和装配

先平均交换两探测腿、交换两未测量腿生成的四个像。再分别给
\(X(1-X)^2,Y(1-Y)^2,t(1-t)\) 赋指数 \((-1+q_i)b\)。
对角值保持原积分不变。以下近原点的多元展开中 \(B_i,C_i\) 在其参数原点正则，
\[
 H=\frac A{q_Xq_Yq_t}+\sum_{\{i,j,k\}}\frac{B_i(q_i)}{q_jq_k}
  +\sum_i\frac{C_i(q_j,q_k)}{q_i}+O(1).
\]
每种自由轴只取一次，故 \(E_3=A,\ E_2=\sum_iB_i(0),\
D=\sum_i B_i'(0)\)。单面取一条轴的留数，另两轴同取 q 的有限部。三种单面的有限部之和为 \(E_1+D\)，应扣去 D 一次。

[合并程序](../src/v20backneg_combine.py)检验 \(XY\) 双面在自由轴的简单留数等于 \(E_3\)，而 \(Xt,Yt\) 共四像给 \(2E_3\)。两条恒等式均通过至 \(b^0\)。[旧表](../results/v20backneg.json)中的 44 项和[独立高极](../results/v20backm1rv_high.json)的 27 项分别逐项相等。独立高极仅用于核对。

## 圈参数与双面约化

[筛选](../src/v20backneg_plan.py)从全部 1016 个 RV 外族的 loop_terms 读取边幂和圈插入。设圈参数数目为 N，Laplacian 次数为 d，\(L=N-2-d\)。每项含
\(\Gamma(L-b)\prod\beta_i^{\nu_i}F^{-L+b}\)，其中
\(F=\sum_{i<j}\beta_i\beta_j s_{M_i\triangle M_j}\)。
在每个取留数的下端变量 \(x\) 上解
\(U_i\ge0,\ U_i+U_j+\operatorname{ord}_x s_{M_i\triangle M_j}\ge1\)，
只取非零弦，取等号的约束须张成相应投影参数空间。用
\(\beta_i=\gamma_i\prod x^{U_i}\)，令所有留数轴上都未缩放的集合 S 满足
\(\sum_{i\in S}\gamma_i=1\)。抽出各轴的 F 首幂后，[多元 Taylor](../src/v20backneg_build.py)按 dlog 的整数阶取零次。F 的第 k 次插入带
\((-1)^k\Gamma(L+k-b)/k!\)，并同步展开投影因子
\((\sum_i\beta_i)^{2L-N-\sum\nu_i-2b}\)。
每个饱和变量给 \(1/(bq_i)\)，光滑部分直接置该 \(q_i=0\)。原始 b 的五次及以上真实行共 87621 条，进入本次筛选的额外像共 5351 条。有限项使用保留到 \(b^6\) 的深表。

[直接积出部分](../src/v20backneg_gamma.py)先按自由轴 \(w,1-w\) 的单项式缩放圈参数，选一条 S 腿为 1，置 \(w=r/(1+r)\)，作 Dirichlet 积分。[剩余盒和可合并五线](../src/v20backneg_box.py)以两类 Euler 积分处理，
\[
 I(i,j,k)=\int_0^1x^i(1-x)^j(1-zx)^k[x^a(1-x)^c(1-zx)^d]^b dx,
 \quad(a,c,d)=(0,1,0),(1,0,1).
\]
令 \(K=bzI(0,0,-1)\)，第一类 \(J=1\)，第二类 \(J=bI(-1,0,0)\)。
[递推](../src/v20backneg_euler.py)在 \(d\log z,d\log(1-z)\) 下给出
\[
 d\binom JK=b\left[\begin{pmatrix}0&-d\\0&-1\end{pmatrix}d\log z+
 \begin{pmatrix}0&0\\-1&1\end{pmatrix}d\log(1-z)\right]\binom JK .
\]
零端初值 \((1,0)\)，一端分支沿 \((1,1),(0,-1)(1-z)^b\)。第一类两个系数为 \(1,\Gamma(1+b)\Gamma(1-b)\)，第二类为 \(\Gamma(1+b)^2/\Gamma(1+2b),1\)。自由轴的附加指数只给矩阵加标量。对正则迭代积分求 q 导数可逐次删去一个字母。对端点项 \(t^{-m-1+(\lambda+sq)b}\) 需补对应的 Taylor 系数除以 \(b(\lambda+sq)\)，若 \(\lambda=0\)，求 q 的一次项时须将对端光滑权展开至 q 的二次。另八组五线的推导和深表复算见[五线说明](v20backneg5.md)。

[短核验](../results/v20backneg_check.json)含 672 个 Gauss 闭式对照，最大绝对差除以 \(1+|\mathrm{参考值}|\) 为 \(6.93\times10^{-61}\) 以下。100 个 \(J_1-K_1=(1-z)^b\) 移位关系、4 个共振端点、25 个独立 Gamma 商均严格一致，覆盖 q 的负一次、常数、一次。

## 测量软极面审计

[法扇](../results/v20backneg_fan.json)出现除普通下端外的候选方向。依照[逐原族的射线](../results/v20backr1s_chi.json)与[真实分子整数下界](../results/v20backr1s_chifloor.json)，在 \(\chi=-1\) 且 \(X=1\) 或 \(Y=1\) 的 349 个非正整数候选中，有 140 个由该族实际没有的分母引入，只是细分。余下按颜色有 472 项。[逐分子核验](../results/v20backneg_soft.json)把各 Laplacian 次数通分，并在同一投影坐标中按整数阶相加。382 项分子恒零。其余 90 项仅有整数零阶，全部位于
\[
 \lambda=1-X\to0,\quad t=\lambda r/(1-Y),\quad F\sim\lambda^3
\]
及其像。令 \(D_y=1-Y,\ w=rY/D_y\)。[齐次分子](../src/v20backneg_upper.py)与[支撑核对及精确合并](../src/v20backneg_upper_reduce.py)将 13 种圈链统一如下。v 为各圈参数的 λ 幂，取 v 为 0 的参数和等于 1。设 v 为 2 的参数依次为 A、可选的 B，\(Y_*=Y\) 或 \(D_y\)。

* v 为 0 的参数只有一个时，v 为 1 的参数记为 d、可选的 e。首项 \(F_0=A(r+d+e)+Y_*B(d+e)+wd\)。
* v 为 0 的参数为 \(1-x,x\) 时，v 为 1 的参数只有 d。此时 \(F_0=A(r+x+d)+Y_*B(x+d)+w(1-x)d\)。

令 \(l=N-2\)，A、B 的 dlog 幂为 \(a,m\)，B 缺失时 \(m=0\)。把 \(F_0\) 写成 \(AP+BQ+R\)。对 A、B 积分给
\[
 \frac{\Gamma(a)\Gamma(m)\Gamma(l-a-m-b)}{\Gamma(l-b)}
 P^{-a}Q^{-m}R^{a+m-l+b},
\]
B 缺失就省去其 Gamma 因子。第一类再积 \(d/(d+e),d+e\)。合并四像、颜色分别求和后，第一类 716 个单项完全相消。第二类 4379 个单项仅余 FFA 和 FAA，精确通分分子分别 44、18 项。两者的 \(1+r\) 和 \(r+x+d\) 分母全部约掉，分子没有 r。合入自由权，余下的 r 积分为
\(\int_0^\infty r^{-2+bq_t}dr\)，在 1 处分开解析延拓后两半相消。[有理分子和幂次表](../results/v20backneg_upper_reduce.json)保留了逐项证据。单取一个探测腿方向会留有 \(1+r\) 或 \(r+x+d\) 分母，故以上消去只对四像和使用。

[全法扇报告](v20backr1s_chi.md)给出的 155 条混合与 54 条单测量软候选，恰好是此处去掉细分后的 209 条。两份计算在这一步一致。[另一份混合软诊断](../results/v20backr1s_diagnostic.json)标记的 FFA、FAA 四极候选 \(15/8,-75/32\) 对应同一外部缩放下的 \(F\sim\lambda\)，其位置为 \(\chi=-1/3\)，与大 χ 约束冲突。这里 \(F\sim\lambda^3\)，位置为 \(\chi=-1\)。两者按 \(F\) 的幂严格分开。本文的消去不判定前者，诊断候选没有用于本表。

## 复算入口

在项目环境令 PYTHONPATH 包含 build/lib 和 src，BLAS 设单线程。从已有深表与五线表复算主结果和短检验用

~~~powershell
python src/v20backneg_plus.py
python src/v20backneg_combine.py
python tests/v20backneg_test.py
python src/v20backneg_upper_reduce.py
~~~

从原始行重建数据时先依次运行 v20backneg_plan.py 的无参和 high 两次、v20backneg_build.py 的无参和 deep 两次。低阶对照表由 v20backneg_eval.py、v20backneg_box.py 和 v20backneg_join.py 生成，涉及五线时使用上文五线说明的相应步骤。测量软审计使用已有 v20backr1s_chi 和 v20backr1s_chifloor，依次运行 v20backneg_soft.py、v20backneg_upper.py make、v20backneg_upper_reduce.py。

