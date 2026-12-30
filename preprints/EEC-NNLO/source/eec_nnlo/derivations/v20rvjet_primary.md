# 一圈三重共线的前三个颜色

数值和符号约定沿用[六色表接口](v20rvjet_guide.md)。下文所用 \(b=-\epsilon\)，所以实虚切割的裸系数满足
\[
 [\epsilon^j] K_{3q;3}=16(-1)^j [b^j]A_{3,\mathrm{RV},b}.
\]
它还要与双实等切割和重整化项合并才能给出完整正向接触项。

[六色总表](../results/v20rvjet_audit.json)列出 \(A_{3,\mathrm{RV},b}\)、\(K_{3q;3}\) 的解析式及数值。该表采用[交叉分母修正和高阶极点核验](v20rvjet_audit.md)后的结果，替代旧版 v20rvjet_assembly.json。全部颜色的 \(K_{3q;3}\) 在 \(\epsilon^{-6},\epsilon^{-5}\) 均为零。下表后两列保留约 12 位有效数字。

|颜色|\(\epsilon^{-4}\)|\(\epsilon^{-3}\)|\(\epsilon^0\)|\(\epsilon^1\)|
|---|---:|---:|---:|---:|
|\(C_F^3\)|0|0|1249.31674402|5995.97758393|
|\(C_F^2C_A\)|0|\(25/2\)|5573.13960360|21948.8516555|
|\(C_F C_A^2\)|\(-15\)|\(-3092/15\)|−52556.3217026|−296376.222822|
|FFf|0|\(92/15\)|6511.24952462|39858.2265299|
|FAf|0|\(67/15\)|1901.11892959|11523.5764615|
|Fff|0|0|600.301001421|4185.85169849|

保持颜色标签的大小写。用 PowerShell 读表时须采用区分大小写的键，可用 `ConvertFrom-Json -AsHashtable` 或 Python 的 `json.loads`。

## 从标量族到颜色

[组装程序](../src/v20rvjet_assembly.py)用原始三元组 \((c,E,N)\) 检查互不重叠的分组。\(C_F^3,C_F^2 C_A,C_F C_A^2\) 共 552 族。其中 504 族分别由 [186 族](../results/v20jrplain.json)、[134 族](../results/v20jrrot.json)、[117 族](../results/v20jreik.json) 和 [67 个普通盒](../results/v20rvjet_box.json) 给出。其余 48 个五边形分成 15 个可直接求和的族及 33 个带最高切余项的族。

把 33 族已知的收缩项另存，以 \(F\) 表示 FAA 的最高切余项，以 \(H\) 表示 FFF 减两倍 FAA 的相应余项。逐测量、逐有理单项式有 \(R_{\rm FFF}+2R_{\rm FFA}+4R_{\rm FAA}=0\)，故三色还需加
\[
 (R_{\rm FFF}, R_{\rm FFA}, R_{\rm FAA})=(2F+H,\,-3F-H/2,\,F).
\]
这里一个最高切余项本身由若干新的收缩积分求出。[两个投影](../src/v20rvjet_linear.py)可在求 \(F\) 前独立组装。[总表程序](../src/v20rvjet_audit.py)还纳入 [FFf 的 17 族](../results/v20rvjet_exact_FFf.json)、[FAf 的 52 族](../results/v20rvjet_exact_FAf.json)与 [Fff 的 3 族](../results/v20end_barnes.json)，按原始 624 族核对投影和计数。字段 X_RV 是逐色的 \([\epsilon^1]K_{3q;3}\)，与双实切割合并时只需另加 \([\epsilon^1]K_{3q;4}\)。

## 普通盒和角平均

[普通盒算法](v20rvjet_FAf.md)的四个端点组合对前三色仍适用。外部负次幂增多，允许 \(w^{-1}\) 或 \((1-w)^{-1}\) 与零角指数同时出现。只要保留对应的 Y、Z 两种角矩，把孤立且不反馈、且被权重严格湮灭的方向剔除，就可沿用三重 Euler 积分。[碰撞约化](../src/v20rvjet_bcollision.py)允许中间出现 \(1/(1-2z)\)，用多项式精确除法验证所有这类因子最终都约掉。

五边形余项还会插入
\[
 H_\sigma(\mu)={}_2F_1(1,\sigma b;1+\sigma b;\mu),\qquad
 d(H_\sigma-1)=-\sigma b[(H_\sigma-1)d\log\mu+d\log(1-\mu)].
\]
\(\mu=r\) 时把 [二分量方程](../src/v20rvjet_bh.py)与原方程取张量积。分母为 \(1-f\) 时，选 q 参考使 \(\mu=t(1-z)/(1-tz)\)。分母为 \(1-x\) 时改用 f 参考使 \(\mu=w\)。分母为 \(-x\) 时改为 \(\mu=1-1/w\)。后两种可把角积分原先的标量斜率换成两个对易矩阵。碰撞区有额外 \(\log(1-w)\) 初值，可对标量泡图的 Gamma 公式求导。大负参数还给出 \(\Gamma(1+4b)\Gamma(1-4b)w^{4b}\) 分支，见[角矩的矩阵初值](../src/v20rvjet_bwmat.py)。

## \(i=0\) 三角的零斜率端点

对 \(i=0,2\) 的三角及测量 12、01，取 \(t=1-f,\ z=q/t,\ w=y/(1-x)\)。[条件角积分](../src/v20rvjet_pc.py)把 \(H_\sigma(1-z)\) 与测量因子并入留数，\(\sigma=1-3j,\ j=0,1\) 对应 12、01。两块斜率矩阵为
\[
 A=\begin{pmatrix}0&0\\-\sigma&0\end{pmatrix},\qquad
 C=\operatorname{diag}(-3j,-1).
\]
第二分量的 Z 角矩在碰撞根处对角留数为零，保留其简单极点矩。\(i=0,\ j=1\) 的情形还有 \(J(1-w)\sim\Gamma(1+b)\Gamma(1-b)(1-w)^b\)，故 \(u\to0\) 的碰撞区出现总斜率 \(1+(1+1)-3=0\)。乘 \(u^{\eta b}\)，先对整个积分取 \(\eta\) 有限部。若 \(V_k=b\int F\,du/(u-r_k)\)，则
\[
 V_0=R/\eta+V_0^{\rm fp}+O(\eta),\qquad
 \sum_k U_k V_k^{\rm fp}=-R.
\]
\(R\) 的非零分量按零基编号 \(10,14,16\) 成比例 \((-3,3,-1)/2\)，并带 \(t^{2b}(1-t)^{6b}\)。对移动根求导会产生
\(bR\,d\log t\) 和 \(bR[d\log(1-2t)-d\log t]\)，分别加在第 2 与第 3 个矩上。对 \(i\ne0,n<-1\) 的高阶极点，积分分部还需保留
\[
 -b[(n+1)I+bU_i]^{-1}(-r_i)^{n+1}R.
\]
[初值程序](../src/v20rvjet_pcontact.py)对碰撞区参数求导，[有理权程序](../src/v20rvjet_pfinite.py)检验 \(1/\eta\) 的系数与真实权重收缩为零。只做零模伪逆会丢掉上式有限部。

## \(i=1\) 三角的正半轴积分

[原始六参数表](../src/v20jric_p.py)在测量 01 时包含 271 项。取
\[
 S=1+X+Y,\quad H=1+h,\quad C=1+a+h(1-c),\quad U=HX+Y,\quad
 D=CU+H,\quad L=CY+H.
\]
记 \(D_j=(1+a+jh)U+H\)，积分中 \(D=D_1-chU\)。这是因为
\[
 \frac{H_\sigma(p/(1-f))}{1-f}
 =\sigma b\int_0^1\frac{c^{\sigma b-1}}{q+(1-c)p}\,dc .
\]
在分母中交换 \(c,1-c\) 必须同时交换权重。令 \(B=(1+a)S/a\)， \(u=d/(1+a+d)\)，并用 \(b,b\) 归一化 Beta 分布定义
\(g(B)=\langle(1-u)/(1+(B-1)u)\rangle\)，于是
\[
 \int_0^\infty\frac{d^{b-1}(1+a+d)^{1-2b}}{dS+a}\,\mathrm{d}d
 =\frac{(1+a)^{-b}}S B(b,b)[1+(B-1)g(B)].
\]
右侧 \(B(b,b)\) 表示 Beta 函数。两分量微分方程由
\(dg=b[(g-1)d\log B+(1-2g)d\log(B-1)]\) 给出。大 \(B\) 分支的前因子为 \(\Gamma(2b)\Gamma(1-b)/\Gamma(b)\)。

所有 \(D^{2b+m}L^y\) 都满足 \(0\le y\le -m\)。先用 \(L=(YD+H^2X)/U\) 展开，令 \(s=chU/D,\ z=hU/D_0\)，则对 \(k\le0\)
\[
 \int_0^1 c^{-2b-1}D^{2b+k}\,dc
 =(hU)^{2b}D_1^k\int_0^z s^{-2b-1}(1+s)^{-1-k}\,ds.
\]
\(k=0\) 给 \(-D_0^{2b} H_{-2}(-z)/(2b)\)。\(k<0\) 的被积式可以二项式展开。由此得到[四分量基](../src/v20rvjet_d2.py) \((1,H_{-2}-1,g,g(H_{-2}-1))\)。提取公因子
\(X^{4b}Y^{4b}S^{-8b}(1+a)^{-b}U^{-3b}D_0^{2b}\)，对其余四个正半轴积分。

[移动根](../src/v20rvjet_push.py)按 \(Y,X,h,a\) 的顺序处理。每个根 \(r_i\) 先保留与留数 \(M_i\) 的行空间相应的矩 \(W_i=b\int dx\,F/(x-r_i)\)。显式的 \(1/(X+1)\) 需要额外投影方向。在每一层都把实际有理权与丢弃方向收缩，确认结果恒为零。积分分部用
\[
 [(n+1)I+bM_i]^{-1}
\]
逐次降低负幂的极点阶，正幂时把 \(M_i\) 换成留数之和。[有理部分](../src/v20rvjet_taylor.py)对分母在各根处直接作 Taylor 展开，外部变量的公共分母用整除消去。三层矩的维数依次为 \(14,31,59\)。

\(h=0\) 的切向初值在真正的零特征空间内，故 \(\sum_i M_i W_i=-F(0)\)。处理高阶极点时要保留 \(F\) 在该处相应的 Taylor 系数。末层出现的 \(a^2+a+1\) 留数在初值的全生成空间上为零，因而所需字母缩为 \(0,\pm1\)。[初值与末层传播](../src/v20jpent_seed.py)验证正半轴内部的表面奇点及两端投影，[最后分部积分](../src/v20jpent_finala.py)保留两个端点的有限部。测量 12 的相应变换与初值见 [d 积分](../src/v20jric_d.py)和[专门的端点程序](../src/v20jric_seed.py)。

## 复算与交叉检验

运行根目录设为 eec_nnlo。最前面的命令复算测量 01 的两个独立积分顺序，中间几行对照原始有理权及条件角核，最后两行汇总。其余输入的来源见上面的族表。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
python src/v20rvjet_d2fast.py
python src/v20rvjet_order.py --full
python src/v20rvjet_d2check.py
python src/v20rvjet_ares.py
python src/v20rvjet_swap.py
python tests/v20rvjet_push_test.py
python tests/v20rvjet_bh_test.py
python tests/v20rvjet_pc_test.py
python src/v20jpent_project.py
python src/v20jpent_sumlast.py
python src/v20rvjet_audit.py
python tests/v20rvjet_assembly_test.py
~~~

[反序计算](../src/v20rvjet_order.py)直接保留 \(c\) 到倒数第二轴。先按 \(X,Y,h\) 积分，再处理 \(1-c\) 的非整数幂，最后才做 \(a\) 轴。该路的矩维数为 \(2,9,16,34,59\)。[交换矩阵](../src/v20rvjet_swap.py)另用分式恒等式
\[
 \frac{1}{(X-\lambda)(Y+\alpha X+\gamma)}=
 \frac{1}{Y+\alpha\lambda+\gamma}
 \left[\frac{1}{X-\lambda}-\frac{\alpha}{Y+\alpha X+\gamma}\right]
\]
把前一路中的 31 个双积分换序。有限根碰撞给出的表面极点用 \(\sum M_iW_i=0\) 消去。

实算中，换序矩阵满秩并且逐字母交织两个微分方程，切向初值到权七全等。[末轴检查](../src/v20rvjet_ares.py)把全部高阶极点和多项式与两端的零模 Taylor 系数收缩，在两端得到的对数留数从 \(b^{-6}\) 到 \(b^1\) 均为零。测量 01 的第 1 号收缩起始项为 \(-1/(15b^4)+5101/(21600b^3)\)。其 \(b^1\) 中的 \(-344G_{01111M}\) 与测量 12 的 \(+404G_{01111M}\) 及同一最高切余项中普通盒的 \(-60G_{01111M}\) 逐项相消。

测量 02 的 [\(i=1\)](../src/v20jric_det1.py) 和 [\(i=2\)](../src/v20jpent_xr.py) 采用横向高斯积分。旧条件角方法在 \(i=1\) 的 \(H_4(r/v)\) 和 \(i=2\) 的 \(H_4(r)\) 上与两种横向积分次序冲突。组装时只用新的两路结果，检查原始分组和两种颜色投影。总表中 \(\log 2,\operatorname{Li}_n(1/2)\) 及未化简的 G 常数全部相消。

[测试](../tests/v20rvjet_push_test.py)分别在各自收敛的 \(b\) 值上直接积 d、c 以及 \(H_\sigma\) 原始 Euler 核。代数检查先把外参数取成正有理数，逐根展开，再与先保留完整参数、最后代入的矩向量比较。两条路径采用不同的高阶分式展开，均保留至 \(b^7\)。二者共享标量族输入，不能独立验证振幅的颜色分解。若总表中保留 G 字母常数，则以 \(dt/(t-a_i)\) 为核，从 0 到 1，最左字母在最外层，M 代表 \(-1\)。有端点奇点时取洗牌正则值。

