# FFA 的两个完整圆盘端面

本页处理[混合五体实图](v20mixreal.md)的 PP 和 \(P\gamma\) 测量，即探测夸克对或探测一条夸克和无色插入。选取固定逆序对 \(i,j\)，记 \(P_g=i+j\)。在上述图 0 至 4 中，圆盘半径平方是 \(d\)，软胶坐标为 \(l\)。把四次 Mellin 减除展开成 16 个活动轴子集后，所有不含 \(d\) 的项可以一起求到常数。它们还给这两种测量的全部 \(\nu^{-4},\nu^{-3}\) 系数。余下含 \(d\) 的项仍参与次数较低的两个极点和有限部。

## 组合四体矩的通式

取四体 Abelian 树的调节量 \((\rho_\gamma\rho_{P_g}^{\,2})^\nu\)，仍用 \(1/2!\) 的胶子标记权。令 \(G^\ast_{PP}\) 为其夸克对测量。令 \(G^\ast_{P\gamma}\) 为只测 \(\gamma\) 与夸克时的两种选择之和再乘 2。后者按[非对称四体接口](../src/v20mixasym.py)的 parts 取第二行第二列，第一列是 PP，两种权的 PP 相同，取简单平均。

记 \(g_r=e^{\gamma_E r\nu}\Gamma(1+r\nu)\)，定义
\[
 \begin{aligned}
 C(\nu)&=2\nu 16^\nu\int_0^1x^{2\nu}(1-x)^{2\nu-1}
      (1-x+x^2)^2\,dx,\\
 Y(\nu)&=\frac{g_{1/2}g_1g_{-3/2}}{g_{-1/2}g_{-1}g_{3/2}},
 \qquad D_\chi(\nu)=C(\nu)+Y(\nu)-16^\nu .
 \end{aligned}
\]
第一行是三个 Beta 函数的线性组合。按[双胶标记](v20mixgg.md)的记号，\(C\) 是同一个函数。

圆盘不活动项的全体为
\[
 \boxed{\mathcal{R}^{\rm face}_{PP}=\frac{2D_\chi}{\nu^2}G^\ast_{PP},\qquad
 \mathcal{R}^{\rm face}_{P\gamma}=\frac{D_\chi}{\nu^2}G^\ast_{P\gamma}.}
\]
先在 \(d=0\) 合并两条共线腿，记 \(x=u_i/(u_i+u_j)\)。相位平均后，五体和四体迹的关系为
\(K_{ij}\mathcal M_5\to2(1-x+x^2)^2\mathcal M_{4,F}/[x(1-x)]\)，见[三维角积分](v20mixsphere.md)对边界的独立检验。由于原五体测量不区分 \(i,j\)，把 \(l=u_j/u_i\le1\) 的积分补成 \(0<x<1\)。调节量在 \(d\) 上的首项为
\[
 \Phi/d\longrightarrow16\,x^2(1-x)^2\,\rho_\gamma\rho_{P_g}^{\,2}.
\]
包含两种交换和分裂核的积分给 \(2C/\nu\)。又有 \(d\) 方向的 \(1/\nu\)，便得到方框里与 \(C\) 成比例的部分。

还须计入 \(l=0\) 时整张软面的角平均。按[圆盘坐标](v20mixreal.md)中已做的方位重新分组，只有 \(l,d\) 都不活动的项需要改动。\(l\to0\) 时胶子分裂分数的简极系数乘 \(16^\nu\)，该处的角因子要从 1 换成 \(16^{-\nu}Y\)。于是 \(C\) 加上 \(Y-16^\nu\)。这也说明为什么把 \(C\) 直接用于已重排的数值数组会从单次对数开始就出错。

## 不经过四体数值网格的最高两极

以 \(T_X=\mathcal L_X[1]\)、\(R_X=\mathcal L_X[\ln\rho_g]\)、\(H_X=\mathcal L_X[\ln s_{ab}]\) 记[三体投影](../src/v20pure.py)中测量 \(X=PP,PG\) 的部分，PG 包括两种夸克标记。对任意一般开角，
\[
 \begin{aligned}
 \nu^2 G^\ast_{PP}
 &=\tfrac54 T_{PP}
 +\nu\left(\tfrac94 R_{PP}+\tfrac32 H_{PP}-\tfrac{17}4 T_{PP}\right)+O(\nu^2),\\
 \nu^2 G^\ast_{P\gamma}
 &=\tfrac12 T_{PG}
 +\nu\left(\tfrac12 R_{PG}+H_{PG}-\tfrac{13}6T_{PG}+\tfrac83T_{PP}\right)+O(\nu^2).
 \end{aligned}
\]

具体地，令未分辨胶子与硬胶子的权率分别为 \(\beta,\alpha\)。两端共线的软主项在一组标号下给
\(T/\beta^2+\nu[\alpha R/\beta^2+H/\beta]\)，其中的 \(1/2!\) 已计入，\(H\) 来自软积分的尺度。沿夸克分裂轴，\(y\) 为末态夸克的能量比例。扣去 \(2/(1-y)\) 后，测夸克时
\(\int_0^1[y(1+y^2)-2]\,dy/(1-y)=-17/6\)，不测时为 \(-3/2\)。PP 中对两种率 \((\alpha,\beta)=(1,2),(2,1)\) 求和，端点的两个夸克都测量。\(P\gamma\) 中只在前一种分配存在未测软胶子，一端测夸克、一端不测，最后还要乘上定义中的 2。若测到的胶子反而进入未测夸克的共线区，则硬测量变成 PP，并新增 \(2\int_0^1(1+y^2)\,dy=8/3\)。

因剩余项同时含 \(l,d\)，至少有两个活动轴。取 \(D_\chi=1-11\nu/6+\cdots\) 就给出这两类测量总和各自的高阶极点
\[
 \begin{aligned}
 \nu^4 \mathcal R_{PP}
 &=\tfrac52 T_{PP}+\nu\left(\tfrac92R_{PP}+3H_{PP}-\tfrac{157}{12}T_{PP}\right)+O(\nu^2),\\
 \nu^4 \mathcal R_{P\gamma}
 &=\tfrac12 T_{PG}+\nu\left(\tfrac12 R_{PG}+H_{PG}-\tfrac{37}{12}T_{PG}
              +\tfrac83 T_{PP}\right)+O(\nu^2).
 \end{aligned}
\]
等式左边的 \(\mathcal R_{PP},\mathcal R_{P\gamma}\) 指实发射，右边的 \(R_X\) 是前述三体对数矩。

## 实际对照

[计算脚本](../src/v20mixface.py)使用 22 阶四体矩并读取前三点的完整子集数组，未重跑五体。结果在 [v20mixface.json](../results/v20mixface.json)。三个角和两种配对的五个 Laurent 系数共 30 组，与独立的直接积分均相差不到 1.91 个样本标准误。两项的常数依次如下。

| \(z\) | PP 降维 | PP 直接减降维 | \(P\gamma\) 降维 | \(P\gamma\) 直接减降维 |
|---:|---:|---:|---:|---:|
| .25 | 97.29843 | +0.0024 | 3195.68607 | +0.013 |
| .50 | 257.39325 | −0.0008 | 2269.78452 | −0.062 |
| .75 | 1449.41115 | −0.0242 | 3336.11337 | −0.333 |

本页只核验独立投影，与[整色数值](v20mixresult.md)不重复相加。总表中的 high 另将九个开角的直接结果与最高两极公式逐点比较。九点的最大绝对差除以 \(1+|\text{预言}|\) 为 \(3.48\times10^{-6}\) 以下，详见[回归检验](../results/v20mixsphere_regression.json)。
