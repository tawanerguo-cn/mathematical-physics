# \(C_F^2 C_A\) 实图中的双胶子测量

此页的 \(G\) 含两种 \(\gamma i\) 测量与一种 \(ij\) 测量，\(\gamma\) 是三条胶子中选作无色插入的那条。三种选择按[固定逆序对](v20mixspin.md)取平均。使用四维树、Born 归一化、开角 \(dz\) 密度，未加其它测量和反项。这里的 \(\nu\) 是解析调节参数。

| \(z\) | \(\nu^{-3}\) | \(\nu^{-2}\) | \(\nu^{-1}\) | 有限项直接积分 | 有限项用单极控制后 |
|---|---:|---:|---:|---:|---:|
| 0.25 | 8.45326617 | −123.6800974 | 1009.63449 | −5974.60 ± 0.87 | −5975.58 ± 0.49 |
| 0.50 | 6.80339644 | −88.9210471 | 649.14748 | −3474.36 ± 0.80 | −3473.87 ± 0.75 |
| 0.75 | 10.08283315 | −128.6744212 | 934.38411 | −5076.12 ± 1.78 | −5076.85 ± 1.32 |

前三列由低体投影计算，第四、五列使用相同的独立扰动样本。总表采用最后一列。四极为零。[逐组回归检验](../results/v20mixgg_regression.json)中，三组七维积分所给三阶、二阶和一阶极点与投影结果的差均小于 1.91 个标准误。有限项与前期独立对照的差均小于 1.23 个合并标准误。

## 测量的逆变换

沿用[四维 Abelian 的反冲坐标](v20puregg.md)。令
\(A=1-U,\ B=1-V,\ E=1-UV\)，夸克、反夸克、未测腿的旋量依次为
\((\sqrt A,0),(0,\sqrt B),(\sqrt U,\sqrt V)\)。
被测腿 \(l,r\) 取 \(\sqrt{\alpha_k}d_k\)，其中
\(d_k=(\sqrt{g_k},\sqrt{1-g_k} e^{i\phi_k})\)。写
\[
 W=|\det(d_l,d_r)|^2,\qquad C_k=1-2\sqrt{UVg_k(1-g_k)}\cos\phi_k,\qquad
 Z=\frac{EW}{C_l C_r},\qquad M=\frac{1-Z}{1-z}.
\]
仅 \(Z<z\) 有贡献。对 \(0<p<1\) 取
\[
 \alpha_l=\frac{C_r(M^p-1)}{W},\qquad
 \alpha_r=\frac{C_l(M^{1-p}-1)}{W},\qquad H=\frac{z M C_lC_r}{W}.
\]
\(H\) 是总质量平方。以 \(u_k,v_k\) 表示三条胶子旋量分量的模方，先记未定标 \(\rho_k=u_kv_k\)。设
\[
 R=\frac{\rho_\gamma\sqrt{\rho_i\rho_j}s_{ij}}{H^3},
 \quad {\cal D}=\frac{\log M}{2z^2(1-z)}\frac{N}{H^3 A B}.
\]
每一测量的密度为
\[
 {\cal D}R^\nu\frac{\sqrt{\rho_i\rho_j}}{s_{ij}}\,
 dp\,d\log U\,d\log V
 \prod_{k=l,r}\frac{dg_k}{g_k(1-g_k)}\frac{d\phi_k}{2\pi}.
\]
这里 \(N\) 已带 \((AB)^2\rho_\gamma\sqrt{\rho_i\rho_j}s_{ij}\)。分母 \(s_{ij}\) 要在取极限前与相空间一起处理。

### \(\gamma i\) 分支

置 \(\phi_j=0,\ U=u_j,\ V=v_j\)。定义
\[
 w=\sqrt{\frac{u_jv_i}{u_iv_j}}\,e^{i\phi_i}
 =\left(\frac{1+\chi}{1-\chi}\right)^2,\quad
 \chi=t e^{i\psi},\quad 0<t<1.
\]
单位圆盘先映到右半平面，再平方。负实轴是零测集，其余点单覆盖。
\(s_{ij}=u_i v_j|1-w|^2\)，且
\[
 \frac{|w|}{|1-w|^2}\,d\log(U/V)\frac{d\phi_i}{2\pi}
 =\frac{d^2w}{\pi |w||1-w|^2}=2\frac{dt}{t}\frac{d\psi}{2\pi}.
\]
取 \(\lambda=\max(U,V)\)，\(U/V=|w|^2g_i/(1-g_i)\)。此时
\[
 R=\frac{\rho_\gamma\rho_i U V}{H^3}\frac{16t^2}{|1-\chi^2|^2},\qquad
 \langle ij\rangle=-4\sqrt{u_i V}\frac{\chi}{(1-\chi)^2}.
\]
精确到 \(t=0\) 时保留最后一式的方向。

电荷共轭允许取 \(g_\gamma\le 1/2\) 并翻倍。设 \(q=\min(g_i,1-g_i)\)，
\((2g_\gamma,2q)=(m,m\beta)\) 或 \((m\beta,m)\)，即每个半球中各有两种排序。
带两种被测胶子选择、反转和圆盘 Jacobian 后，积分为
\[
 \int\frac{dm}{m}\frac{d\beta}{\beta}\frac{d\lambda}{\lambda}\frac{dt}{t}
 dp\,\frac{d\psi}{2\pi}\frac{d\phi_\gamma}{2\pi}
 \frac{8{\cal D}}{(1-g_\gamma)(1-q)} R^\nu .
\]
三条对数轴为 \((\beta,\lambda,t)\)，幂斜率 \((r,2,2)\)，其中第一种排序 \(r=2\)，第二种 \(r=1\)。每条轴都用
\[
 \int_0^1 x^{r\nu-1}f(x,\nu)dx
 =\frac{f(0,\nu)}{r\nu}+\int_0^1 x^{r\nu-1}\left(f(x,\nu)-f(0,\nu)\right)dx .
\]
最大极阶为三。相反半球中 \(m\to0\) 可在 \(|w|^2=O(m)\) 等窄角区保留支撑。生产计算在这一端采用 \(m=\sin^4(\pi u/2)\)，补偿圆盘面积的 \(O(\sqrt m)\) 收缩。另将 \(\phi_\gamma-\phi_i\) 平移 \(\pi\) 做成对求积。

### \(ij\) 分支

现在 \(\gamma\) 未测。两个带色腿都被测，令 \(g_k=\sin^2(\pi u_k^{\rm ang}/2)\)，则
\[
 \frac{\sqrt{\rho_i\rho_j}}{s_{ij}}
 \prod_{k=i,j}\frac{dg_k}{g_k(1-g_k)}
 =\frac{\pi^2}{W}\,du_i^{\rm ang}du_j^{\rm ang}.
\]
\(H^{-1}\) 抵消 \(W^{-1}\) 的角极点。提出 \(U^\nu V^\nu\) 后的系数记为 \(f(U,V)\)，则
\[
 f(U,0)=P(U)f(0,0),\quad f(0,V)=P(V)f(0,0),\qquad P(u)=1-u+u^2/2 .
\]
局部减去 \(P(U)P(V)f(0,0)\) 后余项只需在 \(\nu=0\) 积分。补回的软项为
\[
 2G_{A,GG}^{(1)}(\nu)\left(\frac1\nu-\frac1{1+\nu}+\frac1{2(2+\nu)}\right)^2 .
 \tag{1}
\]
独立地把圆盘变换用于这一对腿，点值也满足相同软极限。

## 与七维积分独立的极点公式

以下各低体量都先令总质量平方为 1，\(\rho_k=s_{ak}s_{bk}/s_{ab}\)。
记 \(T_k(\nu)\) 为[三体 PG 测量](../src/v20pure.py)，权 \((\rho_g s_{ab}^k)^\nu\)，\(T=T_0\)。
记 \(F=G_{F,GG}^{(1)}\) 为 [Abelian 四体](../src/v20purefour.py)的双胶子测量，权
\((\rho_\gamma\rho_P s_{ab})^\nu\)。
\(F_* \) 用 [不对称四体权](../src/v20mixasym.py)
\((\rho_\gamma\rho_P^2)^\nu\)，两种标号取平均。
\(A=G_{A,PG}^{(0)}\) 是[非 Abelian 四体](../src/v20mixfour.py)中的 PG 测量，
权 \((\sqrt{\rho_i\rho_j}s_{ij})^\nu\)。本节的 \(A\) 只表示该积分。

设
\[
 \begin{aligned}
 Q(\nu)&=\int_0^1(1+x^2)[(1-x)/x]^\nu dx,\\
 Q_0(\nu)&=\int_0^1(1+x^2)(1-x)^\nu dx,\\
 C(\nu)&=2\nu\,16^\nu\int_0^1x^{2\nu}(1-x)^{2\nu-1}(1-x+x^2)^2 dx .
 \end{aligned}
\]
这些积分直接展开为 Beta 函数。另记 \(L(\nu)\) 为单个夸克端、含 \(1/2!\) 的
[三共线实核](v20mixtri.md)乘两个胶子的分数和 \(1-x\) 后的矩。
该插入在射影变量中为 \((y+z)/(1+y+z)\)，[精确递推](../src/v20mixweighted.py)得到
\[
 L(\nu)=\frac{2}{3\nu^3}-\frac{31}{18\nu^2}+\frac{44}{9\nu}
 -\frac{32633}{2592}+\frac{13}{3}\zeta(3)+O(\nu).
\]

写 \({\rm PP}\) 为 Laurent 展开中严格负幂的部分。[实现](../src/v20mixgg_poles.py)用到
\[
 \begin{aligned}
 {\rm PP}\ G_{\gamma i}={\rm PP}\Bigg\{&
 \frac{2C(\nu)}{\nu^2}F_*(\nu)\\
 &+\frac{Q(\nu)}{\nu}
       \left[A(\nu)-\frac{C(\nu)}{\nu^2}T(2\nu)\right]\\
 &+T(\nu)\left[L(\nu)-\frac{C(\nu)Q(2\nu)}{2\nu^3}\right]\\
 &-\frac{8\log2}{\nu}
       \left[F(\nu)-\frac{Q_0(\nu)T_1(\nu)}{\nu}\right]_{\nu^0}
 \Bigg\}.
 \tag{2}
 \end{aligned}
\]
前三行依次为 \(i\parallel j\) 面、测到的 \(\gamma\) 与夸克共线面、两条带色腿和同一夸克三共线面。后两面各自减掉与第一面的交集。可按以下步骤检查归一化和角平均。

1. 取 \(t=0\)，以 \(P=i+j\) 替换两条平行腿，\(x=E_i/E_P\)。角平均后，能量测量使胶子分裂函数乘 \(x\)，给出 \((1-x+x^2)^2/(1-x)\)。而 \(R/t^2\) 变为 \(16\,\rho_\gamma\rho_P^2 x^2(1-x)^2\)。径向积分 \(1/(2\nu)\) 和软端的 \(1/(2\nu)\) 已包含在 \(C/\nu^2\) 中。固定方向极限的自旋关联至多含二次谐波，取正交两向就给出均值。
2. 第二步取 \(\beta=0\)。为保持积分上限明确，对 \(\gamma\parallel q\) 的面采用 \(s_{q\gamma}<1\) 的齐次延拓，对 \(qij\) 面采用 \(s_{qij}<1\)。第一面测到光子后，夸克分裂核乘上光子分数 \(1-x\)，留下 \(1+x^2\)。新添调节因子为 \([s_{q\gamma}(1-x)/x]^\nu\)，对应 \(Q/\nu\)。另一面同时测到两个带色腿时按两者分数之和计权，故为 \(L\)。在重叠面先合并 \(i,j\)，夸克共线尺度的斜率为 2，故是 \(Q(2\nu)/(2\nu)\)。
3. 最后只余 \(\lambda=0\) 的单极。固定 \(\phi_\gamma-\phi_i\)，将 \(j\) 取软，逆序干涉除去 \(s_{ij}\) 后的系数为同一四体树乘 \(\cos\phi_i\)。直接取 \(t=0\) 给系数 1，因此
\[
 \int_0^1\frac{dt}{t}\left(\langle\cos\phi_i\rangle_{\psi}-1\right)
 =\int_0^1\frac{dt}{t}\left(\frac{1-3t^2}{1+t^2}-1\right)=-2\log 2 .
\]
   \(\lambda\) 轴给 \(1/(2\nu)\)。上述面项扣除之后，四体积分的有限余项乘 8。这个 8 可直接由软极限 \(N\to2 N_{4,F}\cos\phi_i\)、两种 \(\gamma i\) 选择与圆盘 Jacobian 的 2 得到。四体共线面按同一簇质量延拓，\(\rho_\gamma\rho_Ps_{ab}\) 除以簇质量平方后变为 \((1-x)\rho_gs_{ab}^{(3)}\)，给出 \(Q_0 T_1\)。这样得到式 (2) 的最后一行。

### 只用三体矩和对称四体表求前两极

合并式 (1)、(2)，前两极也可从原始坐标的三条轴直接求得
\[
 \begin{aligned}
 [G]_{-3}&=2T(0),\\
 [G]_{-2}&=2[F+G_{A,GG}^{(1)}]_0+
      \frac43\left(\tfrac12 T'_{-4}(0)-\tfrac{13}{12}T(0)\right).
 \tag{3}
 \end{aligned}
\]
一个独立推导是在 \(\lambda=t=0\) 先补回 \(2F\)，再将 \(\beta\) 斜率和 \(R\) 的差额只算在 \(\beta=0\) 上。此时 \(t\) 轴的角平均抵消 \(\log16\)。令 \(M_P\) 为恢复夸克列模方至 1 后，平行母腿 \(P\) 两个分量模方的最大值。当 \(j\) 带走分数 \(1-x\) 时，
\[
 \lambda=\frac{(1-x)M_P}{1+(1-x)M_P}.
\]
故去掉软端的 \(\lambda\) 积分给 \(\log M_P-11/12\)，其中
\(\int_0^1 ((1-x+x^2)^2-1)\,dx/(1-x)=-11/12\)。
将两种排序对应的 \(r=2,1\) 合并，余项在三体上为
\(\tfrac12\log\rho_g-2\log s_{ab}^{(3)}-2\log x_q-11/4\)，
\(x_q\) 为夸克保留的分数。其归一化权为 \(3(1+x_q^2)/4\)，
故 \(\langle\log x_q\rangle=-5/6\)，化成式 (3)。

[三维直接求积](../src/v20mixgg_faces.py)没有使用 \(x\) 换元，单独保留 \(\lambda\)、\(p\) 和端点角距平方 \(w\)。对光子落在夸克端的排序，\(t_w=\min(w,1-w)\)，
\(\lambda\) 上限在 \(w\le z/(1+z)\) 时为 1，其余为
\[
 \lambda_{\max}=\frac{z-w}{t_w\left[z+\sqrt{(1-z)((1+z)w-z)/(1-w)}\right]}.
\]
这是 \(Z=z\) 的较小根。相应结果见
[四分点](../results/v20mixgg_faces_0.25.json)、
[中点](../results/v20mixgg_faces_0.5.json)、
[四分之三点](../results/v20mixgg_faces_0.75.json)。

## 数值估计的边界

[总表](../results/v20mixgg.json)把按式 (3) 的前两极、按式 (2) 加式 (1) 的单极与直接拟蒙特卡洛有限项放在同一列序中。低维四体积分仍有确定性求积误差。[极点分项](../results/v20mixgg_poles.json)中的 col、odd、even_overlap、triple、ij 分别是第一行、第二行、第三行减项、第三行主项和式 (1)。soft_remainder 仅保留最后一行的单极贡献。各分项行第四列供核对低体输入，不能据此直接加出有限项。

有限项用[实图积分](../src/v20mixgg.cpp)独立完成。每个随机扰动均先算全部四个 Laurent 系数，记结果为 \(Y_k\)。初算发现 \(Y_{0}\) 与 \(Y_{-1}\) 有较强负相关，因此在下一组独立样本开始前，固定三个角共用的系数 18，统计
\[
 Y_{0}+18\big(Y_{-1}-[G]_{-1}\big).
\]
这个线性组合与原有限项有相同的期望，所用单极的确定性误差会放大 18 倍。不对称四体网格从 20 阶增至 26 阶时，对三个角的单极影响均小于 \(1.45\times10^{-4}\)。

汇总取两个独立积分的等权平均。第一组按上文映射，每个扰动 \(2^{18}\) 点。第二组每个扰动 \(2^{17}\) 点，将 \(\beta\) 改用四次映射，在 \(t=1\) 和圆盘方位各象限端点用正弦平方映射聚点。在 \(t=0\) 的面上，方向依赖仅为 \(a+b\cos(2\psi)+c\sin(2\psi)\)，四个象限等量覆盖已使后两项消失，故新方位的 Jacobian 仅乘减除后的 \(t\) 积分。在 \(z>1/2\) 的相反半球还按角边界 \(m=2(1-z)\) 分段。两组各有 8 个独立扰动。每组标准误按扰动均值的样本标准差除以扰动数平方根，组间标准误按方和开根后除以 2。误差未计低体表、截断和浮点误差。表中同时保留两组直接结果及前期对照，前期样本不计入最后均值。

[局部检验](../results/v20mixgg_check.json)在三角点分别重建五列旋量，由十条边复算观测角，再从色序 Gram 矩阵独立收缩。72 个局部比较的最大缩放差小于 \(3.4\times10^{-13}\)。另查了圆盘 Jacobian、\(\lambda=0\) 的角权、\(t=0\) 的方向极限、\(ij\) 单共线权和双精度、长双精度的差异。生产积分对 \(t=0\) 用指定非零方向，对 \(\beta,\lambda\) 端点用 \(10^{-30}\) 代入。测试改成 \(10^{-44}\) 时，节点差除以 \(1+|\text{值}|\) 后最大约 \(3.8\times10^{-10}\)。这些点检验不构成全域误差上界。

另用[独立坐标检查](../tests/v20mixgg_collinear.py)从母腿能量分数 \(x\) 和四体坐标还原五体的 \(t=\beta=0\) 面。三维数值 Jacobian 乘原核与 \((1-x+x^2)^2/(1-x)\) 乘投影核逐点相比，[最大相对差](../results/v20mixgg_collinear.json)为 \(1.04\times10^{-10}\)。中点一次大权重节点的 \(\lambda\) 约为 \(7.6\times10^{-7}\)，\(|w|^2\) 约为 \(3.7\times10^6\)。[长双精度复算](../results/v20mixgg_tail.json)该节点的加权值约为 \(-2.1\times10^6\)，两种精度绝对差小于 \(4.4\times10^{-8}\)。该节点保留在第一组积分中。

## 复现入口

使用项目 Python 环境和单线程运行。积分脚本逐扰动写入检查点，文件名由角度、网格幂、起始种子和模式组成。模式 443 用上述两半球变换与相对方位成对平均。模式 187 保留原先的 \(m\) 变换作独立对照。

```powershell
python tests/v20mixgg_check.py
python tests/v20mixgg_collinear.py
python src/v20mixgg_faces.py .5 .25 .75
python src/v20mixweighted.py
python src/v20mixasym.py 0.5,26 0.25,26 0.75,26
python src/v20mixgg_poles.py
python src/v20mixgg_report.py 17 8 83147 443 .25
python src/v20mixgg_report.py 19 8 273690 187 .5
python src/v20mixgg_report.py 17 8 95237 443 .75
python src/v20mixgg_report.py 18 8 245031 443 .25
python src/v20mixgg_report.py 18 8 542671 443 .5
python src/v20mixgg_report.py 18 8 905134 443 .75
python src/v20mixgg_report.py 17 8 140912 3003 .25
python src/v20mixgg_report.py 17 8 79401 3003 .5
python src/v20mixgg_report.py 17 8 570021 4027 .75
python src/v20mixgg_summary.py
python tests/v20mixgg_regression.py
python tests/v20mixgg_tail.py
```
