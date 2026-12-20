# 五体斜率 3 的单极点与两侧喷注积分

本文只处理[背对背 Mellin](v20backfan.md)中 \(m=3\) 的单极点。经[有序快度](v20backrad.md)分解，三个旁观粒子有两类分配。两侧各有旁观粒子的积分已求成权五以下常数，保留至 \(b^0\)。三个旁观粒子都在同一侧时，本页给出完整源、整体横动量变大时的角核与非平凡二重角留数。完整单极点仍缺同侧积分和交换测量腿的边界修正。两侧分配的表不能直接当作物理谱的系数。

## 1　统一调节

记 \(e^2=1,\ t_1+t_2+t_3=e,\ X_i=t_i^2,\ p_i=\sqrt\tau\,t_i\)，故 \(u_i v_i=\tau X_i\)。当前图的测量腿为 0 和 4。令 \(V=\sum v_i,\ U=\sum u_i,\ \Pi=(1+V)(1+U)\)，则 \(y=\tau/\Pi\)。用 \(z^{5h}E\) 的 \(y^\alpha\) 矩，取
\[
 h=1+b,\quad \alpha=k-3h+\delta,\qquad
 \mathcal W^\eta=\left[\frac{v_1v_2v_3}{(1+V)(1+U)^2}\right]^\eta .
\]
这里 \(k=3,2\) 依次对应 \(y^{-1}\) 与 \(y^0\)。去掉 \(\mathcal W^\eta\) 时要先合并所有位移根。将总横动量的方向积去后，能量用 \(d\log v_i\)，横动量用 \(d^{2h}t_1d^{2h}t_2/\pi^{2h}\)，总测量权为
\[
 \frac{e^{-3\gamma_E b}}{2h\,\Gamma(h)}
 \tau^{k+\delta}\Pi^{-k-1-2b-\delta}
 \mathcal W^\eta d\log\tau .
\]
另乘[原迹](../results/v20_RR.jsonl.gz)的 \(\hat s\) 有理函数。每条 \(u_i\sim1\) 的腿贡献一个 \(\tau^\eta\)，在这一取向下有 \(r=0,1,2,3\) 条此类腿时根为 \(\delta=-r\eta\)。

## 2　两侧分配

取 \(v_1=l,\ v_2=lr,\ u_3=p\)，并在本节用 r 表示正能量比。第二个间隔 \(v_3/v_2\) 趋零。把 \(X_1,X_2,X_3\) 简记为 \(X,Y,Z\)，设
\[
 g_{ij}=2t_i\cdot t_j,\quad T=1+l+lr,\quad W=1+p,\quad
 C=Y-rg_{12}+r^2 X,\qquad F=Y+rX+l C .
\]
原始不变量正好为
\[
 \begin{array}{ll}
 \hat s_{01}=\tau X/l,\quad \hat s_{02}=\tau Y/(lr),
 &\hat s_{03}=p,\quad\hat s_{04}=1,\\
 \hat s_{12}=\tau C/r,\quad \hat s_{34}=\tau Z/p,
 &\hat s_{14}=l,\quad \hat s_{24}=lr,\\
 \hat s_{13}=lp-\tau g_{13}+\tau^2XZ/(lp),
 &\hat s_{23}=lrp-\tau g_{23}+\tau^2YZ/(lrp).
 \end{array}
\]
同侧多粒子边只有 \(\hat s_{012}=\tau F/(lr)\) 额外出现。跨侧边的最低项均为两组能量和的乘积。施加 \(\delta=-\eta\)，需要把
\[
 l^{2\eta}r^\eta p^{-\eta}Z^\eta
 (T+\tau Z/p)^{-k-1-2b}
 [W+\tau(X/l+Y/(lr))]^{-k-1-2b-\eta}
\]
与原迹相乘后取 \(\tau^{-k}\) 系数。原迹最低次为 \(-4\)，因而这里最多需要二阶 Taylor。图中前两条旁观腿不必排序，第三条可独立选择，共三种。再加交换测量腿后的三种指派，暂不加第 4 节的镜像角权。

[原始源程序](../src/v20backfan_split.py)生成 [178,641 项](../results/v20backfan_split.jsonl.gz)，行格式为 \(k,\text{反向位},\text{色号},j,v,c\)，c 是 b 多项式的升幂系数。每行含 \(\eta^j\) 及 v 给出的整数幂。底数依次为
\[
 X,Y,Z,g_{12},g_{13},g_{23},l,r,1+l,1+lr,1+r,T,F,C,p,W .
\]
另外乘上 \(l^{2\eta}r^\eta p^{-\eta}Z^\eta T^{-2b}W^{-2b-\eta}\)。用[未拆分不变量的独立校验](../tests/v20backfan_sources_check.py)，在有理横向构型 \(t_1=(2,3),t_2=(-2,1),t_3=(1,-4)\) 与 \(l=2,r=3,p=5,b=1,\eta=2\)，直接计算每条迹在最低次之后的前两阶级数。两侧和同侧的全部颜色及两个角阶均与[已合并源表](../results/v20backfan_sources_check.json)在模 \(10000019\) 下相等。此测试只比较约去公共非整数权的纯有理项。

## 3　独立 p 轴和四层提升

\(p^a W^d\) 的 p 积分直接为
\[
 B(a-\eta,-a-d+2b+2\eta).
\]
在固定 \(P=t_1+t_2\) 下用 [01 双间隔程序](../src/v20backgap01.py) 的 tensor 收缩 \(g_{13},g_{23}\)，内积分的 \(X,Y\) 均相对 \(P^2\) 归一。其余角积分只需一次
\[
 G(-z-\eta,-h-m)=
 \frac{\Gamma(1+z+b+\eta)\Gamma(2+m+2b)\Gamma(-z-m-2-2b-\eta)}
 {\Gamma(-z-\eta)\Gamma(-1-m-b)\Gamma(3+z+m+3b+\eta)}
\]
及内积分的 G、C、E 三种标量。这里 z 是 Z 的整数幂，m 是内积分提出的 \(P^2\) 整数幂。特别要保留 \(z\ge0\) 的项。它们含 \(1/\Gamma(-z-\eta)\)，能够同其它轴的调节极点相乘，并在有限项出现。

[归并程序](../src/v20backfan_splitpack.py)把所有移位 Gamma 函数除以无整移位的同一个乘积。以 \(\theta=\eta/b\) 记调节比。E 类的共同 Gamma 因子为
\[
 \frac{e^{-3\gamma_E b}}{2h}
 \frac{\Gamma(1+(1+\theta)b)\Gamma(1+2b)
       \Gamma(1-(2+\theta)b)\Gamma(1+(2+2\theta)b)}
      {\Gamma(1+(3+\theta)b)\Gamma(1+(2+\theta)b)\Gamma(1+b)}.
\]
G、C 类还要乘 \(\Gamma(1+b)^2/\Gamma(1+2b)\)。有理部分统一通分后，总分母在固定一般 b 下只有一阶 \(\eta=0\) 零点。剩余两条能量轴贡献至多二阶调节极点，故分子只需模 \(\eta^4\)。[首幂](../results/v20backfan_splitpack_3.jsonl.gz)保留 2,609 个标量行，[次幂](../results/v20backfan_splitpack_2.jsonl.gz)保留 11,450 个。

[两轴积分](../src/v20backfan_splitenergy.py)沿用 [01 的两次 Euler 降阶](../src/v20backgap01_energy.py)，取调节方向 \((2,1)\)。把每个 \(A+\theta cI\) 改为四层上三角块，主对角块 A，第一条上对角为 \(cI\)。用降幂顺序存放 \(\theta^3,\theta^2,\theta^1,1\)，因此矩阵乘法等于截到三次的多项式乘法。端点矩阵满足 \(A^2=pA\) 时，置 \(H=A/p\)，使用
\[
 \theta(A+c\theta I)^{-1}
  =\frac{I-H}{c}
    +\sum_{j=1}^3\frac{(-c)^{j-1}}{p^j}\theta^j H+O(\theta^4).
\]
每条能量轴提出一个 \(b^{-1}\)。剩下的调节展开同公共 Gamma 因子相乘，按 b 和 \(\theta\) 两个指数分别取系数。

[结果表](../results/v20backfan_splitreport.json)的 data 行为 \((k,c,i,j,v)\)，即当前两取向均使用大 v 坐标的 \(b^i\theta^j\) 系数，\(-5\le i\le0,-3\le j\le0\)。[汇总程序](../src/v20backfan_splitreport.py)另用[独立四重留数](../results/v20backrad.json)逐项核对最高调节极点。在四条快度间隔上，\(\prod_i v_i^\eta\) 的斜率为 \(3,2,1,0\)。固定第三条轴的根，剩余三个斜率差之积为 \(-2\)。计入镜像两次后，\(\theta^{-3}\) 列应是对应 \(\log^3 y\) 列乘 \(6/b^3\)。核对前先去掉 E 中的 \(5h\) 倍首幂，84 个系数均严格相等。这个检查没有单独检验二阶、单阶调节极点或有限角常数。

## 4　镜像修正

按探测腿交换 \(u_i\leftrightarrow v_i\)，有严格等式
\[
 \mathcal W^\eta \longrightarrow
 y^{3\eta}(X_1 X_2 X_3)^\eta\,\mathcal W^{-\eta}.
\]
取单极点时，显式的 \(y^{3\eta}\) 在零次 \(\log y\) 列只贡献 1。若 \(\mathcal I(\eta)\) 是用大 v 坐标计算的镜像投影，则还应加
\[
 \sum_{j=1}^3 \frac{(-1)^j}{j!}
       [\eta^{-j}]\,\mathcal I(\eta)
          \big[(\log(X_1 X_2 X_3))^j\big].
\]
方括号内的对数幂在横向积分之前插入。仅把已经积分的调节极点乘一个常数不能完成此步。交换测量腿前也可先把输入迹同其镜像作算术平均，这时 \(\mathcal I\) 取两个方向合并结果的一半。

应先合并大 v 取向的 2:2 与 1:3 两类积分再处理修正。这两个根之间的内侧公共二重极在求和后消失，因为 \(\log(X_1X_2X_3)\) 不依赖快速间隔。把相同取向的根放在一个小围道内，彼此相撞的差商正规，只有跨取向的极点会在调节参数上留极。按 0 至 3 标出四个间隔，尚需处理的冻结对为 \(02,12,03,13\)，以及包含这些对的较高余维面。这样无需重新求 01 类型带两个同侧横向对数的完整质量三角。

## 5　三条旁观腿都在同侧

此时 \(v_i>0,\ u_i=\tau X_i/v_i\)。每个只含 \(0,1,2,3\) 的掩码 m 给 \(\tau F_m\)，其中 \(F_{0i}=X_i/v_i\)，\(F_{ij}=v_j X_i/v_i+v_i X_j/v_j-2t_i\cdot t_j\)，并对多粒子掩码取边和。带 4 的掩码是 \(V_I+\tau F_I\)，其中 \(V_I=\mathbf1_{0\in I}+\sum_{i\in I,i>0}v_i,\ I=m-16\)。[源程序](../src/v20backfan_same.py)给出 [342,944 行](../results/v20backfan_same.jsonl.gz)。行格式为 \(k,c,j,d,w\)，对应 \(\eta^j w(b)\)，d 依次是掩码 \(3,5,6,7,9,10,11,12,13,14,15\) 的 \(F_m\)，以及 \(18,\ldots,31\) 的 \(V_{m-16}\) 的整数幂。另乘 \((1+V)^{-k-1-2b-\eta}\prod v_i^\eta\)。这里有 473 个 \((k,\text{负角分母集合})\)，计数不区分极点的重数。最低次数为 \(-3\)，求次幂时跨侧传播子与 \(1+U\) 各保留一次 Taylor 就足够。

### 整体横动量极点

在 \(k=2\) 时，两个独立横动量的整体大尺度给一个 \(\Gamma(-2b)\) 型极点。置 \(s_i=v_i/V\)，提取此极点时令 \(\sum t_i=0\)，重新定义
\[
 L=\sum_i |t_i|^2/s_i,\qquad
 X_i=|t_i|^2/(s_i L),\qquad Y_i=1-s_i-X_i .
\]
每个角因子均含一份 L。除去它后有
\[
 F_{0i}=X_i/V,\quad F_{jk}=Y_i,\quad
 F_{0jk}=\frac{s_i+(1+V)Y_i}{V},\quad
 F_{123}=1,\quad F_{0123}=(1+V)/V .
\]
这里 \(i,j,k\) 是 1、2、3 的一种排列。把 \(\exp(-L)\) 的高斯积分作归一化，得相对横动量测度为
\[
 \frac{(\prod_i s_i)^h}{\Gamma(2h)} L^{2h}\,d\log L
       \times\text{条件角平均}.
\]
故在大 L 端积分 \(L^{2b}d\log L\) 的留数为 \(-1/2\)。这只描述整体尺度。小能量、角子图等仍可产生极点，不能将这个留数乘上未正则化的其余积分。

在 \(b=0\) 时，以 \(\sqrt{s_i}\) 为第一行，经列相位变换可将复二维正交补中的第二行取为 \(t_i/\sqrt{s_iL}\)。相对球面平均即 Haar \(U(3)\) 的条件平均，三行模平方为 \(s,X,Y\)。合并能量测度，令 \(t=1/(1+V),w=1-t\)，乘入 \(\prod s_i\,w^3\) 后余下为 \(d\log V\) 和 Haar 平均的一半。因子 \(1/2\) 来自第一行均匀单纯形的归一。

[零外动量投影](../src/v20backfan_zero.py)将 \(k=2,j=0,b=0\) 的有理项按三列置换折叠成 [108,879 行](../results/v20backfan_zero.jsonl.gz)，每列底数按 \(s_i,1-s_i,t+w s_i,1-ws_i,X_i,Y_i,R_i=Y_i+t s_i\) 排列，最后两个为 \(t,w\)。[逐列分式](../src/v20backfan_zero_col.py)利用 \(X_i+Y_i=1-s_i,\ X_i+R_i=1-w s_i,\ R_i-Y_i=t s_i\) 将每列所有角逆幂归到一个角分母上。此展开会增加项数。

### 同时含两个有质量角分母的部分

[精确余式](../src/v20backfan_zero_rr.py)直接代入 \(R_i=R_j=0\)。这两项同时出现时次数各为一，且 [六个非空颜色的余式](../results/v20backfan_zero_rr.json)都不为零。置
\[
 x=s_i+s_j,\quad p=s_i s_j,\quad
 A=1-w x,\quad B=A+w^2p,\quad d=A-2twp,\quad
 \Delta=A(A-4tp).
\]
余式分母只含 \(p,t,A,B\)。在固定第一行时，后三个 Y 分量是复二维单位向量的二次型。用一个 Feynman 参数 u 合并 \(R_i,R_j\)，条件角积分等于对应二阶矩阵行列式的倒数，因此
\[
 \left\langle\frac1{R_iR_j}\right\rangle_s
 =\int_0^1\frac{du}{
 u^2 t s_i(1-ws_i)+(1-u)^2 t s_j(1-ws_j)+u(1-u)d}
 =\frac1{\sqrt\Delta}\log\frac{d+\sqrt\Delta}{d-\sqrt\Delta}.
\]
最后一个等号用 \(d^2-4t^2pB=\Delta\)。这把两维角平均精确降到一个代数对数。[两点检验](../tests/v20backfan_zero_check.py)直接在未通分有理项上取同一对极点，两个有理构型、六个颜色的值分别精确相等。再以 55 位十进制对 u 作数值积分，[比值偏差](../results/v20backfan_zero_check.json)不超过 \(7.2\,10^{-56}\)。

若需要保留一般 h，取 \(\sqrt{s_i}\) 的实二维正交补的一组标准正交基。相对横动量为两个 \(2h\) 维矢量，它们的平方和已固定为 1。任一线性组合的角分母由实对称二阶矩阵表示，先作正交对角化，本征值记为 \(\lambda_+,\lambda_-\)。第一个矢量的长度平方服从 \(\mathrm{Beta}(h,h)\)。故任意合并幂 m 的条件角矩为
\[
 \frac{1}{B(h,h)}
 \int_0^1 \frac{z^{h-1}(1-z)^{h-1}\,dz}
 {[z\lambda_++(1-z)\lambda_-]^m}
 =\lambda_-^{-m}
 {}_2F_1(m,h;2h;1-\lambda_+/\lambda_-).
\]
这是合并后的单分母公式，须在 \(\lambda_->0\) 下使用，零本征值先在收敛域取极限。对于上面的稠密二重角核在 \(h=1,m=2\) 时只剩行列式倒数。未完成的积分还包括 \(s_i,s_j,t\) 和其它角分母，且须与子图及共面边界一致正则化。

复算时使用项目的 build/lib 与 src，单线程运行下面各步。四层提升会调用同目录中 01 双间隔和已有 Euler 传输实现。

~~~powershell
python src/v20backfan_split.py
python src/v20backfan_splitpack.py
python src/v20backfan_splitenergy.py
python src/v20backfan_splitreport.py
python src/v20backfan_same.py
python tests/v20backfan_sources_check.py
python src/v20backfan_zero.py
python src/v20backfan_zero_col.py
python src/v20backfan_zero_rr.py
python tests/v20backfan_zero_check.py
~~~
