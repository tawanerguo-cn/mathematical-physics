# 带边幂的四体树在背对背端的 Laurent 系数

沿用[全角四体边插入](v20fourw.md)第 5 节式 (13) 及[背对背普通实树](v20backuv.md)的记号，\(y=1-z,\ \ell=\log y,\ b=-\epsilon\)。本文展开的是
\[
 I=\frac{b^2 W}{\mathcal P(b)}
   =\sum_{j=0,5,1}\int_0^1 R_j(k,z,b)P_j(k,z,b)\,dk,\qquad
 \mathcal P(b)=\frac{e^{-2\gamma_E b}}{(1+b)\Gamma(2+2b)} .
\]
这里只用到 \(I\) 的 \(b^0,\ldots,b^3\)，所以恢复 \(\mathcal P/b^2\) 后是 \(W\) 的 \(b^{-2},\ldots,b^1\)。额外软因子 \(g_1/b^2\) 由 [RR 和 RV 装配](../src/v20backpole.py) 处理。这里不含 \(b^2 W\) 展开中决定该软项有限部的第四阶系数。

## 原数据与切向极限

[六个有理权重表](../results/v20fourw_t0.json.gz) 的末位编号从 0 至 5，依次为 FFF、FFA、FAA、FFf、FAf、S。每个表中 j 分别表示 g、m、u 三种代表边。对应 P 各有 260 项，\(i=26i_\alpha+i_Y\)，其中 \(i_\alpha\) 取十个 t 字母。角矩阵、字母和 k 方向的联络来自[原始 Gauss 表](../results/v20fourw_gauss.json.gz)。为对 y 微分，使用[边界程序](../src/v20backpole_anchor.py)从角方程的 z 导数补齐纯 \(z,z-1\) 两个 dlog。三个 j 的完整联络分别有 9624、10488、11652 条非零项。

令 \(v=\sqrt y,\ x=(1-k)/k\)。取 \(x\ge v\) 半域，逐一计算 \(k\) 和 \(k'=(1-k)/(1-zk)\) 两个取向，后者的 Jacobian 另乘 \(y/(1-zk)^2\)。对 u 插入，在交换探测腿之前静态幂是 \(s_{13}^b\)，交换后的实际边已经改变，不能直接将一个取向倍乘。程序对三个 j 都保留两份。三坐标分别为
\[
\begin{array}{c|ccc}
 & e & k & k'\\\hline
 B&y&1-r&r/[r+y(1-r)]\\
 L&v&u/(u+v)&1/(1+uv)\\
 H&y&y(1-r)/[r+y(1-r)]&r/[r+y^2(1-r)] .
\end{array}
\]
在[切向初值表](../results/v20backpole_seed.json.gz)中，先取 e 的零次且无 \(\log e\) 项，再取 r 或 u 趋于零的对数常数项。初值只依赖 t 端点的显式公式与移动字母路径分割。对 \(P_\alpha\) 的初值分别使用全角式 (7)–(10)，由 \(\beta_1\) 反解 \(\beta_0\)。Gamma 比每因子 \(\Gamma(1+\lambda b)^c\) 对 \(\log\) 贡献 \(c(-1)^n\lambda^n\zeta_n/n\) 的 n 次项，\(n\ge2\)。复核时发现早期初值实现将 c 与 \(\lambda\) 对调，已在初值程序中修复并重算全部取向。结果记录了实际输入的哈希。

## 逐阶传播和收缩

将三图完整微分写成 \(dP=b\sum_\alpha M_\alpha\,d\log p_\alpha\,P\)。令 D 与普通实树相同，
\[
 D_B=r^2(r-1)(r-2),\qquad D_L=u(u^4-1),\qquad D_H=r .
\]
按 \(\xi=e/D\) 作有限阶除法，得到矩阵
\[
 \sum_\alpha M_\alpha\,e\partial_e\log p_\alpha
   =\sum_{s\ge0}A_s\,\xi^s,\quad
 \sum_\alpha M_\alpha\,[d_r\log p_\alpha]_{e=0}
   =\sum_t B_t\,\frac{dr}{r-t}.
\]
L 的第二式将 r 换成 \(u^2\)，其字母只有 \(0,1,-1\)。B 取 \(0,1,2\)，H 取 \(0,1\)。

令 \(P=\sum b^d\xi^n F_{d,n}\)，\(F\) 是 \(\log e\) 的多项式。先在 \(n=0\) 且 \(\log e\) 为零时，用 \(B_t\) 给上一 b 阶的 GPL 加首字母，并加该阶切向初值。其余项由
\[
 (n+\partial_{\log e})F_{d,n}=\sum_{s=0}^n A_s F_{d-1,n-s}
\]
确定。对 \(n=0\) 再单独用第二式验证全部含 \(\log e\) 和非空 GPL 字的系数，检查两个方向的微分相容。见[传播器](../src/v20backuv_wsource.py)。

[有理权重变换](../src/v20backuv_wchart.py) 把 Jacobian 一起代入。三图的最低指数 m 分别为 \(-1,-3,-5\)。第 \(e^n\) 项的共同分母为 \(Q D^{n-m}\)，
\[
 Q_B=r^{28}(r-1)^5(r-2),\quad
 Q_L=u^{11}(u^2+1)^6(u^2-1)^6,\quad
 Q_H=r^{33}(r-1)^5.
\]
有理权重与 P 相乘后，L 的 \(v^{-3}\) 项、H 的所有负次项在各取向分别为零，切向初值中由静态 t 字母 2 引入的 \(\log2\) 项也在这一步消掉。将两个取向相加后，沿用[普通四体树](v20backuv.md)第四节的公共 \(x^\lambda\) 及其端点修正。在两个取向中 x 都取原半域的值，只有 k 与 Jacobian 变换。对每个 j 单独验证 \(\lambda\) 极点全消，奇 v 次逐色、逐 b 幂用[四次单位根关系](v20backvv_odd.md)检验。最后才合并三个 j。积分产生的新常数含 \(\zeta_2\log2,\log^4 2,\zeta_2\log^2 2,\operatorname{Li}_4(1/2)\)。

这里还可以将普通四体树的 Mellin 论证扩展至实幂插入。用普通实树第五节的能量损失坐标，g 与 m 的幂只改变单项式指数中 b 的系数。对 u 插入，先提出 \(A^b\)，再在角球面按第一方向的两个极点分区。一极点邻域中反向光样分母有正下界。若该邻域为 u 的零点，则相应角分母阶数从 p 变为 \(p-b\)，在另一极点附近 \(u/A\) 本身是正解析单位。两方向合并时，无论原图有没有 u 分母，都可以先将这个阶数作为独立解析参数，在实部为正且角积分收敛的区域用 Feynman 参数，随后延拓至 \(p-b\)。若 \(p=0\)，这样也覆盖孤立的分子幂 \(u^b\)。唯一趋于零的方向差量仍是 Z 或 \(1-Z\)，其幂只改变了 b 的斜率。各 Mellin 轴上 \(\sigma\) 的系数仍然为一，故这三种插入不会产生半整数幂。这一论证针对完整角平均，在程序中另按有限阶做了逐项检验。

## 接口和复算

[主表](../results/v20backuv_w.json) 给 \(y^{-1},y^0\) 两阶。函数 v20backuv_w.table() 返回 \((d,\mathrm{色名},n,k,h)\) 对应的有理数，乘 \(b^d y^n\ell^k\) 与 v20backuv.BASIS 的第 h 项即为 I 中的贡献。JSON 中的 rows 为同一键加有理数的字符串，marks 另存每一种标记的贡献。v20backuv_w.evaluate(z,nmax) 默认恢复 \(\mathcal P/b^2\)，返回六种颜色乘 \(b^{-2},\ldots,b^1\) 四列。若设 phase=False 则为 I 的四列。

复算时先按[普通实树](v20backuv.md)第七节设置环境，再运行下列命令。第一步由协作的边界程序提供，只在初值表需要重建时使用。

~~~powershell
python src/v20backpole_anchor.py
python src/v20backuv_w.py
python src/v20backuv_w.py 6
python tests/v20backuv_wcheck.py
~~~

默认从各图的有理权重重新传播。加 --stored 时复用 build 下的分图收缩结果，先检查与初值和矩阵的哈希一致。

## 解析例子与交叉核验

主表有 231 个非零项。[六阶扩展表](../results/v20backuv_w6.json) 覆盖 \(n=-1,\ldots,6\)，有 1021 个非零项。每个 j 中 \(v^{-3}\) 已在有理收缩时消去，\(v^{-1},v^1,\ldots,v^{11}\) 在周期约化后均为零。在这些阶次内，S 的 \(b^{-2},b^{-1},b^0\) 三列为零，\(b^1\) 列的 \(y^{-1}\) 项也为零。令 \(L=\log2\)，第一个非零项为
\[
\begin{aligned}
 [b^1 y^0] W_S={}&-\frac{145}{72}+\frac{1415}{36}\zeta_2
 -\frac{3037}{96}\zeta_3-\frac92\zeta_2^2-\frac{43}8\zeta_2 L
 +\frac{L^4}{6}-4\zeta_2 L^2+4\operatorname{Li}_4(1/2)\\
 &+\ell\left(-\frac{13}3+\frac{121}{12}\zeta_2-6\zeta_3-3\zeta_2 L\right)
 +\frac{\ell^2}{4}(\zeta_2-1).
\end{aligned}
\]

[测试](../tests/v20backuv_wcheck.py) 对六阶表的 I 前三列和[三体投影逆推值](../results/v20backpole_wcheck.json)逐项比较，428 个非零项与零项位置完全一致。该投影使用普通四体树和三体修正，不读取边幂 W 的 P 或其初值。另按[最低阶谱](../src/lo.py) \(A(z)\) 检查
\[
 [b^0] I_{FFF,FFA,FAA}=(4,4,1) A(z),\qquad
 [b^1] I_{FFf,FAf}=(2,1/3) A(z)
\]
在这八个幂次上的有理和对数部分，共 80 处。

恢复 \(\mathcal P/b^2\) 后，取六种颜色与四列的最大绝对差。参照值来自[全角局部级数](v20fourw.md)的 v20fourw_fast 各表，与本方法共用式 (13) 的有理输入，初值位置、传播和最终积分方式不同。[详细记录](../results/v20backuv_wchecks.json)保留了来源文件和分列差值。

| z | 截到 \(y^0\) | 截到 \(y^2\) | 截到 \(y^4\) | 截到 \(y^6\) | 六阶最大缩放差 |
|---|---:|---:|---:|---:|---:|
| 0.99 | 376.3 | 0.1261 | \(2.73\,10^{-5}\) | \(1.56\,10^{-8}\) | \(7.98\,10^{-11}\) |
| 0.95 | 603.1 | 7.747 | 0.1149 | \(8.43\,10^{-4}\) | \(4.20\,10^{-6}\) |
| 0.9 | 700.4 | 54.47 | 2.696 | 0.0681 | \(4.17\,10^{-4}\) |

缩放差对每个分量先用 \(1+|W_{\rm ref}|\) 作除数。各项差值都包括参照解的截断误差，不能解释为严格上界。表中未覆盖更高的 \(b^2\) 列。
