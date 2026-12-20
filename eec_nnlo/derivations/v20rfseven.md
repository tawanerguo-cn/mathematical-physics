# 开角四体 RR 中质量 7 与 15 共存的投影

这里给出 \(z^{N-1+3b}\) 的 \(I=(7,15)\) 和 \(I=(7,15,15)\) 两组。取 \(b=-\epsilon\)。[角幂生成](v20rfour.md)已经固定探测对并求和反冲标签。[分组程序](../src/v20rfseven_rows.py)保留所有分母重数，把相同角边与相同外分母集合的行放进同一批，按颜色独立计算。对 \(N=1\) 共有 395986 条未加辅助幂的输入，分成 94 组支撑。用于完整双实谱的系数是这里 \(K\) 单位的 \(1/16\)。

[原生结果](../results/v20rfseven_all.json)按数字色号 0 到 6 保存，依次表示 FFF、FFA、FAA、FFf、FAf、Fff 和 S。Fff 在这两组中没有原生输入，保留全零列。[下降结果](../results/v20rfseven_mix.json)按 direct、S、J 分开保存。每张表的 `b[c][j]` 是 \(K\) 中 \(b^j\) 的精确系数，键 \(c,j\) 都写作字符串，\(j=-7,\ldots,0\)。`spectrum_b` 给出除以 16 后的谱系数，`rho_minus1` 给出同一 \(K\) 归一的 \(1/\rho\) 留数。原生表和下降表的计数互相独立。

## 角幂及归一化

用 \(p_i\) 表示横向方向，\(p_0=0,p_1=e,e^2=1\)。按 \(02,03,12,13,23\) 次序记 \(D\) 为五个距离平方的整数幂，\(p\) 为 \(D\) 中负幂的下标集合。能量幂为 \(X\)，外分母为 \(\prod_{m\in J}S_m^{-1}\)，其中 \(S_m=\sum_{i\in m}x_i\)。令
\[
 k=|I|-1,\quad A=1+k-\sum_jD_j,\qquad
 \Delta=-\sum_i X_i-5+2|I|+|J|.
\]
和零阶四粒子系数相比，射影测度中 \(S_{15}\) 的幂应从 \(-5-8b\) 改为 \(-5-8b+\Delta\)。在 \(N=1\) 时，\(\Delta=-1,-2\) 两类共有 236055 和 159931 条，\(A=0\) 有 26540 条。横向 Gamma 权取
\[
 g_A=b(1+2b)\Gamma(A-2-2b)/\Gamma(1-2b).
\]
特别地 \(g_0=-1/[4(1+b)]\)。更低的 \(A\) 用 \(g_A=g_{A+1}/(A-2-2b)\)。所提取的公共归一为
\[
 \frac{8e^{-3\gamma_E b}\Gamma(1-2b)}
 {b(1+b)(1+2b)\Gamma(1+b)} .
\]
每一次半轴 dlog 传输的内部定义含 \(b\)，还原外系数时再按积分轴数移回 Laurent 幂。无负角边且外掩码为空、单角边 \(p=(0)\) 且 \(J=(5)\) 的 FFF、FFA、FAA 在 \(N=0\) 从最高极点到常数项均复现旧表。前一组同时包括 \(k=1,2\)。

[常规森林](../src/v20rfseven.py)使用高斯转移坐标和闭式有限矩。对外分母构成包含链的两种掩码 \(i\subset j\)，且 \(S_j-S_i=x_\ell\)，可用
\[
 (S_i^aS_j^c)^{-1}=
 x_\ell^{-1}\left[(S_i^aS_j^{c-1})^{-1}-(S_i^{a-1}S_j^c)^{-1}\right]
\]
重复拆分。\(\Delta\) 在拆分前后不变。对每个未出现零斜率的积分，再用有理权分部和对数传输。[快速算法](../src/v20rfseven_fast.py)按本次积分轴上各极点的幂缓存部分分式，并把余下整数指数编码为加法键。[算符检验](../tests/v20rfseven_fast_test.py)在两组真实输入上逐系数核对了 1320 和 7443 个输出。

## 23 为负角边时的正坐标

令原射影能量为 \((x,y,r,s)\)，探测对为 01，未测量的第 2 条腿在掩码 7 之内。用 \(u\) 表示 \(Q_{012}\) 和 \(Q_{0123}\) 的 Schwinger 参数比。另用 \(w\) 表示 23 的角参数。取射影规范 \(x+y=1\)，令
\[
 v=y/x,\quad z=r+s,\quad d=s/[r(1+z)],\quad h=ur/(r+s),\quad
 C=1+(1+z)d,\quad X=1+(1+d)h .
\]
有 \(r=z/C,\ s=z(1+z)d/C,\ u=h C\)。相应的能量及 \(u\) 的雅可比为
\(z(1+z)/[(1+v)^2 C]\)。记 \(B=(1+u)r+s=z(1+h)\)，
\(P=(1+u)(x+y)+B=(1+z)X\)，\(W=P+wB\)。

若只有 23 是负角边，两个高斯行列式为 \(U=(x+y)W,\ F=PW\)。这里 U、F 都是由[高斯源求导](../src/v20rfseven_raw.py)之前的标量图定义，所有正整数角幂均由源导数产生。每个 \(w\) 积分以
\[
 \int_0^\infty w^a W^{n-b}\,dw
 =P^{n+a+1-b}B^{-a-1}\mathrm B(a+1,-n-1-a+b)
\]
消去。其余[四轴积分](../src/v20rfseven_four.py)按 \(h,d,z,v\) 次序推进。幂中与 b 成正比的部分是
\[
 \left[v^4(1+v)^{-8}z^2(1+z)^{-6}d\, C^{-2}X\right]^b .
\]
辅助幂 \(Q^{-\rho}\) 给出的额外因子为
\[
 \left[\frac{(1+z)(1+v)^2}{vX}\right]^\rho .
\]

若再有一条负角边 \(12\)，另记它的 Schwinger 参数为 \(c\)。直接展开最初的行列式给出
\[
 U=(x+y)W+cy[x+y+r(1+w)],\qquad (x+y)F=PU+crxW .
\]
对于负边 \(02\) 交换 \(x,y\) 的角色，外掩码也按实际标签代换。令
\[
 w=\frac{(1+z)X}{z(1+h)}t,\qquad
 c=\frac{CX(1+t)(1+h)(1+v)}{v(1+d)}a,\qquad
 Y=(1+d)(1+h),
\]
并定义
\[
 U_*=1+d+a(Y+tX),\qquad
 F_*=v(1+z)U_*+az(1+h)(1+t).
\]
于是
\[
 U=\frac{(1+z)X(1+t)U_*}{1+d},\quad
 F=\frac{(1+z)X^2(1+t)F_*}{v(1+d)},\quad
 \mathcal J=\frac{(1+z)^2X^2(1+t)}{v(1+v)(1+d)}.
\]
[六轴程序](../src/v20rfseven_pair.py)按 \(a,t,h,d,v,z\) 顺序积分，初始多项式和各层差值均可线性消元。\(Q^{-\rho}\) 的有理函数底数成为 \((1+z)^2(1+v)^2 U_* /(X F_*)\)。在 \(N=0\) 的 \(p=(0,4),J=(13)\) 和 \(p=(4),J=(13)\) 的 FFF 实例中，直接积分均逐阶复现常数及所有极点。

## 共同调节和端点

令 \(\rho=b\xi\)。两种坐标都将可能的非调节射线集中在 \(d\to\infty\)。[端点程序](../src/v20rfseven_contact.py)在原有 \(b\) 权不变的条件下，写出
\[
 \int_1^\infty \frac{dd}d\,d^{-b\xi}
   \left(H_0+\xi H_1+\cdots\right)
    =\frac{H_0}{b\xi}+\frac{H_1}b+O(\xi).
\]
若存在幂发散，则 \(H_j\) 表示把所有显式幂乘回后，真正乘 \(dd/d\) 的系数。每个线性因子 \(a d+c\) 展为 \(a d(1+c/(ad))\)，保留所需的 Taylor 阶数。在有理权中同步对原行中的 \(\rho\) 系数、横向 Gamma 商和源导数求导。底数的首项对数用 \(2\times2\) 下三角留数矩阵
\[
 \begin{pmatrix} m&0\\ v&m\end{pmatrix}
 \quad \text{对应}\quad f^{b(m+\xi v)}
\]
传播。公共 Gamma 因子还贡献
\[
 \frac{d}{d\rho}\log\frac{\Gamma(1-2b+\rho)}{\Gamma(1+\rho)}
 \bigg|_{\rho=0}=-\sum_{j\ge2}(2b)^{j-1}\zeta(j).
\]
这项只乘 \(1/\rho\) 极点系数。

混合拓扑下降来的 S 组还有一个独立检验。当 \(x_2=t\to0\)，令 \(V=\sqrt t\,p_2,\ U=\sqrt t\,p_3\)，横向维数为 \(2(1+b)\)。在 \(p_3\) 的泡图确实留下调节极点的行上，\(D_{03},D_{13}\) 的幂均为零，\(D_{23}\) 的幂为 \(-1\)，并且 \(X_2+1-\sum D=0\)。此时
\[
 Q_{012}\longrightarrow xy+(x+y)V^2,\qquad
 t Q_{0123}\longrightarrow s(x+y)U^2 .
\]
若 \(D_{03}+D_{13}\) 的幂和大于达到留数所需的 Taylor 阶数，则距离平方分子的剩余幂会抵消 \(U^2\) 分母。约去 \((U-V)^2\) 的项也只剩无标度角积分。对留下的项，先做 \(U\) 的无质量泡，再做 \(V\) 的径向 Beta 积分。记 \(m=D_{02}+D_{12}\) 为幂之和，\(A=2+X_0+m,\ B=2+X_1+m,\ C=3+X_0+X_1+m,\ L=1+X_3\)。每条的留数核为
\[
 \frac{8(-1)^m e^{-3\gamma_E b}\Gamma(1-b)\Gamma(1-2b)}
 {b^2(1+b)}
 \mathrm B(A+4b,B+4b)\,\mathrm B(C+6b,L+2b).
\]
[独立求和](../src/v20rfseven_residue.py)在除去 S 组公分母后得到[留数表](../results/v20rfseven_residue.json)，与对应 \(I=(7,13)\) 组的 \(1/\rho\) 项逐色相消。该等式没有用于拟合常数项。

## 双角边的附加约化

direct 分支中的 \(p=(1,2)\) 对应分母 \(D_{03}D_{12}\)。在 \(x_i=w_i+L_i\) 的高斯转移记号下，分别对 \(i=2,3\) 和相应探测腿 \(k=1,0\) 定义
\[
 Z_k=x_k+L_i,\qquad a_i=L_i/x_k.
\]
于是 \(x_k=Z_k/(1+a_i),\ L_i=Z_ka_i/(1+a_i)\)，雅可比为 \(Z_k/(1+a_i)^2\)。[比例坐标程序](../src/v20rfseven_gauge.py)沿 \(a_2,u,w_3,a_3,Z_0,Z_1\) 消元，取 \(w_2=1\)。三个颜色各通过 15 个扇面检查和 32 个末轴交点系数检查。保留 \(u\) 作为原来的 Schwinger 比值是有用的。若先改成 \(u(w_3+L_3)\)，会额外出现 \(w_2+w_3\) 和 \(L_3\) 同时趋零的零斜率射线。这条变换没有用于该项的系数。对单边 \(p=(1),J=(13,13)\) 的 FAf，固定 \(Z_0=1\) 后用上述乘积坐标得到的结果逐阶复现了普通的转移坐标计算。

对 \(p=(2,4)\)，[角源导数](../src/v20rfseven_laurent.py)还可以在两行列式的导数相乘之前写短。令 \(B=1+u,\ \ell=1+w,\ m=B+c,\ D_2=B+cy+s\ell,\ D_3=1+r\ell\)，其中 \(w,c\) 沿用六轴积分的定义。设 \(\alpha,\beta,\gamma\) 为 02、03、13 三条角边的临时源，则
\[
\begin{aligned}
 U(\alpha,\beta,\gamma)&=(D_2+x\alpha)(D_3+x\beta+y\gamma)-\ell^2rs,\\
 F(\alpha,\beta,\gamma)&=B U +(B+\alpha)m r(D_3+x\beta+y\gamma)\\
 &\quad +(1+\beta)(1+\gamma)s(D_2+x\alpha)
 +\big[(B+\alpha)(1+\gamma)+(1+\beta)m\big]\ell r s .
\end{aligned}
\]
例如用 \(P=B(1+r)+s,\ V=P-By+cr\) 和 \(x+y=1\)，立即得
\[
 \partial_\alpha F=D_3V-sy,\quad
 \partial_\alpha\partial_\beta F=xV,\quad
 \partial_\alpha\partial_\gamma F=yV+s(D_3-2y)
\]
且各导数都在源取零时求值。[乘积程序](../src/v20rfseven_prod.py)在选用较短的表示前先清分母，在六个变量的整数多项式环中核对差恒为零。\(J\) 的不同重数仍保留到权重中。取 \(x+y=1\) 后 \(S_3=1,\ S_{12}=z,\ S_7=(1+z)(1+d)/C\)，故可把这些原始支撑放到同一留数系统。组合后的检查点保留所覆盖的全部原支撑及行数。

在无反冲掩码的 \(p=(2,4)\) 中，[按角幂拆分的程序](../src/v20rfseven_bare.py)把每条有理系数分到唯一一组。以 \(m=\sum_i\max(D_i,0)\) 为角分子次数，先分出 \(m\le2\) 和 \(m=3\)。余下 \(m=4\) 的项按 \(D_{02}\ge2,\ D_{02}=1,\ D_{02}=0\) 分为三组。在同一 \(D\) 上的辅助参数常数和导数总在一起计算。各组先独立求解析调节的 Laurent 系数，最后逐幂相加。内存较大时可以按 \(D\) 细分这五组，细分表保存所用输入的 SHA-256 校验值。

Taylor 展开对 \(b\) 的各系数行分别线性。[按行投影](../src/v20rfseven_piece.py)只在局部 Taylor 运算时使用，随后的分部递推含 \(b\) 乘法，必须先恢复所有系数行才可以执行。环境变量 V20RFSEVEN_PIECE 设置每批允许展开的系数个数。其余可选加速包括 V20RFSEVEN_NATIVE=6 对最外一轴调用整数传输，以及 V20RFSEVEN_FOLD=1 在建立传输矩阵前用因子之间的多项式恒等式合并输入。设置不同内存阈值只改变展开方式和检查点大小。

## 组间化简与按色求和

设一条外角负边连到第 0 个探测方向，Schwinger 转移量为 \(L_2\)，原有剩余能量为 \(w_2\)。在 direct 的 \(p=(0,1),J=(13,13)\) 中，\(x_2=w_2+L_2\) 只有非负整数幂，除显式的 \(x_0\) 和 \(L_2\) 外，分母只依赖 \(q=x_0+L_2\)。[先做这条边](../src/v20rfseven_leaf.py)时使用

\[
\begin{aligned}
 &b\int_0^q dx\,x^{j+2b}(q-x)^h(w+q-x)^n\\
 &\qquad =\sum_{i=0}^n\binom ni w^{n-i}
 q^{j+h+i+1+2b}\,
 \frac{b(h+i)!}{(1+j+2b)_{h+i+1}} .
\end{aligned}
\]

这一步保留了原来的轴数归一。约化后用 \(q\) 替换第 0 个能量，剩下的五个变量直接使用单边 \(p=(1)\) 的留数系统。若输入能量最低幂小于零，有限求和就不适用。

对同一支撑的各色输入，将原始 \((I,J,X,D,\rho\text{ 幂},b\text{ 幂})\) 的系数列作有理行化简。只把线性无关列送入[多列积分程序](../src/v20rfseven_vector.py)。例如 direct 和 S、J 分支的 \(p=(2,4)\) 各有三种颜色，系数矩阵秩均为一。由于留数传输与对偶矩阵对这些列都线性，逐阶恢复色分量没有引入关于不同颜色抵消的假设。推送时把各列按 \(b\) 的同一幂交错排列，单次移位的步长即独立列数。多项式部分的约分在扩大下一轴的留数矩阵前完成。末轴如有正实根，按每个色分量检查交点处的对数系数为零。

计数把每条辅助参数的零次幂输入记一次。若同一原始行的 \(\rho\) 一次幂会乘到极点，它的常数贡献仍然包含在结果中。各组分工由[求和程序](../src/v20rfseven_sum.py)从输入的 \(D\) 和 \(J\) 自动判定。

|原生支撑|条数|
|---|---:|
|无负边，或单负边且不含 23|222719|
|仅 23 为负边|48996|
|23 和 02 或 12 共同为负边|30416|
|含 02、12 两条负边的圈|19957|
|其余双边，外掩码仅来自 \(5,7,9\)|57905|
|其余双边，含其他外掩码|15993|
|合计|395986|

按 FFF、FFA、FAA、FFf、FAf、Fff 和 S 的次序，原生输入数为 \(69352,121258,145776,16374,41568,0,1658\)。三个降阶表独立于原生计数。direct、S、J 分别有 \(5085,23569,24365\) 条 \(\rho^0\) 输入。S 和 J 最后要除以各自的[公共分母](../src/v20rfamix_base.py)。若分母为 \(d_0+\rho d_1+O(\rho^2)\)，原结果为 \(A/\rho+B+O(\rho)\)，则报告的留数及常数分别为 \(A/d_0\) 和 \(B/d_0-A d_1/d_0^2\)。

## 复算和适用范围

零阶检验先用 [分组脚本](../src/v20rfseven_rows.py)生成 \(N=0\) 的输入，再对照已完成的角积分表。对 \(N=1\)，常规输入和调节输入分别由分组脚本的参数 1 和 1 --reg 生成。下降表从 [7、13 与 15 共存的输入](../src/v20rfamix_base.py)读取，用 [stock](../src/v20rfseven_mix.py) 单独分组。同源支撑按 \((p,\operatorname{set}J)\) 和颜色写入检查点。单列与多列推送都可从已写出的检查点继续，六轴双负边使用独立的 native_pair 检查点。[最终汇总](../src/v20rfseven_sum.py)的 --native 只收原生项，--mix 则收 direct、S、J 三份下降表。遇到漏组、重复、计数不符或留数不同就会中止汇总。

[逐支撑接口](../src/v20rfseven_sector.py)的 reduce 接收 \(N,p,\operatorname{set}J\) 以及按原始顺序给出的 \((I,J,\mathrm{rows})\) 迭代器。每个颜色返回二元组，第一项是 \(\rho^0\)，第二项是 \(\rho^{-1}\)。对含 23 的支撑和 \(N>0\)，输入应保留 \(\rho\) 幂。若提高 \(N\) 后端点需要更多 Taylor 阶数，程序用
\[
 B_0=1,\qquad
 B_{n+1}=\frac{\alpha-n}{n+1}B_n,\qquad
 \dot B_{n+1}=\frac{(\alpha-n)\dot B_n+\dot\alpha B_n}{n+1}
\]
计算各线性因子的二项式系数及导数，再逐个相乘。这里点表示对 \(\xi\) 求导。带圈部分另见[固定探测器的角积分](v20rfbeam.md)。本节的全量求和目标为 \(N=1\)，未由这些公式声称已经对更高 \(N\) 作完整的实际求和。

[精确检验](../tests/v20rfseven_exact_test.py)覆盖零阶的六个颜色与支撑组合、公共 Gamma 归一、有理分母及一阶导数、五阶以内的端点 Taylor 系数、S 组独立泡图和原生各表的计数。传入 --mix 或 --native 可将保存的最终系数与分表重新求和的结果逐项比较。

复算时从项目根目录执行下面的命令。已有结果会由分组程序读取，末次汇总会重建数字色号分表 `v20rfseven_color0.json` 至 `v20rfseven_color6.json`，逐一核对后再写原生总表。数字色号避免了 Windows 将 FFF 和 FFf 视为同一文件名的问题。复算所需的含圈和两负边森林表见[对应计算](v20rfbeam.md)。

```powershell
$env:OPENBLAS_NUM_THREADS='1'
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
python src/v20rfseven_rows.py 1
python src/v20rfseven_rows.py 1 --reg
python src/v20rfseven_mix.py stock
foreach ($group in 'direct','desc','native','pair','bare') {
    python src/v20rfseven_queue.py $group
    if ($LASTEXITCODE) { throw $group }
}
python src/v20rfseven_sum.py --native
python src/v20rfseven_sum.py --mix
python tests/v20rfseven_exact_test.py --native --mix --projection
```
