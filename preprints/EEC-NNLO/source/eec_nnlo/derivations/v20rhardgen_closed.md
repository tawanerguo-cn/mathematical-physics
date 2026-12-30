# 从局部母函数到整组的一阶递推

本页使用 [双侧母函数](v20rhardgen.md) 的 \(Q\) 归一化，\(b=-\epsilon\)。各组号为 [五体迹输入](../results/v20_RR.jsonl.gz) 的零基顺序。这里的递推已完成旁观能量和质量积分。每个结果限于 \(m=1\) 分支，不包括同一组可能另有的 \(m=2,3\) 项。

## 1　625 号组的精确结果

该组的掩码为 \((13,13,15,15)\)，共有 48 条 \(FA^2\) 迹。记
\[
 A_b=24b^2+25b+8,\qquad D_b=6b^2+9b,\qquad
 {\cal C}(b)=\frac{\Gamma(1+b)^3}{\Gamma(1+3b)}.
\]
固定 \(x\) 的角核 \(Q(x,b)=\sum_{n\ge0} q_n x^n\) 满足
\[
 q_0={\cal C}(b)
 \frac{9(b+1)(2b+3)^2}{40(2b-1)(2b+1)(3b+2)(5b+4)},
\]
\[
 \boxed{\displaystyle
 \frac{q_{n+1}}{q_n}
 =-\frac{(n+3+2b)(n-3b)\,[A_b(n+1)-D_b]}
 {(n+2-2b)(n+6+5b)\,[A_bn-D_b]}.}
 \tag{1}
\]
等式取一般 \(b\)，再按亚纯恒等式延拓。例如 \(n=0\) 的表观零分母先约分。令 \(\theta=x\partial_x\)，整组母函数为
\[
 Q(x,b)=q_0(1-A_b\theta/D_b)
 {}_3F_2\!\left(\begin{matrix}1,3+2b,-3b\\2-2b,6+5b\end{matrix};-x\right).
\]
这一式给出原点邻域的函数及沿 \(x>0\) 的延拓。

### 推导

取 \(r=r_2,\ s=r_3,\ r_4=1,\ E=r+s,\ R=1+E\)，质量参数为 \(t_{13}=z_0-t,\ t_{15}=t\)，其中 \(0<t<z_0\)。直接取零源得
\[
 D=R+Ez_0,\qquad K=D^2[R+(E+xR)t].
\]
全部迹的源微分次数都为二。令 \(\rho=2+b,\ \eta=3+2b\)。对 [母函数式 (1)](v20rhardgen.md) 中的 \(D^\rho K^{-\eta}\) 保留完整源，按两次乘积律求导后再取零源。若某项分母中 \(K\) 的次幂增加 \(a\)，而 \(D^\rho\) 的次幂降低 \(h\)，置 \(c=\eta+a,\ d=2c-\rho+h\)。将测度中的 \((z_0-t)t\) 并入分子，每一项归为
\[
 B(b)\,x^m r^{i+b}s^{j+b}z_0^u t^v R^{4+2b}
 (R+Ez_0)^{-d}[R+(E+xR)t]^{-c}.
 \tag{2}
\]
\(B(b)\) 是有理系数多项式，\(0\le m\le2\)。[分子程序](../src/v20rhardgen625.py) 合并后有 1,151 个单项。令 \(q=n-m\)，\(q<0\) 的项不计。在 \(z_0=t+y\) 后，将 \(z_0^u\) 展成 \(t^{u-l}y^l\)，再依次作 \(y,t,E\) 及 \(r/E\) 的 Beta 积分。记
\[
 T_*=u+v-l+1,\quad C=c+d-l-1,\quad
 g=i+j+2b-u-v,\quad w=c+d-u-v-6-2b .
\]
则单项对 \(q_n\) 的贡献为
\[
\begin{split}
 B(b)(-1)^q\binom ul l!\,
 &\frac{\Gamma(c+q)\Gamma(d-l-1)}{\Gamma(c)\Gamma(d)}
 \frac{\Gamma(T_*+q)\Gamma(C-T_*)}{\Gamma(1+q)\Gamma(C+q)}
 \\
 {}\times&
 \frac{\Gamma(g-q)\Gamma(w-g)}{\Gamma(w-q)}
 \frac{\Gamma(1+b+i)\Gamma(1+b+j)}{\Gamma(2+2b+i+j)} .
\end{split}\tag{3}
\]
非绝对可积分项可先取各个指数一般，再按同一维数参数延拓。令
\[
 B_n^{(s)}=(-1)^n\frac{(1+2b)_n(-3b)_n}
 {(1+(3+s)b)_n(-sb)_n}.
 \tag{4}
\]
每个 Gamma 参数的 \((n,b)\) 斜率固定，因此抽出 \({\cal C}(b)B_n^{(2)}\) 后，式 (3) 只剩有理函数。对 \(n\ge2\)，程序在有理多项式环内通分全部 3,468 项，得到
\[
 \frac{q_n}{{\cal C}(b)B_n^{(2)}}=
 -\frac{3(b+1)(2b+3)(1+5b)_3(n+1+2b)_2(A_bn-D_b)}
 {8(2b+1)^2(3b+2)(n-2b)_2(n+1+5b)_5}.
 \tag{5}
\]
重新只取 \(m\le0\)、\(m\le1\) 的和，各自化简后仍等于 (5) 的相应值。[多项式记录](../results/v20rhardgen625.json) 中三个分式均通过交叉相乘验证。相邻两项取比即得 (1)。

### 有限项的全开角求和

本支在 \(b=0\) 正规。先取 \(q_0=-81/320\)，其余各项为
\[
 q_n=\frac{81(-1)^{n+1}}{2(n+1)(n+3)(n+4)(n+5)},\qquad n\ge1.
\]
于是
\[
 Q(x,0)=\frac{27}{64}-\frac{27}{16}
 \int_0^1\frac{(1-y)^3(1+3y)}{1+xy}\,dy .
\]
在物理卷积中先置 \(u=x/(1+x)\)，将 \((1-u)^{-3}Q(u/(1-u),0)\) 作 Taylor 展开。卷积给第 \(n\) 项乘 \(1/[(n+3)(n+4)(n+5)]\)。以 \(H_j\) 记调和数，有
\[
 [z^n]E_{625,1}(z,0)=
 \frac{9(6H_{n+5}-11)}{64(n+3)}
 -\frac{9(24H_{n+5}-41)}{64(n+4)}
 +\frac{27(12H_{n+5}-19)}{128(n+5)} .
\]
直接求和，定义
\[
 S_j=z^{-j}\left[-\log(1-z)-\sum_{k=1}^{j-1}\frac{z^k}k\right],\qquad
 T_j=z^{-j}\left[\operatorname{Li}_2(z)+\frac12\log^2(1-z)
 -\sum_{k=1}^{j-1}\frac{H_k z^k}k\right]
 +\sum_{i=j+1}^5 \frac{S_j-S_i}{i-j}.
\]
最终有
\[
 \boxed{
 E_{625,1}(z,0)=
 \frac9{64}(6T_3-11S_3-24T_4+41S_4)
 +\frac{27}{128}(12T_5-19S_5) .}
\]
这个函数已含 Born 归一和按 \(dz\) 的测量因子。接近 \(z=0\) 时以系数式计算可避免幂次相消。

## 2　可直接归并的 20 组

通过 [掩码与零源行列式检查](../results/v20rhardgen20.json) 的 20 组共有 17,801 条原始迹。它们在每个颜色上都有
\[
 \boxed{[x^{n-k}] Q_i(x,b)={\cal C}(b)B_n^{(s)}R_i(n,b),\quad
 R_i\in\mathbb Q(n,b),\qquad n\ge4.}                            \tag{6}
\]
\(s=1\) 的组为 3、29、169，余下 17 组为 \(s=2\)。\(n<4\) 直接截掉下文中 \(j>n\) 的项即可。只要 \(R_i\ne0\)，各组各色的相邻比等于 (4) 的相邻比乘 \(R_i(n+1,b)/R_i(n,b)\)。有理根处按交叉相乘的递推或 (6) 取值。

式 (6) 能在求和后保持低阶，原因是掩码 3 的重数只引起整数移位。固定 \(p=n-k\ge4\)，\(B_{p+k}^{(s)}/B_p^{(s)}\) 为有理函数。因此这 20 组加上 [最终截断的 57 组](v20rhardgen.md)，每个颜色都是
\[
 {\cal C}(b)\left[B_p^{(1)}R_1^*(p,b)+B_p^{(2)}R_2^*(p,b)\right].
\]
相邻三项在两个基底上是三个二维有理向量，取二阶子式即给出至多二阶的递推。若三者共线，降到一阶。此处限于所列的 77 组，其余组仍按局部积分核处理。

### 判据与求 \(R_i\) 的有限公式

去掉 3 后，所有掩码只含单条旁观腿或同一对旁观腿 \(P\)。以 \(P\) 外的一条腿为规范。只存在一个同时带两条探测腿的掩码 \(\gamma\)。它的旁观集合是规范腿本身（\(s=1\)），或正好为 \(P\)（\(s=2\)）。具体还要求
\[
 V_0=R\,D\,A_*\,t_\gamma,\qquad A_*\in\{A,B\}.
\]
最后，把每个剩余质量归为一个三位非零掩码 \(\omega\)，第一、二位记录它是否出现于 \(A,B\)，第三位记录是否含 \(P\)。三种含两位的 \(\omega\in\{3,5,6\}\) 至多出现一种。这里的三位标签只用于 Schwinger 积分。

沿用 [源系数模板](../src/v20rthree_fast.py) 展开
\(
 V^n=\sum_{j\le\min(n,|\mu|)}\binom nj V_0^{n-j}(V-V_0)^j.
\)
计算任何一列都只需 \(j\le4\)。分子合并后取一项，令 \(k_I=d_I+\deg_{t_I}\) 并给 \(k_\gamma\) 另加 \(n-j\)。\(R\) 另有幂 \(n-j\)。将分母 \(A,B,D\) 的整数次数记为 \(a_1,a_2,a_3\)，其斜率 \(s_1,s_2,s_3=2,2,1\)。从原始的 \(3-k+n,3-k+n,1+n\) 出发，加上源作用于各分母的次数，再从 \(A_*\) 和 \(D\) 上各减 \(n-j\)。定义
\[
\begin{gathered}
 G_\omega=\sum_{I:\omega(I)=\omega} k_I,\qquad
 Y_\ell=\sum_{I:\mathrm{spec}(I)=\ell}k_I,\quad
 U_j=a_j+s_j b,\quad p_j=U_j-G_{2^{j-1}},\\
 i=1+\deg_{r_{P_1}}-Y_{\{P_1\}},\quad
 j'=1+\deg_{r_{P_2}}-Y_{\{P_2\}},\quad
 h=i+j'-Y_P,\quad
 w=\sum a_l+2k-4-(n-j)-\sum_I k_I .
\end{gathered}
\]
两个单独旁观能量的 Beta 积分给
\[
 \frac{\Gamma(i+b)\Gamma(j'+b)\Gamma(h+2b)\Gamma(w-h+b)}
      {\Gamma(i+j'+2b)\Gamma(w+3b)}.
\]
令 \(\sigma_1,\sigma_2,\sigma_3\) 是 \(A,B,D\) 的 Schwinger 参数。各质量积分给
\(\prod_I\Gamma(k_I)\) 乘 \(\prod_\omega(\sum_{\ell\in\omega}\sigma_\ell)^{-G_\omega}\)，能量依赖已计入上式。积分总尺度后，公共因子为
\[
 \frac{\Gamma(\sum U_j-\sum k_I)\prod_j\Gamma(p_j)}
      {\prod_j\Gamma(U_j)} .
\]
若无双位标签，再除 \(\Gamma(\sum p_j)\)。若有唯一双位标签 \(\omega\)，记 \(p_\omega=\sum_{j\in\omega}p_j\)，则改乘
\[
 \frac{\Gamma(p_\omega-G_\omega)}
 {\Gamma(p_\omega)\Gamma(\sum p_j-G_\omega)} .
\]
该式由 Dirichlet 单纯形上两坐标之和的 Beta 矩直接得到。最后乘源模板中的有理系数、质量阶乘归一、\(\binom nj\) 及原 Taylor 因子
\((-1)^n\Gamma(3-k+n+2b)/[\Gamma(3+2b)\Gamma(1+n)]\)。

每个 Gamma 参数仅为 \(a n+c b+h_0\)，\(h_0\) 为整数。用
\[
 \Gamma(an+cb+h_0)=\Gamma(an+cb+1)(1+an+cb)_{h_0-1}
\]
把所有整数移位换成有限个线性因子的乘除。普通阶乘中，\(k_\gamma\) 的 \(+n\) 与 Taylor 的 \(1+n\) 消去。\(w\) 总含 \(-n\)，\(s=1\) 时 \(w-h\) 含 \(-n\)，\(s=2\) 时则是 \(h\) 含 \(-n\)。剩余的 \(+n\) 斜率来自未被 \(V_0\) 约掉的那条探测分母及 Schwinger 单纯形。合计，计入分子分母符号后所有不随整数移位改变的 Gamma 函数为
\[
 \frac{\Gamma(1+n+2b)\Gamma(1-n+s b)}
      {\Gamma(1+n+(3+s)b)\Gamma(1-n+3b)}
 \frac{\Gamma(1+b)^3\Gamma(1+(3+s)b)}
      {\Gamma(1+2b)\Gamma(1+s b)}.
\]
乘上 \((-1)^n\) 后正好等于 \({\cal C}(b)B_n^{(s)}\)。其余有限乘积在 \(n\ge4\) 对所有模板项都适用。对较小 \(n\)，若先将整数阶乘解析移位，\(\binom nj\) 在 \(n<j\) 上的零点可能被负整数 Gamma 极点抵消。因此要在原始求和阶段移除 \(j>n\)，代码逐一保留这些修正。

### 已执行的整色通分

[通分程序](../src/v20rhardgen8.py) 实际归档了 3、20、29、154、169、536、599、625 号组的全部 14 个非空颜色，共 1,292 条迹。[精确表](../results/v20rhardgen8.json) 中 num、den 的每项为 \(n\) 的次数、\(b\) 的次数和有理系数。init 存需要替换的低阶有理函数。本表只需在 \(n=0\) 替换个别分组。上述 20 组判据和式 (6) 适用于未压缩的 12 组，未将其大规模多项式通分记为完成。保留这一界限是因为 79 号组仅第一色就有 92,734 个合并前单项，直接通分耗时约五分钟，而局部母函数与有理乘积都可绕开这一步。

## 3　从整组递推直接得到角度系数

写 \(R_i=P/D\)。对上面存表的 14 列，\(q_n=[x^{n-k}]Q_i\) 在 \(n\ge2\) 上满足 \(A(n)q_n+B(n-1)q_{n-1}=0\)，其中
\[
 A(t)=(t+(s+3)b)(t-1-s b)P(t-1)D(t),\qquad
 B(t)=(t+1+2b)(t-3b)P(t+1)D(t).
\]
先约去共同的 \(b\) 幂。令 \(\bar A(t)=t(t-1)A(t),\ \bar B(t)=t(t+1)B(t)\)。这一步把最低两阶的非齐次项准确消掉。则 \(f=x^k Q_i\) 满足
\[
 [\bar A(\theta_x)+x\bar B(\theta_x)]f=0 .
\]
取 \(u=x/(1+x)\)，定义 \(g=(1-u)^{-\lambda}f(u/(1-u))\)。此时 \(\theta_x\) 在 \(g\) 上的作用变成 \(T=(1-u)\theta_u-\lambda u\)。代入后
\[
 [(1-u)\bar A(T)+u\bar B(T)]g=0,\qquad
 [u^n]Tg=n g_n-(n-1+\lambda)g_{n-1}.
\]
只需缓存上一阶的 \([u^{n-1}]T^h g\) 向量，先把 \(g_n\) 设为零算一遍，再用对角项 \(\bar A(n)\) 恢复 \(g_n\)。乘 \((\lambda)_n/(\lambda+J)_n\) 及测量归一化即为 [母函数式 (9)](v20rhardgen.md) 的结果。程序从 \(n=8\) 开始递推，以 \(0\le n<8\) 作种子，直接检查了所有 14 列的 \(\bar A(n)|_{b=0}\) 在 \(n\ge8\) 无整数零点。

[固定角程序](../src/v20rhardgen_z.py) 输出 \([z^{p+b}]E_i/(1-z)^b\)，保留全部 Laurent 幂直到指定阶。公共因子 \((1-z)^b\) 应在汇总以后展开。对固定 Laurent 精度，逐次更新的域运算数和工作向量长度与角度次数无关。[独立检查](../results/v20rhardgen_z.json) 在全部 14 列上递推到 \(n=160\)，其中各取 21 个阶次，逐列比较原三角变换的七个 Laurent 系数，共 2,058 个系数精确相符。625 号还用这一整组算法与第 1 节的独立 Beta 消元比较有理多项式恒等式。

[轮廓和全角复核](../results/v20rhardgen_contour.json) 对 625 号组在 \(n=0,1\) 验到 \(b^1\)，在 \(n=2,3,4\) 验到 \(b^0\)，与原始正射线算法逐项相等。开角二重对数式在 \(z=0.02,0.35,0.75,0.98\) 与直接积分的最大绝对差小于 \(5\times10^{-68}\)。这些数字是数值交叉检查。

在专题目录单进程运行下列命令。前两条 Python 命令分别生成 20 组的判据表和 8 组已压缩表。最后两条查询 29 号组第零色直到 \(p=100\) 的各阶。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python src/v20rhardgen8.py --catalog
python src/v20rhardgen8.py
python tests/v20rhardgen_zcheck.py
python src/v20rhardgen_seq.py 29 0 100
python src/v20rhardgen_z.py 29 0 100
~~~
