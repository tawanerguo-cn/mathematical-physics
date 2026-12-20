# 含 \(Q_{023}\) 与 \(Q_{0123}\) 的四粒子项

这里固定测量对 01，取 \(I=(13,15),(13,15,15)\)。负角边按 \(02,03,12,13,23\) 从 0 编号。边集 \(034,124\) 由独立回路表处理。采用 [四粒子角幂](v20rfour.md) 的 \(b=-\epsilon\) 和 \(K\) 规范，开角谱在 \(z^{N-1+3b}\) 前的系数为 \(K/16\)。

**本节的 \(N=1\) 系数已全部求到 \(b^0\)。** [原生解析表](../results/v20rfthirteen_rows.json) 有 247 个拓扑、867 个颜色单位和 396962 条分子记录。[后代表](../results/v20rfthirteen_children.json) 单列 \(I=(7,13,15^k)\) 降阶后落在本节的 27 个拓扑、91 个颜色单位和 28753 条记录。下表只列原生项的两个最高极点。[汇总](../results/v20rfthirteen_summary.json) 中的 native、S、J、direct 四表给出各自到常数项的精确和。颜色 S 与后代标签 S 是两种不同的索引。

|颜色|颜色单位|原始行数|\([b^{-4}]K\)|\([b^{-3}]K\)|
|---|---:|---:|---:|---:|
|FFF|221|69533|\(128/15\)|\(147628/225-224\pi^2/3\)|
|FFA|230|122026|\(-3/5\)|\(-709769/900+238\pi^2/3\)|
|FAA|228|145366|\(209/48\)|\(-38411753/100800+94\pi^2/3\)|
|FFf|42|17073|0|\(128/45\)|
|FAf|109|41306|0|\(667567/3150-20\pi^2\)|
|S|37|1658|0|\(1/300\)|

[原生输入](../results/v20rfthirteen_inputs.jsonl.gz) 的每一行为 [原始编号、I、p、J、分子记录]，原始编号是 group_rows(1) 从 0 起的序号。文件行号从 0 起，作为原生解析表的键。每个单位的完整索引为 \((I,p,J,c)\)。两张解析表中 b 字典按整数幂给对应的 \(K\)，至 \(b^0\) 未列幂为零。后代表使用独立的 tag:p:J 索引，且每个后代已除以生成程序中相应的 [公共分母](../src/v20rfamix_base.py)。

## 任意角幂的有理级数

[源微分公式](v20jetray.md) 可直接给出全族共用的系数算法。令 \(n=|I|,\ a=n-\sum_i D_i\)，其中 D 是含正次分子的五个角幂。
固定 \(x_1=1\)，用 \(x_0,x_2,x_3\)、簇 13 的 Schwinger 比 u、负角边的 Schwinger 比 \(\alpha_j\) 作 \(d=4+|p|\) 个正变量 \(t\)。记 \(P=(U,F,\Sigma,S_{m_1},\ldots,S_{m_r})\)，其中 U 和 F 见 [两行列式](../src/v20jetr.py)，m 遍历 J 的不同掩码。令
\[
 \sigma=2n+|J|-\sum X_i-5,\qquad
 h=(-3,2,-8,0,\ldots,0),\qquad
 g=(4,1,1,0,\ldots,0).
\]
在对数测度 \(\prod_\ell dt_\ell/t_\ell\) 中，初始单项指数为
\[
 e_i=X_i+1+(4-a)\mathbf1_{i=0}
       -\sum_{j:\ i\in{\rm edge}_j}D_j,\qquad
 e_u=1,\qquad e_{\alpha_j}=-D_j.
\]
对每个正角幂执行 \(-\partial_{\alpha_i}\)，使其作用于 \(U^{a-3-3b}F^{2-a+2b}\)，再将相应源置零。按导数落入 U 和 F 的次数 l 和 m 分类，合并导数产生的多项式分子。其幂向量为
\[
 M=(a-3-l,\ 2-a-m,\ -5+\sigma,\ -{\rm mult}_J(m_1),\ldots,-{\rm mult}_J(m_r)).
\]
每个分子单项 \(t^u\) 给出 \(t^{e+u+gb}\prod_i P_i^{M_i+h_i b}\)。相应的有理系数还包括原始 \(b^j\) 行权、导数的下降阶乘、\(1/\prod_{j\in p}(-D_j-1)!\) 及
\[
 G_a(b)=b(1+2b)\Gamma(a-2-2b)/\Gamma(1-2b).
\]
负整平移用 \(G_a=G_{a+1}/(a-2-2b)\) 延拓。这个公式只需改变 σ 和实输入行，重复 S 分母直接保留重数。

[级数程序](../src/v20rfthirteen_fan.py) 以 P 的共同 Newton 扇作整数拉锥剖分。设一个满维单纯锥的本原生成元按行组成 R，\(L_{ji}=\min_w(Rw)_j\) 取 \(P_i\) 支撑上的最小值。置 \(t_k=\prod_j q_j^{R_{jk}}\)，\(0<q_j<1\)。令
\[
 m=R(e+u)+LM,\quad s=Rg+Lh,\quad
 H_i=q^{-L_i}P_i(t),\quad C_i=P_i(1),\quad B_i=1-H_i/C_i.
\]
每个 \(H_i\) 都有正整常数项且其余系数非负，故 \(0\le B_i\le 1-1/C_i<1\)。令
\[
 \sum_{\ell,w} a_{\ell,w}(b)\tau^\ell q^w
  =\prod_i(1-\tau B_i)^{M_i+h_i b}.
\]
于是当前单项的积分乘 \(b^d\) 等于
\[
 |\det R|\prod_i C_i^{M_i+h_i b}
 \sum_{\ell\ge0}\left(\sum_w a_{\ell,w}(b)
       \prod_{j=1}^d\frac{b}{m_j+w_j+s_j b}\right).
\]
括号内是有限有理和，必须先按同一 \(\ell\) 合并。对每一条非正整幂轴先在零点减到足够阶的 Taylor 多项式，补回解析原函数。由于 \(B_i\) 在闭立方体上的上确界严格小于 1，存在 \(R_0>1\) 使被积核和有限阶 q 导数在 \(|\tau|\le R_0\) 一致解析。Cauchy 估计保证减项前后的 \(\ell\) 级数按组几何收敛。若 m 非正且 s 为零，须保留 [角幂原式](v20rfour.md) 中的共同解析调节直到抵消完成。[原始坐标核验表](../results/v20rfthirteen_fan.json) 对本节 \(N=1\) 两种来源共验证 4758 条射线与 42565 个单纯锥，未发现这种未调节项。其他 N 需要重新运行相同检验。

对需要调节的 N，可令 \(\rho=\delta b\)。在正角边源导数前令 \(a\mapsto a+\rho\)，令 \(\Sigma\) 的幂另加 \(2\rho\)。对应的每条射线斜率为
\[
 s_j+\delta(-R_{j0}+L_{jU}-L_{jF}+2L_{j\Sigma}).
\]
若 \(m_j+w_j=s_j=0\) 且括号非零，只增添一个 \(\delta^{-1}\)。总质量原有 \(k=n-1\) 份，径向 Gamma 和规范因子合起来应改成
\[
 \frac{8e^{-3\gamma_E b}}{(1+b)b^{d+1}}
 \frac{\Gamma(1-2b+\rho)}{\Gamma(1+b)\Gamma(1+\rho)}
 \frac{b\Gamma(a-2-2b+\rho)}{\Gamma(1-2b+\rho)}
 \frac{\Gamma(1+\rho)}{\Gamma(k+\rho)} .
\]
这里右边的 a 取未平移值。后两比值由整数平移化成有理级数。逐项保留 \(\delta\) 到 d 阶，合并同一调节下的各分支并检查负次幂消失，再取常数项。若括号也为零，可先在每条独立的对数测度上加入一般位置的幂移位，并在合并后撤去。该扩展说明如何处理可能的共振，当前程序的有限级数求值只接受已经通过零斜率检查的输入。

无调节时在 \(G_a\) 以外再乘
\[
 \frac{8e^{-3\gamma_E b}\Gamma(1-2b)}
 {b^{d+1}(1+b)(1+2b)\Gamma(1+b)} .
\]
因此提取至 \(b^0\) 只用有理和的 \(b^0,\ldots,b^{d+1}\) 系数。[级数程序](../src/v20rfthirteen_fan.py) 的 nth(N) 从原始迹生成相应角幂的分组。用 audit_group(key,group) 检查未调节射线，再把单一颜色的记录传给 partial(key,data,lmax) 取得有限部分和。截断值未当作精确 zeta 系数使用。

对单个颜色单位，可以在所有锥上先界定可能出现的最低 Laurent 幂。[按幂取系数的程序](../src/v20rfthirteen_powers.py) 给每条射线计算 m 的下界 \(\underline m_j\)。这里对源导数生成的多项式逐条射线取支撑最小值，再对落在 U 与 F 上的各类分拆取最小值。设 \(\nu\) 是行权、径向 Gamma 和下降阶乘的总 b 阶下界。若 \(\underline m_j>0\)，由于 \(w_j\ge0\)，轴因子 \(b/(m_j+w_j+s_j b)\) 至少一次消失。因此该行在一个满维锥上的 Laurent 幂均不小于
\[
 \nu-1-\#\{j\in{\rm cone}\mid \underline m_j\le0\}.
\]
对所有原始行和锥取最小值即为该颜色单位的下界。它允许取到下界的项相消。程序把这一判据逐单位用于有限对数结果。设 row 是前文的键，c 是颜色号，i 是 Laurent 幂，则组中第 \(\ell\) 阶有理和及其规范因子在该幂的贡献由下式精确给出。

~~~python
from v20rfthirteen_powers import shell
term = shell(row, c, ell)[i]
~~~

对 \(\ell=0,1,\ldots\) 作和即为该系数。这里三个后代标签的规范因子已经包括相应的公共分母。对更高的角幂，在确认射线斜率后也可以使用同一算法。

**本节的 958 个颜色单位均不含五阶及更高阶极点。** [幂次表](../results/v20rfthirteen_powers.json) 的 raywise 一栏用上式先排除 878 个单位。其余 80 个单位的初步下界是 \(-5\)。在 [第二次取界](../src/v20rfthirteen_poles.py) 时，保留同一个分子单项在锥内各条射线上的联合赋值。先合并幂向量 M、分子指数和 b 幂都相同的项，再仅对仍可能达到 \(-5\) 的项通分。具体而言，对固定的 b 幂，令 \(M^{\min}\) 为各个 M 的逐分量最小值，将 \(\prod_i P_i^{M_i-M^{\min}_i}\) 乘入分子多项式。重新按分子支撑取界，再排除 79 个单位。这个化简使用了原始核中多项式的关系，结论针对完整级数之和。lower 一栏记录此时的界。余下的唯一候选是第 48 组颜色 2，直接由 [双邻点投影](../results/v20rfthirteen_moments_48.json) 得到首项 \(+1/(6b^4)\)。因此五阶极点的排除无需借用其他层次的切口或颜色求和。

## 有限对数递推

[主程序](../src/v20rfthirteen.py) 用 [森林算法](v20jthirteen.md) 将上式化到多重 zeta 值。把缺席 023 的腿 1 重标度后，\(\Sigma\) 变为 \(E=x+(1+u)y+r+s\)，其中能量已含相应叶子的转移量。齐次校正为 \(E^\sigma\)。其余因子中 \(1+u\) 的次数由同一齐次性抵消 σ，仍为 \(3-n+X_1+2b\)。当叶边阶数 \(k>2\) 时，从二重叶边再乘 \((zL/w)^{k-2}/(k-1)!\)，叶子矩用真实的 k。对于不需要额外面项的正坐标，优先作下列积分。

* 若两变量仅经和及各自幂出现，[Beta 递推](../src/v20rfthirteen_beta.py) 把它们写成和与比例，直接积掉比例。移走 \(\Gamma(1+h b)\Gamma(1+g b)/\Gamma(1+(h+g)b)\) 后，\(b\,\mathrm B(m+hb,n+gb)\) 是有理级数。最后将这一个共同 Gamma 商恢复。
* 若负边只有 23，[独立径向程序](../src/v20rfthirteen_pair.py) 用两个高斯对的重心差、相对向量 01 和 23。三个向量相互独立，方差参数依次是 \(\Sigma/[(x+y)(r+s)]\)、\((x+y)/(xy)\)、\((r+s)/(rs)\)。两条相对向量的 Gamma 形状为 \(a-2-2b,\ 1+b-k\)。令 \(Z=x+y,V=r+s\)，则角距离中 01 向量的系数为 \(y/Z,-x/Z\)，23 向量的系数为 \(-s/V,r/V\)。对每个 Wick 环的向量标记求和，分别乘以两个径向形状的上升阶乘比，直接去掉一条正半轴。
* 外部线 7 可用 [固定两测量腿精度](../src/v20rfthirteen_axes.py)。将父能量和传递量换成它们的和与比例，规范取第二个测量腿精度为 1。两条剩余叶精度再乘 \(1+x\)，雅可比为 \((1+x)^2\)。


## 两个角分母连到同一未测量腿

对于 \(p=(0,2),(1,3)\)，必要时交换未测量腿，使双邻点为 3。沿用 [三角角图](v20jtri.md) 的 \(v,r,y,z=vy,Q_0=1-z\) 与 \(q=w/(z+Q_0w)\)。令 \(H=5-\sigma,\ m=3+X_1-n\)。能量换元为
\[
 (\xi_0,\xi_1,\xi_2,\xi_3)\propto(vx,vy/w,1-v,vr),\qquad x+y+r=1.
\]
在除去 J 的各个能量和以及做 w 积分之前，v 的幂为
\[
 6b+7+X_0+X_1+X_3-n=6b+2+n+|J|-X_2-\sigma .
\]
这里 \(v^2\) 来自换元，\(v^{5+6b+X_0+X_1+X_3}\) 来自三条腿的能量权，\(v^{-n}\) 来自质量分母。代码从左式直接求幂，并用右式复核。将 \(\sum_i\xi_i/\sum_i\xi_i=1\) 插入原式时，分子的每一项使一个 \(X_i\) 加 1，同时使 H 加 1。程序在有理内点检验插入前后各角函数、各 w 基函数前的系数至六阶一致。该项检查覆盖零条、一条和两条相同的移动外分母。

不含腿 1 的外分母不改变 w 积分。含腿 1 的相同外分母若有 t 份，每份为 \(1/q-A\)。其中 \(A_6=1-v(1-x),A_7=1-v\) 的下标按交换前计。设
\(\mathcal B=z^{-2b}q^{6b}(1-Q_0q)^{2b}\)。
[双邻点程序](../src/v20rfthirteen_tri.py) 计算
\[
 z^{-1-m}b\int_0^1 \mathcal B
 q^{H-2-m+t}(1-Q_0q)^m(1-Aq)^{-t}\,dq.
\]
对 \(m\ge0\)，展开整数次幂后只需矩
\(F_{dt}=b\int_0^1 \mathcal B q^d(1-Aq)^{-t}dq\)。
\(F_{d0}=U_{d+1}\)，\(F_{01}=-R/(4A)\) 沿用原来的三个基函数 \(1,T,R\)。若 \(d,t>0\)，则 \(A F_{dt}=F_{d-1,t}-F_{d-1,t-1}\)。对重复外分母，将 \(\mathcal Bq(1-Q_0q)/(1-Aq)\) 的全导数积分，得到
\[
 (Q_0-A) F_{02}
 =-\frac{b z A}{1-A}+(6b A-8b Q_0)F_{01}
       +(1+8b)Q_0 F_{10}.
\]
无移动外分母且 \(m=-1\) 时，取 \(A=Q_0,\ R=(1-6T)/2\)。在最外层角积分，三个距离平方因子的角平均可由其零阶乘积、单对向量收缩两种情况直接相加。若径向分子次数为 n，需要保留 \(\Gamma(-1-b)\)，由 \(\Gamma(-b)=(-1-b)\Gamma(-1-b)\) 恢复。余下角积分的指数可低至 \(S^{1+b}\)，先用 \(S=xy+xrD+yrE\) 消去这个额外的 S。单一角分母且指数 \(S^b\) 时将 \(k=1\) 的递推反解。分部积分的末端仍保留 [零特征空间导数项](v20jtri.md)，并检验原始行向量投影为零。

重叠的外分母 6 与 7 可按 \(S_7-S_6=x_0\) 部分分式展开。\(p=(0,1,3)\) 的额外叶子也可用 [径向源](v20jetF13_triangle.md) 处理。[相应实现](../src/v20rfthirteen_triple.py) 把原有 \(E^{-5}\) 改成 \(E^{-5+\sigma}\)，并保留全部 \(S_{13}\) 重数。不同拓扑都可以使用上文的 Newton 扇级数。

### \(S_{14}\) 的移动极点

在双邻点图中，\(S_{14}=1/q-vx\)，故 \(A_{14}=vx\)。对同时含 \(S_6\) 和 \(S_{14}\) 的项，先用两者的差分解。一般设 \(Y=X+Z\)，[拆分程序](../src/v20rfthirteen_split.py) 使用
\[
\frac1{X^m Y^n}=
\sum_{i=1}^m\frac{(-1)^{m-i}\binom{m+n-i-1}{n-1}}{X^i Z^{m+n-i}}
+\sum_{i=1}^n\frac{(-1)^m\binom{m+n-i-1}{m-1}}{Y^i Z^{m+n-i}} .
\]
这里 Z 是单条腿的能量，分解时同时下降相应的能量幂，故 \(\sigma\) 不变。

由 \(R=-4A F_{01}\) 与上面的二重极点公式可得任意 A 的对数系统
\[
 \frac{dR}{b}
 =(1-6T)d\log Q_0 -2R\,d\log z -8R\,d\log A
  +(-1+6T+2R)d\log(Q_0-A)+4d\log(1-A).
\]
为了使正区间内的附加字母只在最后一轴出现，[正半轴程序](../src/v20rfthirteen_mv.py) 在做完 w 积分后改用
\[
 t=\frac{v}{1-v},\quad s=\frac r{x+y},\quad u=\frac xy ,
 \qquad
 dv\,dr\,dy=\frac{dt\,ds\,du}{(1+t)^2(1+s)^3(1+u)^2}.
\]
将 \(v^{6b}(1-v)^b(1,T,R)\) 与四个角函数作张量积。按 \(t,s,u\) 依次积分时，初值取这三个变量依次趋零的正规化常数。对于 \(A=vx\)，R 在 v 为零处消失。对于 \(A_6,A_7\)，最后 \(A\) 与 \(Q_0\) 之差相对 \(1-Q_0\) 趋零，故正规化初值为 \((1-6T_0)/2\)，其中
\[
 T_0=-\frac12+\frac{2\Gamma(1+6b)\Gamma(1+2b)}{3\Gamma(1+8b)} .
\]
取角函数的同一极限，相当于先取 \(r/(1-y)\to0\)，再令 \(y\to1\)。据此角初值为
\((1,1,1,2\Gamma(1+b)^2\Gamma(1-b)^2/[\Gamma(1+2b)\Gamma(1-2b)])\)。
末轴 \(u=1\) 的字母来自 x 与 y 相等时的根碰撞，须在收缩后检验所有过点留数为零。

[独立插入检验](../tests/v20rfthirteen_mv_test.py) 取 210 组颜色 4 原有的 57 条 \(S_{13}^{-2}\) 行，先用以 y 为末轴的三角图求值。随后插入 \(S_{14}/S_{14}\)，将分子展开成 171 条记录，用上述三条正半轴重算。[比较结果](../results/v20rfthirteen_mv_test.log) 包括 30 个过点检验，全部 Laurent 系数到常数项精确相同。两种实现共用 w 矩与角函数降阶。

### 一条角边的降维

若负角边只有 03 或 13，仍以 3 为邻点。若只有 02 或 12，则先交换 2 与 3。此时 [角函数递推](../src/v20rfbeam_core.py) 中只需要无角分母和相应的单角分母两个基函数，二者在微分下封闭，正半轴系统的初始维数因此为 4 或 6。对掩码 6 和 7，要区分交换前的两种位置。下表给出 \(S_j=1/q-A_j\) 中的 A 以及正半轴参数 s、u。首轴始终取 \(t=v/(1-v)\)。

|原始角边|掩码|A|s|u|
|---|---|---|---|---|
|02、12|6|\(1-v(1-x)\)|\(r/(x+y)\)|\(x/y\)|
|02、12|7|\(1-v\)|\(r/(x+y)\)|\(x/y\)|
|03|6|\(v(1-y)\)|\(r/x\)|\((x+r)/y\)|
|03|7|\(vr\)|\((y+r)/x\)|\(r/y\)|
|03|3|\(1-v(x+y)\)|\(r/(x+y)\)|\(x/y\)|
|全部|14|\(vx\)|\(r/(x+y)\)|\(x/y\)|

第三、四行的绝对雅可比分别为 \(u/[(1+t)^2(1+s)^2(1+u)^3]\) 和 \(s/[(1+t)^2(1+s)^3(1+u)^2]\)。第四行按字典序先趋 \(x=1\)，再趋 \(r/(1-x)=0\)，与原来角极限交换 x 和 y，两个保留的角初值仍为 1。表中正比于 v 的 A 均给 \(R_0=0\)。掩码 5 与 12 对 03 图的能量和分别为 \(1-v(1-x)\)、\(1-v(x+y)\)，不依赖 w。

若部分分式使 \(m=-1\)，同时仍有移动外分母，记
\[
G_{dt}=b\int_0^1\frac{\mathcal B q^d\,dq}{(1-Q_0q)(1-Aq)^t}.
\]
则 \((Q_0-A)G_{dt}=Q_0G_{d,t-1}-A F_{dt}\)，起点是 \(G_{d0}=F_{d1}|_{A=Q_0}\)。[对照检验](../tests/v20rfthirteen_single_test.py) 在 18、96、221 组颜色 0 上对照独立高斯叶子消元，又在 208 组颜色 0 的 139 行分别插入 \(S_6/S_6\)、\(S_7/S_7\)，展开为 278 行和 417 行。[五次结果](../results/v20rfthirteen_single_test.log) 在 \(b^0\) 及以前逐阶相同。

### 角边 03 与 12

对于两条独立的叶边，[12 转移程序](../src/v20rfthirteen_transfer.py) 保留 03 的角函数。其输入是 \(n=2\) 的 \(D_{03}^{-1}D_{12}^{-1}D_{02}^iD_{23}^j\)，其中 \(i+j\le2\)。写 \(L_a=D_{2a}-D_{12}\)（\(a=0,3\)）。把 \(D_{02}^iD_{23}^j-L_0^iL_3^j\) 除以 \(D_{12}\) 只产生多项式，交给单角边公式。剩余的 \(L_0,L_3\) 对横向向量 \(p_2\) 至多一次。

设换元后的四个能量为 \(A,B,C,D\)，和为 1。将 \(D_{12}^{-1}Q^{-n}\) 合并为 \(n\int_0^\infty d\tau\,(Q+\tau D_{12})^{-n-1}\)。作替换
\[
 L=\frac{C\tau}{C+\tau},\qquad \rho_2=C-L,\qquad v=1-\rho_2,\qquad
 (A,B,D,L)=(vx,vyU,vr,vy(1-U)).
\]
这里 \(x+y+r=1,\ 0<U<1\)。\(\rho_2\) 只是剩余能量。关于 \(p_2\) 的二次式为
\[
 Q+\tau D_{12}=vS+\frac{C^2v}{\rho_2}|p_2-M|^2,\quad
 M=\frac{\rho_2(y\hat e+rp_3)+L\hat e}{C},\quad
 d\tau=\frac{C^2}{\rho_2^2}\,dL.
\]
径向矩 \(|p_2-M|^{2l}\) 对应的因子为
\[
 (h)_l\frac{\Gamma(n-b-l)}{\Gamma(n)}\,
 C^{-2b-2l}\rho_2^{b-1+l}v^{-n-1}S^{b-n+l}.
\]
在 M 处，\(CL_0=\rho_2[y-x+r(D_{03}-D_{13})]+L\)，
\(CL_3=\rho_2[x(D_{03}-1)+(y-r)D_{13}]+L D_{13}\)。
两项的线性部分相乘时，角平均再给 \((D_{1a}+D_{1b}-D_{ab})|p_2-M|^2/h\)。因此 C 的剩余幂是 \(X_2+1-i-j\)，本批逐行非负，可直接展开。

能量雅可比 \(v^3 y\) 使 v 的幂仍为 \(7+X_0+X_1+X_3-n+6b\)，并多出 \(yU^{2+X_1+2b}\)。此时 \(z=vyU\)，三个移动外分母的 A 分别为 \(v(1-y),vr,vx\)，均与 U 无关。先沿 \(U/(1-U)\) 推前，再用上节的 \(t,s,u\)。新增对数积分的一份 b 由径向归一中的 \(b\Gamma(n-b-l)/\Gamma(1-b)\) 抵消，故仍按六阶计算。

例如 [第 209 组的对照](../results/v20rfthirteen_transfer_test.log) 只取颜色 0 的 123 行。用四条正半轴及单角边余项得到的结果，与独立高斯叶子消元在全部 Laurent 幂上相同。该对照中 \(J=(13,13)\)，用 \(Q_0^{-2}\) 代替移动外分母。

若选中的外腿连到测量腿 0，[直接转移至 0](../src/v20rfthirteen_tzero.py) 将上面高斯配方中的 x、y 及 \(D_{03},D_{13}\) 互换，令 \(A=vxU\)，\(L=vx(1-U)\)，保持 \(B=vy\)。此时 \(z=vy\) 不随 U 变化。在掩码对 U 无依赖的分支中，乘 \(L^m\) 的项可先做
\[
  \int_0^1 U^{2+X_0+2b}(1-U)^m\,dU
    =\frac{m!}{(3+X_0+2b)_{m+1}} .
\]
具体地，对于 02 和 03 两条负角边，掩码 5 或 7 时转移 02，掩码 6 时交换未测量腿再转移原来的 03。对于 03 和 12、掩码 6，也可用后一种选择。若拆外分母产生负的 C 次幂，则仍使用转移 12 的四轴公式。

转移至 0 时，\(L_1=D_{12}-D_{02}\)、\(L_3=D_{23}-D_{02}\)。把若干个线性部分两两配对，每对给 \(D_{0a}+D_{0b}-D_{ab}\)，平均系数 \(1/(h)_l\) 抵消径向矩中的 \((h)_l\)。于是 \(l\) 对时的有理归一恰为 \(b(1-b)_{n-l-1}/h\)，此处 \(n>l\)。余下角分母为 03、13 两条时，这一过程仍可直接使用，只需将两个角基函数扩充回四个。转移原 02 可处理 \(p=(0,1,3)\) 的空掩码及掩码 5、13。转移原 03 可处理 \(p=(0,1,2)\) 的掩码 6。

[叶子转移对照](../results/v20rfthirteen_zero.log) 还含 35、153、68 三组的颜色 0，与高斯消元所得的各阶系数均相同。它们的外分母分别是 \(S_5,S_7^2,S_5S_7^2\)。[带额外叶子的三角图](../results/v20rfthirteen_extra.log) 中，第 206 组的四种颜色经过这一路线重算，也与六条半轴的高斯消元各阶相同。由此可直接计算 87、3、36、193、237 五组。

### 将 12 转移量的积分直接做完

[原函数程序](../src/v20rfthirteen_primitive.py) 用于 \(p=(1,2)\) 中的 \(S_6,S_7,S_{14}\) 及其重复极点分支。记 \(a=vy,\ z=aU\)，将 w 矩含外因子的结果写作
\[
 W_m(a)=a^{-1-m-2b}\,b\int_0^1
 \frac{q^{H-2-m+t+6b}(1-q+aq)^{m+2b}}{(1-Aq)^t}\,dq .
\]
\(\widehat W_m(a)\) 只将分子括号内的 \(1-q+aq\) 改成 \(1-q\)，外面的 a 幂不变。因为 \(n=2\)，故 \(2+X_1=m+1\)。能量权的 U 幂和 \(W_m(aU)\) 外面的 U 幂恰好抵消。设 r 是分子中的 \(1-U\) 的次数，\(M=m+r+1\)。把 \(1-q+aUq\) 选为积分变量，原函数的上、下限分别给出
\[
 \int_0^1 U^{m+1+2b}(1-U)^r W_m(aU)\,dU
  =c_0 W_M(a)-\sum_{k=0}^r c_k\widehat W_{M-k}(a),
 \qquad c_k=\frac{r!}{k!(1+m+2b)_{r-k+1}} .
\]
该等式先在绝对收敛区域成立，再按 b 延拓。程序按 [有限二项式和](../tests/v20rfthirteen_primitive_test.py) 检查 \(c_k\)，并因少用一条对数积分轴而恢复一份 b。

下限只保留 \(\widehat T,\widehat R\) 两个 w 基函数。由于端点 \(q=1\) 的边界项在 \(\Re b>0\) 时为零，将原递推中的 \(Q_0\) 置 1 并去掉常数基函数即可。所需的联络为
\[
 \frac{d\widehat T}{b}=-2\widehat T\,d\log a,\qquad
 \frac{d\widehat R}{b}=-2\widehat R\,d\log a-8\widehat R\,d\log A
 +(6\widehat T+2\widehat R)\,d\log(1-A).
\]
在三种 A 均随 v 趋零的坐标中，正规化初值为 \((T_0+1/2,0)\)。整数幂中的 a 也等于 \(vy\)，无需再添加一条坐标。

在第 157 和 227 组的颜色 0 上，[三轴原函数与四轴结果](../results/v20rfthirteen_primitive.log) 逐阶相同。第 37 组先交换两条未测量腿，原来的 \(S_5\) 即 \(v(1-y)\)。它与 U 无关，故上式可取 \(t=0\)，此时下限只需 \(\widehat T\)。二重的角分母由 [角矩降阶](../src/v20rfbeam_core.py) 中的拉普拉斯恒等式移去一重。三次线性分子的 Wick 配对也按转移至 0 时的同一规则求和。

[固定外分母检验](../tests/v20rfthirteen_fixed_test.py) 分别取第 37 组中一条具有二重角分母及三次分子的记录，以及第 46 组具有二重 \(S_5\) 分母的颜色 3 共 66 行。两例都与星形高斯消元[逐阶相同](../results/v20rfthirteen_fixed_test.log)。

### 角边 23 的转移

对于包含 23 的链，必要时交换两个未测量腿，使 2 为最外的叶子。换元改为
\[
 (A,B,D,L)=(vx,vy,vrU,vr(1-U)),\qquad C=1-v+L .
\]
此时 \(z=vy\) 不变。用 \(D_{a2}-D_{23}\) 代替正幂中的 \(D_{a2}\)，余项将 23 消掉，交给单角边矩。外点的 Gaussian 均值改为 \(M=(\rho_2(y\hat e+rp_3)+Lp_3)/C\)。在此均值处，
\[
 \begin{aligned}
 C(D_{02}-D_{23})&=\rho_2[(r-x)D_{03}+y(1-D_{13})]+L D_{03},\\
 C(D_{12}-D_{23})&=\rho_2[(r-y)D_{13}+x(1-D_{03})]+L D_{13}.
 \end{aligned}
\]
两两配对的系数为 \(D_{a3}+D_{b3}-D_{ab}\)，能量雅可比为 \(v^3r\)。设两个正幂是 i、j，剩下 \(C^\gamma\) 的指数为 \(\gamma=X_2+1-i-j\)。记 \(m\) 为 L 的次数，能量分数的权为 \(U^{k+2b}(1-U)^m\)，其中 \(k=X_3+1\)。

[02、23 链](../src/v20rfthirteen_chain.py) 的原始 \(S_5=v(x+rU)\)。[13、23 链](../src/v20rfthirteen_chain3.py) 的原始 \(S_5=1-vy-vrU\)，而 \(S_{14}=1/q-vx\) 与 U 无关。若 \(\gamma\ge0\) 就展开 C 的整数幂。若 \(\gamma=-1\)，则保留 \(C^{-1}=(1-v+vr-vrU)^{-1}\)。它与 \(S_5^{-t}\) 同时出现时，先按 \(S_5-C=vx\) 拆分。

于是 U 轴只需普通 Beta 函数及至多二重的线性分母。对 \(A_0+B_0U\) 定义
\[
 B(s)=b\int_0^1\frac{U^{2b-1}\,dU}{1+sU},\qquad s=B_0/A_0,\qquad
 I_k=b\int_0^1\frac{U^{k+2b}\,dU}{A_0+B_0U}.
\]
由积分内的恒等式及一次分部积分，
\[
 I_{-1}=\frac{B(s)}{A_0},\qquad
 B_0I_k=\frac{b}{k+2b}-A_0I_{k-1},\qquad
 b\int_0^1\frac{U^{k+2b}\,dU}{(A_0+B_0U)^2}
 =\frac{b}{A_0(A_0+B_0)}-\frac{k+2b}{A_0}I_k .
\]
这里第二式从 \(k=0\) 开始，先把 \(b/(2b)\) 化成 \(1/2\)。利用
\[
 \frac{dB(s)}b=d\log\frac{s}{1+s}-2B(s)d\log s,\qquad B(0)=\frac12
\]
即可把 \(1,B(s)\) 与原来的三轴联络作张量积。参数 \(s<0\) 时 \(d\log s\) 表示 \(ds/s\)，全程取实积分支。积分中若在无穷远出现零特征值，保留该端点的有限项。

对第 8 组的颜色 0 交换未测量腿，再乘 \(S_5/S_5\)，将原先 362 行展开为 724 行。[23 轴的插入检验](../tests/v20rfthirteen_chain_test.py) 把新的 \(B(s)\) 积分结果与原分母链的高斯积分作[逐幂比较](../results/v20rfthirteen_chain_test.log)，从最低幂到常数项均一致。同一检验还取第 50、232 组的颜色 0，分别含 \(S_5^{-2}\) 和 \(S_{14}^{-2}\)，用传递量及能量比坐标重算。两组的 137 行和 43 行都含有 \(\gamma=-1\) 的项，均与 \(B(s)\) 公式逐阶相同。

对 12、23 链，原始 \(S_6,S_7\) 依赖 U 与 w 两个变量。在 [保留 U 的积分](../src/v20rfthirteen_moving.py) 中，令
\[
 A_6(U)=Q_0-vrU,\qquad A_7(U)=1-v+vr(1-U).
\]
沿用单角边的 w 矩，先沿 \(U/(1-U)\) 积分，再用 \(t,s,u\) 三轴。每个新增因子都是 0、1 两端取值的线性插值。令 \(U\to0\) 时，\(A_6=Q_0\)。对 \(A_7\)，同一边界还有 \((Q_0-A_7)/z=x/y\to0\)。所以 R 的正规化初值在两例中均为 \((1-6T_0)/2\)。[第 159 组对照](../results/v20rfthirteen_moving.log) 的两种颜色均与先消高斯叶子再积分的结果逐阶一致。

第 115 组颜色 6 的 46 行含 \(S_6^{-1}S_7^{-1}\)。[分支检验](../tests/v20rfthirteen_moving_test.py) 先按 \(S_7-S_6=x_0\) 拆成两支，再各自用高斯森林重算。[回归记录](../results/v20rfthirteen_final_check.log) 中的两条 projective comparison 均从最低幂到常数项一致。独立积分对照只覆盖文中列出的样例。全表检查覆盖源行、解析调节斜率、极点阶数、颜色单位和各分支求和。

### 额外叶子与 \(S_6\)

\(p=(0,1,2),J=(6)\) 的第 87 组在本次表中采用上述转移至 0 的三轴结果。另一个可选的 [能量降阶](../src/v20rfthirteen_energy.py) 沿用 [首阶能量导数](v20jetF13_triangle.md)，交换两条未测量腿后记四个能量为 \(x,y,r,s\)，\(B=Q_{023},Q=Q_{0123}\)。把射影导数 \(y\partial_y+s\partial_s\) 移到全密度 f 上，得到
\[
 (2+X_1+X_3+4b)\int f
 =\int f\left[
 (5-\sigma+8b)\frac{y+s}{\Sigma}
 -xrD_{02}\left(\frac1B+\frac1Q\right)
 +ysD_{13}\frac1Q\right].
\]
N=1 时左侧的四个可能因子为 \(i+4b\)，\(1\le i\le4\)。先同乘公共分母，再合并右边三支，最后除回。第一支去掉外分母，第二支合并 \(1/(B^2Q)+1/(BQ^2)\)，相当于在 \(n=3\) 的矩上令 \(m\mapsto m+1\)。末支只剩两条叶边。三支按原始行号合并，不与任何原生图重复相加。

## 复算

在项目根目录按下面的顺序运行。主表和后代表逐项写入，跳过已经求出的键。个别跨方法对照会重新求值。 `--ids` 接原生输入的行号，`--edges` 接负角边条数。`--seconds` 在剩余时间用完后停止开启下一组，`--max-rss` 指定当前进程的内存上限，单位为 MiB。第 91、131 组使用 columns 按独立颜色存档，其余颜色按原始分子在有理数上的线性关系重建。[检查脚本](../tests/v20rfthirteen_ledger_test.py) 比较输入行数与来源编号，回读 276 个独立分支，还原 194 个颜色单位，并核对另三对高阶极点分支与独立输入的分子、积分及符号。下列各步应串行执行。

~~~powershell
$env:PYTHONUTF8='1'
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -u src/v20rfthirteen.py --collect --edges 0
python -u src/v20rfthirteen_fan.py
python -u src/v20rfthirteen_powers.py
python -u src/v20rfthirteen_poles.py
python -u src/v20rfthirteen_children.py
python -u src/v20rfthirteen_tri.py
python -u src/v20rfthirteen.py --ids 18 96 208 221 35 153 68 209
python -u src/v20rfthirteen_mv.py 228 219 135 127
python -u src/v20rfthirteen_mv.py 102 106 110 114 118 122 126 130 134 138 217 226 89 98 23 27 31 64 70 112 120 128 136 146 156 183 187
python -u src/v20rfthirteen_transfer.py 209 35 153 68 97 86 90 62 157 227
python -u src/v20rfthirteen.py --ids 206 --method triple
python -u src/v20rfthirteen_transfer.py 206 87 3 36 193 237
python -u src/v20rfthirteen_primitive.py 37 157 227 147 218 121 137 113 129
python -u src/v20rfthirteen.py --method chain --edges 2 --ids 198 200 155 19 159 145 15 163 176 180 184 188 220 229 149 69 63
python -u src/v20rfthirteen_chain.py 81 75 38 232 50 223 42
python -u src/v20rfthirteen_moving.py 159 123 93 115
python -u src/v20rfthirteen.py --ids 99 139 --max-rss 940
python -u src/v20rfthirteen.py --ids 91 131 --method columns --max-rss 940
python -u src/v20rfthirteen.py --edges 1 2
python -u tests/v20rfthirteen_test.py
python -u tests/v20rfthirteen_tri_test.py
python -u tests/v20rfthirteen_mv_test.py
python -u tests/v20rfthirteen_single_test.py
python -u tests/v20rfthirteen_fan_test.py
python -u tests/v20rfthirteen_primitive_test.py
python -u tests/v20rfthirteen_fixed_test.py
python -u tests/v20rfthirteen_chain_test.py
python -u tests/v20rfthirteen_moving_test.py
python -u src/v20rfthirteen_summary.py
python -u tests/v20rfthirteen_ledger_test.py
~~~

