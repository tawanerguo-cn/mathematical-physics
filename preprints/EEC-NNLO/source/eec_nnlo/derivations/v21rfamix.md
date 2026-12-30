# 小角 \(z^{1+3b}\) 的三质量交叉项

本文只讨论 RR 的 \(I=(7,13,15)\) 和 \(I=(7,13,15,15)\)。取 \(b=-\epsilon\)，K 对应剥去 \(z^{1+3b}\) 的系数，Born 谱系数等于 K/16。沿用[上一阶交叉项](v20rfamix.md)的 \(x,y,r,s,E,U,R,F,Z,A,T,W,J,\Sigma\)，给被积式乘 \(W^{-\rho}\Sigma^{2\rho}\)，先在一般 b 下取 \(\rho\) 的有限部。所有由这些原图消去分母所得的两质量积分都归本分支，各两质量原图另行计算。

## 分出可消去的质量

在基础行（`v20rfour_rows.jsonl.gz`）中，这两个 I 只有 \(j=2,3\)。记
\[
 q=3+3b-\rho,\quad d=-7-8b+2\rho,\qquad
 B_0=y+rE+sU,\quad B_1=x+rR+sF .
\]
当外部只含一个掩码 \(a\) 时记 \(C=Q_a/S_a\)，无外部掩码时 \(C=0\)。对于两种 j，直接拆分程序（`v21rfamix_base.py`）分别使用
\[
 \begin{aligned}
  j=2:\quad &q(B_0+B_1)+dW-C,\\
  j=3:\quad &\binom q2(B_0^2+B_1^2)+q^2B_0B_1
      +dqW(B_0+B_1)+\binom d2W^2
      -C[q(B_0+B_1)+dW]+C^2.
 \end{aligned}
\]
含 C 的项消去 \(Q_a\) 对应的一个质量。其余项中有显式 W 就尽量约去。补足原共同射影幂 \(\Sigma^{-5-8b+2\rho}\) 后，还需乘 \(\Sigma^{-\ell}\)，其中 \(\ell=2+\) 上式中显式 W 的个数。拆分统计（`v21rfamix_split.json`）给出 direct、plain 和 special 三类分子的颜色、分母及条数。每条记录按 \(c,j_b,X,D,n,d,j_\rho\) 保存，系数为 \(b^{j_b}\rho^{j_\rho} n/d\)。

## 两个例外面的提升

剩余的三质量项中，若含 \(U^{-1}\) 或 \(Z^{-1}\)，分别令 \(i=0,1\)。按 \(H=sU,sZ\) 取相应角变量。\(m_3=X_3-D_1-D_3-D_4=-1\) 的项送入 S，外部掩码为 7 的项送入 J。这两类中实际均有 \(I=(7,13,15),\ell=2\)。先按[通用切口投影](../src/v20rfamix_master.py)算 \(N=2\) 的 \(\alpha_2,\beta_{2,i}\)。

对 J，置 \(y=-1,r=1-x,u=rE/y,v=1+u,F_*=1+(1-x)u+s v^i\)，令 \(p=-6-7b+2\rho,\ a=1+3b\)。在单项式 \(f=x^\ell s^d u^k\)，\(\ell+d\le 2,\ 0\le k\le3\) 上取三类列
\[
 \begin{aligned}
 [(p+d)F_*+bsv^i]f,\qquad
 [(a+1+\ell)F_*-bxu]f,\qquad
 \big\{[(b+k)v+u\,b^{1-i}]F_*+buv(1-x+is)\big\}f .
 \end{aligned}
\]
再取主积分列 \(-s^3v^i\)。多项式消元（`v21rfamix_ibp.py`）的系数在 \(\mathbb Q[b,\rho]\) 中，逐行约去公因子。含两个颜色右端的系统大小分别为 \(58\times75,59\times75\)，秩分别为 53、51。主积分系数与 \(\beta_{2,i}\) 恒等。方向零（`v21rfamix_j0.json`）和方向一（`v21rfamix_j1.json`）保存了分部积分向量场。其余两色的最大切口为零，仍须保留切口外后代。

对 S，方向零的 u 权除去公共因子后为 \(u^{2b-2}(1+u)^{b-1}\)。取 \(\partial_u(u^m G^b)\)，依次约去幂次 3、2、1 和 −1。对最后的标量项，置 \(d_k=k+7b-2\rho,\ p_k=k+3b-2\rho\)。在 \(s=0\) 上有
\[
 y^2=\frac{p_2p_3}{d_5d_6}\Sigma^2+
 \frac y{d_6}(d_6y-p_3\Sigma)+
 \frac{p_3\Sigma}{d_5d_6}(d_5y-p_2\Sigma).
\]
后两项分别由一次径向积分分部产生，提升时须让径向导数也作用在第二个系数的 \(\Sigma\) 上。第一项就是 \(\alpha_2\) 中的径向比。方向一的 u 权只有单项式，可逐幂消去。

提升程序（`v21rfamix_lift.py`）固定 \(A,T,W,H\) 求导，然后按 \(W,T,A,H,s\) 或 J 作多项式除法。清分母为
\[
 \begin{aligned}
 D_S={}&(1-b)(1-2b)(1-3b)(1+2b)(1+3b)d_5d_6,\\
 D_J={}&(1+2b)(3+2b)(3+2b-2\rho)(2+3b-\rho)
           (5+6b-2\rho)d_4d_5d_6.
 \end{aligned}
\]
其中 S 的两质量后代存在真正的 \(1/\rho\) 极，故 \(d_5^{-1}\) 与 \(d_6^{-1}\) 的一阶项均需保留。含调节量的原始输入共 3,250,800 行。两个有理点（`v21rfamix_point.py`）上分别直接求值，独立用 Gram 多项式的有限差分重建导数，两个面各四个颜色的全部 16 个差值（`v21rfamix_point.json`）均为零。

## 正常三质量角矩

沿用[一次分母的角联络](v20endFApole.md)。对高斯角积分，令
\[
 D=p^2,\quad E=(p-e)^2,\quad e^2=1,\qquad
 Q=w+dD+vE=aD+c-2v\,p\cdot e,\quad a=d+v,\quad c=w+v.
\]
记 \(F_{m,n}=\int d^{2+2b}p\,D^{-m}Q^{b-n}\)。在 \(m=2,n=-2\) 上，径向分部积分要除以 \(3b\)。改用
\(\nabla\cdot(eD^{-1}Q^{b-n-1})\) 和 \(2v\,p\cdot e=aD+c-Q\)。设 \(\beta=b-n-1\)，则
\[
 F_{2,n}=cF_{2,n+1}+a(1+\beta)F_{1,n+1}
  -\beta a^2 F_{0,n+2}-\beta(ac-2v^2)F_{1,n+2}.
\]
在无腿 3 极点的规范下 \(c=1\)。递推程序（`v21rfamix_high.py`）对负 n 使用此式。独立检验（`v21rfamix_angular.py`）将结果代入未除以系数的径向关系
\[
 (2+2b-4-n+b)F_{2,n}
 =(n-b)\big[aF_{1,n+1}-cF_{2,n+1}\big].
\]

在 \(Z^{-1}\) 的联合端点，\(\tau\) 展开用到 \(\tau^4\) 项。实际四个颜色中需要此项的合并单项式数（`v21rfamix_tensor.json`）分别为 58、149、241、0。所有需要补偿的行都有 \(X_2-D_0-D_2+1\ge0\)。若 \(A_0=Y+(1+Y)v_2^2\) 的分母完全消去，包括出现正幂的情形，展开后每项在剩余的角径向变量上都无尺度。其余项使用[高阶生成公式](../src/v20rfamix_taylor.py)。四个颜色均以两种能量积分次序核对 W 补偿。角分支 3（`v21rfamix_ratio.json`）在积分前就有精确比例 \(1,-3/2,1/2,0\)，每个非零颜色各有 1227 个系数。

分块程序（`v21rfamix_stream.py`）先按旁观变量的幂次聚合，单独压缩权重，最后按每个幂次组合读回再作射线分部积分。中间文件写入 build/v21rfamix。物理结果写入 results。

## 联合端点的独立检验

上阶的两个补偿在 \(b^{-3}\) 上恰好相消。这一阶要保留两者的和。检验时，先在二质量 \(I=(7,15),J_{\rm list}=\varnothing,\ell=2\) 下用 Schwinger 参数独立计算两个分子
\[
 X=(0,0,-1-a,2+a),\qquad d=(0,3,-a,0,-1),\qquad a=0,1 .
\]
再把 \(T/T=(xrE+xsU+rsZ)/T\) 插入被积式，按三质量的高斯项、谐和项、\(\Delta_W\) 和切向对数补偿四部分重算。此时 \(xsU\) 项需要联合端点的 \(\tau^4\) 系数。第一组（`v21rfamix_insert_0.json`）与第二组（`v21rfamix_insert_2.json`）在 \(b^{-7}\) 至 \(b^0\) 的所有系数上精确相等。分别比较 \(b^{-3}\)，得到

| \(a\) | 二质量直接积分 | 高斯项 | 谐和项 | 两项补偿合计 |
|---:|---:|---:|---:|---:|
|0| \(23/4725\) | \(-583/18900\) | 0 | \(1/28\) |
|1| \(-2/35\) | \(2881/9450\) | \(1/27\) | \(-419/1050\) |

四个物理颜色 \(0,1,2,4\) 的补偿合计（`v21rfamix_low.json`）在 \(b^{-3}\) 上依次为
\[
 \frac{2536481}{525}-488\pi^2,\quad
 \frac{43205781}{700}-6256\pi^2,\quad
 -\frac{101295337}{3360}+\frac{12221\pi^2}{4},\quad 0 .
\]

## 后代与张量

[原始行计数](../results/v21rfour_coverage.json)中本分支占 1,412,272 条。合并相同多项式项后，直接消去一个分母、保留普通三质量项、需要额外提升三类各有 349,590、433,109、70,355 条物理记录。这些数目都只计 \(\rho^0\)。提升后再按分母列表分类如下。

|来源| \(7,13\) | \(7,15\) | \(13,15\) | 仍有三个质量 |
|---|---:|---:|---:|---:|
|直接拆分|232,219|57,719|59,652|433,109|
|S|82,209|74,904|36,644|25,354|
|J|102,190|84,342|25,278|20,959|

合并程序（`v21rfamix_merge.py`）逐色核对 7,13（`v21rfnative_2_S.json`）、7,15（`v21rfseven_mix.json`） 及 13,15（`v21rfthirteen_summary.json`） 的行数。二质量表已除 \(D_S,D_J\)，S 支的 \(1/\rho\) 留数在前两列逐项相消。三质量表由 角积分程序（`v21rfamix_high.py`） 在积分前除去相应的公共分母。

分阶段的张量积（`v21rfamix_stage.py`）先存下左支两次射线积分的结果，按右支共同分母下的幂次组合逐个收缩。若待积变量为 \(t\)，按 \(t^{2^j}\) 对多项式递归求商和余数，得到各次幂的系数。该步骤仅使用整次幂和有理数。四个多项式检验（`v21rfamix_parts.json`）与逐项提取系数完全相同。对 FAf 的角分支 2，分阶段程序与整块程序的比较（`v21rfamix_stage.json`）覆盖了 144 个张量分量、617,000 个单项式。

## 复算

在项目目录中运行。依赖为既有的四粒子输入、零阶主项以及三套二质量表。分阶段程序会按源码、输入和左支存档的哈希检查可复用的中间结果。对于不能同时驻留的左支系数，文件缓存（`v21rfamix_spool.py`）在重新读入时核对每段的 SHA-256。完整结果文件存在时，批处理会跳过该分支。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:PYTHONUTF8="1"
python src/v21rfamix_base.py
python src/v21rfamix_ibp.py 0 1
python src/v21rfamix_lift.py S J
python tests/v21rfamix_point.py
python tests/v21rfamix_angular.py
python tests/v21rfamix_parts.py
python src/v21rfamix_high.py collect
python tests/v21rfamix_tensor.py
python src/v21rfamix_high.py "-3,0" "-3,1" "-3,2" "-3,4"
python tests/v21rfamix_insert.py build 0 2
python src/v21rfamix_high.py "-3,91" "-3,93" "-2,91" "-2,93"
python src/v21rfamix_high.py "-1,91" "-1,93"
python src/v21rfamix_high.py "1,91"
python src/v21rfamix_high.py "3,93"
python tests/v21rfamix_insert.py test 0 2
python -c "from v20rfseven_guard import install; install(575); import v21rfamix_high as h; h.setup(); h.pack.P.evaluate4=h.rank.evaluate; h.invoke(2,4)"
& .\src\v21rfamix_batch.ps1
python tests/v21rfamix_stage_check.py
python src/v21rfamix_merge.py --full 0 1 2 4
python src/v21rfamix_merge.py
python tests/v21rfamix_final.py
~~~
