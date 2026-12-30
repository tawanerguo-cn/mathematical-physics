# 背对背裸 RV 的 \(m=3\) 分支进度

取 \(b=-\epsilon,\ h=1+b,\ \xi=(1-z)/z,\ y=1-z,\ H=z^3E\)，约定同[背对背法扇](v20backfan.md)。写 \(H\) 的本支为
\[
 \sum_{n=-1,0}\xi^{n+3b}\{J_{0,n}+J_{1,n}\log\xi+J_{2,n}\log^2\xi\}.
\]
这里只列这两个阶，**尚未得到全部 \(J_0,J_1\)**。[阶段表](../results/v20backr3_pending.json)把已完成色和全色部分和分开。\(J_1\) 的 FFf、Fff、S 已算到 \(b^0\)，其余四种色还缺中央五边形 G11。物理 \(E\) 的 \(y^0 b^{-2}\log y\) 在这三个色中依次为 \(-17/18,8/9,-3/16\)。它们与从其它分支和负幂总和反推的结果相同。未将反推值填入直接结果。

## 1　共同缩放和调节

在原始光锥变量上乘 \(v_2^\rho v_3^\sigma\)。对未约化法扇的 \(w'>0,S'=3w'\) 且整数下界非正的射线，[源程序](../src/v20backr3_source.py)在 845 族中识别出 1931 条。除以 \(w'=2\) 后，\((v_2,v_3)\) 次数只有四种。

|区域|次数|射线数|剥出的额外 \(\xi\) 幂|
|---|---|---:|---|
|T0|\((0,0)\)|669|0|
|T2|\((1,1)\)|503|\(\rho+\sigma\)|
|D|\((1,0),(0,1)\)|759|\(\rho,\sigma\)|

这三个区域各自重新标记探测腿、旁观腿和圈节点。T 对应同一侧三腿共线，D 对应两对共线。共读 18,916,054 个圈分子，保存了 2,888,072 行 T 和 1,850,736 行 D。[源表](../results/v20backr3_source/)的每个文件记录原族号与实际置换，所有保存的圈权直接来自 loop_terms，已经含颜色与维数多项式。

记 \(\eta=b\delta\)。选 \(\rho=\sigma=\eta\)，则三个斜率为 \(0,2,1\)。在同一族中把 T0、T2、D 的系数看作 \(\rho,\sigma\) 的亚纯函数，先不展开相应的 \(\xi\) 幂。没有额外的显式对数是因为以这些投影分离后，相同投影的射线没有公共二维面。记总 D 为 \(D_{\rm even}\)。由双极和单极的抵消逐项得到
\[
 J_2=-\tfrac12 b^2[\delta^{-2}]D_{\rm even},\qquad
 J_1=-b[\delta^{-1}](2T0+D_{\rm even}) .
\]
这里及以下均逐 \(n\) 取值。D 按 \((1,0)\) 和 \((0,1)\) 分开，各自把小纵分量的移位取 \(+\eta\)，大分量的移位取 \(-\eta\)，记其和为 \(D_{\rm odd}\)。

T0 与 D 的交线给 \(\rho=0\) 或 \(\sigma=0\)，与 T2 的交线给 \(\rho+\sigma=0\)。为分离在原点相遇的三条线，可沿 \((\rho,\sigma)=(\eta+t,\eta+2t)\) 对 \(T0/t\) 积小圆。由 \(t=0\) 以外三个留数提取 \(\eta^{-1}\) 时，权重为 \(1,1,1/2\)。每条线余下的一维移位取 Laurent 常数，乘非零常数重标此移位不会改变常数。前两线的留数分别与相应 D 在相同移动极点上的留数相消。在 D 上改变大分量的移位符号，恰好反转 D 与 T2 的那条交线的单极贡献。令 \(C\) 为 T0 与 T2 在 \(\rho+\sigma=0\) 的留数再取横向有限部，即得
\[
 \boxed{J_1=b[\delta^{-1}]D_{\rm odd}-C.}
\]
由 \(\log\xi=\log y+y+O(y^2)\)，物理 \(E\) 的 \(y^{3b}\log y\) 系数是
\(J_{1,0}+(2+3b)J_{1,-1}+2J_{2,-1}\)。[合表程序](../src/v20backr3_pending.py)核对了两种 D 的双极逐项反号。

## 2　中央 360 条公共边

此处另用 \(x\) 表示能量比，避免与物理开角混淆。代码中的局部 z 是本节的 \(x\)。令 \(D=|U|^2,\ E'=|e-U|^2,\ e^2=1,\ S=1+x,\ P=D/x+E',\ f=SP-1\)。取两条正小参数 \(l,r\) 得
\[
 (s_{01},s_{02},s_{03},s_{12},s_{13},s_{23})
 =(1,rx,r,lD/x,lE',lr f),\qquad
 \Sigma=1+rS+lP+lr f .
\]
圈节点 \(G_i\) 的参数写成 \(l^{[0\in G_i]}r^{[1\in G_i]}\alpha_i\)。未缩放参数之和定为 1。令 \(F_0\) 为整个圈二次型的 \(lr\) 系数。[程序](../src/v20backr3_center.py)检查全部节点对和边带入后均没有更小次数。沿 \(l,r\) 两方向取同阶 Mellin 留数，同时展开 \(\Sigma^{-3+n-2b}\)、树因子、圈参数总和及二次型。任意一项均为
\[
 \frac{e^{-3\gamma_E b}\cos\pi b}{2h\Gamma(h)}
 \operatorname{FP}_{\eta=0}\!
 \int x^\eta d\log x\,\frac{d^{2h}U}{\pi^h}
 \int d\alpha\ Q(b)\Gamma(k-b) F_0^{b-k}
 \alpha^\mu x^j D^d(E')^e f^iP^p S^s.
\]
360 条边归为 23 组。所有 Taylor 系数已在[中央表](../results/v20backr3_center/)中，逐行字段为色序、\(n,k,j,d,e,i,p,s,\mu\) 和多项式 \(Q\) 的升幂系数。0—5、9、10、13—15 见 [D 及余积分说明](v20backm2_D.md)。另 11 组的 Dirichlet 和角积分在[标量化](../src/v20backr3_scalar.py)及[正射线求积](../src/v20backr3_eval.py)。使用
\[
 a=D/x,\quad c=E',\quad
 F=f+S(ga+qc),\qquad
 {\cal U}=g+xq+S,\quad {\cal P}=Sgq+xg+q .
\]
以 F 的 Schwinger 参数定标，若角分母总幂为 \(N-b\)，则高斯积分留下
\(x^h S^{-h}{\cal U}^{N-2-3b}{\cal P}^{1-N+2b}\Gamma(N-1-2b)\)，另计外加 Schwinger 参数缩放的 \(S\) 幂。角分子由源导数取得。最后积 \(x\) 保留急度调节有限部。完成组使用的正射线和 Gamma 公因子均由程序处理。22 组合计覆盖 337 条边。

## 3　缺口及断点

G11 的 23 条边有链 \(G=(0,4,8,6,9)\)。相应的首项
\[
 F_0=\alpha_4\alpha_8 f+\alpha_6(\alpha_0 a+\alpha_8 P)
 +\alpha_9(\alpha_0+\alpha_4S)+\alpha_6\alpha_9 .
\]
先积 \(\alpha_9\)，对其余变量作射影换元后，角权 \(g=w+t,\ q=t\)，附加因子有 \(w+Sr(w+t)(1+t)\)。再置 \(w=v(1+t), t=vR/(1+v)\)，此时附加因子变为 \(w[1+Sr(1+R)]\)，且无角辅助参数时 \({\cal U}=(1+t)(S+v)\)，\({\cal P}=(1+t)v(SR+x)\)。[混合五边形](../src/v20backr3_mixed.py)按负幂集合拆了 321,038 个标量项，0、1、2、3 分别指 \(a,c,f,P\)。只有 FFF、FFA、FAA、FAf 四色出现。

负幂集合为空的色序 4、集合为 \((0)\) 的色序 0 已到 \(b^0\)，集合为 \((2)\) 的色序 4 已到 \(b^{-2}\)。[阶段表](../results/v20backr3_pending.json)列明这些断点文件及校验值，部分和统一排除整组 G11，避免把不同精度混用。第一个 \((1)\) 色序 0 的整组推前在内存守护线上停止。应先按 \(n\) 和输入项分块，并保留最后 \(x\) 轴的有限部。含 \(P\) 的辅助参数与另一条角分母并存时，线性化仍未完成。直接交换探测腿及旁观腿会将 \(P\) 化成 \(aS'\)，还会给移位引入 \((E'/D)^\eta\)，需要补端点留数。

无显式对数 \(J_0\) 的 T 正面只完成了[64 个几何](../src/v20backr3_form.py)中编号 0—40 的无 \(\Sigma\) 振幅预处理，41 号在内存上限处停止。不能将这些预处理视为积分结果。它与上述 \(J_1\) 的独立中央计算不互相依赖。

## 复算与续算

已有源文件会被跳过。前两行 Python 只重算合表与检查。其后是从已有断点继续生成各级文件的命令。最后一条只恢复已跑通的两个 G11 断点，未完成的支撑仍须进一步约化。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python src/v20backr3_pending.py
python tests/v20backr3_test.py
python src/v20backr3_source.py run
python src/v20backr3_center.py run
python src/v20backr3_scalar.py
python src/v20backr3_eval.py run
python src/v20backr3_scalar.py 11
python src/v20backr3_mixed.py split
python src/v20backr3_mixed.py debug base-4 0-0
~~~
