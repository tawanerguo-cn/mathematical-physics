# 三条角传播子中的叶子和双邻点

[结果](../results/v20jetF13_triangle.json) 的范围是 \(I=(13,15)\) 或 \((13,15,15)\)，有负幂的角边下标是 \(p=(0,1,3)\)，即 \(02,03,13\)，且 \(J\) 为空或 \((13)\)。颜色 0、1、2 一共 632 条，颜色 4 即 FAf 有 75 条。结果的键 b 为裸喷注在 \(b=-\epsilon\) 下的幂次，缺省幂次为零。它们与 [两条角传播子分区](v20jetF13.md) 互不相交。

## 高斯消元

对簇 13 作前节的 w 变换，在射影能量记号中以 x 表示变换后的四个正能量。令 \(u=w-1\)，\(X_\Sigma=\sum x_i,\ E=X_\Sigma+u x_1\)。利用
\[
 \sum_{i<j}x_ix_jD_{ij}=X_\Sigma \sum_i x_i|p_i-\bar p|^2,
 \qquad \bar p=\sum_i x_i p_i/X_\Sigma,
\]
恢复共同平移，即可使用四个独立的高斯向量，权重为 \(\exp(-\sum x_i p_i^2)\)，角幂仍为 \(D_{01}^{d-3b}\)。此处 \(d=n-3-\sum D\)，\(n=|I|\)，三个角传播子的幂均为 -1。

在 [程序](../src/v20jetF13_triangle.py) 中先对 2 这条末端腿作 [单邻点径向源变换](../src/v20star.py)，传给 0 的高斯精度为 \(l_2\)，保留质量 \(r=x_2-l_2\)。3 同时连接 0 和 1。对两条传播子的 Schwinger 参数作如下变换，
\[
 x_3=s+k+l,\quad \lambda_{03}=x_3k/s,\qquad \lambda_{13}=x_3l/s .
\]
在固定 \(x_3\) 下，参数测度为 \((x_3/s)^3dk\,dl\)。完成平方后，高斯积分给 \((s/x_3^2)^h\)。剩余指数多出
\[
 -k p_0^2-l p_1^2-\frac{kl}{s}D_{01}.
\]
因此叶子 2 的测度与原能量因子合起来给 \(x_2^{X_2+1} r^{b-1}\)，双邻点 3 给 \(x_3^{X_3+2}s^{b-2}\)。

为避免分子投影产生多余的 \(1/x_3\)，在 \(p_3\) 上加源 \(x_3(t p_3^2+v\cdot p_3)\)。积分时同步改变 \(\lambda_{03},\lambda_{13}\)，使其各自乘以 \(1-t\)。相对无源式，结果精确多出
\[
 (1-t)^{2-h}\exp\left[
 t\left(kp_0^2+lp_1^2+\frac{kl}{s}D_{01}\right)
 +v\cdot(kp_0+lp_1)+\frac{s v^2}{4(1-t)}
 \right].
\]
于是若有 m 个 \(p_3^2\) 和 j 对 v 导数配对，余下的 t 导数只产生 \((h-2+j)_i\)。每个含 \(p_3^2\) 或 \(p_3\cdot p_i\) 的因子至多产生一个 \(1/x_3\)。叶子 2 的公式由相同推导给出，径向指数换成 \(1-h\)，传入 0 的附加精度为 \(l_2\)。这些分母在上述各行均被能量幂消掉。

## 对数积分

取 \(z_0=x_0+l_2+k,\ z_1=x_1+l,\ z_0+z_1=1\) 为射影规范。记 \(q=z_0,\ \alpha=k/z_0,\ \beta=l/z_1,\ \lambda=l_2/(x_0+l_2)\)。则
\[
\begin{aligned}
 x_0&=q(1-\alpha)(1-\lambda),&
 x_1&=(1-q)(1-\beta),\\
 x_2&=r+q(1-\alpha)\lambda,&
 x_3&=s+q\alpha+(1-q)\beta .
\end{aligned}
\]
雅可比为 \(q^2(1-q)(1-\alpha)\)。剩余双高斯行列式为
\(D=q(1-q)(s+\alpha\beta)/s\)，质心与相对动量的双倍方差为 1 和 \(D^{-1}\)。探测器边径向倾斜把相对动量的 Gamma 形状改为 \(1+d-2b\)。

去掉行权和统一 Gamma 比，标量因子为
\[
 \frac{q^2(1-q)(1-\alpha)(1+u)^{3-n+X_1+2b} X_\Sigma^{1-n+b}}
 {E^{5+8b}\prod_{m\in J} x_m^{\rm sum}}\,
  (x_0x_1)^{2+2b} x_0^{X_0}x_1^{X_1} x_2^{X_2+1}x_3^{X_3+2}
  r^{b-1} s^{b-2}D^{-1-d+2b}.
\]
乘以已投影的分子矩后，\(\lambda\) 积分为 Beta 函数，形如 \(B(i+1,j+1+2b)\)。令
\(q=x/(1+x),\ \alpha=1/(1+a),\ \beta=1/(1+d')\)。
按 \(u,x,r,a,s,d'\) 的顺序用 [正半轴连接](../src/v20stage.py) 推前，每个对数矩均乘 b。统一常数由 [normalise](../src/v20raycalc.py) 恢复。中间有理量用 \(\prod f_i^{m_i}\) 的形式保存，先用 \(x=(1+x)-1\) 化简 x 的正幂，减少直接拆分多重极点时的项数。初版直接展开 \(x_2,x_3\) 的各项后，FAf 两组独立运行给出相同的解析结果。

运行 `python src/v20jetF13_direct.py` 按颜色和质量组增量写表，已存在的组合跳过。独立复算单个元素可调用 `v20jetF13_direct.calculate(I,J,col,True)`。

## 外部分母为 5 的另外 249 条

[第五掩码分项](../results/v20jetF13_fifth.json) 与上面的 707 条分开存放。\(p=(0,1,3)\)、\(I=(13,15)\)、\(J=(5)\) 时，外部分母为 \(x_0+x_2=r+q(1-\alpha)\)。把上文的 r 换为 \(qR\)，并取 \(d'=aD\)。多出的雅可比为 \(qa\)。外部分母成为 \(q[R+a/(1+a)]\)。按 \(u,x,R,s,a,D\) 的顺序推前，最后一条正半轴的基底只含 \(D, D-1,D+1\)。[精确传输](../src/v20last.py) 逐阶检验正半轴内部 \(D=1\) 处的留数在正则化边界上为零。

[程序](../src/v20jetF13_fifth.py) 先按前三个变量推前，再用 [多项式合并](../src/v20jetF13_pack.py) 处理 s 和 a。按极点和幂次将有理向量带到共同分母，在外部变量的多项式环中约去公共因子，再做分部积分。b 次数和向量分量用独立的不定元标记。[末轴](../src/v20jetF13_terminal.py) 按左乘系数行向量的方向执行 Frobenius 递推。

在检查非平凡 Jordan 块时，原先的末轴转置递推漏掉了零级 Taylor 系数 \(b^r X^r H\) 中的 \(b^r\)。已经修正、重算并覆盖先前结果。[随机多项式和端点对照](../tests/v20jetF13_projection.py) 在三个有理点核对有理向量压缩，并将含三种端点组合的矩阵递推与原始正向算法逐项比对。FAf 这 29 条记录正确的 \(b^{-3}\) 系数是 \(19/180\)。

~~~powershell
python tests/v20jetF13_projection.py
python src/v20jetF13_fifth.py 4
python src/v20jetF13_fifth.py 0
python src/v20jetF13_fifth.py 1
python src/v20jetF13_fifth.py 2
~~~

每次运行从原始行表重算一个颜色。为减小单次负载，也可分段执行。命令末尾附加的两个整数是从零开始的起点和不含的终点，例如按次序用 0 3、3 4、4 5、5 6。分段读取只依赖同一版本脚本产生的 build/v20jetF13 中间表，正式结果不依赖该目录。

## 反射后带 \(J=(10)\) 的 175 条

[总表](../results/v20jetF13_sum.json) 另含 \(p=(0,1,2),I=(13,15),J=(6)\) 的 175 条。反射 \(2\leftrightarrow3\) 后，负角边为 \(02,03,13\)，分母为 \(J=y+s\)。暂以 \(x,y,r,s\) 表示原始四个射影分数，\(\Sigma=x+y+r+s,\ B=Q_{023},\ Q=Q_{0123}\)。令 \(D=y\partial_y+s\partial_s\)。则
\[
 D\Sigma=J,\qquad DB=B-xr D_{02},\qquad DQ=Q-xrD_{02}+ysD_{13}.
\]
取原始密度 \(f=x y\prod_i x_i^{1+2b+X_i}\Sigma^{-5-8b}B^{-1}Q^{-1}J^{-1}\prod D_{ij}^{m_{ij}}\)，并记 \(T=2+X_1+X_3+4b\)。射影积分中 \(\int(D+2)f=0\)，先在可积的解析幂下证明，再延拓回原有幂次。于是
\[
 T\int f=\int f\left[(5+8b)J/\Sigma-xrD_{02}(1/B+1/Q)+ysD_{13}/Q\right].
\]
第一项将 \(J\) 换成 \(\Sigma\)，直接沿用双邻点公式。第二项消去 \(D_{02}\) 的负幂，用 [两种簇幂次的三角核](../results/v20jtri_energy.json)。末项消去 \(D_{13}\)，在 \(z_0+z_1=1\) 下先积掉不出现在 \(J\) 中的叶子精度，得到五轴正射线。所有行的 T 只有 \(1+4b,2+4b,3+4b\) 三种。[程序](../src/v20jetF13_energy.py) 先清除这些分母，[汇总时](../src/v20jetF13_sum.py) 再统一除以 \((1+4b)(2+4b)(3+4b)\)。这些子图仅供计算上式，不另外加入裸喷注。

~~~powershell
foreach ($c in 0,1,2) {
    python src/v20jetF13_energy.py $c triple
    python src/v20jetF13_energy.py $c forest
}
python src/v20jtri_energy.py
python src/v20jetF13_sum.py
python tests/v20jetF13_energy_test.py
python src/v20jetF13_radial.py
~~~

[固定父动量测试](../results/v20jetF13_radial.json) 选择两组 \(h,x\) 和非共线的两个父向量，对单邻点和双邻点逐项比较 Schwinger 积分。直接条件高斯的 \((p^2)^m(p\cdot q)^j\) 矩与径向源重参数化后的表达式在 \(m+j\le3\) 的 40 项上，最大缩放差小于 \(2.38\times10^{-14}\)。

[能量恒等式测试](../results/v20jetF13_energy_check.json) 在两个有理点逐颜色核对原始散度和四个子图，还检查 956 条 \(p=(0,1,3)\) 的射线，没有同时满足幂次不可积且 b 斜率为零的极点。

## 完全独立于能量分部的末轴复核

对 \(p=(0,1,2)\) 的 FFF 共 31 条，另在原始 \(J=(10)\) 下直接做源变换。上文的两个传递比例改记 \(t=1-\alpha,\ h'=1-\beta\)。[独立分区](../src/v20jetF13_six.py) 取
\[
 (t,h')=\frac1{1+a}\left(1,\frac{D}{1+D}\right)
 \quad\text{或}\quad
 (t,h')=\frac1{1+a}\left(\frac{D}{1+D},1\right).
\]
其雅可比绝对值均为 \((1+a)^{-3}(1+D)^{-2}\)。按 \(r,u,x,s,a,D\) 积分。在最后一条正半轴出现 \(D,1+D,1+2D,1+3D+3D^2\) 四个多项式。[有理矩阵末轴](../src/v20jetdbl_general_quad.py) 用两个端点的矩阵递推和迭代积分收缩。在 [第一区](../results/v20jetdbl_general_quad0_0.json) 和 [第二区](../results/v20jetF13_compare_1.json) 的两个 840 维系统中，分别留下 197 和 415 个非零字，含二次字母的项在每区内都已精确相消。经 \(D=z/(1-z)\) 换元，余下只涉及字母 \(0,1,-1\)。两个区域合计后连同 \(\log 2,\operatorname{Li}_4(1/2),\operatorname{Li}_5(1/2)\) 也都消去。[最终对照](../src/v20jetF13_compare.py) 直接相减，\(b^{-7}\) 至 \(b^1\) 九项逐项为零。

直接运行 `python src/v20jetF13_compare.py` 可从保存的两个区域表核对。若需重新积分两区，按以下命令从原始行表开始。最后一步会在新表 v20jetF13_compare_0.json 和 v20jetF13_compare_1.json 写出结果，沿用的原始第一区文件不会被更改。

~~~powershell
foreach ($m in 0,1) {
    python src/v20jetF13_six.py $m 0 2 0
    python src/v20jetF13_six.py $m 0 3 2
    python src/v20jetF13_six.py $m 0 4 3
    python src/v20jetF13_six.py $m 0 5 4
}
python src/v20jetF13_compare.py 0 1
~~~
