# 三条角边和探测边围成的四边形

沿用 [正射线递推](v20jetray.md) 式 (1) 的切口与归一。令 \(x,y,r,s\) 依次是四腿分数，测量边为 01，负幂角边是 02、13、23。另一方向 03、12、23 先交换 2、3。写
\[
 E=D_{02},\quad U=D_{03},\quad R=D_{12},\quad F=D_{13},\quad Z=D_{23},
 \qquad T=xrE+xsU+rsZ,\quad W=T+xy+yrR+ysF .
\]
本节的源记录有 \(I=(13,15)\) 或 \((13,15,15)\)。T 和 W 分别是这两个内部掩码。三条负幂边都是一次极点。其它角变量只出现在分子。

## 能量分母的降阶

先处理外分母 \(J=x+r\) 或 \(J=y+s\) 与 \(TW\) 同时存在的情形。把 [式 (1)](v20jetray.md) 写成射影积分，补偿因子是 \(\Sigma^{-5-8b}\)，\(\Sigma=x+y+r+s\)。令 \(D_J\) 为组成 J 的两项的 Euler 导数之和。令 \(\sigma=1\) 对应 \(x+r\)，\(\sigma=-1\) 对应 \(y+s\)。有
\[
 D_J\Sigma=J,\quad D_J T=T+\sigma xr E,\quad D_J W=W+\sigma(xrE-ysF).
\]

固定不在 J 里的某条腿的分数为 1。写 \(\langle f\rangle\) 表示对原项乘 f 后积分。正射线分部积分给出
\[
 (2+X_J+4b)\langle 1\rangle =
 (5+8b)\langle J/\Sigma\rangle+
 \sigma\left\langle\frac{xrE}{T}+\frac{xrE}{W}-\frac{ysF}{W}\right\rangle .        \tag{1}
\]
\(X_J\) 是两条腿的 X 幂之和。左边系数来自两个能量权 \(4h\)、一个测量因子、原始幂 \(X_J\)，扣掉两个质量和一个分数分母。对收敛域外的幂先引入解析幂，再取有限延拓。分式分解保持同一原始角变量。

第一项把 J 换成 \(\Sigma\)。在 [三腿缩放](v20jetray.md) 后，这比无 J 的公式多一份 \(1/(\Sigma+uy)\)，原 \(1+u\) 的指数保持不变。后三项分别消去 E 或 F，成为两条边的树。前两个树贡献还可以合并为插入 \(1+u\) 的一次积分。[程序](../src/v20cycleeuler.py) 在分母组内先通分，合计四个分支后除以共同多项式。J 没有改变测量角。其它方向的 [独立测试](v20jetF13_triangle.md) 通过了不作能量分部积分的双区域核验。

## 四边形的条件高斯分解

先按 [正射线推导](v20jetray.md) 式 (2) 放开测量长度，四腿高斯精度仍记 \(x,y,r,s\)。三条边的参数记 \(\lambda_{02},\lambda_{23},\lambda_{13}\)。先消去 2，取
\[
 w=r-k-l,\qquad \lambda_{02}=r k/w,\qquad\lambda_{23}=r l/w .
\]
向 0、3 传来的精度为 k、l，还多一条 \(03\) 边 \(\kappa=kl/w\)。设 \(z=s+l\)。再消去 3，令
\[
 p=\frac{z\kappa}{z+\kappa+\lambda_{13}},\quad
 q=\frac{z\lambda_{13}}{z+\kappa+\lambda_{13}},\quad
 v=z-p-q,\quad \ell=l/z .
\]
选规范 \(x+k+p+y+q=1\)。设 \(\xi=x+k+p,\ V=w+v,\ \rho=w/V\)。

用六个变量 \(\xi,A_0,t_0,q,V,\rho\) 解出剩余关系，
\[
 \begin{aligned}
 k&=t_0+\rho A_0,\quad p=(1-\rho)A_0,\quad \ell=\rho A_0/k,\\
 x&=\xi-A_0-t_0,\quad y=1-\xi-q,\quad r=k+\ell z+w,\quad s=(1-\ell)z,\\
 \Sigma&=1+V,\qquad \Delta=\xi(1-\xi)+A_0q/V .
 \end{aligned}
\]
\(\Delta\) 是测量相对向量的精度。两个已消去的向量条件分布可写为
\[
 r p_2=k p_0+\ell z p_3+\sqrt w\,\eta_2,\quad
 z p_3=p p_0+q p_1+\sqrt v\,\eta_3 ,
\]
其中独立噪声 \(\eta_2,\eta_3\) 的单分量方差为 \(1/2\)。先以能量 r 或 s 的分部积分消去 \(p_2^2,p_3^2\)，再对剩余内积做 Wick 收缩。[计算程序](../src/v20cycle.py) 的 derivative 对原始能量求导，angle 是上述条件矩，moment 为最后的两测量腿矩。

## 测度与零斜率面

角分布在消去 2、3 后的两个行列式因子是 \((w/r^2)^h(v/z^2)^h\)。原始雅可比包括三个 Schwinger 参数。将其与 \(r^{1+2b+X_2}s^{1+2b+X_3}\) 合并，在未做分子求导时得到
\[
 d\xi\,dA_0\,dt_0\,dq\,dV\,d\rho\,
 \frac{(wv)^b}{\rho(1-\rho)V^2 k}\,
 r^{X_2+2} z^{X_3+2}(1-\ell)^{1+X_3+2b}
 \Delta^{-1-d+2b},\qquad d=|I|-m_{03}-m_{12}.
\]
这里只列与消元相关的部分。还应乘以 x、y 的能量权、三腿缩放、能量和幂、测量径向 Gamma 以及原始分母。测量相对向量的平方服从形状参数 \(1+d-2b\) 的 Gamma 律。若分子中含 \(r p_1\cdot p_2\) 或 \(z p_0\cdot p_3\)，相应的 r 或 z 移到分母。能量分部积分时对原权、\(\Sigma^{h-|I|}\)、原能量分母逐一求导，之后才作上述变量替换。

最后一个坐标系是
\[
 \xi=\frac{X}{1+X},\quad A_0=\frac{\xi}{1+a},\quad
 t_0=\frac{\xi a}{(1+a)(1+t)},\quad q=\frac{1-\xi}{1+d'},\quad
 \rho=\frac1{1+r'},\quad V=s',\quad K=1+t+a(1+r').
\]
每个新变量都沿正射线取值，另有三腿缩放比 u。此时
\(\ell=(1+t)/K\)。[正射线检查](../src/v20rayaudit.py) 对实际合并分子给出的唯一可能零斜率是 \(V=0\) 的对数项。直接做正则化积分会隐含选定 \(V^\delta\)。在原始 Schwinger 变量中可用不依赖 r、s 的调节因子
\[
 \left(\frac{y\lambda_{23}}{\lambda_{02}\lambda_{13}}\right)^\delta
 =(V f)^\delta,\qquad
 f=\frac{d'r'(1+X)(1+a)(1+t)^2}{X K^2}.
\]
把 \(\int_0^1 V^{\delta-1}dV=1/\delta\) 同 \(f^\delta\) 相乘，故从单用 V 改到原变量时，应补回
\[
 \int [V^{-1}]\mathcal I\ \log f .
\]
[面修正程序](../src/v20cycleface.py) 同时积分 \(1\) 与 \(b\log f\) 两个分量。少积一条射线，归一化时抵消多出的 b。每个纳入总和的分组都检查了不带对数的留数积分为零。若不作修正，改变含原能量导数的坐标可能改变有限项。无总质量分母的某些树另有配对问题，见 [整色合并](v20endface_FAf.md)。

## 数据采用规则

* [直接计算](../src/v20cycleprod.py) 负责组 111、124、126 中的这类角边。未修正的数存入 v20cycle 文件，实际进入 [总和](../src/v20jetjoin.py) 的是每个 v20cycleface 文件的 corrected。
* [能量分部积分](../src/v20cycleeuler.py) 负责组 114 和 117。对 117 的两类树先使用 [独立树积分](v20edge10f.md) 的未除公因子结果，再在同一程序中统一相除。归档的顶层 b 表已经除过一次。
* 上述数字是零起点的质量分组编号，组内仍需按角边和颜色区分。所有 b 表均使用 \(b=-\epsilon\)，包含式 (1) 的归一化。

从头复算直接组可运行 `python src/v20cycleprod.py 0 1 2 4`。复算 Euler 组的指令为 `python src/v20cycleeuler.py 0-0 0-1 0-2 0-4 1-0 1-1 1-2`。后者复用已有子项，若要从头演算可在新的工作副本中只移走 v20cycleeuler 的七个结果文件。
