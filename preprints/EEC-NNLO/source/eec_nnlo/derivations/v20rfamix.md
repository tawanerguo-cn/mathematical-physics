# 正向角展开中三质量交叉项的归约

[四个颜色的完整 \(N=1\) 结果](../results/v20rfamix.json)按 K 的归一化给出 \(b^{-7}\) 至 \(b^0\) 的精确式。每个颜色的 b 字段是 K，spectrum_b 字段是 K/16。表中已计入原始三质量输入经归约产生的全部两质量后代，不能再加入 direct、S 或 J。独立原生的两质量图不计在此处。

|颜色|编号|\([b^{-4}]K\)|\([b^{-3}]K\)|\([b^0]K\) 近似值|
|---|---:|---:|---:|---:|
|\(C_F^3\)|0|0|\(295552/225-400\pi^2/3\)|637.415254235|
|\(C_F^2 C_A\)|1|\(31/15\)|\(-2903/18+44\pi^2/3\)|515.373739099|
|\(C_F C_A^2\)|2|\(181/60\)|\(-727009/2400+26\pi^2\)|20584.514836792|
|\(C_F C_A T_F n_f\)|4|0|\(53173/450-12\pi^2\)|−551.370165403|

各色更高阶的极点都为零。[末次核对](../results/v20rfamix_audit.json)覆盖 32 个级数系数、15 个输入文件的哈希和独立拆分的 380 条 FAf 记录。这里的极点属于指定拓扑的单独贡献，物理谱还包含其余实发射和虚修正。

这里讨论 \(I=(7,13,15^k),\,k=1,2\)，并沿用 [四粒子射线测度](v20jetray.md) 和 [谐和参数](v20endFApole.md)。\(N\) 对应 \(z^{N-1+3b}\)，\(b=-\epsilon\)。给每项同时乘 \(W^{-\rho}\Sigma^{2\rho}\)，在一般 \(b\) 下先取 \(\rho\to0\)。记
\[
 (x,y,r,s)=(x_0,x_1,x_2,x_3),\quad (E,U,R,F,Z)=(D_{02},D_{03},D_{12},D_{13},D_{23}),
\quad J=x+y+r,\quad\Sigma=J+s,
\]
\[
 A=xy+xrE+yrR,\quad T=xrE+xsU+rsZ,\quad W=A+T-xrE+ysF.
\]
测量形式 \(B_0=y+rE+sU\)，\(B_1=x+rR+sF=(W-T)/y\)。原始分子用 [角级数输入](../src/v20rfour.py) 的 \(j,I,J_{\rm list},X,d\) 表示。令 \(q=1+N+3b-\rho\)，\(q_W=-5-N-8b+2\rho\)。每行的多项式来自
\[
 [t^{N+j-3}](1+t B_0)^q(1+t B_1)^q(1+t W)^{q_W}
 \prod_{a\in J_{\rm list}}(1+t Q_a/S_a)^{-1}.
\]
新增射影幂为 \(\Sigma^{-\ell}\)，\(\ell=\sum X_i+5-2|I|-|J_{\rm list}|\)，在乘入新幂次后重算。

## 对任意 \(N\) 的最高切口

基础行中腿 3 有 \(U^{-1}\) 或 \(Z^{-1}\) 时，记方向 \(i=0,1\)，相应地 \(H=sU,sZ\)。外部角参数仍可按 \(m_3=X_3-d_1-d_3-d_4\) 展开。乘上 \(sU,sF,sZ\) 都不改变 \(m_3\)。在 \(m_3<0\) 或 \(7\in J_{\rm list}\) 这两种例外中，基础行只有 \(k=1\)，且 \(j=2,3\)。因此测量中的 \(B_1,W,Q_J\) 至少消去一个质量分母，剩余最高切口只有 \(B_0\) 的幂。\(\Sigma^{-N}\) 为最高切口上公共的新增权重。[基础行遍历与定点检验](../tests/v20rfamix_cert.py) 对此按行检查。

令 \(u=rE/y,\ v=1+u\)。在 \(A=T=W=H=0\) 上
\[
 R=-xv/r,\qquad sF=xu,\qquad B_0=yv^{1-i}.
\]
[角 Gram 行列式](v20endFAJ7.md) 取为
\[
 G=4sEP+(1+E-R)(s+P-D)(sE+P-Q)
 -(sE+P-Q)^2-s(1+E-R)^2P-E(s+P-D)^2,
\]
其中 \(P=sU,\ Q=sZ,\ D=sF\)。设 \(A,T,W,H\) 固定，去掉这些分母后，角测度与能量幂合成
\[
 x^{2+2b-i}y^{2b}r^{-1+2b+i}\,G^{b-1}\Sigma^{-5-\ell-8b+2\rho}
 \,dx\,dy\,dr\,ds\,dE
\]
再除射影尺度体积。以下切口上的积分符号指分部积分的等价类，推导只用总导数恒等式。

### \(m_3=-1\) 的投影

乘掉 \(sH\)，在 \(s=0,y=1\) 上令[原始切口](../src/v20rfamix_cut.py)的分子为
\[
 xJ(x/r)^{(3-j)i}S_{j,i}(u),\qquad S_{j,i}=\sum_m s_{j,i,m}u^m.
\]
此时 \(G_0=-x^2 y J u^2 v/r^2,\ G_1=xyJ u^2/r\)。方向 1 的 \(u\) 只有单项式权重，逐幂可用 \(\partial_u\) 消去。方向 0 的 \(u\) 权重按 \(\partial_u(u^hG_0^b)\) 归约，有
\[
 \frac{\langle u^m v^k\rangle}{\langle 1\rangle}
 =(-1)^m\frac{(2b-1)_m(b)_k}{(3b-1)_{m+k}} .
\]
负整数下标按 Gamma 比延拓。把 \(x,r\) 同比缩放并保留 \(u\)，去掉归一化后的径向权为 \(t^{2+4b}(1+t)^{-5-N-7b+2\rho}\,dt,\ t=x+r\)。因而投到[旧的标量主积分](v20endFAstar.md) \(I_*=\int d\mu\,xy\Sigma/(s^2UATW)\) 的系数是
\[
 \alpha_N=\frac{(2+3b-2\rho)_N}{(5+7b-2\rho)_N}
 \sum_{\substack{j=2,3\\k=N+j-3\ge0}}
 {q\choose k}\sum_m s_{j,0,m}(-1)^m
 \frac{(2b-1)_m(b)_k}{(3b-1)_{m+k}} .
\]

### \(J=0\) 的投影

选 \(y=-1,\ r=1-x\)，置 \(F_0=x+rv\)，则 \(G_i=-sxuv^{1-i}(F_0+s v^i)/r^2\)。乘掉 \(H\) 再除 \(s(-x/r)^i\)，两组原分子分别等于
\[
 C(F_0+s v^i)\quad(j=3),\qquad b x\Psi_i(v)\quad(j=2).
\]
这里 \(C,\Psi_i\) 由[程序](../src/v20rfamix_master.py)按颜色从原始行提取，\(C\) 对两个方向相同。[逐色切口表](../results/v20rfamix_sources.json)列出 \(S_{j,i},C,\Psi_i\) 及 \(N=0,1\) 时的三个投影，表中 reg 即 \(\rho\)。定义
\[
 p=-4-N-7b+2\rho,\quad \lambda=p+b,\quad a=1+3b,\quad
 t=\begin{cases}b-1&i=0,\\ -p&i=1.\end{cases}
\]
\(s\) 方向权重为 \(s^{p-1}(F_0+s v^i)^{b-1}\)，故 \(s^m\) 插入对应
\((-1)^m(p)_m(F_0/v^i)^m/(\lambda)_m\)。余下权重为
\(x^a u^{b-1}v^t F_0^{\lambda-1}\)。
记 \(N_{l,m}=\langle x^l v^m F_0\rangle\)。以 \(x^{l+1}v^m F_0\) 和 \(u x^l v^{m+1}F_0\) 分别作 \(x,v\) 的总导数，得到
\[
 (\lambda+a+l+1)N_{l,m}=\lambda\langle x^l v^{m+1}\rangle,\qquad
 \frac{N_{l,m+1}}{N_{l,m}}=\frac{\lambda+t+a+l+2+m}{\lambda+t+b+1+m}.
\]
因此
\[
 \langle x v^m\rangle=\frac{(a+1)(\lambda+t+b+m)}{\lambda(a+2-b)}N_{0,m},\qquad
 D_m=\frac{N_{0,m}}{N_{0,0}}=\frac{(\lambda+t+a+2)_m}{(\lambda+t+b+1)_m}.
\]
把旧主项 \(\mathcal U,\mathcal Z\) 在当前权重下写成 \(-s^{N+1}v^i\)。每次把 \(\lambda,t\) 移到 \(\lambda+1,t-i\)，归一积分 \(N_{0,0}\) 乘 \((\lambda+1)D_{1-i}/(\lambda+a+2)\)。记 \(m=(1-i)(N-1)\)，\(\Psi_i(v)=\sum_k \psi_{i,k}v^k\)。最终系数为
\[
 \beta_{N,i}=\frac bp
 \frac{(2+3b-2\rho)_N}{(4+7b-2\rho)_N}
 \left[\frac{(5+4b-2\rho)_N}{(3+2b-2\rho)_N}\right]^{1-i}
 \left\{
 C{q\choose N}D_{(1-i)N}
 -{q\choose N-1}\frac{a+1}{a+2-b}
 \sum_k\psi_{i,k}(\lambda+t+b+m+k)D_{m+k}
 \right\}.
\]
\(N=0\) 时省去第二项。这两个系数都含显式 \(b\)，所以求有限项时，旧主项只需要到 \(b^{-1}\)。这些公式确定了任意 \(N\) 在例外切口上的投影，低拓扑和普通谐和积分还要另外计算。

取 \(b=-2/17,\rho=1/23\)，[独立分部积分检验](../tests/v20rfamix_cert.py)将 \(N=0,\ldots,4\) 的分子用多项式向量场直接归约，核对每个系数及标量主项对应列的独立性。两个方向按 \(N\) 递增得到的增广系统秩分别为 \((7,24,53,97,159)\) 和 \((7,23,51,94,155)\)。S 支则在 Laurent 单项式上直接消去高次及最低次幂。

另将 \(N=0\) 的三个系数与零阶旧表的独立函数相比，并将 \(N=1\) 的 J 支两系数与离切口提升用的分部积分解相比。[20 个符号差](../results/v20rfamix_cert_expr.json)都为恒等零。后一组同时保留了任意的 \(b,\rho\)。

## \(N=1\) 的完整分子恒等式

[输入拆分](../src/v20rfamix_base.py)对 \(j=2\) 原样保留分子，对 \(j=3\) 则先消去显式的 \(W\) 和 \(Q_a\)。乘上 \(q(B_0+B_1)\) 的项不消分母。作用于 \(W^2\) 分母的 \(q_W W\) 使 \(k=2\) 变成 \(k=1,\ell=2\)，其余直接消去分母的项归到 direct。余下分为普通项 plain 和两个例外支路 S、J。

[固定切口方程](../src/v20rfamix_ibp.py)独立求解 \(N=1\) 时的 J 项。将结果[提升到切口外](../src/v20rfamix_lift.py)，在 \(A,T,W,H\) 固定时使用向量场
\[
 \partial_s,\qquad L_J=x(\partial_x-\partial_r)
 +\left(\frac{xE}{r}-\frac A{xr}\right)\partial_E,\qquad
 L_S=x\partial_x+r\partial_r-\left(E+\frac A{xr}\right)\partial_E.
\]
\(L_JJ=0,\ L_JR=(1+x/r)R,\ L_SR=0\)。因此支路上的 \(J^{-1},R^{-1}\) 都不产生更高幂次。
\(\partial_E\) 用于不带 \(R^{-1}\) 的项。总导数的边界通量含有 \(G^b\)，在 \(G=0\) 退化面消失，先在收敛域积分，再亚纯延拓。

对 \(R^{-1}\) 余项写 \(Q(E)=Q(-y/r)+(E+y/r)L(E)\)。由 \(R=(A-xy-xrE)/(yr)\) 得
\[
 \frac{Q(E)}R=\frac{Q(-y/r)}R-\frac yx L(E)+\frac{A\,L(E)}{xrR}.
\]
[多项式除法](../src/v20rfamix_red.py)保留了最后一项，另外依次约掉 \(W,T,A,H\) 及 \(s\) 或 \(J\)。清分母取
\[
 D_S=(1-b)(1-2b)(1-3b)(1+2b)(5+7b-2\rho),
\]
\[
 D_J=(1+2b)(3+2b)(3+2b-2\rho)(4+7b-2\rho)(5+7b-2\rho).
\]
两个支路写盘时保留清分母的系数和所有 \(\rho\) 的幂。对 \(D_S^{-1}\) 还要保留一次 \(\rho\) 项，因为 \(I=(7,13)\) 与 \(I=(7,15)\) 的余项有相反的 \(1/\rho\) 极。

[点值测试](../tests/v20rfamix_point.py)从未作约分的 474337 条角级数行出发，在两个有理点分别比较原始、直接拆分、Gram 总导数和全部后代。导数用固定 \(A,T,W,H\) 下的角行列式重建。[\(\rho\ne0\) 的结果](../results/v20rfamix_point.json)显示四个颜色、两个支路的 16 个差值全为零。

## 联合端点的次领项

相对于[零阶联合端点](v20endFAres.md)，\(N=1\) 首次需要在某些行上保留下一项。取 \(x=1,y=Y,r=\tau^2,s=S\)，横向角向量为 \(p_2=v_2/\tau,p_3=v_3/\tau\)。记
\(D=v_2^2,P=v_3^2,Z_0=(v_2-v_3)^2\)，沿探测器方向的分量为 \(a_2,a_3\)。唯一需要处理的角分母是 \(Z^{-1}=\tau^2/Z_0\)。质量和两条角幂满足
\[
\begin{aligned}
 A&=A_0-2\tau Ya_2+\tau^2Y,\qquad A_0=Y+(1+Y)D,\\
 \tau^2T&=SP+\tau^2(D+SZ_0),\\
 \tau^2W&=S(1+Y)P-2\tau YS a_3+\tau^2(A+YS+SZ_0),\\
 \tau^2R&=D-2\tau a_2+\tau^2,\qquad \tau^2F=P-2\tau a_3+\tau^2 .
\end{aligned}
\]
设 \(m=\sum d_j-X_2-k-1\)。在 \(Z^{-1}\) 支上 \(m\le1\)，需取 \([\tau^{2m}]\)。\(m<0\) 没有补偿。若 \(Z_0\) 或 \(A_0\) 约尽，角积分无尺度。略去这些无尺度项，保留 \(Z_0^{-1}\) 时可用
\[
 \langle a_2^2\rangle=\frac{D}{2+2b},\quad
 \langle a_3^2\rangle=\frac{P}{2+2b},\quad
 \langle a_2a_3\rangle=\frac{D+P}{4+4b}.
\]

对于 \(D^iP^j/A_0^p\)，\(j\ge0,p\ge1\)。由两次角泡的 Gamma 比，提取 \(\rho^{-1}\) 与 \(1/\Gamma(\rho-j)\) 的乘积极限后，除了[零阶所列的公共因子](v20endFAres.md)，还要乘上
\[
 \frac{j!}{(1+2b)_j}(-1)^{i+j}
 \frac{(-2b-i-j)_{p-1}}{(p-1)!}\,Y^{i+j+1-p}(1+Y)^{-1-i-j}.
\]
其余幂由
\(Y^{X_1+2+4b}S^{X_3-k+2b}(1+Y)^{-k-2b-n_7}(1+S)^{-n_{13}}(1+Y+S)^{-5-\ell-8b}\)
和 \(\tau\) 展开产生的额外系数给出。[两变量积分](../src/v20rfamix_W.py)分别先积 \(Y\) 和先积 \(S\)，精确核对了 \(b^{-5},\ldots,b^1\) 的各项。

谐和坐标中的切向有限部还需转换到 \(r^\rho\)。沿用[六条射线的字母](v20endFApole.md)，令 \(z_a=1/a,\ h=1+t,\ P=1+X,\ M=1+Py,\ L=X+(1+a)M\)。角联络的零斜率分量含
\[
 \Phi\,(1+z_a(1+X/M))^{2b}(1+z_a/h)^{-2b},\qquad
 \Phi=\left[\frac{X y^4}{P^4 h M}\right]^b.
\]
第二态相对于第一态的比值 \(f(\zeta)\) 满足
\[
 \zeta f'=b\left[1+\left(-1+\frac{2\zeta}{1-\zeta}\right)f\right],\qquad
 f=1+\frac{2b}{1+b}\zeta+O(\zeta^2).
\]
在 \(R\) 幂非负、等于 \(-1\) 两支上，\(\zeta\) 分别取 \(XPy/[(X+1+a)M]\) 和 \(X/[(X+(1+a)Py)M]\)。因此 \(a^{-1}\) 面要乘 \(b\log(X/h)\)，而 \(a^0\) 面还需取
\[
 [z_a]\ b\left[\log(X/h)-\log(1+z_a/h)\right]\!
 \frac{(1+z_a(1+X/M))^{2b}}{(1+z_a/h)^{2b}}
 f(\zeta)^g\,P_{\rm rat}(z_a)
\]
的贡献，\(g=0,1\) 为角态编号，\(P_{\rm rat}\) 是提取整体 \(a\) 幂后的有理分子。这个 \(b\) 配平了少一次积分后的归一化。[计算程序](../src/v20rfamix_face.py)保留了两支的导数。

## 普通角积分及适用范围

[角递推](../src/v20rfamix_ang.py)复用了零阶的两套联络。腿 3 的高次张量由 Wick 配对计数直接生成。若 \(Q=t+uD+vE\)，两种角分母同时存在且 \(n<0\)，就在 \(\langle Q^{b-n}/(DE)\rangle\) 中拆出一因子 \(Q\) 再递推。负整数的 Gamma 比按
\(b\Gamma(n-b)/\Gamma(1-b)=-1/(n-b)_{-n}\) 计算。外部射影幂只改变有理因子，既没有增加新的字母，也不改变旧的对数联络。

无腿 3 极点时，先分别计算 \(x\) 和 \(S,U,V\)，在最后一条 \(C\) 射线上相乘。[分支积分](../src/v20rfamix_core.py)和[预计算的分部积分](../src/v20rfamix_fast.py)会对首块同时作直接归约。谐和支路则先积左右两对子变量，共用的 \(t,y\) 在最后处理。[运行入口](../src/v20rfamix_run.py)将 \(b^{-7}\) 的总归一化计入后保留到 \(b^0\)。两个分支的结果、最高切口主项及低拓扑只可各加一次。

对更高 \(N\) 可先用精确恒等式
\[
 B_0=y+rE+sU=y+\frac{T-rsZ}{x}
      =\frac{A-yrR}{x}+sU,\qquad B_1=\frac{W-T}{y}.
\]
这使 \(Z^{-1}\) 支上同时保留 \(T\) 和角极点的 \(B_0^m\) 只剩 \(y^m\)。\(U^{-1}\) 支若还需保留 \(A\)，则只剩 \((-yrR/x)^m\)。若希望保留 \(A\) 而允许 \(R\) 的幂次较小，还可保留 \((y+rE)^m\) 原样。保留全部三个质量分母的贡献中，\(B_1\) 与显式 \(W\) 的总次数最多为 \(k-1\)，因此新增的腿 3 高次 Wick 收缩都可以分流到较低拓扑。每种展开须保留相应约去分母的全部后代。

任意 \(N\) 的闭式系数给出三个例外主项的全部投影。普通谐和支的有理幂随 \(N\) 增长，联合端点也会出现更高 Taylor 项。上述实际积分及补偿程序只实现到 \(N=1\)。

## 更高次联合端点的生成公式

对 \(m=\sum d_i-X_2-k-1\ge0\) 的 \(Z^{-1}\) 支，若 \(X_2-d_0-d_2+1\ge0\)，则领先的 \(P\) 幂至少等于 \(m\)。每取两阶 Taylor 系数，角平均后这个幂最多降低一。共同角泡中的 \(1/\Gamma(\rho-j)\) 仍然含有 \(\rho\)，无需处理真的 \(1/\rho\) 极。若此界不成立，[生成器](../src/v20rfamix_taylor.py)会要求保留调节参数，不能套用这个有限部公式。

所有 Taylor 系数都由 \(f(z)=1+\sum_{h\ge1}f_hz^h,\ f(z)^\gamma=\sum_{n\ge0}p_nz^n\) 的恒等式产生
\[
 p_n=\frac1n\sum_{h=1}^n[(\gamma+1)h-n]f_hp_{n-h}.
\]
角平均可用母多项式表示。模去 \(Z_0\) 分子后，
\[
 \left\langle(\xi a_2+a_3)^{2j}\right\rangle
 =\frac{(2j)!}{4^j j!(1+b)_j}
 [(\xi+1)(\xi D+P)]^j.
\]
切向分量的高阶项则由
\[
 f(\zeta)=1+\sum_{j=1}^{\infty}\frac{2b(1+3b)_{j-1}}{(1+b)_j}\zeta^j
\]
给出。故任意指定的 Taylor 阶都能用同一组射线字母生成。

[生成器测试](../tests/v20rfamix_taylor_test.py)在 \(b\) 的截断环内比对了 180 组零阶、次领阶角系数和 16 组切向系数。另取 \(b=0\) 和 \(v_2=(2,0),v_3=(3,\mathrm i)\)，这时 \(D=4,P=8,Z_0=0\)。沿圆周旋转，两个投影为 \(z+z^{-1}, 2z+z^{-1}\)。用有理插值求常数项，绕开张量配对，在 \(k=1,2\) 上分别复核至 \(\tau^6\)。

### 两质量独立核对

[插入测试](../tests/v20rfamix_insert.py)从 \(I=(7,15),J_{\rm list}=\varnothing,\ell=1\) 直接计算两种角分子。取
\[
 X=(0,0,-1,1),\quad D=(0,2,0,0,-1)
\]
以及
\[
 X=(0,0,-2,2),\quad D=(0,2,-1,0,-1).
\]
两种输入的 \(m\) 都是 1。先用独立的二质量 Schwinger 参数和完整 \(W^{-\rho}\) 权重算出答案，再插入 \(T/T\)，用三质量的普通角积分、谐和支、切向补偿及 \(\Delta_W\) 分别算一遍。第一种输入的 \(b^{-3},b^{-2}\) 系数是 \(11/1050,-12389/88200\)，第二种是 \(-3/50,871/1000\)。[第一组](../results/v20rfamix_insert_0.json)与[第二组](../results/v20rfamix_insert_2.json)的全部极点和有限项的精确差均为零。

### 两支张量的压缩

记右支变量 \(B=1+c,s\)，余下变量 \(t,y\)。
\[
 Z=B(1+t)-1,\qquad K=Z+Byt,\qquad M=1+s+By .
\]
右支的有理式只涉及 \(B,s,Z,K,K+sZ,M,1+s\)。先取每个因子的最小整数幂，再把余下的分子视作 \(B,s\) 的多项式。各项系数只有 \(y,t\)，所以可放到左支积分中。由此将数百个不同幂串化为一组固定分母乘 \(B^i s^j\)。[压缩程序](../src/v20rfamix_rank.py)和[逐项程序](../src/v20rfamix_run.py)都沿用同一射线次序，所有变换在有理数域及 \(b^8=0\) 的截断环内完成。第二组插入检验采用了压缩程序。最终只保留 \(b^{-7}\) 乘这个截断环所能确定的阶数。

## 复算入口

以下命令从项目根目录运行。需要已生成四粒子输入、零阶的三个主项表以及各低拓扑表。Python 3.12 的本地依赖位于 build/lib。分组表、角联络结果和检查点都用独立的 v20rfamix 前缀。

~~~powershell
$env:PYTHONPATH = "$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS = "1"
python src/v20rfamix_base.py
python src/v20rfamix_red.py S J
python src/v20rfamix_master.py --export
python tests/v20rfamix_cert.py
python tests/v20rfamix_cert_expr.py
python tests/v20rfamix_point.py
python tests/v20rfamix_ratio.py
python tests/v20rfamix_taylor_test.py
python src/v20rfamix_W.py 0 1 2 4
python src/v20rfamix_core.py 4 0 1 2
python src/v20rfamix_rank.py "-2,0" "-2,1" "-2,2" "-2,4"
python src/v20rfamix_rank.py 3,0 2,0 0,0 1,0
python src/v20rfamix_rank.py 0,1 1,1 2,1
python src/v20rfamix_rank.py 0,2 1,2 2,2
python src/v20rfamix_rank.py 0,4 1,4 2,4
python tests/v20rfamix_insert.py 0
python tests/v20rfamix_insert.py 2
python src/v20rfamix_merge.py
python tests/v20rfamix_final.py
~~~

[角态比例检验](../tests/v20rfamix_ratio.py)在 78498 个非零项上逐个核对了方向 3 的比例。颜色编号 \(0,1,2,4\) 对应的系数依次为 \(1,-3/2,1/2,0\)。其余三个方向单独求值。

三质量的 \(W\) 补偿在 \(b^{-3}\) 的四个系数为
\[
 \left(-\frac{44}{25},-\frac{49822}{225}+\frac{68\pi^2}{3},
       \frac{243997}{1440}-\frac{205\pi^2}{12},0\right).
\]
切向端点的同阶系数恰为上述四项的负值。合并后只有 \(b^{-2}\) 及以下发散度的项。[合并入口](../src/v20rfamix_merge.py)检查这个相消关系，并分别核对 direct、S、J 三组低拓扑的颜色行数、\(1/\rho\) 留数及 \(C_FC_A T_F n_f\) 的独立早期汇总。
