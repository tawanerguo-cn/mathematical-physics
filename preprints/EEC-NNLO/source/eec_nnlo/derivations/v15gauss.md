# 五体逐点角度的统一高斯积分

以有限角度 \(0<z<1\) 为目标。这里给出全部双实树分母的同一个角核，将一般分子化成至多四阶的有限微分。例子从原始协变分子一直算到 Laurent 常数，并对同一分子做 C 参数矩。其它通道已走通到参数被积函数，剩余参数积分依然可能有交叠发散。

## 一、先把测量化成一个径向量

用 [两参考腿静系](v4toric.md) 取测量腿 1,2。\(h=1-\epsilon,\ \hat s_{12}=1\)，i,j 为其余三腿，
\(\hat s_{1i}=v_i|y_i|^2,\ \hat s_{2i}=v_i,\ \hat s_{ij}=v_iv_j|y_i-y_j|^2\)，每个 y 有 \(2h\) 个横向分量。记
\[
 \Sigma=\sum_{a<b}\hat s_{ab},\quad s_{ab}=\hat s_{ab}/\Sigma,\quad
 \lambda=(1-z)/z=|\sum v_i y_i|^2/\Sigma .
\]
最后一步来自 \(z=1/(\Sigma x_1x_2)\)。于是 \(z x_1x_2/2=1/(2\Sigma)\)，乘 z 后换元到 \(\lambda\) 的密度为 \(z^3 E(z)\)，E 表示这一对的 dz 谱。采用
\[
 d\Pi_5=\left[\frac{\Gamma(2h)}{\pi^h\Gamma(h)}\right]^3
 \Sigma^{-5h}\prod_i v_i^{2h}\,d\log v_i\,d^{2h}y_i .
\]
先不乘 Born 的 \(\mathcal N_5\) 和输入行权。输入为齐次 m 次多项式 \(N(s)\) 除 \(\prod s_I^{d_I}\)，其中 \(s_I=\sum_{a<b\in I}s_{ab}\)，\(d=\sum d_I=m+2\)。对 \(\lambda^\nu\) 作 Mellin 矩，\(\Sigma\) 的分母幂为 \(p+\nu,\ p=5h-1\)。

将 \(\Sigma\) 与各个分母的 Schwinger 参数分别取为 R 与 \(Rt_I\)，先令 \(w_{ab}=1+\sum_{I\supset\{a,b\}}t_I\)，引入独立边源，分子替换为 \(R^{-m}N(-\partial_w)\)。指数中的正二次型为
\[
 C+y^T A y,\quad C=w_{12}+d_0^T v,\quad
 A=\mathrm{diag}(v) M,\quad M=\mathrm{diag}(a+Lv)-L\mathrm{diag}(v).
\]
这里 \(a_i=w_{1i},d_{0i}=w_{2i}, L_{ij}=w_{ij}\) 在旁观腿上取零对角。积分 y 给出
\(\pi^{3h}\det A^{-h}R^{-3h-\nu}(h)_\nu W^\nu,\ W=v^TA^{-1}v\)。
R 幂积分给 \(\Gamma(\eta)C^{-\eta},\ \eta=p+d-m-3h=2h+1\)。

关键换元为
\[
 c_i=v_i(M^{-1}{\bf1})_i,\quad W=\sum_i c_i,\quad
 P=I+\mathrm{diag}(Lc)-L\mathrm{diag}(c),\quad \xi=P^{-1}a,\quad v_i=c_i\xi_i .
\]
M 与 P 为严格行对角占优的 M 矩阵，逆非负。代入得 \(M=P\mathrm{diag}(\xi)\)，故正正交锥上的逆变换确切。微分 \(P\xi=a\) 得
\[
 \frac{\partial v}{\partial\log c}=\mathrm{diag}(c)P^{-1}\mathrm{diag}(\xi)P,\qquad
 \prod d\log v_i=\prod d\log c_i,\quad
 \frac{\prod v_i^{2h}}{(\det A)^h}=\left(\frac{\prod c_i}{\det P}\right)^h .
\]
故对已经积分的量，可把源导数放在变换后、固定 c 处。先取足够大的实 h 和 \(\nu\) 在零附近，使原相空间树单项式绝对可积（有限多个传播子可用所含任一二粒子边作下界，再用 Hölder）。固定 t 时可在各 w 的小邻域对高斯积分求导，再用解析延拓。若拆分的源项单独取极限不收敛，应保留同一源微分组合或先加解析幂调节。不能在有边界的有限 v 截断上丢掉移动界。

矩中剩余的 \(\Gamma(h+\nu)/\Gamma(p+\nu)\) 由 \(\lambda/W\) 的 Beta 权反演。固定角后得到
\[
 \frac{[\Gamma(2h)/\Gamma(h)]^3\Gamma(\eta)}
 {2z^3\Gamma(h)\Gamma(4h-1)}
 \int_{W>\lambda}\prod_i c_i^h d\log c_i
 \prod_I\frac{t_I^{d_I}d\log t_I}{\Gamma(d_I)}
 \frac{\lambda^{h-1}}{W^h}(1-\lambda/W)^{4h-2}
 N(-\partial_w)[\det P^{-h}C^{-\eta}].
\]
直接做高斯径向积分也得到同一支撑。

## 二、全部分母都只引入一个角度参数比

设 \(c=Wr,\ \sum r_i=1,\ D_0=1+W,\ t_I=D_0 u_I/W\)。定义新边源
\[
 y_{ab}=\sigma_{ab}+\sum_{I\supset\{a,b\}}u_I,\qquad
 w_{ab}=1+D_0 y_{ab}/W.
\]
此处 y 已与横向积分变量无关。对新边按前述顺序取 \(a',d',L'\)，令
\[
 P_0=I+\mathrm{diag}(L'r)-L'\mathrm{diag}(r),\quad
 D=\det P_0,\quad T=D(1+r^Ta')(1+r^Td'),\quad
 V=D[y_{12}+d'^T\mathrm{diag}(r)P_0^{-1}a'] .
\]
因 \(P_0{\bf1}={\bf1},\ r^TP_0=r^T\)，有
\(P=D_0 P_0-W{\bf1}r^T,\ \det P=D_0^2D,\ P^{-1}=(P_0^{-1}+W{\bf1}r^T)/D_0\)，
故 \(C=D_0(T+V/W)/D\)。T,D 正，V 非负。每个分子导数提供 \(W/D_0\)，分母参数测度提供 \((D_0/W)^d\)。由 \(d-m=2\)，与具体迹无关的径向因子为
\[
 d\log W\, W^{2h-2}D_0^{1-4h}\lambda^{h-1}(1-\lambda/W)^{4h-2}
 D^{\eta-h}(T+V/W)^{-\eta}.
\]
令 \(t=\lambda/W=(1-z)\rho/(1-z\rho)\)。幂次恰使 \(1-z\rho\) 的公共幂相消。用 Euler 积分得到
\[
 \boxed{\displaystyle
 E(z)=K_h[z(1-z)]^{h-1}
 \int_{\Delta_2}\prod_i r_i^{h-1}dr_i\,\delta(1-\sum r_i)
 \int_{u_I>0}\prod_I\frac{u_I^{d_I-1}du_I}{\Gamma(d_I)}
 \left.N(-\partial_\sigma)
 \left[D^{h+1}T^{-\eta}{}_2F_1(\eta,\eta;6h;z(1-V/T))\right]\right|_0}
\]
其中 \(\Delta_2\) 的记号表示以该 delta 限定正象限，只实施一次。\(K_h=[\Gamma(2h)/\Gamma(h)]^3\Gamma(\eta)^2/[2\Gamma(h)\Gamma(6h)]\)。最后乘行权和 [\(\mathcal N_5\)](cdr_phase.md)。实区间内自变量严格小于 1，V/T 大于 1 时用负实支。这个推导没有对 z 作小角或背靠背展开。

[通用程序](../src/v15kernel.py) 先按迹作用在 \((\delta D)^i(\delta T)^j(\delta V)^k\) 上取有限个有理数，避免对超几何函数重复求导。这里 \(\delta\) 表示减去零源值。令 \(m'=j+k\)。Euler 被积函数展开产生 \((1-z\rho)^j(z\rho)^k\)，第 l 项的 \(p'=k+l\) 给
\[
 (-1)^l {j\choose l}\frac{(\eta)_{p'}}{(6h)_{p'}}z^{p'}
 {}_2F_1(\eta+m',\eta+p';6h+p';z(1-V/T)).
\]
另乘 \({h+1\choose i}D^{-i}(-1)^{m'}(\eta)_{m'}/(j!k!T^{m'})\)。若算 C 参数矩，把 \([z(1-z)]^{h-1}z^{p'}{}_2F_1\) 替换为 \(6\mathrm B(h+1+p',h+1)\) 乘增加上、下指标 \(h+1+p',2h+2+p'\) 且自变量 \(1-V/T\) 的 \({}_3F_2\)。此式先在收敛域取，单个拆项在 \(V=0\) 时需注意端点解析延拓。代码的 moment 开关仅用于普通收敛点，不能对超出收敛域的单位自变量逐项求值。

**结构检查。** 固定正参数时，V=0 等价于两测量腿在由每个分母的完全子图组成的图中不连通。由 \(P_0^{-1}\) 的非负路径展开即证。源导数仍会带来 V 的导数，故应在微分后置零。这一类的 z 依赖在上述有限组函数内，所有剩余积分均与 z 无关。[清点](../results/v15inventory.json) 对 v4moments 的非零分子行逐一核验齐次关系，148650 个行和测量对组合中 16628 个不连通。其余 132022 个只有一个比值进入角核。计数包含维数幂、颜色和置换，未按线性关系归并。对于后者，可在 \(z_0\in(0,1)\) 展开 Euler 分母，因 \(\rho(1-V/T)\le1\)，展开比模至多 \(|z-z_0|/\min(z_0,1-z_0)\)，在收敛域可统一控制尾项。对 h 的延拓仍需处理 r,u 的边界，不能由此直接交换 Laurent 极限。

[四通道首行](../results/v15kernel.json) 以 h=1.27、z=0.71、两种测量对检查。固定 r,u 对标量部分直接积 W，原矩阵在 t 很小时病态，截去 \(t<10^{-13}\)（这些固定点上被积函数为 \(O(t^{2h})\)）。另以高精度混合微分独立检查第一条 RRg 行的两种测量，分别有 \(V/T=0,93/121\)。两者均属被积函数验证。

## 三、一个真实张量分子的全部剩余积分

取 rrblocks('RRg') 首行、FFF、测量 12。行权 \(1/128\) 抵消分子 128，核为
\[
 \frac{s_{13}s_{25}[(s_{13}+s_{34})(s_{15}+s_{45})-s_{14}s_{35}]}
 {s_{13}^2s_{134}^2s_{25}^2}.
\]
[运行器](../src/v15gauss_run.py) 直接断言与原迹相等。此行仅按原来的置换约定使用，不单独赋予规范不变意义。取
\(r=(xy,(1-x)y,1-y),\ u_{13}=T_1/(xy),u_{134}=U_1/y,u_{25}=V_1/(1-y)\)，
\(e=T_1/(1+T_1+U_1),k=U_1/(1+U_1),l=V_1/(1+V_1)\)。
零源处 \(D=1+U_1,\ T/D=(1+T_1+U_1)(1+V_1), V=0\)。
实际计算用第一节的微分，在 \(s=W/(1+W),q=1/(1+W)\) 下，
\[
 \mathrm{diag}(c)P^{-1}
 =s[\mathrm{diag}(r)-k r_3r_4(e_3-e_4)(e_3-e_4)^T/y]+Ws rr^T .
\]
对旁观边 ij 微分此矩阵 H 得
\(-r_i r_j H b b^T H,\ b=e_i/r_i-e_j/r_j\)。对测量腿到旁观腿的边只需微分双线性型 C。抽出一个 \(1-l\) 后，[程序](../src/v15gauss.py) 得 172 个单项式。每项 \(x^iy^je^mk^ol^ps^a q^b\) 乘五个 Beta 积分
\[
 \mathrm B(h-2+i,h)\mathrm B(2h-4+j,h-2)
 \mathrm B(2+m,2h-1)\mathrm B(2+o,3h-3)\mathrm B(2+p,2h).
\]
取五个指标全零的乘积为 \(B_0\)。[有理化简](../src/v15gauss_reduce.py) 仅余 \(s^4,s^3q\)，系数依次为
\[
 R_0=L(2h-1)(2h+1),\quad R_1=L(4h-3),\quad
 L=\frac{(h-2)^2(2h-3)(2h-1)(3h-2)}{3(3h-5)(3h-4)(3h-1)} .
\]
由 \(q/s=z\rho/(1-z\rho)\)，完整 Born 归一单行谱为
\[
 \boxed{\mathcal N_5 K_h B_0 [z(1-z)]^{h-1}
 \sum_{j=0}^1 R_j \frac{(\eta)_j z^j}{(6h)_j}
 {}_2F_1(\eta+j,\eta+j;6h+j;z)} .
\]
在 h=1，\(B_0\) 有二极，其余因子在开区间解析。直接以 \(\epsilon^2\) 乘上式，求第 0、1、2 阶 Taylor 系数即可，Gauss 级数对任意内点局部一致收敛。C 矩按上节替换，此处 j=1 的单位自变量级数在 h=1 仍绝对收敛。[九点](../results/v15gauss.json) 用两种 Euler 形式和复圆，z=1/2 的二极、单极、常数为 0.003116155097714、0.03496461014998、0.1733617590877。[矩](../results/v15g_moment.json) 的三项为 0.00618879719953、0.0757295260712、0.423225441285。此数既无其它测量对也无其它图。

[矩实现](../src/v15g_moment.py) 对 \({}_3F_2(1)\) 的第 n 项 \(a_n\) 写余和 \(na_nP(1/n)\)。以 x 为 1/n，上下指标为 A,B，则
\[
 P(x)\prod_{b\in B}(1+bx)-P(x/(1+x))\prod_{a\in A}(1+ax)=x\prod_{b\in B}(1+bx).
\]
逐阶解出渐近尾，90 项配 13 阶和 180 项配 17 阶对照，另对 h=1.1 直接求超几何，对 h=3 用 72 点 Jacobi 直接积 z。这里为数值诊断。

## 四、独立相空间检查和失败例

[独立路径](../src/v15gauss_check.py) 令 \(K=p_3+p_4+p_5,\ M=K^2,\ g=s_{12}, A=x_1-g,B=x_2-g\)。先取 \(x_1=t,x_2=(1-t)v/(1-zt)\)，\(M=(1-t)(1-v)\)。在 K 静系取 \(w=2K\cdot p_5/M,\ x=s_{15}/(wA)\)，则 \(Z=gM/(AB)\)，\(s_{25}/(wB)=R-\sqrt{R^2-(x-Z)^2}\cos\phi,\ R=x+Z-2xZ\)。逆数角平均为 \({}_2F_1(1,1/2;h;1-(x-Z)^2/R^2)/R\)。再在 34 静系对 \(u=s_{13}/(A-s_{15}),\,v'=s_{35}/(wM)\) 用
\[
 \langle1/u\rangle=Q=(2h-1)/(h-1),\qquad
 \langle v'/u\rangle=1+(Q-2)s_{15}s_{34}/[(A-s_{15})wM].
\]
这是按相对方向条件平均后的一次 Beta 矩。于是剩下四维 Gauss-Jacobi 求积。h=3、3.35 和三个 z 上 40 阶最大相对差 \(6.12\,10^{-10}\) 以内。此处在绝对收敛维数独立验证，不能代替四维物理余项检查。

调试时初稿把 34、45 对调且径向遗漏 \(1/\lambda\)。修正后 h=3,z=0.5 仍有约 15% 偏差。最小例为 \((x,y,e,k,l,W,h)=(.3,.5,.2,.4,.5,1.4,2.4)\) 的 \(\partial_{a_3}^2\partial_{a_5}\partial_{d_5}\)，混合微分除公共量给 0.204493449888，错误展开给 0.3031314668928。原因是二阶混合导又多乘一次 \(1/[(1+T_1+U_1)(1+V_1)]\)。现已逐项修复并加入回归。矩尾递推初稿漏了一个指标对乘积，h=3 两路相对差 \(8.63\,10^{-10}\)，补回后低于 \(9\,10^{-17}\)。

## 五、继续消去传播子参数

[Euler 积分中的单条边](../src/v15pivot.py)。固定 \(t=z\rho\)。对任一二粒子分母的 Schwinger 变量 u，D,T,V 都是仿射函数，而且对保留任意边源仍成立。若连接两条旁观腿，P 的改变量是秩一，V 的加边行列式也是秩一更新。若接测量腿，只改变一个测量向量或 12 元。展开源后写 \(D=D_0+A u,\ (1-t)T+tV=K_0+B u\)，此处 D 的下标 0 表示去掉该条边。项的结构为
\[
 \int_0^\infty\frac{du}{\Gamma(d)}
 u^{w-1}(D_0+Au)^p(K_0+Bu)^{-q},\quad
 w=d+l,\quad p=h+1-i,\quad q=\eta+j+k .
\]
d 为该边重数，l 是源系数多项式的幂，不超过 i+j+k。置 \(x=Bu/(K_0+Bu)\)，提出
\(D_0^p K_0^{-q}(K_0/B)^w/\Gamma(d)\)，余下
\[
 \mathrm B(w,q-p-w){}_2F_1(-p,w;q-p;1-AK_0/(BD_0)).
\]
若 A=0 则直接用 \(\mathrm B(w,q-w)\)。公式从 h 足够大开始。用次数上界作有理数插值，再对一个额外整点复核，没有按物理结果拟合。四组[验证](../results/v15pivot.json)在 h=3.35、t=.42 比较同一多项式的直接半轴积分。

[共用一个测量腿的所有二粒子分母](../src/v15star.py) 可连同 Euler 角一起消去。取这条腿排第一，其余固定。D 与这组变量无关，\(K=K_0+\sum K_e u_e\)，各 \(K_s=T_s(1-z\rho)+V_s z\rho\) 均仿射。按总次数界，用正整数格点及零点作精确 Newton 差分求出每个源系数的多项式。对幂 \(l_e\)，令 \(\delta_e=d_e+l_e,\ S=\sum\delta_e\)。Dirichlet 积分把 \(K^{-q}\) 替为
\[
 \frac{\Gamma(q-S)}{\Gamma(q)}
 K_0^{S-q}\prod_e(d_e)_{l_e} K_e^{-\delta_e}.
\]
测量对自身的边有 \(K_e=z\rho\)，提出其幂并相应移动 Beta 参数。其它因子都为常数乘 \((1-x_e\rho)^{-\beta_e}\)。连同第二节给出的 \((1-z\rho)^j(z\rho)^k\) 展开式，角积分只剩 Lauricella \(F_D(a;\vec\beta;c;\vec x)\) 乘 Beta 比，其中 \(a=\eta+k+l_0-\delta_{12}, c=a+4h-1\)，\(l_0=0,\ldots,j\)。\(\vec\beta\) 含 \(q-S\) 及各个非 12 的 \(\delta_e\)。

取 \(m=\min(0,x_i)\)，用 \(\rho=y/(1-m+my)\) 把所有自变量化为 \((x_i-m)/(1-m),-m/(1-m)\)，附加指数 \(c-\sum\beta_i\) 并乘 \((1-m)^{-a}\)。在绝对收敛域内，令 \(H(y)=\prod(1-x_i y)^{-\beta_i}\)，由 \(H'/H=\sum\beta_i x_i/(1-x_i y)\) 得有限递推。第 n 项乘 \((a)_n/(c)_n\)。程序采用数值截尾，所列误差为复核差。接近 1 可能慢，超限报错。物理 h 附近单项 Gamma 极点需用共同 Laurent 展开。

[实际迹](../results/v15star.json)取首行及分母掩码 (5,9,13,13,18,18) 的首个非零干涉分子，后一项同步消去 13、14 两条边。固定其它参数为有理数，程序保留原分子，未乘输入行权和外归一。与消去两边后直接积 Euler 角的相对差小于 \(4\,10^{-30}\)，这项检查只独立覆盖角积分。按原始行和测量对计，共有 81919 项可选一条、56548 项可同时选两条，10183 项没有连到测量腿的二粒子边。最后一类中 1680 项完全没有二粒子分母，例如四胶子顶点可能少传播子。这些仍可使用第二节。上述类型是对已检查输入结构的分类，不表示已算出对应数量的物理积分。
