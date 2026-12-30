# 固定正虚度的初级辐射角分布

沿用 [primary_sub.md](primary_sub.md) 的颜色、相空间、形状因子和减除定义。单位 \(Q^2=1\)。给出在每个 \(0<u<1\) 上的三类角密度。这里 PP 包括 \(\{1,2,5\}\) 内全部非自关联对，PS 是它们与 \(\{3,4\}\) 之间的全部对。没有实胶子时去掉 5。SS 公式见前页。数表不含分布端点，不能直接加入对 u 积分后的结果。

## 1. 把 PP 的两个根同时消去

在 \(P=q-K,\ S=P^2\) 静止系，实事件三条腿的能量写成 \(\sqrt S f_i/2\)，其中
\[
 f=(1-y,1-x,\rho),\quad x=s_{15}/S,\quad y=s_{25}/S,\quad \rho=x+y .
\]
设 \(R=s_{ij}/S,\ w=R/(f_i f_j)\)。对 \(12,52,15\) 依次有 \(R=1-\rho,y,x\)。令观察者的四速度为 \(U=q\)，在 P 静止系中记 \(U^0=\gamma,\ v=\sqrt{1-1/\gamma^2}\)。则
\[
 L=\sqrt{1-(1-u)/\gamma^2},\qquad T=\frac{1-u}{1+L},\qquad
 \sqrt S=T/\gamma,\quad k=Tv .
\]
对一般方向，若极角余弦取沿 P 的 boost 方向，\(z=w(1-v^2)/[(1+c_iv)(1+c_jv)]\)。src/primary_fixed.py 中 pp 直接求两个根，剔除区间外的根。每个内根乘 \((1+c_iv)(1+c_jv)/\sqrt{\mathcal D}\)，其中 \(\mathcal D\) 是把上式交叉相乘所得二次式的判别式。并根曲线有可积平方根尖峰，二阶矩可发散。因此只把它当作独立的数值对照。

主算法 cyl 改在被测两光线的静止系中参数化 U。这里先分别将两条光线的时间分量在 P 静止系归一为 1，再取它们之和的静止系。该系中两光线为 \(\sqrt w(1,\pm\mathbf e_3)\)。于是 \(z=(1+U_\perp^2)^{-1}\)，以 \(\eta\) 表示纵向快度，\(\phi\) 表示横向方位。逆变换给
\[
 \gamma=\frac{\cosh\eta+\sqrt{(1-w)(1-z)}\cos\phi}{\sqrt{wz}},\qquad
 D_i=f_i\sqrt{w/z}\,e^{-\eta},\quad D_j=f_j\sqrt{w/z}\,e^\eta,\quad
 D_l=2\gamma-D_i-D_j.
\]
\(D_i=x_i/\sqrt S\)，故 \(p_i\cdot K=\sqrt S(D_i-\sqrt S f_i)/2\)。分别把 \(i,j,l\) 的结果放回 \(1,2,5\) 的槽位。正能及 \(0<S\le (1-\sqrt u)^2\) 自然满足。观察者的质量壳测度 \(d^3U/U^0=\gamma^4 v^2dv\,d\Omega=d(U_\perp^2)d\eta\,d\phi/2\) 给
\[
 2k|dS|\,\frac{d\Omega}{4\pi}\delta(z-z_{ij})
 \longrightarrow \frac{T^3}{L\gamma^4 z^2}\,d\eta\,\frac{d\phi}{2\pi}.
\]
这一步用到 \(|dS/dv|=2vT^2/L\)。乘能量权 \(SR/(2z)\)，再乘 \(S\langle P_4^2\rangle/32\)，即为每个真实配对。四体对应 \(w=1,f=(1,1),R=1\)，乘 \(\langle\mathcal B\rangle/16\) 和 \(\langle H\rangle/16\) 分别给 Born 与有限干涉。相减和正负方位平均后才对 \(x,y\) 积分。设 \(x=\rho b/2,\ y=\rho-x\) 并用交换对称性，测度为 \(\rho\,d\rho\,db\)。

在 \(x=0\) 边，12 和 52 的 \(w\to1\)，两对的 \(R\) 之和为 1，两个相应实核合成映射树。15 的 \(w\to0\)，固定内部 z 有 \(\gamma\gtrsim1/\sqrt{w}\)，测度抑制为 \(O(w^2)\)。在软边，含 5 的 \(R\) 消失，12 复原映射树。配对 \(\phi,\phi+\pi\) 抵消横向动量的一次项。对固定内部 z 及正 u，\(\gamma\ge (1-\sqrt{1-z})\cosh\eta/\sqrt{wz}\) 控制大快度。与前页的 \(SxyP_4^2\) 界合用，\(\rho,b\to0\) 角落也可展开。不能把这个界当作一致的 \(u\to0\) 估计。

小角时 \(\eta,\phi\) 在最小 \(\gamma\) 附近有宽度约 \(\sqrt z\) 的峰。adapted 取 \(\tanh\eta=\sqrt z\tan[(2t-1)\arctan(1/\sqrt z)]\)，\(\tan\phi=\sqrt z\tan(\pi t'/2)\)，用反射及正负配对折至首象限。b 用等权均匀及 \(b=zs/[1-(1-z)s]\) 两通道的联合密度。早期原型的快度 Jacobian 将 \(\arctan(1/\sqrt z)\) 误放分母，均匀常数检验得到 0.462 而非 1。现代码已更正。直接用能量积分检验 PP 的 \(3\mathcal B/2\)，在 [测试](../tests/test_primary_fixed.py) 中另有二次根与柱坐标两条路径。

## 2. PS 的圆周投影

将衰变腿方向记为 K 静止系中的 \(\mathbf n\)，对每个 \(\mathcal B,H,P_4^2\) 写成 \(\mathbf n^t M\mathbf n\)。常数吸入单位阵。树张量由迹直接得到。一圈干涉在此仅有次级矢量衰变，衰变张量二次，关于初级产生平面反射对称。故只需在四个单位化方向 \((1,1,0),(0,1,1),(1,2,\pm1)\) 上计算，解出 \(M_{xx},M_{yy},M_{zz},M_{xz}\)。避开了次级方向平行 z 轴时的数值退化。采用 [高精度回算](abrr_virt.md) 的经验触发器。

令 \(K=(E,0,0,k)\)，\(\boldsymbol v=k\mathbf e_z/E\)，\(\boldsymbol p_i^*\) 为 K 系中初级三动量。设
\[
 h=\frac{p_i\cdot K}{x_i E},\quad R^2=(h-z)^2+\frac{u}{E^2} z(1-z),
 \quad \mathbf a=\frac{\sqrt u\,\boldsymbol p_i^*/(x_i E)+z\boldsymbol v}{R},
 \quad m=(h-z)/R .
\]
\(\mathbf a\) 为单位轴，角度 delta 固定 \(\mathbf n\cdot\mathbf a=m\)。写 \(d=\boldsymbol v\cdot\mathbf a,\ \boldsymbol w=\boldsymbol v-d\mathbf a,\ l=1+md,\ s=1-m^2\)。两条次级腿交换后给相同贡献。由圆周上单位向量二阶和四阶矩的系数 \(1/2,1/8\) 得
\[
 \frac{x_i E}{2R}\left[
 m^2(l^2+s|\boldsymbol w|^2/2) M_{aa}
 +2mls M_{aw}+s(l^2/2+s|\boldsymbol w|^2/8)(\operatorname{tr} M-M_{aa})
 +s^2 M_{ww}/4\right].
\]
此式含能量权、两个次序及 delta 的 Jacobian。逐个初级腿应用后求和。对每个事件，PS 的零次矩和一次矩分别为 \(2E(1-E)\operatorname{tr}M/3\)、\((E-u)\operatorname{tr}M/3\)。在 64 个点用 144 阶数值积分验证，两矩最大缩放误差小于 \(8\times10^{-14}\)。

## 3. 复算和数值

~~~sh
python src/primary_fixed_mc.py 6
python src/primary_fixed_moment.py
python tests/test_primary_fixed.py
~~~

以 \(u=0.075\) 计算九角。PP 采用 16 组 \(2^{16}\) 点 Sobol，直接双根对照每组 \(2^{14}\) 点。PS 为 16 组 \(2^{15}\) 点，虚图与 Born 用 36、60 阶双重 Gauss 积分。PP 虚图为 96、192 阶。SS 的 \(4u/(1+u)^2\) 以下无运动学支撑，以上按前页算法。结果与完整随机化样本见 results/primary_fixed.json。半角每单位 \(du\,dz\) 为
\[
 17.48514(201)-11.74611(660)-4.16746(115)=1.57156(699).
\]
括号为各自有限样本的标准误，虚图网格变化另计约 \(6.0\times10^{-6}\)。两种 PP 方法九点最大差为 1.63 个估计标准误以内，双根路径的长尾使该比值只作诊断。results/primary_fixed_moment.json 分别按原始事件和角度投影计算 \(6z(1-z)\) 矩，不用九点插值。三对的 RR 减天线及三对的 Born 控制项的六个差中，最大的是 PS 实图，差为 \(0.02461\) 即 2.78 个估计标准误。该检验不含 H。数值不作严格界声明。
