# 最后六个双轴干涉的锥变换和物理维数延拓

沿用 [v4r 第 1、4 节](v4r.md) 全部归一化和 [六对列表](v7ward_six.md)。这里只谈五体树级裸 PP 的 \(C_F C_A T_F n_f\)，Born、CDR、\(a=\alpha_s/(2\pi)\)。非对角图对系数内已有因子 2，探测器仅测 12 与 21。结果不能直接加入匹配角谱。

## 1. 将径向和角向平均合为一个积分

记 \(h=1-\epsilon,\ x=x_1,\ y=x_2,\ R=zxy,\ m=1-x-y+R,\ A=x-R,\ B=y-R,\ U=1-y,\ V=1-x,\ Z=mR/(AB),\ W=1-Z\)。保留 v7 的 \(t,u,v\)，写 \(c=1-t,\ b=tu,\ b'=tv\)。四个角分母依次为
\[
 A b,\quad B b',\quad Uc+A(t-b),\quad Vc+B(t-b').
\]
[原始行](../src/v7ward_six.py) 先把 \(t^j u^i v^k\) 改成 \((1-c)^{j-i-k}b^i b'^k\)，本组 440 行均有 \(j\ge i+k\)。若分子有 \(A b\)，先约同名分母。若只剩负号分母，用 \(A b=A+mc-[Uc+A(t-b)]\) 降幂。另一轴相同。全程用 \(\mathbb Q(\epsilon)\) 合并，见 [resolve 和 decomp](../src/v8six.py)。

给 \(c,b,b',t\) 同乘独立 Gamma 随机变量 \(T\)，形状 \(3h\)，速率 1。由于 \(t\) 服从 Beta\((2h,h)\)，\(Tc,Tt\) 独立且形状为 \(h,2h\)。角平均可用一个 \(2\times 2\) Wishart 行列式表示。对球面上均匀的单位向量 \(\mathbf n\) 只需用
\[
 \langle(l-\mathbf g\cdot\mathbf n)^{-2h}\rangle
 =(l^2-|\mathbf g|^2)^{-h}.
\]
这是将单轴余弦化为 Beta\((h,h)\) 后直接积分所得。在 \(l>|\mathbf g|\) 时取正实支。四条分母先分别提出 \(A,B,A,B\)，再用非负 Schwinger 参数 \(p,q,r,s\)。没有的分母将对应参数置零且不积分。记
\[
 C=1+rU/A+sV/B,\quad
 D=1+p+q+r+s+pr+qs+Z(pq+rs)+W(ps+qr).
\]
前式来自 \(Tc\)，后式来自 \(Tt\)。因为两探测轴夹角余弦为 \(1-2Z\)，将两轴合矢量代入 \(l^2-|\mathbf g|^2\) 正给 D。

若余下 n 个角分母，分子 \(c^{\ell-2}b^i b'^j\) 的平均为下式对这些参数作 \(0\) 至 \(\infty\) 积分，再乘提出的分母之倒数
\[
 \frac{(h)_{\ell-2}}{(3h)_{\ell+i+j-2-n}}
 C^{2-h-\ell}D^{-h}
 \sum_{k=0}^{\min(i,j)}(-1)^k k!\binom ik\binom jk(h)_{i+j-k}
 (D_p/D)^{i-k}(D_q/D)^{j-k}(Z/D)^k .
\]
分母的 Pochhammer 来自除去 T 的总齐次矩，有限和来自 \((-\partial_p)^i(-\partial_q)^j D^{-h}\)。先在大实 h 的收敛域使用，再延拓。该步骤保留角分母任意重叠，不依赖四维角公式。

## 2. 两个正号参数可以显式积掉

以下 \(D,D_p,D_q\) 表示 \(p=q=0\) 处的值。记 \(G=1+r+s,\ L=ZD/(D_pD_q)\)，有 \(D_pD_q-ZD=WG^2,\ 0<L\le Z\le z\)。若仅有 p，\(D^{-h}\) 积分为 \(-D^\epsilon/(\epsilon D_p)\)。此时没有 i，j 至多为一。若带 \(D_q/D\) 因子，就再乘 \((L-\epsilon)/(1-\epsilon)\)，这由直接求导得到。仅有 q 时对换。

双正号存在时 \(i=j=0\)。先积 p，继而令 \(q=D v/D_q\) 再令 \(u=1/(1+v)\)。得到
\[
 J=\frac{D^{1+\epsilon}}{-\epsilon D_pD_q}
 \int_0^1\frac{u^{-1-\epsilon}\,du}{L+(1-L)u}
 =\frac{D^{1+\epsilon}}{\epsilon^2D_pD_q}\,{}_2F_1(1,1;1-\epsilon;1-L).
\]
为消除 \(L\to0\) 合流，在 \(-1<\Re\epsilon<0\) 把积分写成正半轴减去 \(u>1\) 的尾段，随后按恒等式延拓
\[
 \boxed{J=\frac{\pi\epsilon}{\epsilon^2\sin(\pi\epsilon)}\,
   \frac{1}{Z}\left(\frac{WG^2}{Z}\right)^\epsilon+
 \frac{D^{1+\epsilon}}{\epsilon D_pD_q}
 \sum_{n\ge0}\frac{n!}{(1+\epsilon)_{n+1}}L^n.}
\]
固定 \(0<z<1\) 时，第二项级数和所需有限阶导数在 \(0\le L\le z\) 一致收敛。第一项不含 D，对其做扇区时无需针对 D 再分割。由此六对最多只剩 **两个能量和两个负号参数**，没有额外角平方根。直接使用未连接的 Gauss 函数在固定能量和非整数维数检验，见 [独立实现](../src/v8six_fixed.py)。

## 3. 统一的端面延拓

用 [v4r 第 7 节](v4r.md) 的能量射影变量 \(X,P,Q\)，最大者置 1，\(\kappa=1-z,\ E=X+P+Q,\ Z_0=\kappa(X+P)+Q,\ R_0=\kappa X+P+Q\)。\(x=X/E,\ y=Q/Z_0,\ Z=zP/R_0\)，能量测度为 \(\kappa(xy)^{2h}m^{2h-1}/(E Z_0^2)\) 乘其余两个变量的微分。负号参数可分别按 1 分半，或在 \((1,r,s)\) 中选最大者作射影分母。程序同时对 \(X+P,Q+P,C,D,G\) 作单项式化。\(D_p,D_q\) 与 G 同阶。正系数多项式的最低次数单项式逐个检查存在。用整数矩阵 M 记录从单位立方体到 \((X,P,Q,p,q,r,s)\) 的幂次，逆变量取负次，保持对数测度的绝对行列式为 1。完整次数和 h 斜率见 dualchart。正则单元的幂用实对数。所有轴的 Mellin 指数为 \(b-d\epsilon\)，程序检查 \(d\ge0\) 且当 \(b\le0\) 时 \(d>0\)。因此两支都有公共的大实 h 收敛区间，避开拆分的离散参数极点。使用 projective 的划分时包括有理系数在内至多四极点。

每一轴在 N 个移位 Legendre 零点用 Lagrange 基 \(\ell_j(y)=\sum a_{ji}y^i\) 插值平滑部分。用精确亚纯矩
\[
 w_j(\epsilon)=\sum_i\frac{a_{ji}}{b+i-d\epsilon}
\]
代替通常求积权。对应于先作有限阶端面 Taylor 减除再加回显式 Mellin 极点。每个固定内角下单元在实立方体某一复邻域解析，因此插值逼近在有限阶导数范数下收敛。该论证针对精确算术，实作的高阶差分会放大舍入。乘 v4r 第 4 节的 \(\mathcal N\) 后输出裸结果。未作任何外部物理数据拟合。

## 4. 一项可显式算完的极点

对 \((2,3)\)，单负号及无角分母项至多二极点。双负号块在基本扇区分法下只有四个三极点扇区，来自 \(P\to0\) 同时 \(r,s\gg1/P\)，再分 \(r>s,s>r\) 和 \(X,Q\) 的两张图。此时 \(D\sim Zrs\)。将 decomp 的双负号行在 \(\epsilon=0\) 直接求和，乘 \(mC\) 后于 \(m=0\) 得 \(-4 R^2(R+A+B)/(AB)=-4R^2/(AB)\)。三根斜率分别是 4、3、2，每张图给因子 \(-1/24\)。恢复 \(1/(UV)\)、Jacobian、\(\mathcal N(0)=1/4\)，以 \(v=X/Q\) 合并
\[
 [\epsilon^{-3}]I_{23}
 =\frac{z}{12(1-z)}\int_0^\infty\frac{v^2dv}{(1+v)^3(1+(1-z)v)^3}
 =\frac{z\,{}_2F_1(3,3;6;z)}{360(1-z)} .
\]
在 \(z=1/2\) 给 \(0.00727556485285935\)，20 节点与之相差小于 \(10^{-10}\)。

## 5. 实测与局限

- 在 \(x=.38,y=.29,z=.725,h=6.25\)，未拆分的正号闭式与原始迹数值积分的六对最大相对差 \(2.66\,10^{-11}\)。在 \(h=6.23,z=.5\) 由独立保留所有正参数的路径与 v7 五维直接积分比较，最慢的 \((1,4)\) 八节点相对差约 \(10^{-3}\)，\((2,3)\) 十八节点为 \(4.93\,10^{-10}\)。共用原始 CDR 迹和最后一次衰变投影。
- [中心角小计](../results/v8six_join.json) 把裸六对加到 v7 的 112 对。由三极点至常数约为 \((-0.11844,-1.0310,-2.601,11.0)\)。所取两次离散各图变化的绝对值之和约 \((3.45\,10^{-6},8.72\,10^{-5},.00172,.0174)\)。四极点余量约 \(7.5\,10^{-9}\)，只按旧表可用列相加，旧 112 的四极点另见 v7 记录，未证明消去。
- 误差主要来自 \((1,4)\) 的高阶 Mellin 权。射影法 14、18、22 节点有限项为 18.0555、18.0728、18.1054，四极点残余随阶数升高恶化至 \(2.53\,10^{-7}\)。取 18 作工作值。另一划分 16 节点为 18.0647。这些变化不构成误差界。其余五对有九角试算，但接近端点时个别数值仍严重不稳。例如 \(z=.95\) 时 \((1,3),(2,4)\) 的 18 节点有限项应当对称，却相差逾千。**禁止把试算表当作九角已收敛值**。下一步应对 \(b<0\) 的角点做解析 Taylor 减除，或仅将这些扇区升至多倍精度，并随 \(z\) 重新缩放能量射影图。
- 调试中曾遗漏 \(q=Dv/D_q\) 的 D 因子，产生非零伪五极点。修正后两种正号公式的恒等式已纳入快速测试。收敛维数不能对平滑化后的高次 Mellin 插值直接用低阶 N，验证走普通 Gauss 路径。

~~~bash
python tests/v8six_test.py
mkdir -p build/six8
g++ -O3 -march=native -DFAST -std=c++17 src/v8six_eval.cpp -o build/six8/fast
g++ -O3 -march=native -std=c++17 src/v8six_eval.cpp -o build/six8/eval
python src/v8six_fixed.py
python src/v8six_verify.py
python src/v8six_run.py
for pair in 04 13 14 15 24; do python src/v8six_phys.py "$pair"; done
python src/v8six_max.py
python src/v8six_join.py
~~~
