# 六边插入四体树的全角 GPL 解

取 \(b=-\epsilon,\ h=1+b,\ Q^2=1,\ 0<z<1\)，沿用 [四体树归一](v20four_uv.md) 与 [六个色算符](v11col.md)。这里计算
\[
 W_c=\int d\Phi_4\,{\cal E}_z
 \sum_{i<j}s_{ij}^{\,b}\,{\cal C}_{ij,c},\qquad
 c=(FFF,FFA,FAA,FFf,FAf,S).
\]
S 按 \(\kappa=N_\gamma d^{abc}d^{abc}/N_c\) 单独外乘。取 \([b^{-2},b^{-1},b^0,b^1,b^2]W\) 即够用，外层软投影还要乘 \(g_1/b^2=e^{\gamma_E b}\Gamma(1+b)/b^2\)。合并重叠面和共线延拓时须遵守 [四体分解](v20four.md)。本文只计算 \(W\)。

下文给出**最高权五的有限 GPL 生成式**。三个扇区各用 26 个角函数、10 个第一层字母。对第二层，用 [有理矩阵](../results/v20fourw_gauss.json.gz) 与六个系数文件 \(\texttt{results/v20fourw_t0.json.gz}\) 到 \(\texttt{v20fourw_t5.json.gz}\)，按式 (13)–(16) 直接生成 GPL。数值求和用 [局部幂级数](../src/v20fourw_finite.py)，无需相空间抽样。

## 1. 从真分子到带一条幂权的反冲球面

固定探测腿 1、2，把所有标签的 24 个置换求和除以 4。能量 \(x,y\) 与角度 z 定义
\[
 g=zxy,\quad A=x-g,\quad B=y-g,\quad m=1-x-y+g,\quad Z=\frac{gm}{AB}.
\]
按 12、13、14、23、24、34 排列，六条边为 \(g,u,A-u,v,B-v,m\)。取 \(\xi=u/A\)，固定 \(\xi\) 后
\[
 v=B[Z+(1-2Z)\xi]+\sqrt{d\,\xi(1-\xi)}\cos\phi,\qquad d=4B^2Z(1-Z).
\]
球面平均为 \(\xi^b(1-\xi)^b\,d\xi/\mathrm B(h,h)\) 乘归一化的 \(\sin^{2b}\phi\,d\phi\)。把色算符与分子、分母同步重标号，记三条代表边对应的有理核为 \(C_g,C_m,C_u\)。经交换探测腿和反冲腿，积分中只需
\[
 g^b C_g+m^b C_m+4 A^b \xi^b C_u . \tag{1}
\]
这一步仅在能量积分或探测腿交换平均后成立。代码的 \(j=0,5,1\) 依次表示 g、m、u，取 \(r=1,1,2\)。球面中幂权为 \(\xi^{(r-1)b}\)。[约化程序](../src/v20fourw_reduce.py) 直接读入 [四体关联源](../results/v11col.json) 的七个基函数，包含两个对角色序、同味交换和 S。前两个扇区用 [无标记球面 IBP](v20four_uv.md)。

对 \(C_u\) 在 v 上作部分分式。剩下的四条方位角分母 \(L_i\) 为
\[
 (L_6,L_{10},L_7,L_{11})=(v,B-v,H,x+y-H),\qquad H=g+A\xi+v .
\]
写 \(L=C(\xi)\pm\sqrt D\cos\phi\)，其中 C 为一次式，\(D=d\,\xi(1-\xi)\)，\(Q=C^2-D,\ \Delta=\sqrt Q\)。由偶次方位角矩得到
\[
 F=\langle 1/L\rangle_\phi
 =\frac1\Delta\,{}_2F_1(\tfrac12,b;1+b;-D/Q),\qquad
 \langle 1/L^2\rangle_\phi=\frac{(1-2b)CF+2b}{Q}. \tag{2}
\]
令 \(W_r=\xi^{rb}(1-\xi)^b,\ \mu=W_r F\)。用 \({}_2F_1=b\int_0^1 s^{b-1}(1+sD/Q)^{-1/2}ds\) 作一次分部积分，得
\[
 \partial_\xi\mu=\left[\frac{(r-1)b}{\xi}+(b-\tfrac12)\frac{Q'}Q\right]\mu
 +\frac{bW_r}{Q}\left[(\xi^{-1}+(\xi-1)^{-1})C-2C'\right]. \tag{3}
\]
光样的 \(Q\) 为完全平方。式 (2) 中 \(L^{-2}\) 的有理系数 \(R_2\) 均含该平方因子，约分后 \(R_2/Q\) 没有内点双极。类时 Q 令 \(q_i=[\xi^i]Q,\ \delta=q_1^2-4q_0q_2\)。减去 \(\partial_\xi[-2CQ'R_2\mu/\delta]\) 即消除 \(1/Q\)。再减去 \(\partial_\xi[Q\,R(\xi)\mu]\) 降低高阶极点和无穷远的次数。无 F 的有理余项按 \(\partial_\xi[W_r/(\xi-a)]\) 降阶。先在收敛维数做这些运算，再亚纯延拓。

[精确角有理表](../results/v20fourw_reduce.json.gz) 中标记列只剩 17 项。N 表示 \(\langle\xi^b\rangle\)，\(I_{i,j}\) 表示 \(b\langle \xi^b/[(\xi-a_j)L_i]\rangle\)，\(j=0\) 时省去 \(\xi-a_j\)。\(P_{i,l}\) 表示 \(b\langle \xi^b/(L_i L_l)\rangle\)。外部共享的方位角极点正好重新组成四个 P。无标记的 \(B_0,\ldots,B_7\) 沿用 [上一节的角基](v20four_uv.md)，\(B_0=1\) 的 b 因子已并进有理系数。

## 2. 全阶角微分方程

令
\[
 \begin{aligned}
 (a_0,a_1,\ldots,a_6)&=(\infty,0,1,-g/A,-y/A,x/A,1+y/A),\\
 U_j&=b\left\langle\frac{\xi^{(r-1)b}}{\xi-a_j}\right\rangle,\quad 1\le j\le6,\\
 Y_{i,j}&=\ell_{i,j} b\left\langle\frac{\xi^{(r-1)b}}{(\xi-a_j)L_i}\right\rangle .
 \end{aligned} \tag{4}
\]
Y 的 \(j=0\) 同样省去 \(\xi-a_j\)。对 \(i=6,10,7,11\)，j 各取 \(0,1,2\)，再分别加 \(3,6\)、\(4,5\)、\(3,4\)、\(5,6\)。\(\ell_0=\sqrt{q_2}>0,\ \ell_1=C(0),\ \ell_2=C(1)\)，其余取 \(\ell_j^2=Q(a_j)\) 的有理解，符号使 \(m=0\) 时 \(\ell_j=C(a_j)\)。[生成器](../src/v20fourw_de.py) 逐项验证平方。共享极点的
\[
 P_{i,l}=\frac{\eta_l}{A\ell_{i,j}}\,(Y_{i,j}-Y_{l,j}),\qquad
 \eta_7=1,\ \eta_{11}=-1 .
\]
这里按 \(i,l=(6,7),(10,7),(10,11),(6,11)\) 取 \(j=3,4,5,6\)。无标记的原角基同样由式 (4) 给出，具体缩放见 [project](../src/v20fourw_t.py)。

以点号表示外参数 t 或 k 的导数。对每一个 \(Y_{i,j}\)，选二次向量场 \(V=c+v\xi+u\xi^2\)，使
\[
 \dot Q+VQ'=(\lambda_0+2u\xi)Q,\qquad
 V(a_j)=\dot a_j \quad (j>0).
\]
\(j=0\) 取 \(u=0\)。若 Q 有两个根，先用仿射场跟随两根，再加常数倍 Q 满足第三条件。若 Q 是完全平方，取跟随重根的仿射场即可。由式 (2)–(3) 作用 \(\partial_{\rm ext}+\partial_\xi V\)，零阶项恰被 \(\dot\ell_j/\ell_j\) 抵消。源项用
\[
 \frac{[(\dot d/d)+V(\xi^{-1}+(\xi-1)^{-1})]C-2(\dot C+VC')}{Q}
 =\frac{c}{C(0)\xi}+\frac{V(1)}{C(1)(\xi-1)}
\]
化简。略去 i，写 \(\sigma=\lambda_0-\dot d/d+(r-1)v\)，有
\[
 \begin{aligned}
 \dot Y_0/b={}&\sigma Y_0+
 \frac{c\ell_0}{C(0)}[(r-1)Y_1+U_1]+\frac{V(1)\ell_0}{C(1)}U_2,\\
 \dot Y_j/b={}&[\sigma+(r+1)u a_j]Y_j+
 (r+1)u\frac{\ell_j}{\ell_0}Y_0\\
 &+\frac{c}{a_j}\left[(r-1)\left(Y_j-\frac{\ell_j}{C(0)}Y_1\right)
 +\frac{\ell_j}{C(0)}(U_j-U_1)\right]
 +\frac{V(1)\ell_j}{(a_j-1)C(1)}(U_j-U_2),\\
 \dot U_j/b={}&r(\dot a_j/a_j)(U_j-U_1)+[\dot a_j/(a_j-1)](U_j-U_2).
 \end{aligned} \tag{5}
\]
\(j=1\) 时在 Y 式省去 \(c/a_j\)，\(j=2\) 省去 \(V(1)/(a_j-1)\)。\(U_1,U_2\) 是常数。这里的 v、u 仅表示 V 的系数。

以 \(X=(1-k)/(1-zk), Y=k, q=zXY,\ x=tX, y=tY\) 作能量图，\(0<t,k<1\)，有 \(g=t^2 q,\ m=(1-t)(1-tq)\)。角向量乘上
\[
 \phi_j^b=\left[z(1-z)(xy)^2m f_j\right]^b,\qquad (f_0,f_5,f_1)=(g,m,A)
\]
得到 \(\chi_j\)。定义
\[
 \mathcal P=\frac{e^{-2\gamma_E b}}{(1+b)\Gamma(2+2b)},\qquad
 J=\frac{t(1-q)}{1-zk}\,\frac{(xy)^2}{2}.
\]
式 (1) 给出 \(bW/\mathcal P=\sum_j\int dk\,dt\,R_j\chi_j\)，R 包括 J、色系数、角基缩放和 \(j=1\) 时的 4。对 t、k 分别代入式 (5)。使用 [有理分解](../src/v20fourw_gauss.py) 得
\[
 d\chi=b\left[\Omega+\sum_{\alpha\in{\cal A}} M_\alpha\,d\ln(t-\alpha)\right]\chi,\qquad
 \Omega=\sum_p N_p\,d\ln p(k,z) , \tag{6}
\]
其中 d 只对 t、k，所有矩阵是有理常数。先求 [t 留数](../results/v20fourw_de.json)，再从 k 方程减去字母移动项，逐个检查剩余式与 t 无关。十个 \({\cal A}\) 字母是 [无插入九个](v20four_uv.md) 再加 \(1+(1-kz)^2/[kz(1-k)]\)。除 0、1 外全部大于 1。

## 3. 不含待定常数的 t 边界

记 \(w=1-t,\ A_*=X-q,\ B_*=Y-q,\ L=z(1-q)/(1-z)\)。此时 \(Z=Lw+O(w^2)\)。式 (6) 在 \(w=0\) 的正则化常数记为 \(\beta_1\)。下列公式中所有 \(a_j\) 在 t=1 求值。定义
\[
 \begin{aligned}
 N_r&=\mathrm B(1+rb,1+b)/\mathrm B(h,h),\\
 U_1&=(1+(r+1)b)N_r/r,\qquad U_2=-rU_1,\\
 U(a)&=-\frac{bN_r}{a}\,{}_2F_1(1,1+rb;2+(r+1)b;1/a),\\
 S_r&=(1+2b)L^{rb}\,
 \frac{\Gamma(1+2b)\Gamma(1+rb)\Gamma(1-rb)}
      {\Gamma(1-(r-1)b)\Gamma(1+(r+1)b)} .
 \end{aligned} \tag{7}
\]
\(U_j=U(a_j)\) 对 \(j\ge3\) 成立。三件事确定其余 20 项。

1. 在 m=0 的硬区，\(v=B_*\xi\)。令 \(a_H=-q/(1-q),\ a_{\bar H}=1/(1-q)\)。得到
\[
 Y_{7,0}=U(a_H),\quad Y_{11,0}=-U(a_{\bar H}),\quad
 Y_{7,j}=U_j-U(a_H),\quad Y_{11,j}=U_j-U(a_{\bar H})\quad(j>0).
\]
2. 在 \(\xi\sim Z\) 区，写 \(\xi\sim Z p^2,\ v/B\sim Z(p-e)^2,\ e^2=1\)。角测度为 \(Z^h\Gamma(2h)/\Gamma(h)\,d^{2h}p/\pi^h\)。用
\[
 \int\frac{d^{2h}p}{\pi^h(p^2)^\alpha[(p-e)^2]^\gamma}
 =\frac{\Gamma(h-\alpha)\Gamma(h-\gamma)\Gamma(\alpha+\gamma-h)}
 {\Gamma(\alpha)\Gamma(\gamma)\Gamma(2h-\alpha-\gamma)}
\]
并取 \(\gamma=1,\ \alpha=-(r-1)b\) 或 \(1-(r-1)b\)，得到 \(w^{rb}\) 项。硬区和此项一起给
\[
 Y_{6,0}=U_1+\frac{r-1}{r}S_r,\qquad
 Y_{6,1}=\frac{r+1}{r}S_r,\qquad
 Y_{6,j}=U_j-Y_{6,0}\quad(j\notin\{0,1\}).
\]
3. 在 \(1-\xi\sim Z\) 区，额外幂 \(\xi^{(r-1)b}\) 首项为 1，再软幂为 \(w^b\)。由同一计算
\[
 Y_{10,0}=-U_2,\quad Y_{10,2}=-2S_1,\quad
 Y_{10,j}=U_j-U_2\quad(j\notin\{0,2\}).
\]

上述值乘 \([z(1-z)(XY)^2(1-q)\hat f_j]^b\)，\((\hat f_0,\hat f_5,\hat f_1)=(q,1-q,A_*)\)，即为 \(\beta_1\)。其中 S 项已取掉 \(w^{rb}\) 或 \(w^b\)，分别由矩阵 \(w^{bM_1}\) 还原。式 (7) 只需到 \(b^4\)。\(U(a)\) 的 GPL 可用
\[
 U(a)=-bU_2\sum_{n=0}^{3} b^n\,G\big(( [1]-(r+1)[0])^n[1];1/a\big)+O(b^5) . \tag{8}
\]
方括号表示字母，乘法为串接，G 对字线性。该式由式 (5) 最后一行与 \(U(\infty)=0\) 得到。Gamma 比按 \(\log\Gamma(1+x)\) 展开。于是每个 \(b^n\) 的超越权至多 n。

## 4. 第一层 GPL 与第二层微分方程

下文每个 j 分开计算。取
\[
 P_\alpha=b\int_0^1\frac{\chi(t)}{t-\alpha}\,dt,\qquad
 \sum_\alpha M_\alpha P_\alpha=0. \tag{9}
\]
取足够小的正实 b。物理解在 0、1 都消失，第二式由 \(\partial_t\chi\) 积分而来。以下有限和给出第一式至 \(b^4\) 的值。令 \(G\) 使用标准两端正则化，空字为 1，
\[
 T=\sum_{n=0}^{4}b^n
 \sum_{\alpha_1,\ldots,\alpha_n}
 G(\alpha_1,\ldots,\alpha_n;1)M_{\alpha_1}\cdots M_{\alpha_n},\qquad
 \beta_0=T^{-1}\beta_1\pmod {b^5}.
\]
这里 \(\beta_0\) 只指 t=0 的常数列。则
\[
 P_\alpha=
 \delta_{\alpha0} M_0^{-1}\beta_0-
 \delta_{\alpha1} M_1^\#\beta_1+
 \sum_{n=0}^{3}b^{n+1}\sum_{\alpha_1,\ldots,\alpha_n}
 G(\alpha,\alpha_1,\ldots,\alpha_n;1)M_{\alpha_1}\cdots M_{\alpha_n}\beta_0
 \pmod{b^5}. \tag{10}
\]
两项分别来自 \(t^{b M_0}\) 和 \(w^{b M_1}\) 的径向积分。\(M_0\) 可逆。\(M_1\) 在 j=0、1 时含方位角齐次解 \(D^{-b}\) 引入的零特征值。物理 \(\beta_1\) 无此分量。令 \(\Pi=\prod_{\lambda\ne0}(I-M_1/\lambda)^2\)，本问题的 \(\lambda\in\{1,2,3\}\)。直接验证 \(\Pi^2=\Pi,\ M_1\Pi=0\) 后用 \(M_1^\#=(M_1+\Pi)^{-1}-\Pi\)。可逆时用通常逆。[锚点程序](../src/v20fourw_period.py) 以两端幂对数级数匹配求和，包含检查 \(\Pi\beta_1=0\)。

对 k 求导，在式 (9) 的移动字母项作 t 分部积分。因两个端点字母固定，\(\dot\alpha/(t-\alpha)^2\) 无端点边界项。再用
\[
 \frac1{(t-\alpha)(t-\lambda)}
 =\frac{1/(t-\alpha)-1/(t-\lambda)}{\alpha-\lambda}
\]
得闭合方程
\[
 d_k P_\alpha=b\Omega P_\alpha+
 b\sum_{\lambda\ne\alpha}M_\lambda(P_\alpha-P_\lambda)\,d_k\ln(\alpha-\lambda). \tag{11}
\]
此式只需 \(26\times10=260\) 个分量，不用列举权五全部单词。三个扇区的非零连接分别为 6532、7088、7872 条，按 \(j=0,5,1\)。记合并后 \(dP=b\,\mathbb M P\)。

## 5. 两层有理部分和最终 GPL

[第一层有理约化](../src/v20fourw_t.py) 把 R 逐项部分分式。令 \(P_{a,n}=b\int (t-a)^{-n}\chi\,dt,\ J_n=b\int t^n\chi\,dt\)，其中积分端点仍为 0、1。端点只有一次极点，其他字母上的 \(n\ge2\) 以及所有多项式可按
\[
 \begin{aligned}
 [(n-1)I-bM_a]P_{a,n}
 &=b\sum_{\lambda\ne a}M_\lambda\left[
 \frac{P_\lambda}{(\lambda-a)^{n-1}}-\sum_{i=1}^{n-1}
 \frac{P_{a,i}}{(\lambda-a)^{n-i}}\right],\\
 [(n+1)I+b\sum M_\lambda]J_n
 &=-b\sum_\lambda M_\lambda\left[\lambda^{n+1}P_\lambda+
 \sum_{i=0}^{n-1}\lambda^{n-i}J_i\right]
 \end{aligned} \tag{12}
\]
递推。两式由全导数直接得到。矩阵逆只需有限几何级数。合并后
\[
 b^2 W/\mathcal P=\int_0^1 dk\ R(k,z,b)P(k,z,b)\pmod{b^5}. \tag{13}
\]
这里的 R 已是约化后的系数。其逐色存档正是六个 \(\texttt{v20fourw_t*.json.gz}\)。每个扇区的 \([i,p,d]\) 表示 \(p/d\) 乘 \(P_i\)。下标 \(i=26\alpha_{\rm idx}+y_{\rm idx}\) 按 \(\texttt{v20fourw_gauss.json.gz}\) 的 letters、names 从零起算。多项式按 \([[\nu_t,\nu_k,\nu_z,\nu_b],c]\) 列项，\(\nu_t=0\)，分母不含 b。该 JSON 中 angular、base、matrix 的每行 \([i,j,p,c]\) 依次在式 (6) 的 t 部分、\(\Omega\)、式 (11) 增加一条 c 倍 dlog 的 \(i\leftarrow j\) 连接。

用 [第二层 Hermite 约化](../src/v20fourw_end.py) 消掉所有高阶极点。令 D 为 R 分母及 \(\mathbb M\) 字母的无重因子积，L 取所需的额外重数，故 R 分母整除 \(DL\)。取 \(B=D L'/L\)，按 \(n=0,\ldots,4\) 依次解
\[
 N_n= D A_n'-B A_n+L H_n,\qquad
 N_0=DL R_0,\quad
 N_n=DL R_n-A_{n-1}D\,\mathbb M/dk,\qquad \deg H_n<\deg D . \tag{14}
\]
给 A 选一个常数规范，置 \(k^{\deg L}\) 的系数为零。代码逐行检验多项式恒等式。写 \(A=\sum b^n A_n,\ H=\sum b^n H_n\)，则
\[
 R P\,dk=d((A/L)P)+(H/D)P\,dk\pmod{b^5} . \tag{15}
\]
取任一非奇异 \(k_*\in(0,1)\)，按式 (7)–(10) 得到 \(P_*\)。把 \(\mathbb M=\sum_\rho C_\rho\,dk/(k-\rho),\ H/D=\sum_\rho h_\rho/(k-\rho)\) 在 D 的根上分解。记 \(G_*(w;k)\) 为从 \(k_*\) 到 k 的 GPL，\(C_w\) 为按字串顺序相乘的矩阵。最后的有限和为
\[
 \boxed{\displaystyle
 W=\frac{\mathcal P}{b^2}\,\mathrm{FP}\!
 \left[
 \left\{\frac{A}{L}\sum_{|w|\le4} b^{|w|}G_*(w;k)C_w
 +\sum_{\rho,\,|w|\le4}h_\rho b^{|w|}
 G_*(\rho,w;k)C_w\right\}P_*
 \right]_{k=0}^{k=1}\pmod {b^3}.} \tag{16}
\]
FP 对括号整体取端点常数。实际测量在能量端点可积，分项中出现的对数和高阶极点在合并后相消。可在上下半面绕过表观内点极点，合并结果沿实区间可继续。特殊角度要先合并重合字母，例如 \(z=1/2\) 时 \(2k^2z^2-k^2z-2kz+1=1-k\)。[该角度的 51 阶有理约化](../results/v20fourw_h5_1_2.json.gz) 可供复核。一般角度直接在 \(\mathbb Q(z)\) 上解式 (14)，特殊角度先代入再分解。执行器接受开区间内的有理角度。

式 (16) 没有剩余积分。第一层、第二层 GPL 的基点常数都已指定。它是未展开的矩阵表达式，未尝试约化为最小函数基。


## 6. 另一条权四路线与交叉核验

在建立式 (5) 之前，还可把权到二的标记角主积分直接写成实二对数。它和式 (16) 共用有理树及角约化，后续求解和径向极点提取分别进行。

设 \(T(\xi)=1\) 或 \(1/(\xi-a)\)。记 \(C_*=1/C(0)\) 当 \(a=0\)，否则为零。光样线的零点为 \(\lambda=Z,1-Z\)，记 \(V_*=T(\lambda)/B\)，类时线的 \(V_*=0\)。标记与无标记之差给出
\[
 \begin{aligned}
 b\left\langle(\xi^b-1)\frac{T(\xi)}L\right\rangle
 ={}&-\frac{C_*}{2\mathrm B(h,h)}+
 \frac{V_*(\lambda^b-1)}{\mathrm B(h,h)}\\
 &+b^2\int_0^1\left[
 \ln\xi\left(\frac{T(\xi)}{\Delta}-\frac{C_*}\xi\right)
 -\frac{V_*\ln\lambda}{|\xi-\lambda|}
 \right]\,d\xi+O(b^3).
 \end{aligned}\tag{17}
\]
类时线省去含 \(\lambda\) 的项。为见第二项，在式 (2) 中先保留非解析主部
\[
 \Gamma(1+b)\frac{\Gamma(\frac12-b)}{\sqrt\pi}
 D^{-b}\Delta^{2b-1}.
\]
乘上 \([\xi(1-\xi)]^b\) 后，光样线上只剩常数乘 \(|\xi-\lambda|^{2b-1}\)。对常数因子和两侧积分上下界的幂作展开，一次项正好相消。余下的有限积分只需四维方位角平均。

光样线上，第一项扣除后的积分可用
\[
 \int^v\frac{\ln\xi}{\xi-a}d\xi
 =\ln v\ln|1-v/a|+\operatorname{Re}\operatorname{Li}_2(v/a)
\]
在 \(0,\lambda,1\) 的值，\(a=0\) 则用 \(\ln^2v/2\)。类时线上令 \(C_0=C(0), E=C(1)\)，
\[
 p=\frac{t-C_0}E,\quad q'=\frac{tq-C_0}E,\quad
 \alpha=C_0/E,\quad\eta=1-g/(C_0 E),\quad
 \xi=\frac{\alpha y(1-\eta y)}{(1-py)(1-q'y)} .
\]
此处 \(\xi\) 和 y 同时从 0 到 1，且
\(d\xi/\Delta=dy/[E(1-py)(1-q'y)]\)。\(T(\xi)\) 的新分母也分裂为一次因子。利用
\(\ln \xi=\ln y+\sum_{\eta,p,q'}(\pm)\ln[(1-cy)/(1-c)]\)
便得到 [实二对数表达](../src/v20fourw_masters.py)。对 \(a=0\) 项保留从 \(\xi\) 到 y 的有限部变化 \(+\ln^2\alpha/(2C_0)\)。

角插入后，[按 t 部分分式](../src/v20fourw_expr.py)，[以 GPL 字母积分](../src/v20fourw_k.py)，[加上已知的三种径向幂](../src/v20fourw_boundary.py)。这一路在 t=0 定边界，无需式 (6)–(11)。[权四矩阵](../results/v20fourw_k.json.gz) 有 2374 个状态、9985 条微分连接、8558 个有理系数。只有这一条独立路线使用该文件。

### 验证层次

- [极限恒等式](../tests/v20fourw_boundary.py) 在 b 未展开时，把 \(m\to0\) 的三种硬共线系数、四种再软系数以及光样单极的额外非解析项逐色约化。与 [分裂和软投影](v11col.md) 比较的 [48 个差分子](../results/v20fourw_boundary.json) 全为零。
- [平坦性检验](../tests/v20fourw_flat.py) 在每个 t 极点 a 取 \([M_a,\Omega+\sum_{\lambda\ne a}M_\lambda d\ln(a-\lambda)]\)。[216 个有理矩阵](../results/v20fourw_flat.json) 在 \(U_2=-rU_1\) 的物理子空间上全为零。另把式 (7) 的七个硬区常数与两个软区系数作为形式独立量，三个扇区的 27 列逐一满足 \(M_1\beta=\lambda\beta\)，全部 \(\lambda>0\)。这在有理数域排除了零特征值和额外 Jordan 解的贡献。
- [直接角平均](../tests/v20fourw_azimuth.py) 在 \(z=1/2,\ k=2/5,\ t=9/10\) 从式 (2) 的两条 Gauss 级数计算 \(r=1,2\) 的 52 个函数。保留移动光样点的非解析幂，对 \(\xi=0,1\) 的简单极点作解析端点减除，仅在此检查中对其余一维函数求积。逐个比较 \(b^0,\ldots,b^4\)，[最大绝对差](../results/v20fourw_azimuth.json) 从 \(6.12\times10^{-8}\) 降至 \(5.87\times10^{-14}\)。
- [两套 t 原函数](../tests/v20fourw_period.py) 在 \(z=1/2,k=2/5,3/4\) 比较。式 (17) 所需的主积分与微分方程解逐点相差不到 \(4.5\times10^{-39}\)。加权、无权三扇区的 156 个式 (9) 零通量约束检查至 \(b^4\)，最大残差 \(7.9\times10^{-69}\)。最后用探测交换 Jacobian 合并两个 k 值，六色前四列的 [最大绝对差](../results/v20fourw_period.json) 小于 \(3.2\times10^{-26}\)。这种交换平均保证式 (1) 所用的四倍单代表与另一条路线对称化的径向项一致。
- [权五求值器](../src/v20fourw_finite.py) 用 Arb 和 Acb 进行矩阵级数运算。[另一实现](../src/v20fourw_fast.cpp) 用 GMP 的实数对表示复数，每个局部多项式 \(p(a+\delta x)=p_0+p_1x+p_2x^2\) 直接递推 \(x p'\Phi/p\) 的系数，再对 \((a+\delta x)^j/D(a+\delta x)\) 的对数矩求和。后一实现从 t=1 传输 \(\chi\) 和 \(b\int_t^1\chi(s)/(s-\alpha)\,ds\)，到 t=0 补 \(M_0^{-1}\beta_0\)。两种实现求同一有限 GPL。数值截断差是稳定性诊断，Arb 的显示半径只含算术舍入。

### 复算

在项目 eec_nnlo 下执行。第一组重建权五解和 \(z=1/2\) 的验证点，其余开角将命令最后两项改为 z 的分子、分母即可。C++ 版本需要 g++ 和 GMP，纯 Python 版本只使用项目的 Python 依赖。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
python src/v20fourw_reduce.py
python src/v20fourw_de.py
python src/v20fourw_gauss.py
python src/v20fourw_t.py
python src/v20fourw_end.py 1 2
python tests/v20fourw_boundary.py
python tests/v20fourw_flat.py
python tests/v20fourw_azimuth.py
python src/v20fourw_finite.py 54 63 -1 1 2
python src/v20fourw_finite.py 42 56 1 1 2
python src/v20fourw_fast.py 48 66 1 1 2
python src/v20fourw_pack.py --compute
~~~


九点全部采用 54 至 72 阶的 GMP 递推，原始表保留 25 位供相消。六色最高两极相消的最大绝对残差为 \(4.08\times10^{-15}\)，裸 RR 双极对独立路径的最大绝对差为 \(2.59\times10^{-13}\)。用 \(1+T_{\rm LO}\) 缩放分别小于 \(5.30\times10^{-17}\)、\(3.36\times10^{-15}\)。两项均在 \(z=0.01\) 取到最大值。FAf 与 S 的 \([b^0]\) 正规差应为零，残差小于 \(1.08\times10^{-14}\)。对四维直接积分的最大缩放差为 0.00328，出现在 \(z=0.99\)。该点 [66 阶递推](../results/v20fourw_fast_99_100_66.json) 与 [另一路 48 阶结果](../results/v20fourw_finite_99_100_48.json) 的 30 个数最大缩放差为 \(6.06\times10^{-9}\)。在 [半角 66 阶](../results/v20fourw_fast_1_2_66.json)，全部 30 项对 54 阶 Acb 的最大绝对差为 \(5.24\times10^{-17}\)，前四列对独立权四 62 阶的最大绝对差为 \(8.17\times10^{-21}\)。这些比较只说明已观测到的稳定性，尤其不能把表中 25 位全部视为正确位数。


## 7. 数值接口

[汇总表](../results/v20fourw.json) 按字符串角度索引。每点的 raw 依序给 W 的 \(b^{-2}\) 到 \(b^2\)，g1W 给 \(g_1W/b^2\) 的 \(b^{-4}\) 到 \(b^0\)。regular 是 \(g_1W-b^2(O+\mathcal P_{\rm col})\) 的 \(b^0,b^1,b^2\)，供 [v19 的拆法](v20four.md) 使用。这三块描述同一部分，不能相加。若使用 [完整单角投影](v20ang.md)，应以 g1W 为软项，按那里的重叠记账。

\(z=1/2\) 的 W 结果如下。表中所有幂次均按 b 的正负号，未乘 \(g_1\)。

| 色 | \(b^{-2}\) | \(b^{-1}\) | \(b^0\) | \(b^1\) | \(b^2\) |
|---|---:|---:|---:|---:|---:|
| FFF | 14.55432177665 | −109.48095262449 | 358.67896212040 | −551.47828147637 | −265.18235417746 |
| FFA | 14.55432177665 | −166.88028508691 | 984.76962126374 | −4111.77347474441 | 14370.89414965504 |
| FAA | 3.63858044416 | −56.67633446136 | 509.67471819571 | −3485.46247256911 | 20512.49788963440 |
| FFf | 0 | 7.27716088833 | −94.63711504197 | 699.44397300419 | −4133.01682241204 |
| FAf | 0 | 1.21286014805 | −22.83390696830 | 223.17327368056 | −1560.03758767712 |
| S | 0 | 0 | 0 | 0.02529860028 | −0.35399256863 |

在这个角度，[下半面路径](../results/v20fourw_finite_1_2_54.json) 与 [实二对数上半面路径](../results/v20fourw_transport_1_2_62.json) 的前 24 个数最大绝对差 \(2.96\times10^{-18}\)。全部 30 个数与 [另一阶数的上半面](../results/v20fourw_finite_1_2_42.json) 相比，最大绝对差 \(3.93\times10^{-12}\)，与 [GMP 递推](../results/v20fourw_fast_1_2_48.json) 相差 \(3.37\times10^{-12}\)。较早的 [四维直接积分](../results/v20four.json) 与这 30 个数的最大缩放差为 \(4.60\times10^{-6}\)，缩放分母取 \(1+|W|\)。背对背区的 44 阶权四对照在 \(z=0.95,0.99\) 的算术半径过大，未用来提供这两点的数值。

[汇总程序](../src/v20fourw_pack.py) 逐点读取高阶结果和 [重叠面](../results/v19insert.json)、[单角延拓](../results/v19col.json)、[双角面](../results/v19extend.json)，检查最高两极相消，再与 [独立双极](../results/v17check_double.json) 比较。该检查不进入式 (16) 的求解。汇总表中的小残差保留原值，不强制清零。

第二组独立重建权四结果。

~~~powershell
python src/v20fourw_expr.py
python src/v20fourw_k.py
python src/v20fourw_transport.py 62 65 1 1 2
python tests/v20fourw_period.py
python src/v20fourw_pack.py
python tests/v20fourw_check.py
~~~
