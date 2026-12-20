# 矩、解析积分和约束秩

采用 [conventions.md](conventions.md) 的约定。$F_f=T_F n_f$，三阶的 $C_{ff}$ 是剥去 $C_F F_f^2$ 后的开放区间密度。下面的 $C_{\rm ev}$ 指 event shape。三阶已有两个不同投影的解析结果，
$$
\begin{aligned}
 6\int_0^1 z(1-z) C_{ff}(z)\,dz
 &= -\frac{71092151}{132300}+\frac{296\pi^4}{175}
 +\frac{1390\pi^2}{81}+\frac{3115124}{11025}\zeta_3
 =136.4144619395994389810113\ldots ,\\
 V_{0,3}^{ff}
 &=\frac{7738451}{1215000}+\frac{2257\pi^2}{16200}
 -\frac{742}{45}\zeta_3
 =-12.0764442081521899041112\ldots .
\end{aligned}
$$
第一式由四体衰变球面矩和有理积分求出，第二式经小角解析减除，详见 [moments_v0.md](moments_v0.md)。两者都没有用数值整数关系拟合。它们各自只覆盖一个颜色分量。

## 1. 全区间矩

每个事例满足 $\sum_i x_i=2$，$\sum_{i<j}s_{ij}=Q^2$。含自关联，$\sum_{ij}x_ix_j/4=1$，$\sum_{ij}x_ix_j z_{ij}/4=1/2$。等价地对后式可用 $\sum_i E_i\hat n_i=0$。设 $f_n$ 是开区间的 $a^n$ 系数，$r_n$ 是总截面相对 Born 的系数。闭区间将每个领先幂 $\ln^k z/z$ 作用在 $\phi(z)-\phi(0)$，背端同理，将剩余普通函数直接积分，再加 $V_{0,n}\phi(0)+V_{1,n}\phi(1)$。此时 0、1 次矩分别为 $r_n,r_n/2$。Born 为 $(\delta(z)+\delta(1-z))/2$。

$M_n(p)={\rm FP}\int_0^1 z^p f_n(z)dz$ 取上下截断独立趋零时双展开的常数项，等价于上述加号部分和普通余项的矩之和，不含两接触项。因此
$$
 V_{0,n}=r_n/2+M_n(1)-M_n(0),\qquad V_{1,n}=r_n/2-M_n(1).
$$
若用该式求接触项，就不能再把两个和规则当作独立检验。另一个有用的检验不涉及接触项。令 $\Theta^{kl}=\sum_i E_i\hat n_i^k\hat n_i^l/Q$，则
$$
 C_{\rm ev}=\tfrac32(1-\operatorname{Tr}\Theta^2)
 =6\sum_{ij}\frac{x_ix_j}{4}z_{ij}(1-z_{ij})
 =3\sum_{i<j}\frac{s_{ij}}{Q^2}(1-z_{ij}).
$$
故 $C_{\rm ev}$ 的一阶矩系数为 $6[M_n(1)-M_n(2)]$。更高次 $\langle C_{\rm ev}^k\rangle$ 需要多点能流，不能简单视为此 EEC 的更高单项式矩。

## 2. 低阶解析投影

src/moments.py 取已知的开放区间 $B$ 附件 data/nlo_coeffs.json，用 [nlo.md](nlo.md) 的 $g_{ij}$ 定义逐项求积。它与直接数值求积共享函数定义。令 $L=\ln z$，$H=\ln(1-z)$，
$M_g(s)={\rm FP}\int_0^1 z^{s-1}g(z)dz$，$Y_g={\rm FP}\int_0^1g(z)dz/(1-z)$，$c_j=[z^j L^0]g(z)$。对非零整数 $s$ 用原函数 $(z^s-1)/s$，消去上界多项对数，得
$$
 s M_g(s)=c_0-c_{-s}
 +\operatorname{sgn}(s)\sum_{j=\min(s,0)}^{\max(s,0)-1}\sum_{a,h}D_{g,a,h} M_h(j+a),
 \qquad g'=\sum_{a,h}D_{g,a,h}\,\frac{z^{a-1}}{1-z}h .
$$
例如 $g'_{31}=-2g_{22}/[z(1-z)]$，$g'_{35}=2g_{23}/[\sqrt z(1-z)]-4\zeta_2/(1-z)$。半整数格点只需 $g'_{23}=-L/[\sqrt z(1-z)]$，给 $s M_{23}(s)=c_0-c_{-s}+3\zeta_2-{\rm FP}\psi_1(s+1/2)$，其中 $\psi_1$ 为 trigamma。其余 $M_g(0)=-{\rm FP}\int Lg'$ 和 $Y_g={\rm FP}\int Hg'$ 可直接以几何级数和对数积分化简。例如 $\int LH^2 dz/z=-\zeta_4/2$，$\int LH^2 dz/(1-z)=-2\zeta_4$，$\int L\operatorname{Li}_2(z) dz/(1-z)=-3\zeta_4/4$，$M_{35}(0)=g_{23}(1)^2-4\zeta_2^2=5\zeta_2^2$。所需初值和导数表为 src/moments.py 的 M0、Y 和 derivatives。计算中须保留分项的零端点 $c_{-s}$。直接用数值 cutoff 对两个相消的幂发散项做差会损失精度。

对 $n=1,2$ 分别比较守恒关系得出的两个接触项与 [endpoints.md](endpoints.md) 的独立匹配值，符号差为零。扣掉两端 plus 后普通余项的 $z$ 矩也与该节一致。双端消失矩给
$$
\begin{aligned}
 A_{C_{\rm ev}} &= C_F(4\pi^2-33),\\
 B_{C_{\rm ev}} &= C_F^2\left(-\tfrac{8947}{224}-\tfrac{201}7\zeta_3+\tfrac{2}{15}\pi^4+\tfrac{101}{24}\pi^2\right)\\
 &+ C_F C_A\left(-\tfrac{209821}{840}-\tfrac8{15}\pi^4+\tfrac{247}{18}\pi^2+\tfrac{7057}{35}\zeta_3\right)\\
 &+ C_F F_f\left(\tfrac{18759}{140}-7\pi^2-\tfrac{2728}{35}\zeta_3\right).
\end{aligned}
$$
这复现 [Kardos 等，2009.00281v3](https://arxiv.org/abs/2009.00281v3) 附录 B。$N_c=3,n_f=5$ 分别为 $8.637890139143245967\ldots,172.85900575195280087\ldots$。results/moments_checks.json 另存 $p=0,\ldots,6$ 的所有颜色闭区间矩和普通余项矩。

## 3. 三阶最高味数的六对测量

本节 $Q=1$，标签 $a,b$ 指初级，$c,d$ 指次级，$A=1-x_a,B=1-x_b,x=x_a,y=x_b,u=s_{cd},K=A+B,D=\sqrt{K^2-4u},S=1-K+u,M=AB-u$。从 [bubbles.md](bubbles.md) 的切割振幅及其 UV 反项组合出发，写 $G$ 为尚未对次级衰变球面平均的核，$F=\langle G\rangle$，
$$
\begin{aligned}
 F&=M(1/A^2+1/B^2)+2(1+u)S/(AB),\\
 G&=\frac34\left[F+\frac{2S+X^2+Y^2}{AB}-\frac{(AX-BY)^2}{A^2B^2u}\right],\qquad
 X=s_{ac}-s_{ad},\quad Y=s_{bc}-s_{bd}.
\end{aligned}
$$
对测量 $O$ 做生成积分
$$
 I_O(\nu)=\int_{0}^1dA\int_{0}^1dB\int_{\max(0,A+B-1)}^{AB}du\ u^{\nu-1}\langle G O\rangle
 =R/\nu+J+T\nu+O(\nu^2).
$$
对于双端消失权，泡链反项和时间样相位已合并，对 $e^{-5\nu/3}\sin(\pi\nu)I_O/\pi$ 在零点求零、一、二阶导数并相应乘 $(2/3)^{n-1}$，即
$$
 (\mathcal B_1,\mathcal B_2,\mathcal B_3)[I_O]
 =\left(R,\frac23(J-5R/3),\frac49[2T-10J/3+(25/9-\pi^2/3)R]\right).
$$
对应每阶的 $C_F F_f^{n-1}$。不对缺少 $1-z$ 或 $z$ 抑制的权直接使用此映射。

次级静止系中设单位方向为 $(j,\ldots,v)$，$j=\sqrt{1-v^2}\cos\phi$，则
$$
 x_{c,d}=(K\pm Dv)/2,\quad X=\alpha v+\beta j,\quad Y=(D-\alpha)v-\beta j,\quad
 \alpha=\frac{DB+u(B-A)(2-K)/D}{K},\quad \beta^2=\frac{4SuM}{D^2}.
$$
这些式子由 $X+Y=Dv$ 及 $s_{ac}+s_{ad}=B-u,s_{bc}+s_{bd}=A-u$ 得出。令 $d=\alpha-(B-u)D/K,e=D-\alpha-(A-u)D/K$。用直接平方配方，六对测量变为
$$
\begin{aligned}
 C_{\rm ev}&=3[P-Q_v/(K^2-D^2v^2)],\\
 P&=u+\frac{SM}{xy}+\frac{(B-u)[A(1-K)+u]}{xK}+\frac{(A-u)[B(1-K)+u]}{yK},\\
 Q_v&=4u^2+K\left[\frac{(dv+\beta j)^2}{x}+\frac{(ev-\beta j)^2}{y}\right].
\end{aligned}
$$
PP 对独占 $3SM/(xy)$。SS 贡献 $3u-12u^2/(K^2-D^2v^2)$。余者来自四个 PS 配对。方位角取 $\langle j^2\rangle_\phi=(1-v^2)/2$、$\langle j^4\rangle_\phi=3(1-v^2)^2/8$，极角只需
$$
 I_i=\frac12\int_{-1}^1\frac{v^{2i}dv}{K^2-D^2v^2},\quad
 I_0=-\frac{\ln r}{2KD},\quad I_i=\frac{K^2 I_{i-1}-1/(2i-1)}{D^2},\quad r=\frac{K-D}{K+D},\quad i=1,2
$$
（递推适用于 $i=1,2$）。这一步没有在测量之前把次级对等同于一个有质量粒子。

## 4. 完成三重积分

取 $w=(K+D)/2$，$a'=A/w$，则 $u=rw^2$，$B=w(1+r-a')$，$0<w<1,0<r<a'<1$，$dA\,dB\,du/u=w(1-r)dw\,da'\,dr/r$。PP 的积分可由 [ibp_pp.md](ibp_pp.md) 第 7 节独立给出。其余 PS+SS 利用 $A\leftrightarrow B$，将 $P,Q_v$ 中分母为 $y$ 的项替换成对称的 $x$ 项。以下简记 $a'$ 为 $a$，本节此符号不表示耦合常数。

src/moments_reduce.py 将角积分与测度相乘，化为
$$
 \int_0^1da\int_0^a dr\int_0^1dw\
 \frac{r^\nu w^{2\nu}}{1-aw}
 \sum_{m=0}^6\sum_{j=0}^1 c_{mj}(a,r)w^m\ln^j r .
$$
$c$ 的全部有理分式在 data/moments_apart.json。$r$ 的极点只在 $0,1,-1,a-1$。$r=0$ 仅无对数项有一阶极点。先在固定 $a\in(0,1)$ 合并 $r,w$ 结果再取 $a$ 两端极限。具体使用
$$
 [\nu^k]\int_0^1\frac{w^{m+2\nu}dw}{1-aw}
 =\frac{(-2)^k}{a^{m+1}}\left[\operatorname{Li}_{k+1}(a)-\sum_{i=1}^m\frac{a^i}{i^{k+1}}\right].
$$
$r=0$ 极点直接给 $a^\nu/\nu$。其余令 $F_{j,n}(b)=\int_0^a \ln^j r\,dr/(r-b)^n$，$L=\ln a$，得到
$$
\begin{aligned}
 F_{j,1}(b)&=-\sum_{k=0}^j\binom jk(-1)^k k! L^{j-k}\operatorname{Li}_{k+1}(a/b),\\
 F_{j,n}(b)&=\frac{j F_{j-1,n-1}(b)-(n-2)F_{j,n-1}(b)-aL^j/(a-b)^{n-1}}{(n-1)b}.
\end{aligned}
$$
第一式可对 $a$ 求导核验，第二式对 $r\ln^j r/(r-b)^{n-1}$ 分部积分。$b=a-1$ 时多对数参数为负，在实轴连续。src/moments_1d.py 输出 data/moments_1d.json，$X,Y,Z$ 表示 $\operatorname{Li}_{1,2,3}(a)$，$x,y,z$ 表示负参数 $-a$ 的相应函数，$T=\operatorname{Li}_3(a/(a-1))$。

最后在 $a$ 中对每个多对数单项式的有理系数部分分式。简单极点前置对应的 GPL 字母。多重极点和多项式用原函数 $(a-b)^{1-n}/(1-n)$，对多对数因子求导，把权重降低一阶。上、下界的幂乘对数取有限部，特别是 $a=0$ 需提取多对数的相应 Taylor 系数。具体代码在 src/moments_gpl.py。采用核 $da/(a-b)$，以 shuffle 去掉开头的 1 和末尾的 0，$G(0;1)=G(1;1)=0$ 取切向正规化。中间出现的字母 2 在合并时消掉，三档 Laurent 系数剩余 2、12、27 个字，见 data/moments_gpl.json。除普通 MZV 外只用 $G(-1,0;1)=-\zeta_2/2$、$G(-1,0,0;1)=3\zeta_3/4$，由 $1/(1+a)$ 级数逐项积分。src/moments_exact.py 最后得到
$$
\begin{aligned}
 R_{PS+SS}&=-205/6+4\pi^2,\\
 J_{PS+SS}&=31769/210-23\pi^2/6-4092\zeta_3/35,\\
 T_{PS+SS}&=-28895107/88200+67\pi^2/36+148853\zeta_3/1225+1349\pi^4/525 .
\end{aligned}
$$
按上节的线性映射，加上 PP 的 $(7/6,-521/108,19589/972-14\pi^2/81+4\zeta_3/3)$ 后得到 results/moments_exact.json。第一、二阶复现前面的 $C_F,C_F F_f$ 投影。三阶 PP 为 $20.0501771678105164\ldots$，PS+SS 为 $116.3642847717889226\ldots$。

## 5. 数值和外部比较

src/moments_pair.cpp 用 $a=r+(1-r)t$ 做三维 Gauss–Legendre 求积。令 $h=w(1-r)^2\langle G C_{\rm ev}\rangle$，$h(0)=6(1-w)(x^2+y^2)/(xy)$，其中 $x=1-wt,y=1-w(1-t)$ 在 $r=0$ 处取值。对 $r$ 减去 $h(0)$ 并加回 $h(0)w^{2\nu}/\nu$。$D/K$ 较小时对 $I_i$ 展开几何级数，避免相近数相减。这条数值路线同时包含 PP、PS、SS，不调用开放 EEC 曲线。另在 36 个内部点上用 $120\times12$ 个球面节点直接对六个不变量求和，与球面矩法比较，最大相对差 $3.90\times10^{-17}$ 以内。两者共享衰变振幅和角变量。$n=24,40,64,96,128$，映射幂次 5，三阶对解析矩绝对差依次约为 $4.33\times10^{-7},6.10\times10^{-9},8.70\times10^{-11},1.95\times10^{-12},1.29\times10^{-13}$。绝对差是本机运行的观测值。按开放角度曲线积分的另一条检查见 [endpoints_ps.md](endpoints_ps.md)。

以下数字按 $N=3,n_f=5$，$a=\alpha_s/(2\pi),\mu=Q,\sigma_0$ 归一。三阶非 singlet 按 $C_F^3,C_F^2 C_A,C_F C_A^2,C_F^2 F_f,C_F C_A F_f,C_F F_f^2$ 系数记为 $k_1,\ldots,k_6$。换算旧文献的列时总和为
$$
 \frac{C_F}{4}\left[N^2(k_1+2k_2+4k_3)-2k_1-2k_2+\frac{k_1}{N^2}
 +n_f N(k_4+2k_5)-\frac{n_f}{N}k_4+n_f^2 k_6\right].
$$
表中数字已乘相应的权。原始抄表与误差定义在 data/moments_published.json。

| 资料 | $N^2$ | 1 | $1/N^2$ | $n_f N$ | $n_f/N$ | $n_f^2$ | 另报总和 |
|---|---:|---:|---:|---:|---:|---:|---:|
| [0903.4658v2](https://arxiv.org/abs/0903.4658v2) 表 1 至 3，页 12 至 14 | 8816(37) | 285.4(4) | 3.31(3) | −6930(80) | −85.48(7) | 1123.5(5) | 3212.2(88.7) |
| [0909.5056v2](https://arxiv.org/abs/0909.5056v2) 表 5、19，页 16、22 | 9800 ± 100 | 290 ± 20 | 7 ± 5 | −6870 ± 80 | −110 ± 20 | 1120 ± 20 | 4200 ± 100 |
| [2009.00281v3](https://arxiv.org/abs/2009.00281v3) 表 1，页 8 | — | — | — | — | — | — | 3525 ± 3 |

第一篇的式 (2.7) 区别于总截面归一化，其表中误差只含统计量。第 3 节还估计第一阶 C 参数矩约 6% 的技术截断系统误差，未单独给出 $n_f^2$ 的系统误差。第二篇的式 (15)、(16)、(23)、(24) 给出归一化和颜色，明确忽略 singlet，式 (28) 把 slicing 与数值积分误差线性相加。第三篇自己的数值列在一、二阶分别为 8.6332(5)、172.834(5)，与解析值的差已大于表中括号。这里不从任何总和推断 singlet。解析的 $n_f^2$ 列为 $1136.787182829995\ldots$，与第一篇表值差 $13.28718\ldots$，远超过仅列的统计误差，与第二篇相差 $16.78718\ldots$，在所列误差内。三篇总和彼此有张力，不能把其中一个总和当作高精度 bootstrap 输入。

## 6. 未定函数的零空间

tests/test_moments.py 用有理数检验候选变形 $\sum_{j=0}^8 b_j z^{j+1}(1-z)$，$b_j\in\mathbb Q$ 任意。两端保持所有领先幂，接触项固定时施加 0、1 次矩得到秩 2，加入 $6z(1-z)$ 得秩 3，尚余 6 维。结果和全部零空间列在 results/moments_checks.json。题设的变形在第三个投影上给 $-1/70$。更强反例为
$$
 \delta f=z(1-z)(2z-1)[7(2z-1)^2-3].
$$
它在上述三个投影都为零，但未参与求解的 $\int z^3\delta f\,dz=1/630$。若未知前端接触项，约束更弱。这个多项式空间仅用于证明确实不唯一，未假设它是 QCD 函数基。

## 7. 复现

在项目根目录执行以下命令。已保留 data/moments_reproduction.log，普通 Python 与 SymPy 完整重算符号部分约 67 秒。本机初期一次约分在直接展开整个有理表达式时耗时过长，改用先通分后约分和多项式环。初期低阶 $Y_{32},Y_{33}$ 手算把 $\int H\operatorname{Li}_2(z)dz/(1-z)=3\zeta_4$ 写错，低阶接触项对比失败，已修正并重算。

~~~sh
mkdir -p build
g++ -std=c++17 -O3 src/moments_pair.cpp -o build/moments_pair
build/moments_pair 0 > results/moments_pairs.csv
{ echo 'n,p,A_over_CF,Bf,Cff,max_abs_G_identity'
  for n in 24 40 64 96 128; do build/moments_pair "$n" 5; done
} > results/moments_quadrature.csv
for stage in reduce 1d gpl exact pslp v0
do
    python "src/moments_${stage}.py" || exit 1
done
python tests/test_moments.py
~~~

## 8. 高阶投影

对整数 $j=1,2$，把权重改为 $6z^{1+j}(1-z)$。仍以 $v,\phi$ 积分，把方位角变量 $\sqrt{1-v^2}\cos\phi$ 简写为 $t$。PS 有四个等价配对，SS 有一个，故在积分号下的等效权重为
$$
\begin{aligned}
 O_{PS,j}&=6\left[\frac{(B-u+X)^{j+1}}{x^j(K+Dv)^j}-
 \frac{(B-u+X)^{j+2}}{x^{j+1}(K+Dv)^{j+1}}\right],\\
 O_{SS,j}&=3u\left[\left(\frac{4u}{K^2-D^2v^2}\right)^j-
 \left(\frac{4u}{K^2-D^2v^2}\right)^{j+1}\right].
\end{aligned}
$$
这是把三阶事件级测量的每一对再分别乘 $z_{ik}^j$，并利用 $c\leftrightarrow d$ 取对称平均。令 $k=1+r,d=1-r$，先对 $t^{2m}$ 取平均 $4^{-m}\binom{2m}m(1-v^2)^m$。极角积分只需
$$
 P_{i,p}=\langle v^i/(k+dv)^p\rangle,\qquad U_{i,p}=\langle v^i/(k^2-d^2v^2)^p\rangle .
$$
$P_{i,p}=(P_{i-1,p-1}-kP_{i-1,p})/d$，$P_{0,p}$ 直接积分。$U$ 在奇次 $i$ 为零，在偶次 $i>0$ 用 $U_{i,p}=(k^2 U_{i-2,p}-U_{i-2,p-1})/d^2$，对 $p\ge2$，
$$
 U_{0,p}=\frac{(4r)^{1-p}+(2p-3)U_{0,p-1}}{2(p-1)k^2}.
$$
与上面 $j=0$ 的有理积分结构一样，只需推广 $w$ 积分的 $(1-aw)^{-1}$ 到 $(1-aw)^{-1-j}$。若 $\binom{t-m+j-1}{j}=\sum_{l=0}^j c_l t^l$，则
$$
 [\nu^k]\int_0^1\frac{w^{m+2\nu}dw}{(1-aw)^{1+j}}
 =\frac{(-2)^k}{a^{m+1}}\sum_{l=0}^j c_l
 \left[\operatorname{Li}_{k+1-l}(a)-\sum_{t=1}^m t^{l-k-1}a^t\right].
$$
高重极点在 $a=1$ 的常数项同样要取 Taylor 系数。src/moments_gpl.py 的 right 使用 $\operatorname{Li}_2$ 反射公式和 $\operatorname{Li}_3$ 反演公式给出该系数。PP 的矩在 results/ibp_moments.json。数值复核由 src/moments_higher_num.py 对 [endpoints_ps.md](endpoints_ps.md) 的二维 PS 加上 PP、SS 曲线做外层积分。该数值路径和此处的符号约化共享上游振幅。复现命令如下，原运行使用可选的 python-flint 0.9.0 为 SymPy 加速。

~~~sh
for j in 1 2
do
    python src/moments_higher.py "$j"
    python src/moments_higher_check.py "$j"
done
python src/moments_higher_num.py
~~~

结果见 results/moments_higher1.json 与 results/moments_higher2.json，
$$
\begin{aligned}
 6\int z^2(1-z)C_{ff}(z)dz
 &=\frac{288570917}{132300}-\frac{41702\pi^2}{675}
 -\frac{29674\pi^4}{4725}-\frac{8087108\zeta_3}{11025}
 =77.94666033651845358973\ldots ,\\
 6\int z^3(1-z)C_{ff}(z)dz
 &=-\frac{5196505208}{2679075}+\frac{27001\pi^2}{486}
 +\frac{16248734\zeta_3}{33075}+\frac{125137\pi^4}{14175}
 =59.12957463694521345623\ldots .
\end{aligned}
$$
积分区间为 0 到 1。与 results/moments_higher_num.json 的最细网格分别相差 $6.27\times10^{-18}$、$5.84\times10^{-18}$。两次低阶系数均同本节第 2 部分的解析投影一致。结果可用于未参与求解的高次矩验收。

在第 6 节的九维多项式空间内追加这两项投影，精确矩阵秩上升至 5，零空间仍有 4 维。设 $X=2z-1$，则
$$
 f_5=z(1-z)X(33X^4-30X^2+5)
$$
保持两端、接触项、两个守恒矩及三个双端消失矩。单项式 $z^5$ 是未用的检验，$\int z^5 f_5 dz=1/9009$。完整矩阵和零空间列在 results/moments_checks.json 的 all_three_weighted_moments 字段。故即使在三阶最高味数这一已知多个矩的情形，也不能仅凭这些数据确定全角度密度。

### 8.1 分开 PS 和 SS

对 SS 单独使用第 8 节的球面递推。由于 $O_{SS,j}$ 不含 $x$、$y$ 的分母，剩下 $w$ 只有非负整数次幂。先积 $w^{m+2\nu}$，再积 $a\in(r,1)$。除去仅依赖 $r$ 的因子，有理式对 $a\leftrightarrow k-a$ 对称，可唯一写为
$$
 P(a)+c_2\big[a^{-2}+(k-a)^{-2}\big]+c_1\big[a^{-1}+(k-a)^{-1}\big].
$$
积分后这两项为 $2c_2(1/r-1)-2c_1\ln r$。最后只需 $r$ 上的有理式乘对数幂，按第 4 节相同程序计算。因 $u\to0$ 时双端消失权抑制了 SS 测量，生成积分在 $\nu=0$ 正则，取 $J,T$ 即可。PS 由前述 PS+SS 减去 SS。第一个权重 $6z(1-z)$ 下得到
$$
\begin{aligned}
 C_{SS}&=-\frac{10601}{12150}-\frac{73\pi^2}{27}+\frac{284\zeta_3}{75}+\frac{14\pi^4}{75}
  =-4.82217712840339827932\ldots,\\
 C_{PS}&=-\frac{331393493}{595350}+\frac{541\pi^2}{27}+\frac{3058676\zeta_3}{11025}+\frac{158\pi^4}{105}
  =121.18646190019232085507\ldots .
\end{aligned}
$$
全部三项投影见 results/moments_secondary.json。复现执行 python src/moments_ss.py 和 python src/moments_higher_num.py，再运行 python tests/test_moments.py。后者逐对比较相应曲线的外层积分。
