# 双胶子探测的四体 singlet 盒图在小角的解析展开

沿用 [si3cut.md](si3cut.md) 的 \(S_{gg}\)，对应 \(a^3\kappa\) 的系数。这里的三个数是单个探测对在 \(z^0\) 的结果。其 \(1/z\) 系数为零。这与整个 NNLO EEC 的小角领先幂系数分开。

\[
 \begin{aligned}
 S_{gg}(z)&=b_2\ln^2 z+b_1\ln z+b_0+O(z\ln^2z),\\
 b_2&=\frac{11\pi^2}{720}-\frac{16091}{108000},\\
 b_1&=\frac{404693}{1080000}+\frac{377\pi^2}{21600}-\frac{11}{24}\zeta_3,\\
 b_0&=-\frac{42092413}{64800000}+\frac{75787\pi^2}{1296000}
             -\frac{877}{7200}\zeta_3+\frac{11\pi^4}{4800}.
 \end{aligned}
\]

## 展开和换序

原矩阵中存在 \(z^{-4}\) 分母。在全角级数的三格上，抽出 \(\ln z\) 与显式的 \(z\) 幂，余下的各系数在 \(z=0\) 附近照样解析。特别是 \(m=zpq\)，\(G_m=\ln r\ln(1-mr)+\operatorname{Li}_2(mr)\) 对 \(m\) 正则。hard box 中 \(\ln^2 s\) 精确抵消。割函数和未割盒各至多给一个 \(\ln z\)。三格中出现的 \(1-k,1-m\) 在此极限有正下界，边界对数仍受可积函数控制。故可先在固定内部 \(x,y\) 点证明负幂项恒等消失，再在 \(z=0\) 的固定域上积分常数阶。没有由边界移动产生的负幂或常数项。

记 \(R=x+y,\ w=1-R\)，这里 \(R\) 只在极限中等于全角的 \(r\)。矩阵 \(M\) 由 FLINT 在 \(\mathbb Q(x,y)\) 上逐元作 Laurent 展开。全部负幂只可能来自 \(V_{0,1,3,4,5}\) 与 \(D_{0,1}\) 的组合。使用

\[
 \begin{aligned}
 \ln v&=\ln w+\ln(1+xyz/w),\\
 D_1&=\sum_{j\ge1}(1-x^j-y^j)z^j/j,\\
 B_e(0)&=0,\qquad
 \partial_z B_e=xy\left[-\frac{\ln(v/t)}{t-v}
               -\frac{\ln(v/u)}{u-v}+\frac{\ln(v/(tu))}{tu-v}\right].
 \end{aligned}
\]

\(B_e(0)=0\) 可固定 \(y\) 对 \(x\) 微分验证导数为零，再代 \(x=0\) 用反演式。\(B_e,D_1\) 各自线性起始，故至多余 \(z^{-2}\)。si3small.py 的 no_negative 在把 \(\ln w,\ln t,\ln u\) 当作独立元时已得到 \(z^{-2},z^{-1}\) 两项为零。为取常数阶保留 \(\ln v,B_e\) 至三阶及 \(D_1\) 至四阶。

其余组合可以直接取 \(z\to0\)，保留 \(L=\ln z+\ln x+\ln y\)。用
\[
 \begin{aligned}
 U&=\operatorname{Li}_2(x)-\operatorname{Li}_2(y/u),\qquad T=U|_{x\leftrightarrow y},\\
 B_u&\to U+(\ln u-\tfrac12\ln w)L,\qquad
 B_t\to T+(\ln t-\tfrac12\ln w)L,\\
 I&\to-(2\operatorname{Li}_2(R)+\ln w\,L)/R,\\
 D_2&\to\ln x-\ln t-L/2,\quad
 D_3\to\ln y-\ln u-L/2,\quad
 D_4\to(2\ln R-L)/R .
 \end{aligned}
\]
代入 \((xy)^2 V^tMD/2\)，对称项可交换 \(x,y\)。si3small.json 和 si3const.json 的 integrand 给出全部系数。字符串的小写字母代表对数，v 对应 \(\ln w\)，r 对应 \(\ln R\)，大写 I 代表 \(\operatorname{Li}_2(R)\)，大写 T、U 如上，空串代表 1。积分域 \(0<x<R<1\)，测度 \(dx\,dR\)。例如 \(b_2\) 的 \(\ln u\) 核为
\[
 \frac{-R^3+2R^2x+2R^2-2Rx^2-2R+x^4-2x^3+2x^2}{4R}.
\]

## 解析积分路径一，逐次 GPL 原函数

si3const.py 用 \(p=x/R\) 消去三角域，先对 \(p\in[0,1]\) 积分，再对 \(R\in[0,1]\) 积分。记 \(G(a,w;p)=\int_0^p ds\,G(w;s)/(s-a)\)，空字为 1，全零字为相应的对数幂除以阶乘。余下正则化采用以 0、1 为端点的单位切向基，将端点展开的常数项作为值。最后只对完整的可积和取极限。

固定 \(R\)，置 \(C=1/R,\ D=1-1/R\)。用下式把各项转为 GPL，再用 shuffle 乘法。以下未标末参的字以 \(p\) 为末参。

\[
 \begin{aligned}
 \ln x&=\ln R+G(0),&\ln y&=\ln R+G(1),\\
 \ln u&=G(C),&\ln t&=\ln w+G(D),\\
 U&=-\operatorname{Li}_2(R)-G(0,C)+\ln w[G(1)-G(C)]-G(1,C)+G(C,C),\\
 T&=\operatorname{Li}_2(R)-\ln w\,G(1)-G(1,D)-G(0,D)+G(D,D).
 \end{aligned}
\]
对 \(p\) 求导再代 \(p=0\) 即可验证。所有 \(p\) 的有理权都为多项式。记 \({\cal M}_i(W)=\int_0^1dp\,p^i G(W;p)\)，则分部积分给
\[
 (i+1){\cal M}_i(a,W)
 =(1-a^{i+1})G(a,W;1)-\sum_{j=0}^{i}a^{i-j}{\cal M}_j(W).
\]
为化简端点字，以 \(a_0=1,a_{n+1}=0\) 记
\[
 dG(a_1,\ldots,a_n;1)=
 \sum_{j=1}^n G(a_1,\ldots,\widehat a_j,\ldots,a_n;1)\,
 d\ln\frac{a_{j-1}-a_j}{a_{j+1}-a_j}.
\]
相同相邻字母的差在相邻两项中抵消，固定端点取常数切向。差的对数微分只给 \(R\) 的字母 \(0,1,2\)。含 \(C,D\) 的字在 \(R=0\) 处为零，其余字是常量。这就固定了所有积分常数。

剩下的 \(R\) 权通分后仅含 \(R^j\) 及 \(R^j/(R-1)\)。后一类先作多项式或负幂部分分式，单极点直接在 GPL 前加字母 0、1。对 \(j\ne-1\) 再按上式分部积分，负幂必须保留下限。si3const.py 中 zeros 按 \(G'(a,W;R)=G(W;R)/(R-a)\) 递推 \(R=0\) 处 \(R^k\ln^\ell R\) 的系数，下限取 \(R^{-1-j}\ln^0R\) 的系数。不能简单将此项设零。

\(b_0\) 最后只余 21 个端点字，精确有理系数见 si3const.json 的 gpl_words。0、1 字用 shuffle 删首 1 或尾 0 后，收敛字对应 \((-1)^{\#1}\) 倍多重 zeta。权四用 \(\zeta(3,1)=\zeta_4/4\)，\(\zeta(2,2)=3\zeta_4/4\) 及对偶。前两式也可由 \(\zeta_2^2\) 的 shuffle 与级数乘法得出。字母 2 还需要
\[
 G(2,1;1)=\zeta_2/2,\quad G(2,1,1;1)=-3\zeta_3/4,\quad
 G(2,2,1;1)=-\zeta_3/8,\quad G(2,1,0;1)=-5\zeta_3/8.
\]
另外 \(G(0,2,1;1)+G(2,0,1;1)=-G(2,1,0;1)\) 由 shuffle 给出。前两项令 \(y=1-R\) 即为交错级数，后两项分别化为
\(-\tfrac12\int_0^1\ln^2(1+y)dy/y\)、
\(\int_0^1\ln(1+y)\ln(1-y)dy/y\)。
后一项用 \(2AB=(A+B)^2-A^2-B^2\) 展开。前者所需的积分 \(\int_0^1\ln^2(1+y)dy/y=\zeta_3/4\) 令 \(t=1/(1+y)\) 后分部积分即得，所需的
\(\operatorname{Li}_3(1/2)=7\zeta_3/8-\zeta_2\ln 2/2+\ln^32/6\)
可由下式取 \(h=1/2\) 得到，该式求导后只需二对数反射、反演，常数取 \(h\to0\)。
\[
 \operatorname{Li}_3(h)+\operatorname{Li}_3(1-h)+\operatorname{Li}_3(-h/(1-h))
 =\zeta_3+\zeta_2\ln(1-h)-\tfrac12\ln h\ln^2(1-h)+\tfrac16\ln^3(1-h).
\]

## 解析积分路径二，调和和检查两项对数

si3small.py 对 \(b_2,b_1\) 另走一次积分。单项 \(R^{A-1}p^{B-1}\) 上，\(\ln u=\ln(1-Rp)\) 的矩为
\[
 -\sum_{n=1}^\infty f(n),\qquad f(n)=\frac1{n(n+A)(n+B)}.
\]
附加 \(\ln w\) 的矩改为 \(\sum f(n)H_{n+A}\)。其它对数由微分单项指数或直接用 beta 函数求得。二对数 \(U\) 使用
\(\partial_R \operatorname{Li}_2(y/u)=-(\ln w-\ln u)/(Ru)\)
分部积分。分母 \(1/(R-1)\) 的残余项先合并成
\(u^4\ln u(\ln u-\ln y+\ln R)/[4(R-1)]\)，固定 \(x\) 对 \(y\) 积分给 \(u^4\ln u[-\zeta_2+\operatorname{Li}_2(u)]/4\)。
所有求和均可作部分分式、平移指标后用 \(\sum H_n/n^2=2\zeta_3\)。si3const.py 将这条路径和 GPL 路径作精确等式检查，结果均相同。

## 数值检查和复算

把三个 \(b_i\) 与全角原级数独立比较，\(z=10^{-6},10^{-8},10^{-9}\) 时，原值减去解析对数及常数的余项分别约为 \(6.14\times10^{-7},1.07\times10^{-8},1.34\times10^{-9}\)。没有用这些点拟合解析系数。另在三个固定 \((R,p)\) 点取 \(z=10^{-18}\)，对照未平移矩阵的 70 位求值和局部展开，最大绝对差 \(2.66\times10^{-18}\)。早期把 \(B_e\) 的导数符号反写，局部检查出现约 \(0.04\) 差异，旧日志已保留，以上采用修正后的结果。

在项目根目录，使用 si3cut.md 的依赖和环境运行

~~~sh
python src/si3small.py
python src/si3const.py
python src/si3ctest.py
python src/si3smallcheck.py
~~~
