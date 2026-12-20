# 缺少总质量分母时的端点项

在裸四粒子切割 \(K_{3q;4}\) 中，单独固定所有能量后，无总质量分母的 \(I=(7)\) 和 \(I=(7,7)\) 使腿 3 的角积分无尺度。但当角度增大与能量趋零同时发生时，先删去无尺度角积分会漏掉一个联合端点。这里给出联合端点的系数和单独的 Beta 函数检验。

[结果表](../results/v20jthirteen_contact.json) 的 values 按 \(b^{-5},\ldots,b^1\) 排列，\(b=-\epsilon\)。原先计入单簇表的行数保持不变，每个颜色的总和只加一次这个修正。FFF、FFA、FFf 的修正为零。FAf 和 FAA 的 \(b^{-3}\) 系数依次为 \(1/45,-38/45\)，\(b^{-2}\) 系数依次为 \(-179/675,\pi^2/3+31303/2700\)。

## 从源分母确定符号

记 \(A=s_{012}\)、\(B=s_{0123}\)，取 \(a=1,2\)。补入恒等因子 \(B/B\)，Schwinger 参数 u 取簇 7 与总质量参数之比。直接微分得
\[
 \frac{a\,u^{a-1}B}{(B+uA)^{a+1}}
 =\frac{d}{du}\frac{u^a}{(B+uA)^a}.
\]
在相同的 \(u^{-\eta}\) 调节下分部积分，取 \(0<\operatorname{Re}\eta<a\) 后解析延拓，
\[
 \int_0^\infty \frac{a\,u^{a-1-\eta}B}{(B+uA)^{a+1}}\,du
 =\eta\int_0^\infty\frac{u^{a-1-\eta}}{(B+uA)^a}\,du.
\]
等价地，将原分母写成 \(A^{-a+\eta}B^{-\eta}\) 时，外因子是
\(\Gamma(a)/[\Gamma(a-\eta)\Gamma(\eta)]=\eta+O(\eta^2)\)。
因此 \(u\to\infty\) 端只保留 \(u^{-1}\) 项，符号为正。这里的端点阶数在固定 b 时判定，先取 \(\eta\to0\)，再对 b 作 Laurent 展开。对幂发散的分支必须连同次领先项取系数。具体而言，若被积式含 \((uP+Q)^{m+b\lambda}\)，对应的一阶因子是 \((m+b\lambda)Q/(uP)\)。

## 定位端点

[求值程序](../src/v20jthirteen_contact.py) 先消去负角边形成的树，取 \(x_1=1\) 为射影规范。记两条叶的剩余精度为 r、s，负角边 23 的编号是 4。只有 23 时，令 \(r,s,L_{23}\) 同时除以 \(1+u\)。若另有一条边连到测量点，先将 23 的转移写成有限比例，再把 \(r,s\) 和另一条边的转移量同时除以 \(1+u\)。雅可比都是 \((1+u)^{-3}\)。[端点提取](../src/v20jseven_face.py) 在这些坐标下只需取 \(u^{-1}\)，没有多做一次射线积分，也不再引入一重 b 极点。

[独立计算](../src/v20jthirteen_checkcontact.py) 直接从角图的两个行列式和角分子的导数重建原始 Schwinger 式，保留完整能量齐次次数。在把簇外能量重标度后的原始图中，取 t 为 u，联动比例为
\[
 x_2\sim t^{-1},\quad x_3\sim t^{-1},\quad \alpha_{23}\sim t,\quad t\to\infty .
\]
其余参数不随 t 缩放。该程序逐个检查所有分组，含没有 23 的分组和角图成环的分组。[检查记录](../results/v20jthirteen_checkcontact.json) 覆盖 3579 条原始记录、165 个颜色分组和 2979 条射线。两种参数化得到相同的 28 个非空端点积分，每一个积分的 Laurent 系数都逐阶相同。

## FAf 的闭式

FAf 只有原始第 26 号分组 \(I=(7),J=(3,7)\) 有贡献。负角边 \(p=(4)\) 对应 52 条记录，\(p=(2,4)\) 对应 8 条记录。固定 \(y=x_1=1\)，写 \(\mathrm B\) 为 Euler Beta 函数。下式中的指数均已包含 b 的线性项。

第一支的 97 个单项形如
\[
 w^{W-1}s^{S-1}r^{R-1}(r+w)^d x^{X-1}(x+1)^g(x+1+s+w)^h .
\]
令 \(T=W+R+d\)，按 \(r,s,w,x\) 顺序积分，得到
\[
 \mathrm B(R,-d-R)\,\mathrm B(S,-h-S)\,
 \mathrm B(T,-h-S-T)\,\mathrm B(X,-g-h-S-T-X).
\]
第二支的 167 个单项形如
\[
 w^{W-1}(1+w)^d c^{C-1}s^{S-1}r^{R-1}x^{X-1}(x+1)^g
 \big[(1+w)(x+1+s)+w(r+c)\big]^h .
\]
令 \(L=R+C\)，按 \(r,c,s,x,w\) 顺序积分，得到
\[
 \mathrm B(R,-h-R)\,\mathrm B(C,-h-L)\,\mathrm B(S,-h-L-S)\,
 \mathrm B(X,-g-h-L-S-X)\,\mathrm B(W-L,-d-h-W).
\]
每个 Beta 函数用 \(\Gamma(z+1)=z\Gamma(z)\) 移去整数部分。连同裸切割归一化，两支具有相同的因子
\[
 G(b)=e^{-3\gamma_E b}
 \frac{\Gamma(1-2b)\Gamma(1-b)\Gamma(1+2b)\Gamma(1+6b)
       \Gamma(1+4b)^2}{\Gamma(1+8b)^2}.
\]
第 26 号分组中 b 的显式次数至多为 1，角分子至多含一个正次幂，径向参数 \(a-\sum D_i\) 只有 1 和 2。角矩、径向因子、端点的一阶展开各至多另给一次 b，故提取的系数是至多四次的多项式。[直接 Beta 计算](../tests/v20jthirteen_contact_test.py) 在有理函数环中合并两支的整数平移因子，[结果](../results/v20jthirteen_contact_beta.json) 为
\[
 \Delta K_{FAf}(b)=G(b)
 \frac{(1+6b)(1+7b+10b^2+2b^3)}
 {b^3(1+2b)(1+8b)^2(3+8b)^2(5+8b)}.
\]
特别地，
\[
 G(b)=1-\tfrac{17}{4}\pi^2b^2+227\zeta(3)b^3-\tfrac{4133}{480}\pi^4 b^4+O(b^5).
\]
两支的 \(b^{-3}\) 系数为 \(7/90\) 和 \(-1/18\)，相加给出 \(1/45\)。一次项为
\[
 [b^1]\Delta K_{FAf}=\frac{463011896}{2278125}
 -\frac{72097}{6750}\pi^2-\frac{40633}{675}\zeta(3)-\frac{4133}{21600}\pi^4 .
\]

另对[原 FAf 匹配表](../results/v20jaf_matched.json)的 \(I=(13,15),(13,15,15)\) 部分换路径求值。[复算表](../results/v20jthirteen_af.json)中 21 个分组的 756 条记录逐组无差异。这项核对没有再次计入总和。

## 复算

使用[混合 13 分组](v20jthirteen.md)中的 Python 环境。在项目根目录按顺序运行

~~~powershell
python src/v20jthirteen_contact.py
python src/v20jthirteen_checkcontact.py
python tests/v20jthirteen_contact_test.py
python src/v20jthirteen_af.py
~~~
