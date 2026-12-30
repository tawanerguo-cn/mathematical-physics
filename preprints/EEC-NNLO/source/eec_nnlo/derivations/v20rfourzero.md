# 硬圈与硬反冲的第 62 组

沿用 [硬圈展开](v20r00.md) 的归一化。第 62 组含 27 个独立测量路由，约化后的圈链为 \(N=(0,1,3,7,15)\)，无额外的 13 或 14 分母。输出的每一行对应剥掉 \(a^3\,dz\,z^{n+b}\) 后的 Laurent 系数，\(b=-\epsilon\)。输入中 87、88 两个路由带 \(T_3^{-2}\)，因此先保留 \(n=-2,-1,0\)，再合并同色项。

[原始权提取和射线积分](../src/v20rfourzero.py) 按路由反转和两对粒子各自的交换重标号。程序对源文件逐条解码，只保留本组引用的 226 行，随后按颜色分别遍历原有的圈 Laplace 递推。使用固定 \(\alpha_0=1\) 的射影规范和七条正射线，取序 \(6,5,1,4,2,3,0\)。第一个坐标为 \(x/y\)，第二个为 \(t/(1-t)\)，第三个为 \((x+y)/(1-x-y)\)，后四个是 \(\alpha_1,\ldots,\alpha_4\)。每次处理一个颜色和一个角幂。每条射线的原函数乘 \(b\)，另有从圈 Gamma 函数提出的 \(b\)，因此中间有理级数和端点矩计算到 \(b^8\) 就够取有限项。

## 前两条射线的直接解

令 \((\alpha_1,\alpha_2,\alpha_3,\alpha_4)=(a,d,c,e)\)，\(m=1-x-y\)，
\[
 H_0=1+a+d,\quad A=x+y+ay,\quad B=A+mH_0,\quad T=tA,\quad \Delta=B-T.
\]
固定角的零阶圈多项式有 \(F_0=cT+eB\)，且 \(H=H_0+c+e\)。对展开后任一项有 \(h,k\ge0\)，考虑积分
\[
 J=\int_0^\infty dc\,de\ c^h e^k H^{\eta-2b}F_0^{b-U}.
\]
置 \(s=c+e,\lambda=c/s,\ M=h+k+2\)，则
\[
 J=H_0^{M+\eta-U-b}\,
 \operatorname B(M-U+b,U-\eta-M+b)
 \int_0^1 \lambda^h(1-\lambda)^k (B-\lambda\Delta)^{b-U}\,d\lambda .
\]
在 \(B-\lambda\Delta=r\) 下，两个端点分别为 \(B,T\)。按 \((B-r)^h(r-T)^k\) 展开，并用
\(\sum_{j=0}^{h}(-1)^j\binom{h}{j}/(p+j)=h!/(p)_{h+1}\)
压缩其中一重和。最后一个积分等于
\[
\begin{aligned}
\frac{1}{\Delta^{M-1}}
\bigg[&
 B^b\sum_{j=0}^k
 \frac{(-1)^{k-j}\binom{k}{j}h!\,B^{h+1+j-U}T^{k-j}}
 {(1+j-U+b)_{h+1}}\\
&+T^b\sum_{j=0}^h
 \frac{(-1)^{k+j+1}\binom{h}{j}k!\,T^{k+1+j-U}B^{h-j}}
 {(1+j-U+b)_{k+1}}\bigg].
\end{aligned}
\]
约化后两支的共同正则因子是
\(\Gamma(1+b)^2/\Gamma(1+2b)\)。除原测量权外，剩下的非整数幂分别为 \((B/H_0)^b,(T/H_0)^b\)。以上等式先在径向积分收敛时使用，随后对参数亚纯延拓。两个原函数的 \(b^2\) 足以抵消 Beta 函数与有限和中各自可能出现的一阶极点。

[直接解程序](../src/v20rfourzero_beta.py) 以每个分子产生 \(h+k+2\) 项的方式实现此式。[两参数核验](../tests/v20rfourzero_pair.py) 改用未压缩的二重和，保留两个端点各自的系数。对照射线算法时需匹配列向量的基底。在四维矩阵表示中，\(B,T\) 两个幂分别对应左特征向量
\[
 (2,-1,-1,1),\qquad (2,-1,0,0).
\]
若第二步保留零点原函数而用五维表示，则相应向量为
\[
 (1,-1/2,0,-1,1),\qquad (1,-1/2,0,0,0).
\]
核验程序也检验每一个留数矩阵的特征向量条件和两支缩并后的共同正则因子。

## 五维求积与复算

本组正式结果走上面的 Beta 路径。若先在所有形式分母上统一展开，FFF 的 \(n=0\) 就会产生 760,291 个含 \(b\) 的单项，使两条射线的中间矩阵超过本地内存限制。[有界分组](../src/v20rfourzero_pack.py) 固定 \(H\) 与 \(F_0\) 的次数，每组单独约去三个形如 \(v-1-u=0\) 的线性恒等式，再合并同一角幂和颜色。FFF 的 \(n=0\) 因而只需 34,591 个向量系数，FFA 和 FAA 分别为 95,913 和 95,896 个。两个包含 \(n=-2\) 的颜色 FFA、FAA 均在分子约分时严格为零。

记三条正轴依次为 \(f=x/y,\ \tau=t/(1-t),\ p=(x+y)/m\)。令 \(V=1+f+a\) 和 \(W=pV+(1+f)H_0\)。有
\[
 B=\frac{W}{(1+p)(1+f)},\qquad
 T=\frac{p\tau V}{(1+p)(1+f)(1+\tau)},\qquad
 \Delta=\frac{pV+(1+\tau)(1+f)H_0}{(1+p)(1+f)(1+\tau)}.
\]
于是两支权 \((x^2y^2mt(1-t)B/H_0)^b\) 和 \((x^2y^2mt(1-t)T/H_0)^b\) 只需线性因子。对 \(\tau,d,p,a,f\) 依次积分，两支分别生成终点矩。共同正则因子与 [原归一化](v20r00.md) 相乘得
\[
 \frac{e^{-3\gamma_E b}\Gamma(1-b)^2\Gamma(1+b)}
 {2(1+b)\Gamma(1+2b)^2\Gamma(1-2b)} .
\]
最后按总次数提取 \(b^0\) 及全部负次幂。[汇总文件](../results/v20rmv_00_62_0.json) 的 `profiles` 按 \(B,T\) 两支先后记录余下五维积分的各次递推。两支已合入 `terms`，无须另加。

## 检验

[角展开独立测试](../results/v20rfourzero_check.json) 在两个正有理点直接将六个物理不变量组成 \(F(z,\delta)\)，对 \(F^{b-u}\) 和未移位的外分母作截断多项式运算，最后代入偶次方位角矩。该测试读入全部 218,547 条圈权，不调用正式角移位递推。每点核对 10 个颜色与角幂组合，从 \(b^0\) 到 \(b^8\) 共 180 个有理系数精确相等，包括消去的两个 \(n=-2\) 组合。

两种展开方式的[逐点对照](../results/v20rfourzero_pair.json) 在两个正有理点覆盖所有非零颜色和角幂，直接用未合并的双重二项式和重新计算两个幂的系数，与解析降维逐阶相等。FFF 的 \(n=-1\) 此外还与五维矩阵表示的列向量逐项核对。

[七条射线直算](../results/v20rfourzero_seven.json) 覆盖 FFF、FFA、FAA 的 \(n=-1\) 及 FAf、S 的 \(n=0\)。完整七维计算和先积两参数的五维计算在这五项中从 \(b^{-8}\) 到 \(b^0\) 的 45 个系数全部符号相等。两个路径共用圈权和末端周期算法。FFF、FFA、FAA 的 \(n=0\) 由两参数闭式与五条余射线给出，未单独做七维端到端复算。

在项目根目录用 Python 3.12 运行。`build/v20rfourzero` 中的中间表可按颜色复用。全部计算在单进程内按顺序执行，每次启动单独设置 930 MiB 的内存上限。

```powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python src/v20rfourzero_all.py
python tests/v20rfourzero_check.py
python tests/v20rfourzero_seven.py
python tests/v20rfourzero_pair.py
```
