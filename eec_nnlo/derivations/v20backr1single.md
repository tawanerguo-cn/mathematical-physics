# 背对背平衡 RV 的两条 \(t^b\) 单面

沿用背对背平衡四体面的 \(m=1,n=0\) 记号，\(b=-\epsilon,\ q=\chi+1\)。本页取两条 \(t=0,1\) 的圈尺度分支。将 \(t,1-t\) 的指数 \(\chi b\) 各改为 \(s_t-b\)，保持其它指数中的 \(\chi\)。所求为
\[
 T_t(q,b)=\frac{[s_t^{-1}]H(\chi,b,s_t)}{bq}.
\]
它还包含与 \(X,Y\) 的重叠。与其它单面组合时，应按包含排除关系扣掉相应重叠。全局归一为
\[
 \frac{e^{-3\gamma_E b}\cos(\pi b)}{2(1+b)\Gamma(1+b)^2}.
\]
这里不乘外部快度因子。

## 1　先固定面，再取有限阶

令 \(A=1-X,\ D=1-Y\)。把另一条 \(t\) 面的末两条腿交换后，两面均使用
\[
 s_3=AD,\quad s_5=AY(1-t),\quad s_9=AYt,\quad
 s_6=XDt,\quad s_{10}=XD(1-t),\quad s_{12}=XY,
\]
\[
 s_7=A+(D-A)t,\quad s_{11}=D+(A-D)t,\quad
 s_{13}=Y,\quad s_{14}=X,\quad s_{15}=1 .
\]
圈图的环路参数掩码为 \(M_i\)，\(F=\sum_{i<j}\alpha_i\alpha_j s_{M_i\oplus M_j}\)。[选择程序](../src/v20backr1single_sel.py) 从原 [CDR 核](../src/v20kernel.py) 取图、颜色、外线分母和圈分子，枚举使 \(F\) 首项为 \(t^1\) 的真正法向射线。大参数保持不变，小参数按 \(\alpha_i=t v_i\) 伸缩。位向量 \(U_i\) 取 0 或 1。先检验最低单项式连同大参数的秩，再按分子筛选。

若该项的参数幂为 \(\nu_i\)、分母幂为 \(L-b\)，外线分母含 \(d\) 条 \(s_9,s_6\)，分子含 \(a_9,a_6\) 条，则要取的光滑 Taylor 阶数为
\[
 k=d+L-1-a_9-a_6-\sum_i U_i(1+\nu_i).
\]
这是 \(t^{s_t-1-k}\) 的留数条件。共有 886 个图与法向的候选入射。代入实际分子后所有留下的 \(k\) 均在 0 到 2 之间。由射影自由度取 \(\sum_{U_i=0}\alpha_i=1\)，则 [Taylor 程序](../src/v20backr1single_poly.py) 同时展开
\[
 (1-t)^{h-b}\left(1+t(A/D-1)\right)^c
             \left(1+t(D/A-1)\right)^f,
 \quad
 (1+t\sum v_i)^{2L-N-\sum\nu_i-2b},
\]
以及 \(F/t=F_0+tF_1+t^2F_2\)。特别是第一个指数必须留 \(-b\)。与 \(\Gamma(L-b)\) 合并后，选出后两项的 \(r\) 次幂只需把 \(L\) 增至 \(L+r\) 并乘 \((-1)^r/r!\)。按外线因子的共同最小幂提取分母，再在 \(\mathbb Q[X,Y,b,\boldsymbol\alpha]\) 中完整合并。

## 2　所有小参数均可一次消去

交换 \(X,Y\) 和 \(A,D\) 后可统一把唯一的小运动学质量取作 \(AYt\)。令大参数依次为 \(u_0,\ldots,u_{p-1}\)。对所有入射均有
\[
 F_0=AY u_0 u_{p-1}+\sum_j v_j H_j(u),\qquad p=2\ \text{或}\ 3.
\]
没有 \(v_i v_j\) 的二次项。把 \(L,\nu\) 理解为 Taylor 移位后的值，设 \(\lambda=L-\sum_{j\text{ 小}}(1+\nu_j)\)，则
\[
 \Gamma(L-b)\int_{\mathbb R_+^{N-p}}\!
   \frac{\prod_j v_j^{\nu_j}\,dv_j}{F_0^{L-b}}
 =\Gamma(\lambda-b)(AYu_0u_{p-1})^{b-\lambda}
   \prod_j\frac{\nu_j!}{H_j^{1+\nu_j}} .
\]
此式先在收敛域由 Laplace 积分得到，再作亚纯延拓。两大参数时 \(H_j\) 总是单项式，剩下 Beta 函数。三大参数时，除掉 \(X,Y,A,D\) 的单项式后只有
\[
 H_0=u_0+r u_1,\qquad H_2=u_2+(1-r)u_1,\qquad r=X\ \text{或}\ A.
\]
同端分母合并，异端由于 \(H_0+H_2=1\)，可部分分式到只余一个。此结构由 [约化代码](../src/v20backr1single_reduce.py) 对每个实际图项检查。

以 \(H_0^{-n}\) 为例，交换两端也使用同一公式。令 \(z=1-r\)，\(u_0=w(1-s),u_1=ws,u_2=1-w\)。若三条幂为 \(i+b,k,j+b\)，大参数积分成为
\[
 B(i+k+2-n+b,j+1+b)
 \int_0^1 \frac{s^k(1-s)^{i+b}}{(1-zs)^n}ds .
\]
第二因子用 [Euler 递推](../src/v20backneg_euler.py) 化到 \(1\) 和
\[
 W(z)=b z\int_0^1 \frac{(1-s)^b}{1-zs}\,ds
 =\frac{bz}{1+b}\,{}_2F_1(1,1;2+b;z).
\]
除掉共用 \(\Gamma(1-b)\Gamma(1+b)^2/\Gamma(1+2b)\) 后，整个面只剩下三种外因子
\[
 X^{\chi b}A^{(1+2\chi)b}
 Y^{(1+\chi)b}D^{2\chi b}\,\{1,W(X),W(A)\}
\]
乘 \(X,Y,A,D\) 的整数幂和 \(b\) 的有理系数。两个外轴各至多一个 \(1/b\)，最后还要除以 \(b q\)，所以此处保留系数到 \(b^3\) 足以决定总有限项。

## 3　两种独立的外轴算法

[直接 Laurent 求值](../src/v20backr1single_eval.py) 在 \(q=0\) 保留每一轴的 \(q^{-1},1,q\) 项。令 \(V=z^{a b}(1-z)^{d b}(1,W)^T\)。由
\[
 z(1-z)W'=b(z-W)
\]
可得
\[
 dV=b\left[
 \begin{pmatrix}a&0\\0&a-1\end{pmatrix}d\log z+
 \begin{pmatrix}d&0\\-1&d+1\end{pmatrix}d\log(1-z)\right]V .
\]
原点正规值为 \((1,0)^T\)，另一端有斜率 \(d,d+1\) 两支。用 [HPL 与端点正则项](../src/v20backneg_euler.py) 在每一端分开极项和光滑余量，再对独立调节参数微分，得到相乘时所需的一阶正幂。两轴相乘，乘回共同 Gamma 因子及归一，最后除以 \(bq\)。

[独立复算](../src/v20backr1single_bridge.py) 先对一般整数 \(\chi\) 做矩递推。记
\(I_{ij}=\int_0^1 z^{i+a b}(1-z)^{j+d b}W(z)dz\)，则
\[
 0=[i+1+(a-1)b]I_{i,j}
 -[i+j+2+(a+d)b]I_{i+1,j}
 +b\,\mathrm B(i+2+a b,j+1+d b).
\]
结合 \(I_{ij}=I_{i+1,j}+I_{i,j+1}\)，可以全部化为普通 Beta 函数和一个收敛矩 \(I_{-1,0}\)。若上式微分矩阵依次记为 \(M_0,M_1\)，则
\[
 [b^k]I_{-1,0}=\sum_{w\in\{0,1\}^k}(M_w)_{21}G(0,w;1).
\]
用 [正则 MZV](../src/v20mzv.py) 计算。自由 Y 轴只有 \(\chi+1,2\chi\) 两个端点斜率，X 轴可能的斜率为 \(\chi,2\chi+1,\chi+1,2\chi+2\)。在未除 \(bq\) 的系数上乘
\(\chi^2(2\chi+1)(\chi+1)^2\) 即为多项式。\(b^r\) 的次数至多 \(5+r-\ell\)，其中 \(\ell=-2\) 是外轴积分前所见的最低幂。这是因为剩余调节参数仅以 \(\chi b\) 乘在指数中，每个正规项的 \(b\) 次数至多给一个 \(\chi\) 因子，每个极项相应减一次。程序用 \(\chi=2,\ldots,12\) 的精确代数值恢复多项式，最高次数也至少留两个冗余点作恒等检验。最后在 \(q=0\) 用
\[
 \frac1{(q-1)^2(2q-1)}=-1-4q-11q^2+O(q^3)
\]
恢复三个负幂。

## 4　结果与复算

筛选器处理了 17163466 个图内原始项，按端面计 7023440 个有效入射，其中 Taylor 阶数 0、1、2 分别有 4698230、1970114、355096 个。886 个候选轨道中有 320 个二大参数、566 个三大参数。最后留下 [16 个 Euler 块](../results/v20backr1single_euler.json)，共 1120 个单项式。[主结果](../results/v20backr1single.json) 和 [独立递推](../results/v20backr1single_bridge.json) 的 79 个非零系数完全相同。字段 terms 依次是颜色下标、\(b\) 幂次、\(q\) 幂次及精确表达式，未列项为零。\(b^{-5}\) 至 \(b^0\) 范围内，六个非单态颜色的项数依次为 18、18、18、9、9、7，单态贡献为零。此前 [双、三面数据](../results/v20backneg.json) 中 Xt_and_images 和 \(q^{-3}\) 所列 41 项全部吻合。

在工程根目录把 PYTHONPATH 设为 build/lib 与 src，单线程运行。前两步按 200 族存检查点。已有原始表时可从约化或求矩阶段开始。

~~~powershell
python src/v20backr1single_sel.py 0 1016 200
python src/v20backr1single_poly.py
python src/v20backr1single_reduce.py
python src/v20backr1single_eval.py
python src/v20backr1single_bridge.py
python tests/v20backr1single_test.py
~~~

[测试](../tests/v20backr1single_test.py) 重新检查每个面的大参数个数及分母互补条件，用普通 Gauss 超几何函数核验 Euler 递推，用数值积分核验分部积分，另逐项核对上面两组等式。
