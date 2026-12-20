# X 单面直接两线泡

[结果表](../results/v20backxbub_2.json)是 [X 共线面](v20backm1rv.md) 的直接 \(B=2\) 部分。
固定 \(\chi_X=-1\)，余轴取 \(\chi=q-1\)。
表内已乘 \(\operatorname{norm}(b)/(bq)\)。每行依次给出色编号、\(b\) 次幂、\(q\) 次幂、精确系数，省略零。
直接表共 945 行，求和得到 66 个非零系数，覆盖 \(b^{-5}\) 到 \(b^0\) 的 \(q\) 主部。
各色 \(q^{-3}\) 皆为零。这里未并入 \(B=3\) 降出的泡权，也未加其它拓扑或扣除面交叠。

## 约化

令 \(u=1-Y,\ h=1-t,\ C=1-Yh,\ D=1-Yt\)。
[输入程序](../src/v20backm1rv_colreduce.py)的每个掩码对 \(G\) 给出 \(m=S_{G_0\oplus G_1}\)。
用 \(t\leftrightarrow h\) 把 \(m=uh\) 统一到 \(ut\)。
令 \(a=1+n_0-J+b,\ d=1+n_1-J+b\)。
除外部有理权，若 \(P=p_0\beta_0+p_1\beta_1\) 且 \(p_0>0,\ell>0\)，泡为
\[
 \Gamma(J-b)m^{b-J}p_1^{-\ell}
 B(a,d)\,{}_2F_1(\ell,a\,;\,a+d\,;\,z),\quad z=1-p_0/p_1 .
\]
\(p_0=0\) 时将后两因子换成 \(B(a,d-\ell)\)，\(\ell=0\) 时只需 \(B(a,d)\)。
直接表中的非平凡 \(z\) 只有 \(Y,D\)。

[泡约化](../src/v20backxbub.py)对 \(\beta_0=x\) 作 Euler 分部积分，保留两分量
\[
 J_0=\Gamma(1+b)^2/\Gamma(1+2b),\qquad
 K=bz\int_0^1\frac{x^b(1-x)^b}{1-zx}\,dx .
\]
它们满足 \(dJ_0=0,\ dK=b[-2K\,d\log z+(K-J_0)\,d\log(1-z)]\)。
\(z=Y\) 的 \(Y=0\) 起值为 \(K=0\)。
\(z=D\) 在同一端点保留两支
\(K\sim J_0-\Gamma(1+b)\Gamma(1-b)(Yt)^b\)。
将 \([Yu^2th]^{(q-1)b}m^b\) 乘入后，共得三个标量系统与两个二阶系统。

[积分程序](../src/v20backxbub_run.py)先消去 \(t\)，四根为 \(0,1,1/Y,1-1/Y\)，再积 \(Y\) 的 \(0,1,2\) 三根。
每轴用 \(b\,d\log\) 归一，边界逆矩阵中的极点先按 \(q\) 展开。
五个系统第一轴与第二轴的逆矩阵在 \(q=0\) 最多分别有一阶、二阶极点，可用扫描程序复核。因此五列截断足以保留乘 \(q^{-1}\) 后的主部。
有理权先乘 \(b^3\)，加上两次能量归一和外部 \(1/b\)，最终将级数次数下移六阶。
归一化所含余弦和正则 Gamma 因子已经一并计入。

## 验证与续算

[独立核验](../tests/v20backxbub_check.py)在 \(b=13/71,Y=3/7,t=4/9\) 对 170 种参数直接计算原始 Gauss 表达式。
49 位工作精度下，最大相对误差为 \(3.23\times10^{-46}\) 以下。
五个系统取 \(J_0/(Yu\,th)\) 的可分离权，与两个 Beta 函数乘积在全部六个 \(b\) 阶及四个候选 \(q\) 阶逐项精确相等。
此项检查覆盖标量分量与端点投影，未对完整耦合系统作另一套全表重算。

在项目根目录将 PYTHONPATH 设为 build/lib 与 src，按次序运行

~~~powershell
python src/v20backxbub.py 2
python src/v20backxbub_run.py 2
python tests/v20backxbub_check.py
~~~

若缺少输入 build/v20backm1rv/alpha2.jsonl.gz，用现有共线源分块执行 python src/v20backm1rv_colreduce.py 2。

本轮按收尾要求停在直接泡。续算从 v20backxbub.py 的 raw(3) 对接 results/v20backm1rv_bub3.json.gz 开始，先核对文件字段和 \(b\) 分母阶数。
原有六因子的行可沿用同一流程。代码遇到 \(1-ut,1-uh\) 的非零附加幂时会停止，需要先检验能否约消或换图，再扩展积分根集。不能直接当作零项跳过。

