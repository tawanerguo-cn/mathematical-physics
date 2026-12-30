# 71　按阶数和角幂查询最高味数系数

[统一接口](../src/coefficients.py)计算无质量矢量流开角谱中的
\[
 c_{k,n,j}=[a^k C_F(T_F n_f)^{k-1}z^n L^j]\,
               \frac1{\sigma_0}\frac{d\Sigma}{dz},
 \qquad a=\frac{\alpha_s^{\overline{\rm MS}}(Q)}{2\pi},
 \quad z=\frac{1-\cos\chi}{2},\quad L=\log z.
\]
输入为整数 \(k\ge1,\ n\ge-1\)，默认返回该阶 \(j=0,\ldots,k-1\) 的全部精确式。这里沿用[第 7 节](07_highest_flavour.md)的非单态电荷结构、Born 归一化及 \(0<z<1\) 上的普通函数。其它颜色项和端点分布不在输出中。

## 71.1　命令行与 Python

从项目目录运行。第一条命令给出六阶 \(z^0\) 的全部系数和小数点后 50 位，第二条只计算正对数的精确式，第三条重建[归档样例](../results/coefficients.json)。

```powershell
python -B src/coefficients.py --n 0 --k 6 --digits 50
python -B src/coefficients.py --n -1 --k 4 --logs-only
python -B src/coefficients.py --out results
```

单次查询把 JSON 写到标准输出。`exact` 中的 `L0` 表示 \(c_{k,n,0}\)，`L1` 表示 \(c_{k,n,1}\)，其余类推。传入 `--digits d` 时增加 `decimal` 和 `numeric`，每个十进制数的绝对误差严格小于 \(10^{-d}\)。这是小数位数，末位不承诺最近舍入。`--logs-only` 跳过常数列计算，\(k=1\) 时返回空表。`--out` 只用于重建固定样例。

在 `src` 目录或把它加入 Python 模块搜索路径后，可直接调用

```python
from coefficients import exact_coefficients, coefficients

exact = exact_coefficients(-1, 4)
print(exact[3])                         # 13/90
report = coefficients(0, 6, digits=50)
print(report["decimal"]["L1"])
```

`exact_coefficients` 以整数 \(j\) 为键返回 SymPy 表达式。`coefficients` 返回与命令行相同的可序列化对象。两者都接受 `logs_only=True`。精确计算使用 [`mixed_moments.row`](../src/mixed_moments.py) 和 [`flavour_constants.constants`](../src/flavour_constants.py)，分别实现[第 40 节](40_mixed_moments.md)的正对数列和[第 42 节](42_flavour_constants.md)的常数列，最后统一用 `reduce_weight_five` 化简权五。查询本身不读取样例或低阶表。数值计算和样例重建还需要 python-flint，沿用项目的 `common.flint_imports()`，可用项目内的 `build/lib`。阶数和角幂没有表格上限，所需时间和内存随矩展开项数增长。

## 71.2　高权常数如何计算

精确式中保留的 `Z_3_2_1` 表示 \(\zeta(3,2,1)\)，采用严格降序定义
\[
 \operatorname{Li}_{a_1,\ldots,a_d}(x)
   =\sum_{m_1>\cdots>m_d\ge1}
       \frac{x^{m_1}}{m_1^{a_1}\cdots m_d^{a_d}},\qquad
 \zeta(\mathbf a)=\operatorname{Li}_{\mathbf a}(1).
\]
每个 \(a_i\) 为正整数，在 \(x=1\) 要求 \(a_1\ge2\)。空指标的值为 1。符号表示收敛常数，未要求将一般高权常数约化到最小基底。

把指标写成二进制字 \(w=0^{a_1-1}1\cdots0^{a_d-1}1\)。取 \(\omega_0=dt/t,\ \omega_1=dt/(1-t)\)，字的第一位对应最大的积分变量。由级数求导，首位为 0 时去掉它并除以 \(x\)，首位为 1 时去掉它并除以 \(1-x\)。因此级数等于同一字在 \(x>t_1>\cdots>t_{|w|}>0\) 上的迭代积分。

在 \(1/2\) 处分割积分域。令 \(w=uv\)，前缀 \(u\) 对应 \(t_i>1/2\)。在这段用 \(t\mapsto1-t\)，积分次序倒转，两种微分形式互换。记反序后逐位互补为 \(u^\vee\)，即得
\[
       \boxed{\displaystyle
       \zeta(\mathbf a)=\sum_{w=uv}
       \operatorname{Li}_{u^\vee}(1/2)\operatorname{Li}_v(1/2).}  \tag{71.1}
\]
这里用字作下标时，按每个 1 结束一个指标来解码。原字以 0 开头、以 1 结束，因此非空的 \(u^\vee,v\) 都以 1 结束。中间允许首指标为 1，两个积分都收敛。以 \(\zeta(2)\) 为例，字 \(01\) 给出 \(2\operatorname{Li}_2(1/2)+\operatorname{Li}_1(1/2)^2\)。

设 \(H_m(v)\) 是首指标求和至 \(m\) 的严格降序调和和，\(H_m(\varnothing)=1\)。对 \(w=(a,v)\) 同时递推
\[
 \begin{split}
 H_m(w)&=H_{m-1}(w)+m^{-a}H_{m-1}(v),\\
 S_m(w)&=S_{m-1}(w)+2^{-m}m^{-a}H_{m-1}(v).
 \end{split}                                                     \tag{71.2}
\]
非空字从 \(H_0=S_0=0\) 开始。每轮按指标个数从多到少更新，因而使用的总是 \(H_{m-1}(v)\)，不会把相等指标误算进去。整个查询共享所有用到的尾字。

由于 \(v\) 的所有指标至少为 1，按从 \(\{1,\ldots,m-1\}\) 选出的子集作放大，有
\[
 0\le H_{m-1}(v)\le\prod_{r=1}^{m-1}(1+1/r)=m .
\]
于是对所有非空字都有统一的绝对尾界
\[
 0\le \operatorname{Li}_{w}(1/2)-S_N(w)
       \le \sum_{m>N}2^{-m}=2^{-N}.                               \tag{71.3}
\]
这条界在首指标为 1 时同样成立。

## 71.3　如何核对最后一位的误差

每个 \(S_N\) 用 Arb 球算术计算，再把区间 \([0,2^{-N}]\) 加入其球。式 (71.1) 的乘积、总和、普通 \(\zeta\) 函数、\(\pi\)、有理数和最终的系数表达式均使用球算术。故在合并系数以前就计入了截断误差，强烈的相消也受到最后一次区间检验。

若请求 \(d\) 位，初始精度 \(p\) 为整数 \(10^d\) 的二进制位数加 64，取 \(N=p+8\)。对每个结果球 \(I\)，从 \(10^d I\) 的中点选一个附近的整数 \(r\)，再检验整个球满足
\[
                         |10^d I-r|<1 .
\]
只有全部系数通过才输出 \(r/10^d\)。若有失败，将工作位数翻倍，连同半点级数重新计算。数值部分记录实际的 `working_bits`、`terms_per_half_polylog`、`half_polylog_tail_le` 和 `absolute_error_lt`。本次 50 位表用了 231 比特和 239 项，共求了 46 个不同的未约化多重 \(\zeta\) 值。

## 71.4　归档和独立核对

`compute()` 对 \(n=-1,0,1\) 生成 \(k=3,4,5,6\) 各阶的全部系数。结果按 `coefficients[n][k]["exact" 或 "decimal"]["Lj"]` 存放，JSON 中的 \(n,k\) 为十进制字符串。三阶与[归档 NNLO 表](../evidence/v20ffcol.json)逐项精确比较，先核对原表 SHA-256。九项之差全为零。四至六阶另有 45 个系数，以下只列常数列的近似值，完整精确式和小数见[结果文件](../results/coefficients.json)。

| \(n\) | \(c_{4,n,0}\) | \(c_{5,n,0}\) | \(c_{6,n,0}\) |
|---:|---:|---:|---:|
| \(-1\) | \(-48.8451708209\) | \(266.073189894\) | \(-1760.39946929\) |
| \(0\) | \(-66.6490005336\) | \(374.859644673\) | \(-2544.09863529\) |
| \(1\) | \(-80.2511637170\) | \(456.234982874\) | \(-3124.70689601\) |

另外在 256 比特、\(N=280\) 下独立检查半点求和，共 25 项。把单个权 2 至 8 的字以及对偶字 \(2,\{1\}^{w-2}\) 与 Arb 的普通 \(\zeta(w)\) 比较。对偶来自上面的变量替换在整个单位区间上实施。另外检验
\[
 \zeta(\{2\}^r)=\frac{\pi^{2r}}{(2r+1)!}\quad(r=2,3,4),\qquad
 \zeta(3,3)=\frac{\zeta(3)^2-\zeta(6)}2 ,
\]
以及第 42 节的 \(\zeta(3,2),\zeta(2,3)\) 两式。全 2 的公式由 \(\prod_{m\ge1}(1+t^2/m^2)=\sinh(\pi t)/(\pi t)\) 取系数得到，\(\zeta(3,3)\) 用严格降序的级数乘法。

最后对 \(3\le w\le8\) 逐个检验 \(\sum_{i=2}^{w-1}\zeta(i,w-i)=\zeta(w)\)。在 \(m>n\ge1\) 处先作有限等比求和，得到
\[
 \sum_{i=2}^{w-1}\frac1{m^i n^{w-i}}
 =\frac1{m(m-n)n^{w-2}}-\frac1{m^{w-1}(m-n)} .
\]
两项求和后分别给 \(\sum_{n\ge1}H_n/n^{w-1}\) 与 \(\sum_{n\ge1}H_{n-1}/n^{w-1}\)，相减即得所需等式。全部 25 个差值球均包含零，且绝对值小于 \(10^{-65}\)。这些检验针对数值求值器。四至六阶系数由第 40、42 节公式求出，这里没有以独立的高阶全谱验证它们。
