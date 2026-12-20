# \(C_F C_A T_F n_f\) 的三圈正向接触

取 \(z=(1-\cos\chi)/2\)、Born 分母、\(\mu=Q\)，令 \(a=\alpha_s/(2\pi)\)，\(h=\alpha_s/(4\pi)=a/2\)，\(b=-\epsilon\)。下列等式均已提出色因子 \(C_F C_A T_F n_f\)，记作 FAf。以 \(a^3\) 计的 \(\delta(z)\) 系数为
\[
\boxed{\begin{aligned}
 V_{0,3}={}&\frac{60930021719}{777600000}
 -\frac{125299}{40500}\pi^2+\frac{114541}{10800}\zeta_3
 -\frac{2341}{4050}\pi^4
 +\frac{28}{3}\zeta_5+\frac{8}{3}\pi^2\zeta_3
\end{aligned}}
\]
即 \(45.58049772147351521087\ldots\)。在 \(N_c=3,\ n_f=5,\ T_F=1/2\) 时，该项对总分布的贡献是 \(10\,a^3 V_{0,3}\,\delta(z)\)。以 \(h^3\) 计的夸克喷注常数为
\[
\begin{aligned}
 J_{3q}(0)={}&\frac{291824854001}{43740000}
 -\frac{111584771}{486000}\pi^2-\frac{6706439}{4050}\zeta_3
 -\frac{20581}{2430}\pi^4
 +\frac{1472}{9}\zeta_5+\frac{896}{27}\pi^2\zeta_3\\
 ={}&2153.55159592744362842\ldots .
\end{aligned}
\]
[整色解析表](../results/v20endface_FAf.json)还保留了两个裸切口各阶及原匹配记号 \(W\)。本页只给正向接触及相应的喷注常数。开区间的普通函数和 \(z=1\) 处的接触另行计算。

## 一、决定有限接触的那一阶

[移位 Mellin 极点分解](v20endface.md)给出
\[
 X=[\epsilon^1]\big(K_{3q;3}+K_{3q;4}\big),\qquad
 V_{0,3}=V_{\rm before\;X}-\frac{X}{48},\qquad
 J_{3q}(0)=J_{\rm before\;X}-\frac X3 .
\]
两个截距取[局部匹配表](../results/v20endface_contact.json)中 FAf 的 V0_before_X 与 J3q_before_X。该色的 K3_e1_evaluated 为零，故以完整切口输入时 \(X\) 恰等于该表中的余项 \(R_{\rm FAf}\)。系数 \(1/48\) 来自 \(A_3^{\rm noVV}=(K_{3q;3}+K_{3q;4})/16\) 和正向极点 \((\alpha+3b)^{-1}\) 的 \(1/3\)。其负号来自 \(b=-\epsilon\)。

[一圈三体切口](v20rvjet_FAf.md)含 52 个不同的原始族，五边形降阶后的子项均归回其母族。它的[存档](../results/v20rvjet_exact_FAf.json)中，\(K_{3q;3}\) 是 \(A_{3,\rm RV}\) 的 16 倍并已按 \(\epsilon\) 展开。[四体树合计](../results/v20jetjoin_FAf.json)由下文的互斥分组直接获得，转成 \(\epsilon\) 为
\[
\begin{aligned}
 K_{3q;4}={}&-\frac{97}{15\epsilon^3}-\frac{50807}{450\epsilon^2}
 +\frac1\epsilon\left(-\frac{107161949}{81000}+\frac{15629}{540}\pi^2\right)\\
 &-\frac{7067835533}{540000}+\frac{287159}{648}\pi^2+\frac{7073}{5}\zeta_3\\
 &+\epsilon\left(-\frac{2362412143811}{19440000}
 +\frac{591397187}{108000}\pi^2+\frac{152077}{9}\zeta_3
 +\frac{4159501}{64800}\pi^4-\frac{32}{3}\pi^2\zeta_3\right)
 +O(\epsilon^2).
\end{aligned}
\]
两切口相加得到
\[
\begin{aligned}
 K_{3q;3}+K_{3q;4}
 ={}&-\frac2{\epsilon^3}-\frac{27559}{450\epsilon^2}
 +\frac1\epsilon\left(-\frac{8324801}{9000}+\frac{451}{18}\pi^2
                         -\frac{64}{3}\zeta_3\right)\\
 &-\frac{25452691123}{2430000}+\frac{1775719}{5400}\pi^2
 +\frac{33998}{15}\zeta_3-\frac{844}{135}\pi^4+\epsilon X+O(\epsilon^2),\\
 X={}&-\frac{31728594324463}{291600000}
 +\frac{1538219263}{324000}\pi^2+\frac{12810649}{675}\zeta_3
 +\frac{5663431}{32400}\pi^4-\frac{3344}{9}\pi^2\zeta_3
 -\frac{8672}{3}\zeta_5\\
 ={}&-29516.90113329858945485\ldots .
\end{aligned}
\]
这里 \(\epsilon^{-5},\epsilon^{-4}\) 两项均为零。从 \(\epsilon^{-5}\) 到 \(\epsilon^0\) 的六项与[重整化群预言](../results/v20end_match.json)逐阶作精确代数相减，六个差均为零。**重整化群只核验到常数项。决定接触的 \(X\) 来自两切口积分的一次项。** 直接把重整化约束代入匹配式，无法确定 \(X\)。

## 二、四体树的 15844 条记录怎样计数

[共线筛选](../src/v20jet4.py)把测量对固定为 01，余下共线腿为 2、3，硬反冲为 4。按[正射线公式 (1)](v20jetray.md)取 \(z^{-3}\) 次的平方振幅，把内部簇的质量掩码存成含重数的 \(I\)，把含反冲腿的外分母去掉腿 4 后存成 \(J\)。负角幂的下标 \(p\) 从 0 起，次序为 \(02,03,12,13,23\)。例如 \(I=(7,13,15)\) 对应 \(s_{012}s_{023}s_{0123}\)，\(p=(2,4)\) 对应 \(D_{12},D_{23}\)。

全色[源表](../results/v20jet4_rows.jsonl.gz)有 137 个质量分组、162425 条合并记录。颜色 4 即 FAf 有 15844 条，分成 241 个键 \((I,p,J)\)。[合并程序](../src/v20jetjoin.py)以源表逐键计数，每接收一个键便将其从待处理集合移除。第二次使用同一键会立即报错。最终 241 个键均已移除，未覆盖行数为零。只用质量组号不足以去重，同组可以有多种角边。

|合计表中的分量|键数|记录数|
|---|---:|---:|
|[jetpair](v20jetpair.md)，只有二体内分母|4|16|
|[jetind](v20jetind.md)，[jetmix](v20jetmix.md)|2 + 9|80 + 232|
|[jetdbl_all](v20jetdbl.md)|6|1071|
|[jetone_answer](v20jetone.md)，不含总质量的单簇|45|736|
|[jettwin_answer](v20jettwin.md)，[jetsquare_answer](v20jetsquare.md)|3 + 20|80 + 2674|
|[endFAtwin](v20endFAtwin.md)|12|1071|
|[jetF_cross](v20jetF.md)|7|192|
|[jaf_matched](../results/v20jaf_matched.json)，含下节六个面修正|63|4010|
|[jetdbl_over_60_63](v20jetdbl_over.md)|26|2694|
|[jbeam_total](v20jbeam.md)|7|245|
|[jetF13_af](v20jetF13.md)，只取分区表的 uvmaster|28|2466|
|[jetF13_sum](../results/v20jetF13_sum.json)，[jtri_total](v20jtri.md)|3 + 3|104 + 69|
|[cycle_114、124、126](v20cycle.md)|1 + 1 + 1|29 + 33 + 42|
|[jthirteen_contact](v20jthirteen_contact.md)，只加留数|0|0|
|**合计**|**241**|**15844**|

前 16 条的角向积分无尺度，逐条通过 [classify](../src/v20jetpair.py) 后按零值登记。第 60 至 63 组的 2694 条已包含 126 条交叠极点和互补部分。此处 [\(D_{03}^{-1}\) 主积分](v20edgemaster.md) 的因子为
\[
 \frac{b(1+b)(2b^2+5b+1)}{2(b-1)(3b-1)} .
\]
它有一阶零点，所以[该主积分的常数项](../results/v20edgemaster.json)已足以计算本色的 \(b^1\)。此结论依赖 FAf 的系数。把主积分或交叠子表再加一次都会重复计数。

## 三、需额外处理的零斜率面

这里要区分两类来源。带总质量掩码 15 的六个混合面已经在原键的 \(b\) 表内完成匹配。无 15 的两个面保留原键数，另加一份共同的留数表。

### 含 15 的六个混合面

[筛选和修正](../src/v20jafrepair.py)逐个检查 63 个分组。以 \(u\) 为三体质量与总质量的 Schwinger 参数之比。若正射线上的密度为 \(u^{-1-m_v-n_v b}du\)，则 \(n_v=0\) 且 \(m_v\le0\) 的面不能单靠维数延拓规定有限部。本色在此表恰有六例，均为 \(n_v=0,\ m_v=-1\)。

| \(I\) | \(J\) | \(p=(4)\) 的记录数 | \(p=(2,4)\) 的记录数 |
|---|---|---:|---:|
| \((7,15)\) | \((3)\) | 181 | 46 |
| \((7,15)\) | \((7)\) | 152 | 50 |
| \((7,15,15)\) | 空 | 281 | 77 |

两列共 787 条，已经包含在 4010 条内。依照[零斜率面与有限部](v20jseven.md)，对射线 \(v_u=-1\) 取 \(z_j=Z_j u^{-v_j}\)。先给原始 Schwinger 比加 \(u^{-\eta}\)。\(m_v=-1\) 时要保留分母和分子的次领先项，才能得到 \(du/u\) 的完整系数 \(R(Z)\)。若 \(l\) 为逐轴顺序中 \(v_l\ne0\) 的最后一轴，逐轴有限部实际对应 \(z_l^{\eta/v_l}=u^{-\eta}Z_l^{\eta/v_l}\)，故目标有限部比它多
\[
 -\frac1{v_l}\int R(Z)\log Z_l .
\]
此处 \(Z_l\) 在原射影规范中定义。[面提取程序](../src/v20jseven_face.py)对两列得到的射线依次为 \((-1,1,1,1,0)\)、\((-1,1,0,1,0,1)\)，这是各自消元顺序下的分量。相应最后一轴编号为 2、9，均有 \(v_l=1\)。六个面不带对数的留数积分逐一为零，故可以消去辅助调节，但带对数的有限部仍有贡献。六个修正相加得到
\[
\begin{aligned}
 \Delta_{\rm mix}(b)={}&-\frac{17}{36b^3}+\frac{1099}{216b^2}
 +\frac1b\left(-\frac{35773}{720}+\frac{289}{144}\pi^2\right)\\
 &+\frac{90637991}{194400}-\frac{18683}{864}\pi^2-\frac{3859}{36}\zeta_3\\
 &+b\left(-\frac{24929485193}{5832000}
 +\frac{608141}{2880}\pi^2+\frac{249473}{216}\zeta_3
 +\frac{70261}{17280}\pi^4\right)+O(b^2).
\end{aligned}
\]
每组采用 before_match 加 face_match.correction 后的 b 行。此式只展示改变量。

### 无 15 的两份留数

固定各能量再删去无尺度积分会遗漏一个能量和角度同时退化的面。对 \(A=s_{012},\,B=s_{0123}\) 引入 \(A^{-k+\eta}B^{-\eta}\)。其 Schwinger 比积分前的因子 \(\Gamma(k)/[\Gamma(k-\eta)\Gamma(\eta)]\) 为 \(\eta+O(\eta^2)\)。在固定 \(b\) 先令 \(\eta\to0\)，它与无穷远 \(du/u\) 项的 \(1/\eta\) 相乘，留下正号的面系数。

FAf 仅有第 26 组的 \(I=(7),J=(3,7)\) 非空。\(p=(4)\) 和 \(p=(2,4)\) 分别含 52 和 8 条记录，均已登记在 jetone_answer。按[端点化简](v20jthirteen_contact.md)和[独立 Beta 计算](../results/v20jthirteen_contact_beta.json)，两者相加须补
\[
 \Delta_{\rm no\,15}(b)=
 \frac{e^{-3\gamma_E b}\Gamma(1-2b)\Gamma(1-b)\Gamma(1+2b)
       \Gamma(1+6b)\Gamma(1+4b)^2}{\Gamma(1+8b)^2}
 \frac{(1+6b)(1+7b+10b^2+2b^3)}
 {b^3(1+2b)(1+8b)^2(3+8b)^2(5+8b)}.
\]
两份 \(b^{-3}\) 系数为 \(7/90\) 和 \(-1/18\)，合计 \(1/45\)。因此上两类修正合计在 \(b^{-3}\) 为 \(-9/20\)。若同时漏掉这两类，三体与四体之和在 \(b^{-3}\) 会从正确的 \(2\) 变成 \(49/20\)。[原 Schwinger 坐标的核对](../results/v20jthirteen_checkcontact.json)独立检查了无 15 的面提取。

### 四边形另按原分组取值

[四边形推导](v20cycle.md)中的正则化因子不同，不能并入上面的六面修正。第 114 组取[能量分部积分结果](../results/v20cycleeuler_114_4.json)的顶层 b。第 124、126 组只取[第一张](../results/v20cycleface_124_4.json)和[第二张](../results/v20cycleface_126_4.json)面表中的 corrected。将二次角分子拆成低拓扑和线性角分子后，[124](../results/v20jetdbl_over_audit124.json) 与 [126](../results/v20jetdbl_over_audit126.json) 的另一套无零斜率面算法逐阶重现了修正结果。以上独立复算仅用于核对。

## 四、检验范围与调用

[合并程序](../src/v20endface_FAf.py)从各子表复原树图，加入三体一圈并逐阶核对重整化约束，再将 \(X\) 代回截距关系。[统一接口测试](../tests/v20closed_contact.py)重新读取原始行表，按每个键移除记录，核对 52 个虚图族的唯一性、两类额外面、三个四边形分组、\(b\) 与 \(\epsilon\) 的符号、\(X,J_{3q},V_{0,3}\) 闭式及五味权重。此测试复算各表的合并关系，未从最初的场论振幅重新积分每一个子表。局部独立核验覆盖的范围见各分组推导。

在项目根目录运行，前两条 Python 命令会重建合并表，第三条只读已有记录。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS="1"
python src/v20jetjoin.py FAf
python src/v20endface_FAf.py
python tests/v20closed_contact.py -v
~~~

~~~python
from v20analytic import forward_offset, forward_terms
from v20endface_FAf import closed, endpoints

print(closed())
assert forward_offset("FAf") == endpoints()["v0"]
assert not list(forward_terms("FAf"))
print(endpoints(normalized_total=True)["v0"])
~~~

[统一前向接口](../src/v20analytic.py)对已闭合的颜色直接返回接触系数，余项流为空。FAf、FFf、Fff、S 均按此规则。nf5 的七项权依次为
\((64/27,16/3,12,40/9,10,25/3,40/99)\)。若还有待算颜色，forward_offset("nf5") 只给已知部分，需另加 forward_terms("nf5") 的各项一次。上述剥色系数采用 Born 分母，改用总截面归一时应走 endpoints 的转换。
