# v19 本地迁移检查点

先读 [停算状态与本地启动](report_v19.md)。项目尚未解完，以下保留 v18 和更早记录。

# 当前恢复点 · 第十八轮

[报告](report_v18.md) · [复算](README.md) · [机器状态](results/status_v18.json)。物理有限 C(z) 未完成。完整回归后下一条命令直接生成含测量 delta 的全色物理减除核，固定一个角及余变量。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v18flow.py && python src/v18flow_check.py
python src/v18eval.py 0.5 C_parameter
~~~

|部分|已确认|尚待计算|
|---|---|---|
|裸 RR 全色含单态|11 类尺度的幂次证明，110 个代表锥，真分子的联合面 Taylor 投影和逐点、矩两种张量减除|预编译每个面的指数表，对角方向及剩余径向求积。先核 v17 直接最高极，再求含维数导数的三极及以下|
|FFF、FFA、FAA、FFf、FAf|原始 44 种跨分量形状全角和 C 权已逐色算到常数|余下 586 种含同分量测量和单态。整色锥法已包含前 44 种，不能再加一次|
|Fff、VV|沿用既有 Fff 全解和 v13 的 VV 转换|与其余切口重组并逐色核对|
|RV 与单态|1016 种几何的正支撑和负斜率 UV 方向、角核、局部样本|还需对 UV 及红外平移后的圈参数和四体积分，合并单态全部切口|
|第一矩|同切 A5+B5+D5 及软投影二对数公式，双软三共线公共层|控制小切余项及重尾，其他列同调节复算。没有外推或拟合物理极限|
|两端点|沿用 v17 及更早的独立端点约束|闭区间接触项及完整有限谱端点匹配未完成|

首要任务是把物理面投影变成能批量积分的系数。按树掩码和原始射线去重，1212 个子集含空面，合并成 419 个不同的树与面组合。可预编译分母逆级数和稀疏收缩索引，按面维数与阶数比较 v17 商空间。拆开原始形状后不能继续假设各自只有对数极点。

---

# 当前恢复点 · 第十七轮

[报告](report_v17.md) · [机器状态](results/status_v17.json) · [复算](README.md)。完整 C(z)、闭区间端点和物理第一矩外部差额均未完成。下一条命令用原始分子和提取后的低维公式分别复核。

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v17probe.py FFf 3 3 7 7 15 23 --compressed
python src/v17audit.py
~~~

|通道|已有证据|下一关键问题|
|---|---|---|
|RRg、RRi、RRq、RRs|从 630 原始形状直接积分全角四极，RRq 的三极也直接完成|其它三极必须含四轴余项及维数导数，单极至常数待积|
|FFF、FFA、FAA、FFf、FAf|反项预言给出裸 RR 最高两极闭式、双极级数，最高非零极有独立直接检验|实现全域差分稳定积分，对照九角及第一矩，不能拿预言填缺项|
|Fff、VV、RV、单态|Fff 沿用全解，VV 有 v13 转换，单态已含于全维平移核|四体有限积分、闭圈和单态各切口合并|
|物理交叠|混合面和外偶极解析扣重，七类首软回调共同投影|双软与三共线完整联立，余项与 D5 同切去调节|
|第一矩与端点|C 参数专用方向与全图减除，首软转移完成|59 条真实小角方向的整体抵消与其余通道，外部差额未闭合|

---

# 当前恢复点 · 第十六轮

[报告](report_v16.md) · [机器状态](results/status_v16.json) · [复算](README.md)。物理全角 C、闭区间端点、第一矩外部差额未完成。下一条可运行命令为

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
cp results/v16fans.json.gz build/fans16.gz
python src/v16local.py && python src/v16verify.py
~~~

|通道|完成和验证|当前缺口|
|---|---|---|
|RRg、RRq、RRi、RRs|全分母及真分子精确约化，原始 630 形状全参数分区，五阶留数逐色为零。压缩 265 形状全减除定义，六列局部核执行到常数|以原始同分母迹合并四轴交面，算完剩余四极到有限项。五轴候选的维数一阶项也会贡献四极|
|FFF、FFA、FAA、FFf、FAf、单态|约化表 (5,6) 的开角闭合级数及第一矩，独立 IBP 和全锥复核|完整有限部、单态各切口重组|
|Fff、VV、RV|Fff 沿用全解，VV 有 v13 转换，v16joint 转移与四体投影核对|四体物理有限积分及共用局域方案|
|交叠和第一矩|软取向补偿保持 I4，七组首软切换差有独立回调复核|其余双面、相反软主部、物理共线及 D5 的共同去切|

---


# 当前恢复点 · 第十五轮

[报告](report_v15.md) · [机器状态](results/status_v15.json) · [复算](README.md)。完整全角 C、两端分布和 C 参数外部差额仍未完成。核验后继续

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v15kernel.py && python src/v15pivot.py && python src/v15star.py
~~~

|对象|已核验|未完成|
|---|---|---|
|FFF、FFA、FAA、FFf、FAf|v15forest 双面减单面再投影的负幂在独立硬边对数下闭合，v15angles 九角复核|局域完整减重、五体及实虚物理有限部|
|RRg、RRi、RRq、RRs|v15gauss 统一参数角核，v15star 共用测量腿的两边可积，第一条 RRg 一个测量对全积分|按共同分母合并真分子，解析延拓剩余参数并做全色和|
|Fff、单态、VV|Fff 开角沿用既有解，VV 有 v13 转换，单态已入共同角核|单态全切口有限和与分布端点|
|交叠与矩|v15joint 的转折项，v15wall 的全域级数，v15a 的首软能量对数|同一技术切下合并其余历史、真实共线和 D5，再比外部矩|

优先推进 v15gauss 第五节后的参数边界减除。双面延拓和分区过渡项有重叠，避免重复加入。

---


# 当前恢复点 · 第十四轮

[报告](report_v14.md) · [机器状态](results/status_v14.json) · [复算](README.md)。完整全角 C 和 C 参数第一矩外部差额未完成。先核验原包，再在工作副本运行

~~~bash
bash tests/resume.sh
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v14strip.py && python src/v14fraction.py && python src/v14direction.py && python src/v14base.py
~~~

|对象|本轮结果|未解的共同问题|
|---|---|---|
|五色五体|内旁观 t 小于 S 平方，解析重建 v10 mixed，宽角双软、混合的第二尺度|恢复混合层 x 和方向两端的 CDR 公共项，勿叠加四维有限部|
|有限角|独立两球双面覆盖退化三角形，前三极解析|单面差、正规两球、共用旁观与其它切口|
|C 参数|v13a 硬对数在原回调间相消，合并软投影已积|真实共线、大角软、其余历史、树与 D5 共调节|
|其余|Fff 开角解析，v13 三体转换保留|RR、RV 有限余项，单态，端点和独立物理验证|

以下为历史恢复点，由本轮报告更新。

# 当前恢复点 · 第十三轮

[报告](report_v13.md) · [数据](results/status_v13.json) · [复算](README.md)。完整全角 C 和第一矩外部差额未完成。先 bash tests/resume.sh，随后运行

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src" OPENBLAS_NUM_THREADS=1
python src/v13spin.py && python src/v13double.py && python src/v13integral.py
~~~

|对象|现有证据|下一关键问题|
|---|---|---|
|FFF、FFA、FAA、FFf、FAf 双实|真实五体迹与局部单面含自旋，积分为 v12 的 I4。独立双共线去软组精确减重|同腿三共线、软共线、双软时的映射后最小质量与补偿项。减后有限体积分|
|实虚、双虚非单态|v12 条件下全极点，v13 三体转换已得任意开角级数|RV 同一映射减后积分，天线转换只作用在余项之和|
|Fff 与 S|Fff 保留解析与端点，三体转移矩复核。S 保留旧极点和数值路径|单态全角解析和端点|
|一般有限角|非退化形状的多墙公式，中心三角形两极和下端单面系数|三角形退化、下端联合减除和常数|
|第一矩|U 内高 q 新硬共线差和软投影|与真实留数及其它层在同一调节下相消，U 外及 D5|

---

# 当前恢复点 · 第十二轮

[报告](report_v12.md) · [状态数据](results/status_v12.json) · [复算](README.md)。以本段为准。全色有限 C 与外部差额未完成。先执行 bash tests/resume.sh。下一条复算如下。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
python src/v12pair.py && python src/v12angles.py && python src/v12finite.py && python src/v12ledger.py
~~~

|对象|本轮有效结论|未解|
|---|---|---|
|FFF、FFA、FAA、FFf、FAf|v12pair 在因子化下分切口算出四极到单极并符号相消。v12angles 九角投影，v12finite 最小连通方案的三体有限项|真实四、五体局域验证、有限转换和 RR、RV 减后积分，不能与旧天线方案直接相加|
|Fff|保留解析及分布，v12ledger 用四体泡和一次 UV 重组|用作独立控制|
|S|继承 singlet_pole 的单极和全切割估计|逐点解析重组和端点|
|有限角|v12angv 跨碰撞墙的等边 Dalitz 密度两极，完整能量比区间|退化三角形、T 两端及正规余项|
|第一矩|v12a 同侧 A40 余项联合界，v12soft 分离软项闭式|合并真实留数和软项，q>1、其它区域及 D5，未得外部差额|

---

# 当前恢复点 · 第十一轮

[报告](report_v11.md) · [机读状态](results/status_v11.json) · [复算](README.md)。本段优先。Born、CDR、开角 dz，物理全角和端点尚未完成。先 bash tests/resume.sh，随后执行

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
python src/v11inclusive.py && python src/v11identity.py && python src/v11assemble.py
~~~

|对象|新增和有效范围|仍需推进|
|---|---|---|
|RR 交叠|v11col 全色单软及嵌套，v11weight 五列真实带权四体，v11residual 单面减重|v10 双面直接加此余项已被两腿反例否证。构造有序 qg、gg 的低极匹配|
|FFF|两腿辅助衰变加四体转移，RR、RV 与 VV 四极符号相消|五体和四体减后常数，独立原积分检验|
|FFA、FAA、FFf、FAf|四体色边投影和单面余项，v10 的最高两极保留|低极、UV、有限项和联合边界|
|有限角、S|v11ang 六色固定构型方向平均到常数，碰撞面自旋项|四外变量和交叠区，单态全切口|
|Fff|继承已完成的 v6nf2|作为独立核验|
|第一矩|v11a 对 D40 映射逆质量组在指定区域证明改权后联合绝对可积|其余区域、A40、迭代项、D5 和外部差额，禁用旧 A5 裸均值|

---

# 当前恢复点 · 第十轮

[第十轮报告](report_v10.md) · [机读状态](results/status_v10.json) · [复算](README.md)。下列优先于旧条目。物理全角及端点未完成。首选任务为四体单软回冲与混合反项对齐。先运行 bash tests/resume.sh，然后重算双软上界变换和双面投影。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
python src/v10boundary.py && python src/v10match.py
~~~

|对象|最高阶段和证据|待解决|
|---|---|---|
|RR 五体|v10exact 六核解析、v10joint 未平均公共项、v10single_pair 子共线、v10boundary 双软界|四体回冲、单软与嵌套共线的同图减除及有限余项，联合二喷注极限|
|RV、VV、UV|v10validate.high 核对非单态前两极，继承四体条件积分和三体虚部结果|统一方案的两低极和常数，含回冲差与 UV|
|FFF|夸克三共线闭式、软边与双独立投影|一般积分，A5 内部修复与真软共线联合界|
|FFA、FAA|各自母腿闭式，v10ell 完整交叉分母块的四极闭式和其余数值|非链式角分母、其它块及全色消极点|
|FFf、FAf|三共线两类母腿中非零项、费米对双软匹配|D5 大 Y 和硬方向联合界，去切与解析求和|
|Fff|已完成解析和分布，沿用 v6nf2|继续作为独立核验|
|S|沿用全切割估计与条件积分，双软及三共线相应留数为零|逐点解析、端点和验证|
|C 参数|v10a_split、v10spectator 和 v10fix，旧 A5 无普通期望|在真实未分辨与映射零质量同时逼近时证明可积性，完成后才能给外部差额|

严禁把 v10match 的低极或有限项作为物理 RR，或在其上重复叠加 v10boundary。旧 A5 批量和 v10a 批量均未用 v10fix，不能作第一矩校准。

---

# 当前恢复点 · 第九轮

先按 [README](README.md) 复跑，读 [报告](report_v9.md)、[机读状态](results/status_v9.json)。全色无切逐角与端点未完成。旧 A5 的误差解释已撤回，见 [内部反例](derivations/v9a.md)。历史表只保留追溯用途。

下一条命令在热启动后直接重算六个三共线积分和逐角反项。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
python src/v9tc.py && python src/v9tc_check.py
~~~

优先使用 [三共线](derivations/v9triple.md) 的 results/v9ordered.json，分数为 (1,t,tu)/D。t=0 是双软公共面，u=0 是单软分数边，B 项额外有 u 的负 ε 次幂。将这两个投影带回 [双软](derivations/v9soft.md) 的同一质量和能量边界，先比较局部角张量，再扣积分上界差。固定质量的分数端点可能离开共线小角图，禁止直接等同于物理双软。用 [局部图](derivations/v9limits.md) 约束拼接，校验最高两极。其余未解项包括二喷注联合极限、单软对四体的有限匹配、RV 与 UV 补偿、负二及负一极的独立抵消、有限角外层和端点。第一矩独立线须在全部 A5 样本启用移动极点消项，并处理 D5 大 Y 联合退化。

---

# 当前恢复点 · 第八轮

完整全色逐角解析式和全部端点未完成。本节优先于历史条目。阅读[任务书](EEC_NNLO_Codex_Prompt.md)、[报告](report_v8.md)和 [README](README.md)，先运行 bash tests/resume.sh。第八轮有独立的[机读状态](results/status_v8.json)。只用本地环境。

**下一条主线**　执行以下命令。从 [v8overlap 第 3 至 5 节](derivations/v8overlap.md) 的精确双共线角平均出发，取两个分数同时趋零。先对五体实核按 \(x+y\) 及 \(x/(x+y)\) 分区，保留 \(s_{ik}\sim xy\) 与 \(s_{ikj}\sim x+y\) 的共同分母。在两软腿分属不同母方向和趋于同一母方向时分别和双软流作差，固定问题中的 EEC 测量，检查单软迭代项及其双计数。优先检验新反项同一映射下的四、三体补偿，不能把单独的 v8dcangle 直接当作物理极点。第二条主线是在 Gram 配方坐标上把三重条件积分延到 \(r,q,T\) 的共线退化面，要求 \(\epsilon\) 一致性，当前球算术界只适用于固定内点。

~~~bash
export PYTHONPATH="$PWD/build/lib:$PWD/src"
export OPENBLAS_NUM_THREADS=1
python src/v8gram.py
python src/v8double.py
python src/v8dcangle.py
python src/v8ds.py
python src/v8split.py
~~~

|对象|完成的最高阶段|未解问题|
|---|---|---|
|五体 RR|固定五外变量的三重条件积分常数项有解析迭代表示。全 120 标号、全色、一个物理样本的有理权重与有界求积，另做一次维数项|非退化内点之外的联合延拓、外部五变量积分。入口 python src/v8period.py|
|四体 RV 与 UV|已有条件 IBP、显式减除匹配和数值重组|圈参数和外层边界须与新 RR 局部反项对齐。入口 python tests/v7all.py|
|FFF|原天线有限窗，加独立双共线全维解析投影|完整裸色列的积分与端点。python src/v8dcangle.py|
|FFA、FAA|原 A 层保留。B4、B5 新低切，B5 四项合并。FAA 的独立双共线共同留数为零|全域去切、硬轴同时退化及全角。python tests/v8b_test.py|
|FFf|保留原无切窗和逐角估计，新增双共线与软共线全维系数|外部积分解析，低阶极点独立检查。python src/v8corner.py|
|FAf|PP 118 对中心角裸小计，六对锥变换。D 转折层在方向紧窗内去软对内切|双软方向趋硬轴的联合余项，其它测量对与全色消极点。python tests/v8six_test.py|
|Fff|完整解析与分布|保持独立交叉检验。python src/v6nf2.py|
|S|既有全切割估计、接触项，新增三重条件积分与双共线零留数|解析求和和无窗逐角验证。python tests/v8ell_test.py|

主表 results/v8b.csv 只在 v7 上叠加原 B 的两个低切壳。\(3I_0=3479.60\pm60.12\)，误差仅含统计。外部差额仍未解决。不得将历史表、裸核、未减重的反项或分箱当作可相加的全角结果。

---

# 当前恢复点 · 第七轮

仍缺全色无切逐角 \(C(z)\) 的解析式及完整端点。先读 [任务书](EEC_NNLO_Codex_Prompt.md)，按 [README](README.md) 做快速回归。新进展在[本轮报告](report_v7.md)和[机读状态](results/status_v7.json)。本节优先于下方历次记录。主表为有符号窗及真矩。

## 最影响全题的两个待解问题

1. **剩余横向积分是否留下独立周期**。先运行 python src/v7jac.py 和 python src/v7gm.py，读[能量推导第 5 节](derivations/v7energy.md)。已知特定四腿分母两根留数差在全置换后非零，尚不能推出整体系数含亏格二周期。以 t 为变量，将两根留数差乘判别式平方根，在二次扩张上直接有理重建。对 \(R(t)dt/Y\) 先提取第三类留数、全导数和四维无留数部分。乘对数分部积分时需同步保留对数导数和移动边界。将各分母及其对称轨道的投影相加，检验实际能消到哪一步。若不消，再做带源项的输运。只增加有理内点或图对计数不能替代此检验。
2. **维数极限和技术切**。五体条件积分已消去 v 与一个方位角，仍须对 \(T,r_1,r_2,q_1,q_2,t\) 的边界统一展开。D 转折层固定 \(u_0\) 已解决两个角点，下一步做 \(u/(E_3+E_4)^2\to0\) 与最小边去切的联合缩放。A、B 原核和 D 仍需无切结果。实际差额应通过原始分区、映射与同点重放验证，禁止依外部第一矩调系数。

|对象|目前达到的阶段|缺口和入口|
|---|---|---|
|全部 RR、RV、四体 UV|保留传播子的条件解析 IBP，基上界 22、10、8，符号维数证书。五体二重条件积分有对数及二重多对数求值器|外部 IR 边界与圈参数积分。python tests/v7all.py|
|FFF|原 C 天线有限窗沿用。三胶子及同味交换的条件积分和四腿非零留数|完整颜色 Laurent 合并和无窗求值。python src/v7li.py RRg-1 RRi-1|
|FFA、FAA|重做大角软映射差、原 A4 与 A5 低切、九窗和真矩。B4 亦有全域有限差|B 的低切与多重未分辨联合极限。python tests/v7rv_test.py 及 python tests/v7a_test.py|
|FFf|原无切窗与逐角数值研究。当前新增全 RRq 条件解析积分、跨组横向积分检验|解析外积分与端点。python src/v7third.py run|
|FAf|D 层两个角点双对数。测初级对的裸 RR 在 118 个非零干涉中 112 对出 Laurent 九角，20 对用统一 42 维系统|其余 6 对有收敛域递推，缺物理维数边界。仍缺其他探测类的全色闭合。python src/v7ward_six.py 与 python src/v7ward_join.py|
|Fff|既有全角闭式与分布。新增四体圈的条件 IBP 复验|保持独立验证，不修改已知归一化。python src/v6nf2.py|
|S|既有全部切割数值窗与接触项。新增树与圈条件积分、非零四腿留数|解析求和与逐角核对。python src/v7li.py RRs-1|

[主表](results/EEC_NNLO_v7.csv) 只叠加独立的新壳和大角软差，不再加历史 v6 壳或 112 对裸小计。主估计 \(3I_0=3481.78\pm60.11\)，低统计的 A 两层同切结果 \(3464.27\pm60.17\)。与 3525(3) 的接近只属交叉检验。图形模型与各家数值有差异。抽样标准误不含技术切系统偏差。用 python src/v7join.py 重建。

---

# 当前恢复点 · 第六轮

先执行 [README](README.md) 的快速回归，再看[本轮报告](report_v6.md)和[状态数据](results/status_v6.json)。首个七项共同数值结果已经得到。**全色无切逐角 \(C(z)\) 尚未得到。** 主表中九项是有符号窗，末项是真矩。非单态显式极点检验仍为第五轮的匹配方案。第一矩 \(3 I_0=3235.13\pm52.36\) 未通过与 3525(3) 的独立检验。优先弄清系统差异，禁止通过拟合调整归一化。

|对象|完成内容|下一缺口与复算|
|---|---|---|
|FFF|C 层无技术切截九窗、17 模、对边伪差的严格双对数及旧约定差额|四体两独立批次有张力，尚缺无窗一般解。python tests/v6c_check.py|
|FFA、FAA|A、B 三至五体九窗和第一矩，五个一般单未分辨交换恒等式|A 映射自旋与多重未分辨极限，低切尾部。python tests/v6ab_test.py 和 python src/v6ab_shell.py|
|FFf|无切截的整色九窗和矩，既有逐角估计|解析有序级数余量和端点。python tests/v6ff_check.py|
|FAf|D 的全套五体有切逐角积分、12 个映射抽样通道、四体第二组角边界、严格有序软角积分|转折层与非有序区的统一极限。python src/v6ordered.py 和 python src/v6fixed.py|
|Fff|闭式、分布和卷积|独立核对技术切及事件形状门槛。python src/v6nf2.py|
|S|全切割九窗和矩、已有接触项、45 位原始坐标重放|高精度解析求和。python src/v6sing_collect.py --check|

优先从 [交叠推导第 4 节](derivations/v6ds.md) 的新尺度出发，固定映射能量与双软能量的比，不再只测固定幂射线。验收时先在原始角域重算各壳、镜像奇部分和极限两侧的方位补偿。另一主线是将[角微分算符](derivations/v6angle.md)应用到有一致可积性证明的减除组合，单独的原始树算符已有 303 块的精确有理检验。主表重新合并用 python src/v6join.py，不要拿低切重放的 D 层逐角结果替换同窗数据。

---

# 当前恢复点 · 第五轮

完整 \(C(z)\) 未求出。先执行 [复算入口](README.md) 四组快速测试，再读 [本轮报告](report_v5.md) 和 [状态表](results/status_v5.json)。极点检验采用积分天线，未宣称全部裸切割的 Laurent 数值已重组。下列状态优先于历史记录。

|颜色或层|实际达到的阶段|仍需完成|
|---|---|---|
|六个非单态|VV 加积分反项的显式极点与三体补偿、RV 直接与映射极点已代数核验。四体 UV 在九角独立复核|四体有限函数全域恒等、五体交叠面分析、无切逐角求和|
|FFF|\(C_{\rm ant}\) 四五体硬核、63 条局部路径、首矩与原实现对照|有限切截与论文差异。复算 python tests/v5c_check.py --proof|
|FFA、FAA|A、B 四体极点、大角软项、有限点 IBP 与原始五体核|剩余 A、B 层全局减除、角投影和解析积分。复算 python tests/v5cp_test.py|
|FFf|既有全切割数值、三矩、子项解析和有序级数，新增 E 层交换标号核对|高阶余项和接触项。复算 python tests/v5dp_test.py|
|FAf|D 层三四体点、三个共同真矩、九个共同窗。五体双软主项和硬区次项。由 FFf 转换三矩|硬边与次级对共线重叠、去技术切、去平滑和一般角解析式。复算 python src/v5join.py 与 python src/v5strata.py|
|Fff|完整闭式及两端分布|保留交叉检验。python src/eec.py 0.5|
|矢量单态|全切割估计、两接触项、分项解析及有序级数|独立求和与误差控制。bash tests/quick_v3.sh|

优先执行 python tests/v5ds_test.py、python src/v5d5_tail.py 和 python src/v5strata.py。对照 [局部幂次](derivations/v5ds.md)、[径向分区](derivations/v5radial.md) 和 [旋转补偿](derivations/v5spin.md)。下一步要把 \(K_{-3}\) 的作用推广到硬 Dalitz 边、映射后共线和劈裂分数端点，构造共同减除，特别检查 \(\widehat A_i\to0\)。独立目标是固定角下可积的五体密度。自由五体角投影已经通过，物理核未通过。不能将平滑角表或局部根号规律当成一般角或全区结论。A、B 和 C 层需共用这些方法，检查不同减除方案下的三体补偿和有限四体核，特别是第三层第一矩的外部差异。

---

# 恢复点 · 2026-12-13 · 第四轮

按顺序执行 bash tests/quick.sh，bash tests/quick_v3.sh，V4B_SLOW=1 bash tests/quick_v4.sh。详见 [复算入口](README.md)、[本轮报告](report_v4.md)、[程序状态](results/status_v4.json)。[九角表](results/EEC_NNLO_v4.csv) 中总和缺失，不得相加部分结果。

|颜色|现有物理结果与核|当前障碍|
|---|---|---|
|FFF、FFA、FAA|VV、UV、全维 RV 和 RR 图核及一般角收敛表示。FAA 单尺度圈和三胶子衰变 PP 已实际求值|完整 RR 和 RV 的 Laurent 级数未求和，整色低阶极点未独立验证|
|FFf|前轮有全切割估计，本轮核覆盖圈和双实，另有 PP 闭式|缺整色的直接求和、独立截断误差和完整端点|
|FAf|VV、UV 及非 Abelian 四五体核，已有部分 PP、X、s34 支路|缺全部探测对重组、其余回路与消极点|
|Fff|闭式与分布。裸重组见 results/v4ledger.json|已完成，可作内部对照，无法检验五体|
|S|已有整色估计与两接触项，新增独立 CDR 盒图与树切割检验|一般表示仍缺实用截断控制|

**下一次以完整 UV 算例为判据。** 新解压目录先执行 bash src/v4fan.sh，随后 python src/v4direct.py uv faces 1 复现失败。优先在 src/v4direct.py 中对面抽取准确 Taylor 系数，和 src/v4prune.py 的逐面及交面条件结合，使最先求出的各阶留数能在完整四体反项上与 results/v4b_uv.json 对照。非 Abelian 测试取 z=1/2，FAA 的三阶、二阶、单阶极点与有限项依次为约 −13.34146163，−142.6728579，−842.5182702，−3784.564784。只提高网格层数无法保证有用结果。仍需独立重建至少一个缺失整色，并对照已知端点和分箱。检索与出处记录在 derivations/sources.md，之前的计算条件见 data/environment.log。

---

# 恢复点 · 2026-12-13 · 第三轮

先运行 bash tests/quick.sh 和 bash tests/quick_v3.sh。主报告为 [report_v3.md](report_v3.md)。[九角表](results/EEC_NNLO_v3.csv) 的 sub 和 bare 列不得累加。所有无量纲约定沿用 [conventions.md](derivations/conventions.md)。

|列|已完成与证据|下一个缺口和可复算入口|
|---|---|---|
|FFF、FFA、FAA|三体原始 VV，完整五体 CDR 核含鬼和同味交换，J=1 一般维角表及 J=2 两维数角表，63 次矩比较|四体全维 RV 及 RR 的 Laurent 重求和，独立核对低阶极点。python src/cdr_project5.py i g|
|FFf|全切割取序级数，V、X、D3、F0 解析，九点 QMC 和新整色三矩|高阶重求和、交叠区独立审核、常数及角点尾部。python src/series3.py 和 python tests/audit3_test.py|
|FAf|三体原始 VV，双实全部 CDR 迹、55 图对 PP 全维解、另有局部族。X、裸四体闭圈三角和泡|剩余 PP 的 P 与 S、T 交叉项及非 PP 测量，完整 RV 与反项。python src/cdr_decay_mb.py 和 python tests/ca3_verify.py|
|Fff|PP、PS、SS 开区间闭式及分布|已保留首轮接口。python src/eec.py 0.5|
|S|三体、四体盒 gg 测量解析，所有切割的有序系数与去调节论证，全切割数值及两个接触项|实用误差常数和独立求和，尤其是 F、B 混合对及 RR 软匹配。python src/srv3_fan.py、python src/singlet_series3.py、python src/singlet3.py|

全色缺口是有限角度和接触项。没有从端点、有限个矩或受技术切影响的旧分箱推断未知函数。不能以固定 J 的四维极限消掉乘极点的维数项。具体外推障碍见 [全维收敛域](derivations/cdr_phase.md) 与 [初级线收敛性](derivations/primary_convergence3.md)。

---

# 恢复点 · 2026-12-13 · 第二轮

先在 eec_nnlo 目录运行 bash tests/quick.sh，再按 README 的路径设置环境。第二轮总结见 report_v2.md。第一轮和本轮公式的共同约定是 Born、\(a=\alpha_s/(2\pi)\)、按 \(dz\)、中心尺度 \(Q\)。当前 C 的总和仍未给出，eec.C 未指定 part 时抛出异常。不要将下表的切割和已经重组的贡献再相加。

| 颜色 | 当前最高阶段 | 验证和障碍 |
|---|---|---|
| \(C_F^3,C_F^2 C_A,C_F C_A^2\) | 三体原始 VV 至有限项，匹配天线 GPL，双端领先幂 | 各色 RR、RV 有限项及独立低阶极点还缺。分箱和原程序诊断见 nsref.md |
| \(C_F^2 T_Fn_f\) | V 全角解析含角接触项，X 双积分，两端解析。初级匹配及全切割的三矩、九个光滑投影、九个逐角数值估计已执行 | 四至单重极点已按本分解逐项验算。R 已用全相空间变换直接计算。尚缺全部交叠区的一致界、高精度独立逐角基准和解析积分。整色零角接触项未完成 |
| \(C_F C_A T_Fn_f\) | X 以 +1 进入，另有一般三体 VV、RR 的色分解、两端约束 | 缺非 Abelian 实辐射、三胶子虚图及一致减除 |
| \(C_F(T_Fn_f)^2\) | PP、PS、SS 全角闭式和完整分布 | 第一轮有效，额外的参考分箱核对见 nsref_diagnostics.csv |
| \(\kappa\) | 全切割数值，三体 GPL，两端接触项解析 | 仍需解析约化四、五体，含三质量三角 |

## 新的恢复命令

1. 运行 python tests/test_angle_flow.py、python src/assemble_flow.py、python tests/test_flow_result.py 和 python src/primary_result.py，读 derivations/angle_flow.md。最终逐角数表是 results/EEC_CF2Tnf_points.csv。旧切片表 EEC_CF2Tnf_decomposition.csv 仅使用 subtotal_before_residual，不能把各段 R_decade_k 再加入最终表。平滑角权和单点约束由不同程序执行。
2. 优先处理局部估计中小角与近共线的联合峰。python src/flow_audit.py 重现最重样本，python src/flow_mirror.py 以相反方位和两种质量变化重算。下一步在两条天线的联合共线区使用分区变量，分析 \(\sqrt\lambda\) 与各个横动量同时缩小的幂次。应对照未配对、配对、不同 a 的结果。未证有限方差。另可将新的夹角 Jacobian 用于独立五体检验，非 Abelian 的颜色干涉和反项须另推。
3. 运行 python src/assemble_primary.py 和 python src/assemble_beta.py，用已有样本重组。九个多项式窗的解析说明、控制变量和协方差见 primary_local.md。它们满足的矩不应被重复当作独立信息。独立外部基准需另找或重算，原版有 soft_dual.md 记录的局部异常。
4. 同味交换已给出有理化、先后积分和字母表。运行 python src/exch_linear.py、python src/exch_alphabet.py，再从 derivations/exch_linear.md 的下一层积分继续。X 未写成展开的完整 GPL 系数表。
5. beta 平滑投影与三矩已保存。若修改分解，重新执行 bash tests/secondary.sh。改变物理值应同时独立审查旧的回归基准。完整重算命令见 README。所有大样本保存了均值或逐 scramble 数据，非有限事件会报错。

## 第一轮检查点索引



- results/ibp_pp.json、data/nlo_ss_coeffs.json、results/ps_hpl.json 是最高味数的三张闭式表。results/ps_gpl.json 是独立传输表示。results/nf2_distribution.json 给尺度与两种归一化。九点表见 results/EEC_NNLO_points.csv。
- results/endpoints.json、endpoints_crosscheck.json 保留一般色的两端领先幂与背端接触项。完整单色值查 completed_channels.json。results/moments_singlet_reduced.json 与 singlet_self.json 分别为 S 的解析零角值和直接 Monte Carlo。
- results/ibp_raw.json 保存未匹配的六色 VV，amplitude_angle_coefficients.json.gz 为已匹配三体及 S 的 GPL。results/ibp_poles.json 前两阶分通道，ibp_insertions.json 检查较低阶的匹配算符。对一般色并未从各自的四、五体相空间独立验证全部低阶极点。
- results/reference_ns_pilot_bins.csv 为全 NS 三个多重度低统计试算，技术截断与方差均有限制。不能作精确中角检验。最高味数独立检验见 results/nf2_bin_comparison.csv。
- results/singlet.csv、singlet_moments.json、singlet_fixed_tests.json 已合并单态测量。粗样本和各分量须用相同 recoil 映射。数值误差是 scramble 间标准误。
- results/rr_master.json、rr_master_check.json 包含带测量的五体软流乘劈裂积分及检验。该子族不是全套 RR。

## 第一轮留下的其他路线（初级线优先看上方）

1. 先执行 python src/rr_master.py 和 python tests/test_rr_master.py。为含额外 \(s_{il}\) 的分母保留 \(l,h\) 的两体方向，按同一 \(u,t,r\) 变量再做球面约化。现有核仅允许 \(l,h\) 通过总动量出现。该限制阻止了绝大多数 RR 干涉的投影。
2. 运行 python src/ibp_insertions.py 和 python tests/test_ibp_vv.py。选择同一套天线或 CoLoRFulNNLO 分解，以 \(C_F^2 T_F n_f\) 为目标，需把 \(q\bar q Q\bar Qg\) 的双未分辨重叠和一圈四体单未分辨的积分核放到同一基底。现有三体相消不能取代这一步。
3. 单态执行 bash src/reference_rr_build.sh 后可用 python src/singlet.py 0.37 12 8 做新角度。进一步解析需约化带三质量三角形的四体 F 和减除后的五体核，尚无完整 DE。肩部和端点精度另需重复分区检验。
4. 单粒子谱给出的非单态硬矩还差小角三圈 jet 匹配的其他五色常数。先用 python src/moments_sia.py 及 python src/moments_hard.py 对照已解颜色。不要从硬函数直接读出一般非单态的接触项。
