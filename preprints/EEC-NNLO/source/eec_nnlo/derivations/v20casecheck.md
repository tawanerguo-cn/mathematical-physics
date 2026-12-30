# v20 检查点文件名与颜色一致性审计

在 Windows 默认文件名规则下，FFF、FFf、Fff 可能指向同一文件。三者在七色序列中分别是 0、3、5。JSON 对象的三个键在 Python 中仍然互异。这次核查将实际写坏的历史文件、已修复的计算和可能因新命令触发的风险分开处理。

## 已确认的历史覆盖

[审计记录](../results/v20casecheck.json) 的 old_tri 保存了三条直接证据。build/v20r11tri 中旧名 FFF_j.gz 的 gzip 文件头存的是 FFf_j。单独解压第一个 gzip 成员，校验通过且逐字节等于新 3_FFf_j.gz 的内容。第一个成员结束后仍有无效尾部，不能把这些文件当成完整 FFF 检查点。

| j | 旧文件解出的 FFf 行数 | 重建的 FFF 行数 | 残留字节 |
|---|---:|---:|---:|
| 0 | 3144 | 12793 | 86639 |
| 1 | 1996 | 10910 | 75425 |
| 2 | 4322 | 16052 | 101807 |

[现有三角程序](../src/v20r11tri.py) 对非单态加数字前缀，S 单独保留。核查重新读取 input.gz，只做原有 oriented 分流。从输入得出的 249246 行与 18 个新压缩块在统一换行后哈希相同。另将 18 个约化后的 JSON 与[正式有理表](../results/v20r11tri_rows.json.gz)逐个比较，均一致。最后从 charts 列重加得到[三角表](../results/v20r11tri_sum.json)的 26 项。旧污染文件未被删除，现行汇总不读取旧名。

[低拓扑](v20r11low.md) 的旧路径有同类错误，负责者已改为 FF_nf 和 F_nf2 并重算。按原 [输入清单](../results/v20r11low_input.json) 推出每个掩码、颜色、测量 j 的应有检查点。NLP 的 129 个现行名字两两可区分，若去掉修复则有 18 组共 39 个槽冲突。LP 的 105 个检查点原有 12 组共 27 个槽冲突。两个版本的现行文件均全部在位，原来会冲突的同组内容互异。对 NLP、LP 分别复核 159、123 个分区键，并由 by_N 重加每个颜色的 Laurent 表。检查点本身没有内嵌颜色，内容互异只能排除直接重复，无法单凭文件证明每条积分公式。

## 现行装配和数值点

- [端点装配](../src/v20closed.py) 的 FFF 从 jetjoin_FFF 取 26580 行，FFf 从 jetledger_FFf 取 6394 行，Fff 的四体树为零。三者的 RV 分别有 134、17、3 族。对七色、七个 Laurent 幂、三种量 \(K_{3q;4},K_{3q;3},K_{3q;34}\) 共 147 个位置核对有理表达式。树共 162425 行，RV 共 624 族。纯色的 552 个 RV 族单独检查去重和五张分表的求和。FFf 的 1324 行混合 7 组另核 label、mask 及计数。没有在现有 [v20closed](../results/v20closed.json) 查到因旧三角或低拓扑检查点造成的污染。这里核对的是归档中的分色和加法，没有重做高维积分。
- [三点总表](../results/v20threepoints.json) 检查 35 份输入哈希、21 个颜色位置、两种归一以及电磁与非单态加权。FFF、FFf、Fff 另从纯色、含味、最高味数三套文件分开读取。九个角的 [H3](../results/v20hard.json) 核对了颜色顺序和这三列在每个角上的区分度。
- 十个 RV 数值子目录共 209 份工作文件，文件名中的阶数、半径、模式和节点号与内部 job 或 config 一致。[RR 总表](../results/v20rrsum.json) 的九个角和 C 参数，分别按各自覆盖集与共同覆盖集重加五个 Laurent 幂，共 100 个 SU(3) 数值，最大归一差低于 \(6\times10^{-24}\)。
- 逐色 [普通盒](../results/v20r11box_sum.json) 的真实支撑不含 FFf、Fff，[五边形降阶器](../src/v20rmv_cut.py) 的颜色域是 FFF、FFA、FAA、FAf。按分色档名无法同时命中这三个同形色。普通盒的 LP 和 NLP 各自从分量复原 18、22 个非零项。另核对 [rfone 的 N=1 总表](../results/v20rfone_answer.json) 中七色共 42 个系数，原来从数字索引合表构造。此前按阶单色命令仅归档 S。该命令的默认七色路径已经由负责者[增加数字索引](../src/v20rfone_orders.py)。

## CLI 与缓存保护

[jetline](../src/v20jetline.py) 保留 v20jetline_7_FFf.json 及 FFf 的历史命名。原本会与它同名的两个颜色分别用 0_FFF 与 5_Fff。读回时校验 label、mask，再检查完整输入键中有无重复或外来行。[jetledger](../src/v20jetledger.py) 与 [jetdbl_all](../src/v20jetdbl_all.py) 也核对读回的颜色。标签接受精确的大小写、零起算数字或该数字的字符串形式。

[jetjoin](../src/v20jetjoin.py) 只允许 FFF、FFA、FAA、FAf，先校验整批命令再做计算。FFf 要从独立的 jetledger 路径装配。Fff 和 S 在此切口没有四体树。[jetdbl_exact](../src/v20jetdbl_exact.py) 只接受有记录的 0、1、2、4 列，保留 reverse 位置参数，并接受 --reverse。针对错误颜色和错配缓存做了内存回归，五条错误 CLI 另通过命令入口验证，禁止这些测试触发积分或写入正式文件。

[核查脚本](../src/v20casecheck.py) 也扫描 v20 源码、测试、推导、数据及 results、build 中 v20 前缀目录的文件名。对 gzip 读取文件头，完整复算范围限于上面列出的块。对 results 中不超过 1 MiB 的 JSON 比较可疑同名颜色的非零数组和字典。较大表只按路径、文件头或上述指定指标抽查。扫描数在 inventory 中，随其他算例生成可变。裸字符串 v20sing_Bqq 与 v20sing_bqq 分别对应推导文件名和测试模块，目录和扩展名都不同。没有将共享零项、同一文件中的多种颜色或没有实际调用的猜测计作污染。

~~~powershell
$env:PYTHONPATH="$PWD\build\lib;$PWD\src"
$env:OPENBLAS_NUM_THREADS=1
$env:OMP_NUM_THREADS=1
python -B src/v20casecheck.py
~~~

重新运行只更新自己的 JSON。历史损坏 gzip 的取证依赖本机保留的 build 文件，若换到只有正式 results 的发布目录，旧项可以为空，构建块复核也会标注缺失。现有结果的文件哈希和动态统计以本次留档为准。
