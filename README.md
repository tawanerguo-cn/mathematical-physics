# 电子正电子湮没的 NNLO 能量关联

从[第 20 轮报告](eec_nnlo/report_v20.md)开始。若要复核或续算，另见[状态与断点](eec_nnlo/STATUS_v20.md)。

本轮得到两端全部奇异分布、小角区首个幂修正的七色闭式，以及背对背区首个幂修正的两个最高对数。开角函数已有收敛级数表示。尚缺能在任意角度快速、可靠地计算全部颜色的求值实现，C 参数矩的数值差额也没有解决。

| 内容 | 推导 | 结果 |
|---|---|---|
| 端点分布 | [接触项与加分布](eec_nnlo/derivations/v20closed.md) | [七色解析表](eec_nnlo/results/v20closed.json) |
| 小角 | [首个幂修正](eec_nnlo/derivations/v20rjoin.md) | [两行全部系数](eec_nnlo/results/v20rjoin.json) |
| 背对背 | [高次对数及证据范围](eec_nnlo/derivations/v20backsolve.md) | [已核与候选分列](eec_nnlo/results/v20backsolve.json) |
| 全角 | [级数与误差界](eec_nnlo/derivations/v20rglobal.md) | [九点数值估计](eec_nnlo/results/v20nine.csv) |
| C 参数矩 | [直接测量](eec_nnlo/derivations/v20cmjoin.md) | [九点积分对照](eec_nnlo/derivations/v20cmnine.md) |

## 复现 v20

本仓库保存截至 v20 的研究快照。源码、推导、测试和主要结果可直接浏览。较大的结果文件在 [v20 Release](https://github.com/tawanerguo-cn/EEC-NNLO/releases/tag/v20) 中。各 ZIP 独立可解压。在仓库根目录运行下列命令可下载、核验并补齐所有数据。需要 Python 3.10 或更高版本。

```sh
python fetch_results.py
cd eec_nnlo
python -m pip install -r requirements.txt
python tests/v20_release.py
```

快检使用已经计算的中间表，不能替代从头生成全部积分。环境版本及未解决的数值差异见 [STATUS_v20.md](eec_nnlo/STATUS_v20.md)。历史报告按原版本保留。

## License

Original contributions are distributed under the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). Third-party materials retain their own terms. EERAD3, MCFM and code combining their routines remain under GPL-3.0-or-later as detailed in [the original notice](eec_nnlo/refs/NOTICE.md). MITNC restrictions do not apply to those materials.
