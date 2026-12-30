# Seidel 与 Tang 的外部有限矩阵证书

本目录按原样保留 Alexander Seidel 与 Xiang Tang 的 *The fermionic Moore–Read spectral gap*，版本 v0.2。[Zenodo 档案](https://doi.org/10.5281/zenodo.25621111)的发布日期为 2026 年 12 月 25 日，[GitHub 标签](https://github.com/aseidelusa/fermionic-moore-read-gap/tree/v0.2)附有证明、程序、数据与许可。原文和数据使用 CC BY 4.0，软件使用 MIT 许可。作者名单、许可原件和原始操作说明均在压缩包内。

## 归档核对

[Seidel-Tang-v0.2.zip](Seidel-Tang-v0.2.zip) 于 2026 年 12 月 29 日 UTC 从 [Zenodo 文件接口](https://zenodo.org/api/records/25621111/files/aseidelusa/fermionic-moore-read-gap-v0.2.zip/content)直接取得。只改了外层文件名。大小 8,125,711 字节，MD5 与该版本元数据相符。共 116 个 ZIP 条目，CRC 全部通过。逐一计算了包内清单所列 107 个文件的 SHA-256，均与清单相同。

| 项目 | 数值 |
|---|---|
| Zenodo 包 MD5 | `d2cd270e5a0b19558455cfd1be19f8e8` |
| 本次计算的包 SHA-256 | `6bece0d974a66db16f33489660a8e4bd47a0f4236a3092b5042bbe1172074f3e` |
| 外部见证的预期 SHA-256 | `7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca` |

## 引用范围

[本题需要的有限不等式](../复核/平面有限证书的输入与定价.md)来自平面文稿和相应的检验程序。球面文稿给出[原球面问题的外部结论](../../../references/Moore-Read/外部球面正隙证明.md)。三体闭曲面证明只依赖平面有限不等式，还需另外证明局部提升、交换尾界和角动量容量的不等式。

包内 `planar/receipt` 及 `sphere/receipt` 的运行记录属于原作者。下面单列本次实际运行的记录。

## 2026 年 12 月 29 日的完整重放

**作者发布的完整有限检查通过。** 在独立 Colab CPU 实例中从作者的 [GitHub Release](https://github.com/aseidelusa/fermionic-moore-read-gap/releases/download/v0.1/calm17h.npz) 取得见证，实收 651,025,906 字节，SHA-256 与上表一致。复核 ZIP、见证和内部清单后，[环境与启动脚本](replay_colab.py)将原版校验程序交给无特权用户执行。使用 Python 3.12.3、NumPy 2.3.5、SciPy 1.17.0、python-flint 0.9.0、GMP 和两个 CPU 工作进程。命令在解压后的原仓库根目录执行。

~~~bash
bash verify.sh /content/verify-st02/calm17h.npz 2
~~~

从 UTC 22:12:10.875 启动到 23:21:51.123 正常退出，含环境准备约 69 分 40 秒。[本次标准输出与错误日志](重放日志.txt)共 26,460 字节，SHA-256 为 `facabd1dd8a5d171d21e90a3b67d6c303f524f2658f3481c248a89e18e823f49`。[结束记录](result.json)与日志末行相符。原版脚本把一段内部清单核对称为 “Integrity only”，后续继续执行矩阵重建与全部数学检查。

| 检查 | 本次运行输出 |
|---|---|
| 平面有限块 | 三个核心重建通过。936 个分区中 771 个非空，带符号的有限部分通过。 |
| 角动量与定价 | 两套实现分别检查 70 个扇区、1,191 个正枢轴。原始与对偶的再次精确检查得到向下取整值 $21973974496234\times10^{-15}$。 |
| 球面小磁通 | 分母 3、50 的合同变换各核对 $2\le L\le17$ 的 136 块，总维数 20,457。另用特征多项式核对 $2\le L\le12$ 的 66 块。 |
| 输出比对 | 三个小磁通日志、平面最终日志和球面算术日志均通过脚本的逐字节比对。大磁通数值推论在 $L\ge10^{22}$ 通过。 |

这复算了作者的代码和见证，未独立重写其矩阵算法。无穷阶尾项的解析理由、球面估计及本项目对其他曲面的推广仍要分别看相应证明。见证可用前述公开链接及摘要重新取得，项目里未再存一个 651 MB 的副本。
