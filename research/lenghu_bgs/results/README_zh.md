# 红移恢复结果与版本索引

[English](README.md) · [研究流程](../README_zh.md)

下表列出更新光纤模型后，成功率的单侧 95% Clopper–Pearson 下限达到 95% 的首个已测试开快门时间。下限按八个曝光时间点作 Bonferroni 校正。125、250 和 500 s 是查看 750 s 结果后追加的测试点，因此时间分辨率和取点方式都影响阈值的解释。

| 消光修正后的 BASS r 总星等 | 星系数 | 冷湖暗夜模型 | 冷湖亮夜模型 |
| --- | ---: | ---: | ---: |
| r < 19.5 | 578 | 500 s | 500 s |
| r < 20.5 | 1,332 | 750 s | 1500 s |

同一星系可同时属于两个累计样本。各值表示此网格上的模拟曝光时间；标准暗夜等效深度另见下列专项分析。

- 更新光纤模型的[主报告](tractor_redrock_20261121/analysis_extended/RESULTS_zh.md)、[对比图](tractor_redrock_20261121/analysis_extended/recovery_comparison.png)、[逐目标结果](tractor_redrock_20261121/analysis_extended/individual_results.csv)、[成功率曲线](tractor_redrock_20261121/analysis_extended/success_curves.csv)和[阈值表](tractor_redrock_20261121/analysis_extended/exposure_thresholds.csv)。
- [冻结的实验设计](leader_195_205_20261116/extended_20p5/input/frozen_design.json)和[样本目录](leader_195_205_20261116/extended_20p5/input/frozen_sample.csv)。
- [原圆对称光纤模型结果](leader_195_205_20261116/extended_20p5/analysis_20261119/RESULTS_zh.md)和[光纤模型验证](high_sersic_legacy_20261121/REPORT_zh.md)。
- [历史标称曝光实验](effective_bgs_20261121/RESULTS_zh.md)、[更新光纤模型后的等效深度估算](effective_bgs_proxy_20261123/RESULTS_zh.md)和[点估计插值示例](effective_bgs_point95_20261123/RESULTS_zh.md)。
- [后续平滑大气模型](atmosphere_qiu_calibrated_20261115/README_zh.md)单独存档，上表采用原始分段模型。

在仓库根目录运行 `python research/lenghu_bgs/verify_results.py`，可从逐目标结果复算成功率曲线和阈值，无需下载光谱。两份历史报告为发布调整过链接，原始和发布版本的哈希见[变更记录](publication_edits.json)。完整原始报告、输入光谱及运行记录保存在 Gravity 上。
