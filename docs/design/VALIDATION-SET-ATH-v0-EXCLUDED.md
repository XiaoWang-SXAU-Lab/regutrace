# 验证集 v0：排除的文献及原因

- PMID 37176133（WRKY41/WRKY53，Guvermectin 开花）：摘要只显示 SOC1、LFY 表达变化，没有直接结合实验，排除。
- PMID 28539971（SVP/WER/SPL3 的 ChIP 方法）：方法学论文，靶基因的结合只作为方法演示，证据不足以作为验证对，排除。
- MYB2 的 βVPE：论文正文未给出 AGI 编号，状态为 unresolved，不进入检验，直到找到 AGI。

## ATRM 自动粗分类（2026-12-15）

- 来源：ATRM `Regulations_in_ATRM.xlsx`，1,431 对，974 个 PMID；可用 PMID 摘要 967 个。
- 关键词分类（摘要级）：直接结合关键词 563 对；功能关键词 634 对；仅相关 234 对。
- 收紧为直接结合方法关键词（EMSA、Y1H、ChIP、directly bind、binds to the promoter）后：296 对，101 个 TF，173 个靶基因。剔除 footprint（系统发育足迹不是结合实验）后保留 v1 候选。
- 人工抽查 10 条：误判明显（系统发育足迹、方法词不在摘要、全基因组 ChIP 未指明靶基因），误判率估计 30–40%。
- 结论：ATRM 候选只能作为待全文核对的候选池，不能直接作为验证集。
- 候选文件：`_rsWGCNA-local/external/atrm/atrm_direct_candidates_v1.tsv`（本地，未入库，文件来自第三方）。
