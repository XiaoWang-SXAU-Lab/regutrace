# 验证集 v0：排除的文献及原因

- PMID 37176133（WRKY41/WRKY53，Guvermectin 开花）：摘要只显示 SOC1、LFY 表达变化，没有直接结合实验，排除。
- PMID 28539971（SVP/WER/SPL3 的 ChIP 方法）：方法学论文，靶基因的结合只作为方法演示，证据不足以作为验证对，排除。
- MYB2 的 βVPE：论文正文未给出 AGI 编号，状态为 unresolved，不进入检验，直到找到 AGI。

## ATRM 自动粗分类（2026-12-15）

- 来源：ATRM `Regulations_in_ATRM.xlsx`，1,431 对，974 个 PMID。
- 人工抽查 10 条：误判明显（系统发育足迹、方法词不在摘要、全基因组 ChIP 未指明靶基因），误判率估计 30–40%。
- 结论：ATRM 候选只能作为待全文核对的候选池，不能直接作为验证集。
- **定稿候选文件（2026-12-15，Windows 重生成）**：同步盘 `reference/regutrace-validation-2026-12-15/atrm_direct_candidates_v1.tsv`（312 对、110 TF、184 靶基因、397 PMID，231 个有 PMCID；摘要命中直接结合方法）。该目录 README 说明生成方法与用法。**以后测试统一用这份。**
- 旧记录（不再使用）：办公室 Mac 初次粗筛得到 296→280 对（98 TF/350 PMID），候选池文件只存在 Mac 本地，未保留；摘要级 563/634/234 的粗分数值为当时口径。

## 前 25 对全文核对与去留（2026-12-15，AI 辅助初读）

数据见同步盘 `reference/regutrace-validation-2026-12-15/triage_top25.txt` 与 `triage_top25_review.md`。**用户决定：不做全量 312 对核对，以前 25 对结果往下走。**

- 写入验证集（6 对，`accepted`）：LHY→TOC1、MYC2→SPA1、MYC2→RD22、EGL3→GL2、EGL3→CPC、EGL3→ETC1（后三对为 GL3 直接结合启动子 + EGL3 复合体激活，notes 已注明；进入最终统计前建议人工复核原文）。
- **其余 19 对按用户要求也写入验证集，状态标为 `literature_supported`（文献支持，不当 accepted）**：
  - 部分支持（1 对）：EGL3→TRY（只有复合体激活证据，无直接结合句）。
  - 未确认（4 对）：LHY→CRY2（仅 inference 陈述）、LHY→GI（只有 GI/ELF3 描述）、MYC2→JR1（只有突变体表达变化）、MYC2→PDF1.2（只有表达调控）。
  - 无全文（14 对）：11 对无 PMCID；3 对有 PMCID 但未匹配到靶基因别名（PIF3→CH1、PIF3→GUN5、MYC2→ATHCHIB）。其中前三类共 19 对均来自 ATRM 候选与摘要级关键词，notes 写明“ATRM 候选/摘要级，未全文核对”及全部 pmids。
