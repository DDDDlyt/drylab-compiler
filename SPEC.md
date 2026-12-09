# drylab-compiler 规范

四阶段 JSON 交接均使用 UTF-8、稳定排序键。

1. **InputManifest**（输入拥有者）：`{cohort_id:string, synthetic:true, organism:string, assay:string, design:[{sample_id,condition,batch,replicate}], samples:[{sample_id,rin,total_reads,q30_pct,mapping_rate_pct,rrna_pct,duplication_pct,strandedness}]}`。sample_id 在 design/samples 中唯一且对应。
2. **PrecheckReport**（`precheck.py` 拥有）：`{cohort_id,status,reason_codes,checks,per_sample_findings}`。checks 包含 schema/integrity、replicate_balance、batch_condition_confounding（chi2,dof,p_value,status），状态仅 `PASS|WARN|FAIL`。
3. **TriageReport**（`triage.py` 拥有）：`{cohort_id,status,findings:[{fact,inference,risk,evidence_id,action_recommendation}],kb}`。`KBClient` 仅 HTTP GET `/search?q=...&k=...`，离线时返回 degraded。
4. **CompiledBundle**（`compiler.py` 拥有）：输出 `precheck.json`、`triage.json`、`report.md`、`bundle.json`、`checksums.sha256`。bundle 记录 fixed_timestamp（若提供）和各文件校验；固定时间戳下所有字节确定。
