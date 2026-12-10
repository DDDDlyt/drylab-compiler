# drylab-compiler 规范

四阶段 JSON 交接均使用 UTF-8、稳定排序键。

1. **InputManifest**（输入拥有者）：`{cohort_id:string, synthetic:true, organism:string, assay:string, design:[{sample_id,condition,batch,replicate}], samples:[{sample_id,rin,total_reads,q30_pct,mapping_rate_pct,rrna_pct,duplication_pct,strandedness}]}`。sample_id 在 design/samples 中唯一且对应。
2. **PrecheckReport**（`precheck.py` 拥有）：`{cohort_id,status,reason_codes,checks,per_sample_findings}`。checks 包含 schema/integrity、replicate_balance、batch_condition_confounding（chi2,dof,p_value,status），状态仅 `PASS|WARN|FAIL`。
3. **TriageReport**（`triage.py` 拥有）：`{cohort_id,status,findings:[{fact,inference,risk,evidence_id,action_recommendation}],kb}`。`KBClient` 仅 HTTP GET `/search?q=...&k=...`，离线时返回 degraded。
4. **CompiledBundle**（`compiler.py` 拥有）：输出 `precheck.json`、`triage.json`、`report.md`、`bundle.json`、`checksums.sha256`。bundle 记录 fixed_timestamp（若提供）和各文件校验；固定时间戳下所有字节确定。

## v0.2 扩展（保持默认输出兼容）

- `adapters.import_nfcore_multiqc` / CLI `import-csv`：读取 CSV 样本表及 CSV/TSV MultiQC 指标（含 FastQC/STAR/RSeQC 别名），拒绝缺列、样本不匹配、重复 ID、PII 和非合成输入；输出经过 schema/privacy_lint 验证的 manifest。`--compile-out` 可继续编译。
- `diff.diff_bundles` / CLI `diff`：比较状态、增减原因、逐样本发现及文件 SHA-256 变化；相同项不列入 delta。`render_diff_markdown` 提供 Markdown，CLI 支持 `--format json|md`、`--out`，stdout 使用 UTF-8。
- `compile_manifest(..., emit_html=False)` 默认不改变五文件合同。启用时增加 UTF-8/LF `report.html`，纳入 `bundle.json.files` 及 `checksums.sha256`；CLI `run`、`demo`、`import-csv --compile-out` 使用 `--html`。
- `html_report.render_html_report(precheck_report, triage_report, generated_at)` 返回确定性的 HTML5 单文件，内嵌 CSS/SVG，无脚本、外部依赖；所有动态文本经 `html.escape(..., quote=True)`。四列证据表合并 fact/evidence_id，其余为 inference、risk、action_recommendation。
- HTML 渲染输入可扩展 `samples` 和 `design`，由编译器从已验证 manifest 提供，不写入原有 precheck JSON。用于四项 QC 水平条形图与 WARN/FAIL 阈值参考、批次×条件列联表；chi2/dof/p_value 来自 precheck。单独传入旧 precheck 报告时明确显示原始数值/设计行不可用。
