# drylab-compiler 规范

四阶段 JSON 交接均使用 UTF-8、稳定排序键。

1. **InputManifest**（输入拥有者）：`{cohort_id:string, organism:string, assay:string, design:[{sample_id,condition,batch,replicate}], samples:[{sample_id,rin,total_reads,q30_pct,mapping_rate_pct,rrna_pct,duplication_pct,strandedness}]}`，支持两类输入范围：`synthetic: true` 的合成输入；以及 `synthetic: false` + `governance: "public_non_human_geo"` + 合法 `GSE` 编号（`geo_accession`）+ 固定非人模式生物白名单内 `organism` 的公开非人 GEO 输入。sample_id 在 design/samples 中唯一且对应；专用隐私 linter 拦截患者/PII 字段与人源/临床标记。
2. **PrecheckReport**（`precheck.py` 拥有）：`{cohort_id,status,reason_codes,checks,per_sample_findings}`。checks 包含 schema/integrity、replicate_balance、batch_condition_confounding（chi2,dof,p_value,status），状态仅 `PASS|WARN|FAIL`。
3. **TriageReport**（`triage.py` 拥有）：`{cohort_id,status,findings:[{fact,inference,risk,evidence_id,action_recommendation}],kb}`。`KBClient` 仅 HTTP GET `/search?q=...&k=...`，离线时返回 degraded。
4. **CompiledBundle**（`compiler.py` 拥有）：输出 `precheck.json`、`triage.json`、`report.md`、`bundle.json`、`checksums.sha256`。bundle 记录 fixed_timestamp（若提供）和各文件校验；固定时间戳下所有字节确定。

## v0.2 扩展（保持默认输出兼容）

- `adapters.import_nfcore_multiqc` / CLI `import-csv`：读取 CSV 样本表及 CSV/TSV MultiQC 指标（含 FastQC/STAR/RSeQC 别名），拒绝缺列、样本不匹配、重复 ID、PII 和非合成输入；输出经过 schema/privacy_lint 验证的 manifest。`--compile-out` 可继续编译。
- `diff.diff_bundles` / CLI `diff`：比较状态、增减原因、逐样本发现及文件 SHA-256 变化；相同项不列入 delta。`render_diff_markdown` 提供 Markdown，CLI 支持 `--format json|md`、`--out`，stdout 使用 UTF-8。
- `compile_manifest(..., emit_html=False)` 默认不改变五文件合同。启用时增加 UTF-8/LF `report.html`，纳入 `bundle.json.files` 及 `checksums.sha256`；CLI `run`、`demo`、`import-csv --compile-out` 使用 `--html`。
- `html_report.render_html_report(precheck_report, triage_report, generated_at)` 返回确定性的 HTML5 单文件，内嵌 CSS/SVG，无脚本、外部依赖；所有动态文本经 `html.escape(..., quote=True)`。四列证据表合并 fact/evidence_id，其余为 inference、risk、action_recommendation。
- HTML 渲染输入可扩展 `samples` 和 `design`，由编译器从已验证 manifest 提供，不写入原有 precheck JSON。用于四项 QC 水平条形图与 WARN/FAIL 阈值参考、批次×条件列联表；chi2/dof/p_value 来自 precheck。单独传入旧 precheck 报告时明确显示原始数值/设计行不可用。

## v0.3 扩展（保持默认五文件合同兼容）

- `count_matrix.audit_count_matrix` / CLI `audit-counts`：解析基因 × 样本计数矩阵（CSV/TSV，`gene_id` + 样本列，强制通过 `privacy_lint` 与 `schema` 校验），计算各样本 `library_size`、`detected_genes`、`expressed_genes_ge10`、`zero_inflation_pct`、`top10_gene_pct` 与同组 `log2(CPM+1)` 留一平均皮尔逊相关 `within_condition_corr`，输出 `MATRIX_LOW_LIBRARY_SIZE`、`MATRIX_HIGH_ZERO_INFLATION`、`MATRIX_TOP_GENE_DOMINANCE`、`MATRIX_OUTLIER_CORR` 判定（`PASS|WARN|FAIL`）。
- `adapters.import_star_fastqc_dir` / CLI `import-star`：读取样本表与每样本 STAR `<sample_id>.Log.final.out` 及可选 `<sample_id>.qc.json`，生成经 `schema`/`privacy_lint` 校验的 `InputManifest`（可选 `--compile-out`）。
- `fixtures.generate_synthetic_fixture` / CLI `generate-fixture`：基于 `random.Random(seed)` 确定性生成 `clean`/`degraded`/`confounded`/`outlier` 预设的 `manifest.json` 与 `counts.tsv`（100% 合成数据）。
- `batch.compile_batch` / CLI `batch`：批量编译多个合成队列至 `<out>/<cohort_id>/`（拒绝重复 `cohort_id`），按严重度（`FAIL` > `WARN` > `PASS`）汇总生成确定性 `batch_summary.json`、`batch_summary.md` 及可选离线无脚本 `batch_summary.html`。

## v0.4 扩展（保持默认五文件合同兼容）

- `de_audit.audit_de_table` / CLI `audit-de`：支持 DESeq2（`gene_id`/`log2FoldChange`/`pvalue`/`padj`）与 edgeR（`gene`/`logFC`/`PValue`/`FDR`）列别名，统计 `NA padj` 比例、上下调基因数与方向偏斜、极端 `|LFC|>15`、10 区间原始 p 值直方图及 `DE_*` 告警（`DE_HIGH_NA_PADJ`、`DE_EXTREME_LFC_OUTLIERS`、`DE_SEVERE_DIRECTION_SKEW`、`DE_EXCESSIVE_SIGNIFICANT_FRACTION`）；提供确定性 Markdown 与离线零脚本 SVG 火山图 + p 值直方图 HTML 报告（`--format html`）。
- `count_matrix.render_count_audit_html` / `audit-counts --format html`：新增离线零脚本 SVG 条形图与样本质控 HTML 报告。
- `fixtures.generate_synthetic_fixture`：使用独立随机流同步生成合成 `de_results.tsv`，不改变既有 `manifest.json` 与 `counts.tsv` 字节确定性。

## v0.6 扩展（保持默认五文件合同兼容）

- `precheck._chi`：保留既有 `status`/`chi2`/`dof`/`p_value` 字段，新增 `min_expected`、`small_expected_warning`（`< 5` 时为 `True`）及 2×2 纯标准库 `fisher_exact_p_value`（其他维度为 `None`）。
- `privacy_lint.HUMAN_PATTERNS`：补充 `hg19`/`hg38`/`grch37`/`grch38` 与中文“人类”标记拦截。
- `count_matrix` & `de_audit`：隐私扫描透传 manifest 的治理元数据（`synthetic`/`governance`/`geo_accession`/`organism`）；`count_matrix` 新增 `between_condition_corr` 与 `MATRIX_POSSIBLE_SAMPLE_SWAP`（组间相关高出组内相关 `> 0.15` 时 WARN）；`de_audit` 对阈值校验 `math.isfinite`，支持真实 DESeq2 `NA` `pvalue`/`log2FoldChange`（记录 `na_pvalue_count`/`na_lfc_count`）并新增 `DE_PVALUE_RIGHT_SKEW` 诊断。
- **v0.7.0 新增纯标准库诊断图**：`count_matrix` 新增 `pca`（top-500 高变异 `log2(CPM+1)` 基因、Gram 矩阵 + Jacobi 对称特征分解、固定符号规范化确保逐字节确定性）与 `correlation_matrix`（对称 `N×N` Pearson 相关系数矩阵），`render_count_audit_html` 渲染内联 SVG **PCA 散点图**与**样本相关性热图**；`de_audit` 在输入含 `baseMean`/`logCPM` 时新增 `ma_points`，`render_de_audit_html` 渲染内联 SVG **MA 图**。
- **v0.8.0 新增纯标准库差异表达引擎（`run-de`）**：`de_engine.py` 复用 `privacy_lint`/`schema`/`count_matrix._read_matrix` 统一门禁，实现 median-of-ratios size factor、经验贝叶斯方差收缩双样本 t 检验、正则化不完全 beta 精确双侧 Student-t p 值与独立过滤 BH FDR（`baseMean < min_basemean` 时 `padj = NA`）；输出 `de_results.tsv`、`de_summary.json` 及可选离线 `de_report.html`。
