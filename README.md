# drylab-compiler

标准库实现的合成 RNA-seq 预检查与分诊编译器。只接受 `synthetic: true` 数据，并通过 HTTP（默认 `127.0.0.1:8781`）可选查询知识库。

架构：schema/privacy_lint → precheck（设计与 QC）→ triage（证据合同）→ compiler（可复现 dist bundle）。

```powershell
python -m drylab_compiler run examples/synthetic_rnaseq_cohort/clean_pass.json --out dist --no-kb
python -m drylab_compiler validate examples/synthetic_rnaseq_cohort/clean_pass.json
python -m drylab_compiler demo --out dist --fixed-timestamp 2026-01-01T00:00:00Z
python scripts/verify.py
```

v0.2 新增标准库模块：`adapters.py` 导入合成 nf-core CSV 样本表与 MultiQC CSV/TSV（支持 FastQC/STAR 别名列）；`diff.py` 比较 bundle 的状态、原因、样本发现和校验值；`html_report.py` 生成离线 HTML/SVG 报告。

```powershell
python -m drylab_compiler import-csv --samplesheet examples/nfcore_multiqc_demo/samplesheet.csv --multiqc examples/nfcore_multiqc_demo/multiqc_general_stats.txt --cohort-id SYN_DEMO --out imported --compile-out bundle-html --no-kb --html
python -m drylab_compiler run examples/synthetic_rnaseq_cohort/clean_pass.json --out bundle-html --no-kb --html --fixed-timestamp 2026-01-01T00:00:00Z
python -m drylab_compiler diff bundle-before bundle-after --format md
```

`diff` 支持 `--format json|md` 和 `--out`。`run`、`demo` 及 `import-csv --compile-out` 支持 `--html`，额外生成 `report.html` 并纳入 bundle 和 SHA-256 清单；默认仍输出原有五个文件。HTML 无脚本或外部资源，包含 QC 阈值图、批次×条件列联表与四列分诊证据。固定时间戳和相同输入/知识库响应可复现全部输出字节。
