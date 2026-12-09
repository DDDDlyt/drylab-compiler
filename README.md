# drylab-compiler

标准库实现的合成 RNA-seq 预检查与分诊编译器。只接受 `synthetic: true` 数据，并通过 HTTP（默认 `127.0.0.1:8781`）可选查询知识库。

架构：schema/privacy_lint → precheck（设计与 QC）→ triage（证据合同）→ compiler（可复现 dist bundle）。

```powershell
python -m drylab_compiler run examples/synthetic_rnaseq_cohort/clean_pass.json --out dist --no-kb
python -m drylab_compiler validate examples/synthetic_rnaseq_cohort/clean_pass.json
python -m drylab_compiler demo --out dist --fixed-timestamp 2026-01-01T00:00:00Z
python scripts/verify.py
```
