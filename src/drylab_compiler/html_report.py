"""Offline, deterministic HTML/SVG rendering using only the standard library."""

from html import escape
import math


def _e(value):
    return escape(str(value), quote=True)


def render_html_report(precheck_report: dict, triage_report: dict,
                       generated_at: str) -> str:
    """Render evidence and optional ``samples``/``design`` report extensions.

    Legacy precheck reports lack raw metrics/design; show their absence explicitly.
    Four evidence columns combine fact and evidence_id, as in the Markdown report.
    """
    p = precheck_report
    parts = ['<!DOCTYPE html>', '<html lang="en"><head><meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width, initial-scale=1">',
             '<title>Drylab QC report</title><style>',
             'body{font:16px system-ui,sans-serif;margin:2rem;color:#172b40;background:#f4f7fa}'
             'section{background:white;padding:1rem;margin:1rem 0;border:1px solid #ccd6e0}'
             'table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccd6e0;'
             'padding:.5rem;text-align:left;overflow-wrap:anywhere}'
             '.badge{font-weight:bold;padding:.25rem;border:2px solid currentColor}'
             '.PASS{color:#176536}.WARN{color:#805500}.FAIL{color:#ad2020}'
             'svg{width:100%;min-width:650px}figure{overflow:auto;margin:1rem 0}'
             '.bar{fill:#376fa3}.warn{stroke:#976600;stroke-dasharray:5 4}'
             '.fail{stroke:#ad2020;stroke-dasharray:2 3}text{font:14px sans-serif}',
             '</style></head><body><header><h1>Drylab QC report</h1>',
             '<section><h2>Cohort: ' + _e(p.get('cohort_id', '')) + '</h2>']
    status = p.get('status', '')
    css = status if status in ('PASS', 'WARN', 'FAIL') else ''
    parts.append('<p>Status: <span class="badge ' + _e(css) + '">' + _e(status)
                 + '</span></p><p>Generated at: ' + _e(generated_at) + '</p>')
    parts.append('<p>Reason codes: ' + ', '.join(_e(v) for v in p.get('reason_codes', []))
                 + '</p></section></header><main><section><h2>Per-sample QC</h2>')
    samples = sorted(p.get('samples', []), key=lambda s: str(s['sample_id']))
    design = p.get('design', [])
    by_id = {row['sample_id']: row for row in design}
    if not samples:
        parts.append('<p>Raw QC metrics unavailable in this report.</p>')
    for metric, maximum, warn, fail in (('rin', 10, 7, 5),
            ('mapping_rate_pct', 100, 75, 50), ('rrna_pct', 100, 15, 30),
            ('duplication_pct', 100, 55, 75)):
        if not samples:
            break
        height = 45 + 40 * len(samples)
        parts.append('<figure><figcaption>' + _e(metric) + ' — WARN threshold '
                     + _e(warn) + '; FAIL threshold ' + _e(fail) + '</figcaption>'
                     + '<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="'
                     + _e(metric) + '" viewBox="0 0 900 ' + _e(height) + '">')
        for threshold, cls in ((warn, 'warn'), (fail, 'fail')):
            x = 350 + threshold / maximum * 440
            parts.append('<line class="' + _e(cls) + '" x1="' + _e(x)
                         + '" x2="' + _e(x) + '" y1="10" y2="' + _e(height) + '"/>')
        for i, sample in enumerate(samples):
            value = sample.get(metric)
            try:
                number = float(value)
                width = max(0, min(maximum, number)) / maximum * 440 if math.isfinite(number) else 0
            except (TypeError, ValueError):
                width = 0
            y = 30 + i * 40
            row = by_id.get(sample['sample_id'], {})
            label = ' / '.join(str(v) for v in (sample['sample_id'],
                              row.get('condition', ''), row.get('batch', '')))
            parts.append('<text x="5" y="' + _e(y) + '">' + _e(label) + '</text>'
                         + '<rect class="bar" x="350" y="' + _e(y - 16)
                         + '" width="' + _e(width) + '" height="20"/>'
                         + '<text x="805" y="' + _e(y) + '">' + _e(value) + '</text>')
        parts.append('</svg></figure>')
    for row in p.get('per_sample_findings', []):
        parts.append('<p>' + _e(row['sample_id']) + ': '
                     + ', '.join(_e(v) for v in row.get('findings', [])) + ' ('
                     + ', '.join(_e(v) for v in row.get('reason_codes', [])) + ')</p>')
    parts.append('</section><section><h2>Batch × Condition</h2>')
    if design:
        conditions = sorted({r['condition'] for r in design})
        parts.append('<table><thead><tr><th>Batch / Condition</th>'
                     + ''.join('<th>' + _e(c) + '</th>' for c in conditions)
                     + '</tr></thead><tbody>')
        for batch in sorted({r['batch'] for r in design}):
            parts.append('<tr><th>' + _e(batch) + '</th>' + ''.join(
                '<td>' + _e(sum(r['batch'] == batch and r['condition'] == c for r in design))
                + '</td>' for c in conditions) + '</tr>')
        parts.append('</tbody></table>')
    else:
        parts.append('<p>Design rows unavailable in this report.</p>')
    chi = p.get('checks', {}).get('batch_condition_confounding', {})
    parts.append('<p>' + '; '.join(_e(k) + ': ' + _e(chi.get(k, 'unavailable'))
                 for k in ('chi2', 'dof', 'p_value')) + '</p></section>')
    parts.append('<section><h2>Triage Evidence</h2><table><thead><tr>'
                 '<th>Fact / evidence_id</th><th>Inference</th><th>Risk</th>'
                 '<th>Action recommendation</th></tr></thead><tbody>')
    for finding in triage_report.get('findings', []):
        parts.append('<tr><td>' + _e(finding.get('fact', '')) + '<br><small>'
                     + _e(finding.get('evidence_id', '')) + '</small></td>'
                     + ''.join('<td>' + _e(finding.get(k, '')) + '</td>'
                               for k in ('inference', 'risk', 'action_recommendation')) + '</tr>')
    parts.append('</tbody></table></section></main></body></html>')
    return '\n'.join(parts) + '\n'
