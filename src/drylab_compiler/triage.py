"""Convert precheck evidence into findings; knowledge access is HTTP only."""

import json
import urllib.parse
import urllib.request


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


class KBClient:
    """Small HTTP knowledge client with an explicit degraded fallback."""

    MAX_RESPONSE_BYTES = 1024 * 1024

    def __init__(self, base_url="http://127.0.0.1:8781", timeout=1.5):
        self.base_url = base_url.rstrip("/")
        self.timeout = timeout

    def search(self, q, k=3):
        """GET search results, returning degraded on transport/JSON errors."""
        try:
            if urllib.parse.urlsplit(self.base_url).scheme not in ("http", "https"):
                return {"status": "degraded", "error": "invalid_url"}
            query = urllib.parse.urlencode({"q": q, "k": k})
            opener = urllib.request.build_opener(_NoRedirect())
            with opener.open(
                self.base_url + "/search?" + query, timeout=self.timeout
            ) as response:
                if response.status != 200:
                    return {"status": "degraded",
                            "error": "http_" + str(response.status)}
                body = response.read(self.MAX_RESPONSE_BYTES + 1)
                if len(body) > self.MAX_RESPONSE_BYTES:
                    return {"status": "degraded", "error": "response_too_large"}
                result = json.loads(body.decode("utf-8"))
                if not isinstance(result, (dict, list)):
                    return {"status": "degraded", "error": "invalid_results"}
                return {"status": "ok", "results": result}
        except Exception as error:
            return {"status": "degraded", "error": type(error).__name__}


def run(precheck_report, kb=None):
    """Return five-field findings, including a summary for a clean PASS.

    Markdown renders four columns by combining fact and evidence_id.
    """
    p = precheck_report
    codes = p.get("reason_codes")
    if (not isinstance(codes, list)
            or any(not isinstance(code, str) or not code.strip() for code in codes)):
        raise ValueError("reason_codes must be a list of non-empty strings")
    findings = []
    for code in sorted(set(codes)):
        findings.append({
            "fact": code,
            "inference": "Precheck identified a design or QC issue.",
            "risk": "May reduce interpretability or reproducibility.",
            "evidence_id": "precheck:" + code,
            "action_recommendation": "Review and remediate before analysis.",
        })
    for sample in p["per_sample_findings"]:
        findings.append({
            "fact": sample["sample_id"] + ":" + ",".join(
                sorted(sample["findings"])),
            "inference": "Sample-level QC deviation.",
            "risk": "Potentially unreliable sample.",
            "evidence_id": "qc:" + sample["sample_id"],
            "action_recommendation": "Inspect sample; consider repeat.",
        })
    if not findings:
        findings.append({
            "fact": p["status"],
            "inference": "No precheck issues identified.",
            "risk": "Precheck does not rule out downstream analytical risks.",
            "evidence_id": "precheck:summary",
            "action_recommendation": "Proceed with downstream review.",
        })
    knowledge = kb.search("RNA-seq precheck triage") if kb else {
        "status": "disabled"}
    return {"cohort_id": p["cohort_id"], "status": p["status"],
            "findings": sorted(findings, key=lambda f: (f["evidence_id"],
                                                      f["fact"])),
            "kb": knowledge}
