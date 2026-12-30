"""Generate a portable, offline experiment explorer from the numerical record."""

import json
from pathlib import Path
from .measures import HERE
from .ledger import DOMAINS, STAGES
from .tools.sensitivity import evaluate


def render(target, rows, data, status, paired=None):
    def display(run):
        return dict(run, sensitivity={k: evaluate(v) for k, v in run["scores"].items()})

    payload = {
        "rows": rows,
        "run": display(data),
        "paired": dict(paired, run=display(paired["run"])) if paired is not None else None,
        "status": status,
        "domains": DOMAINS,
        "stages": STAGES,
    }
    raw = json.dumps(payload, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
    # A source note must not be able to terminate the JSON script element.
    raw = raw.replace("<", r"\u003c").replace("&", r"\u0026")
    template = (HERE / "explorer.html").read_text(encoding="utf-8")
    if template.count("__HELA_DATA__") != 1:
        raise ValueError("Missing unique data anchor")
    (Path(target) / "index.html").write_text(
        template.replace("__HELA_DATA__", raw), encoding="utf-8"
    )
