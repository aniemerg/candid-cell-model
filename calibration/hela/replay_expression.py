"""Per-gene readouts of the connected expression stocks."""

from .replay import point
from . import working_stocks as stocks


def expression(run, tag):
    run.source(*stocks.INPUTS)
    _, rows, out = stocks.simulate(tag, run.rtol)
    run.balance("Fed · 24 h", rows)
    for code in stocks.STUDIES:
        z = [r for r in out if r["study"] == code]
        pts = [
            point("24 h", i, r["gene"], r["observed"], r["predicted"], r["reference"])
            for i, r in enumerate(z)
        ]
        run.measure(
            "stock_" + code,
            pts,
            plot="scatter",
            mode="log2",
            unit={
                "TPM": "TPM",
                "spots": "spots per cell",
                "BJ17": "chains per cell",
                "MO21": "chains per cell",
            }.get(code, "h⁻¹"),
            caption="Logarithmic axes. The diagonal means agreement. Each point represents one measured gene product in the connected projection.",
        )
