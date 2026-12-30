"""Re-evaluate PGK inhibition with less product feedback and activated PFKP."""

from dataclasses import replace
from pathlib import Path
import sys

from .pgk_grid import grid
from .pgk import options
from .measures import OUT, write_json

DEST = OUT / "pfk_response"


def variants():
    base = options()
    for label in ("reference", "matched", "measured_Km"):
        cfg = base[label]
        for activation in (0.0, 1.0):
            for damping in (0.0, 0.1, 1.0):
                if activation == 0 and damping == 1:
                    continue
                for fraction in (1.0, 0.1, 0.05, 0.03, 0.025, 0.02):
                    m = replace(
                        cfg.metabolism, pfkp_response=activation, pfk_product_feedback=damping
                    )
                    p = replace(cfg.lower_path, pgk_fraction=fraction)
                    yield (
                        f"{label}_A{activation:g}_D{damping:g}_P{fraction:g}",
                        label,
                        replace(cfg, metabolism=m, lower_path=p),
                    )


def develop(dest=DEST):
    grid(dest, variants)
    write_json(
        dest / "context.json",
        dict(
            source="https://doi.org/10.1042/BCJ20200656",
            role="Retrospective PGK Table 1 and Fig 8A development.",
            design="A1 replaces PFK shape by a normalized human PFK-P response with adenylates. "
            "D weakens effective FBP product feedback. P is the fraction of assayed PGK capacity. "
            "The original A0 D1 grid is in pgk_grid. No fit to Figs 11, 12 or 13.",
            interpretation="Check Fig 8A cumulative as well as relative glucose and lactate. Check "
            "all 11 pool ratios, effective GAPDH activity and upstream responses, not just FBP.",
        ),
    )


if __name__ == "__main__":
    develop(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
