"""Cell-level old-chain disappearance after an idealized protein label switch.

Use the live HeLa program plus the existing Zecha development alternatives.
See frozen/protein.md for the prospective scoring and exclusions.
"""

from math import exp, log
from pathlib import Path
import sys

from ..measures import FROZEN, read, write
from .simulations import DIRECT, GENES, reference

TIMES_H = (0.5, 4, 7, 11, 27, 48)


def forecasts():
    model = {r["gene"]: r for r in reference(DIRECT.pulse())}
    table = read(FROZEN / "turnover/rates.csv.gz")
    for g in GENES:
        (source,) = [r for r in table if r["gene"] == g]
        p = model[g]
        mu = p["reference_growth_h_inv"]
        for name, k in (
            ("cell", p["chain_intrinsic_h_inv"]),
            ("raw", float(source["raw_h_inv"])),
            ("typical", float(source["typical_h_inv"])),
        ):
            yield dict(
                gene=g,
                accession=source["accession"],
                model=name,
                intrinsic_h_inv=k,
                growth_h_inv=mu,
                half_life_h=log(2) / k,
                balanced_turnover_h=log(2) / (k + mu),
                old_fraction_at_block_end=exp(-(k + mu) * 20),
                **{f"old_{h:g}h": exp(-(k + mu) * h) for h in TIMES_H},
            )


if __name__ == "__main__":
    write(Path(sys.argv[1]), forecasts())
