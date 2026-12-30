"""Forecast soluble chain partition at inoculation before consulting SEC data."""

from math import sqrt
from pathlib import Path
import sys

from ..measures import FROZEN, read, write
from .simulations import DIRECT, FOLD, GENES


def forecasts():
    focus = read(FROZEN / "abundance/focus.csv")
    protein = {r["gene"]: r for r in focus if r["gene"] in GENES}
    pair_mass = sum(float(protein[g]["mass_Da"]) for g in GENES) / 1000
    for v in (DIRECT, FOLD):
        cell = v.pulse(before_dose=True)
        x = cell.observe(0.0, cell.start, cell.controls())
        complex_copies = x["tgt_u"] * cell.context.copies_per_u
        for g in GENES:
            mass = float(protein[g]["mass_Da"]) / 1000
            n = x[g + "_chains"]
            yield dict(
                variant=v.name, gene=g, accession=protein[g]["accession"],
                monomer_kDa=mass, pair_kDa=pair_mass, twofold_kDa=2*mass,
                midpoint_kDa=sqrt(pair_mass*pair_mass/2),
                total_chains=n, TGT_per_cell=complex_copies,
                paired_fraction=complex_copies/n,
                nominal_pair_meets_twofold=pair_mass >= 2*mass,
            )


if __name__ == "__main__":
    write(Path(sys.argv[1]), forecasts())
