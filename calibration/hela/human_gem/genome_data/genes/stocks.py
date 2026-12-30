"""Export the pinned HeLa host's ownership by accession, without packed indices."""

import csv
from pathlib import Path

from runs.hela_gem.adapter import shared_cell
from runs.hela_gem.files import write_csv
from runs.hela_gem.residues import members

HERE = Path(__file__).parent


def stocks():
    b = shared_cell().program
    by_id = {m.accession: m for m in members()}
    with (HERE / "mapping.csv").open() as f:
        for r in csv.DictReader(f):
            m = by_id.get(r["accession"])
            if not m:
                continue
            number = b.chains[b.names.index(m.cohort)] if m.cohort in b.genes else m.copies
            yield dict(
                ensembl=r["ensembl"],
                accession=r["accession"],
                owner=m.cohort,
                reference_copies=number,
                evidence=r["match"],
            )


if __name__ == "__main__":
    write_csv(HERE / "stocks.csv", stocks())
