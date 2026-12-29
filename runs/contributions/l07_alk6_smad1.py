"""GDF5-bound BMPR1B supplies the existing phospho-SMAD1 pool.

OPM-O00238-Q15797, PMID 9136927 supports direct type I receptor
phosphorylation of SMAD1. Select the GDF5 receptor cohort of
l09_bmpr1b (human smooth muscle, PMID 16716349). Treat SMAD1 and
SMAD5 as alternatives within a grouped response, without inferring
relative preference. BMPR2 priming is implicit as in receptor capture.

Compare SMAD4 and CBP partition at equal GDF5 and different SMAD1
inputs. The occupied receptor persists through both transfers. Each
activated SMAD1 contributes one chain and two phosphates, including
two chains per mixed SMAD1/4 assembly. Use the existing BMP2/BMP9
SMAD1 access rule without adding another substrate allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_sostdc1 import smad1, smad1_p
from runs.contributions.l09_bmpr1b import engaged, atp_c, adp_c


class Alk6SmadOne(Component):
    source = (
        "Assume two available ALK6 chains per receptor unit at 0.5/T "
        "each at unit ATP and SMAD1, matching the SMAD5 branch. "
        "Linear low-substrate approximation before kinase saturation."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=activity * kinase * resting * atp,
                   per_cycle=[move(1, resting, marked), move(2, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    Alk6SmadOne(kinase=engaged, resting=smad1, marked=smad1_p, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {}
