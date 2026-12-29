"""Q7Z2Y5, PMID 12837278. COS7 actin redistribution and HEK293T
immunoprecipitate activity motivate an optional NRK-dependent Ser3
transfer independent of LIMK1. Treat active NRK as an effective
kinase complex. The assay does not establish purified human kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PerinuclearMark(Component):
    source = (
        "Assume rapid cofilin mixing with a perinuclear active cohort. "
        "Choose 1 U apparent substrate half-scale and match TESK1 at "
        "unit substrate, ATP and kinase. Buffer Mg and protons. "
        "l12_limk1 limits shared substrate and l12_ssh1 restores it."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * atp * free / (half + free),
                   per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "perinuclear_active_nrk", U)
reaction = PerinuclearMark(kinase=active, free=cofilin, marked=marked, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional NRK-positive pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active lifetime."),
)
# Free plus marked remains fixed. Each transfer competes with filament return.
start: dict[Stock, Quantity] = {active: 0 * U}
