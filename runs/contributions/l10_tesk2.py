"""Q96S53. PMID 11418599 supports TESK2-dependent Ser3 modification
and predominantly nuclear localization in transfected human cells.
PMID 22623727 supports cofilin shuttling. In a TESK2-positive context
assume a rapidly exchanging fraction encounters nuclear kinase and
modified cofilin returns to the pool recovered by SSH1. Use the same
nucleocytosolic adenylate convention as CDK4. No claim of measured
Ser3-specific transport or human nuclear phosphorylation rates.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearCofilinMark(Component):
    source = (
        "Assume one tenth of free cofilin accessible during rapid "
        "exchange. Borrow TESK1 1/T hazard at unit enzyme and ATP. "
        "Retain cofilin count and one phosphate per ATP spent. "
        "No sustained sequestration during the pulse."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    accessible = parameter(0.1, within=(0, 1))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * accessible * free * atp,
        per_cycle=[move(1, free, marked), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_tesk2", U)
parts: tuple[Component, ...] = (
    NuclearCofilinMark(enzyme=active, free=cofilin, marked=marked, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional nuclear TESK2 pulse."),
    degradation(active, 0.1 / T, source="Borrow NRK mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
