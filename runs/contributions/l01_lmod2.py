"""Compare cardiac thin unit delivery at fixed ATP-ACTC1 and troponin.

Each intermediate holds one ATP-bound cardiac monomer and one
LMOD2. Completion adds three ADP-Pi subunits to l01_actc1, leaving
phosphate release to that module and ATP exchange to l12_cfl2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_actc1 import monomer, immature
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacEncounter(SkaPairing):
    source = (
        "Q6P5Q4 PMID 18403713 leiomodin nucleation in muscle. Resolve "
        "the first bound actin with assumed 1/(U T) encounter and "
        "0.5/T escape, matching ACTC1 growth and aging timescales."
    )


class CardiacSeed(Component):
    source = (
        "Assume a trimer nucleus with two remaining monomers recruited "
        "cooperatively, 1/(U^2 T) at low occupancy. Immediate LMOD2 "
        "release. Hold tropomyosin stimulation implicit at reference level."
    )
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    finish = cycle(rate=activity * bound * substrate * substrate,
                   per_cycle=[spend(1, bound), spend(2, substrate), form(1, factor),
                              form(3, polymer)], publish_extent=True)


free = cell.stock(cytosol, "available_lmod2", U)
bound = cell.stock(cytosol, "lmod2_atp_actc1", U)
parts: tuple[Component, ...] = (
    CardiacEncounter(first=free, second=monomer, pair=bound),
    CardiacSeed(bound=bound, substrate=monomer, factor=free, polymer=immature),
    Access(pool=monomer).named("atp_actc1_access"),
    Access(pool=free).named("lmod2_access"),
    Access(pool=bound).named("lmod2_actc1_access"),
    synthesis(free, 0 * U / T, source="Optional cardiac LMOD2 pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime like skeletal LMOD3."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
