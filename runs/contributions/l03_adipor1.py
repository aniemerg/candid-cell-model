"""R03 Q96A54 598026-28 (IDA). doi:10.1038/nature08991 reports
AdipoR1-dependent extracellular Ca influx upstream of CaMKK and AMPK in
myocytes and mouse muscle. Borrow pathway order for a human muscle-like
pulse. The downstream pore is implicit, not assigned to ADIPOR1 itself.
Treat one ligand unit as one binding-competent adiponectin assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ampk import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdiponectinResponse(Component):
    source = (
        "Q96A54. Assume reversible occupancy of a stable receptor pulse, "
        "one T association time at unit ligand, and Ca entry half the "
        "illustrative cardiac L-channel rate per occupied site."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, occupied)])
    dissociate = cycle(rate=release * occupied,
                       per_cycle=[spend(1, occupied), form(1, receptor), form(1, ligand)])
    entry = flow(source=outside, target=inside, rate=permeability * occupied * outside,
                 publish_total=True)


class CalciumAMPKRecovery(Component):
    source = (
        "Assume rapid calmodulin activation of available CaMKK2 with "
        "half response at 1 U Ca. Map to the existing alpha1 beta1 gamma2 "
        "AMPK pool. At unit ATP, kinase and calcium, match 0.5/T decay. "
        "Share inactive substrate with degradation under a 2/T ceiling."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(target, capacity=limit * target, grant=proportional)
    recover = cycle(rate=activity * kinase * signal / (signal + 1 * U) * target * atp,
                    per_cycle=[spend(1, target), spend(1, atp), form(1, product), form(1, adp)],
                    publish_extent=True)


free = cell.stock(cytosol, "surface_adipor1", U)
ligand = cell.stock(cytosol, "adiponectin_outside", U)
bound = cell.stock(cytosol, "adiponectin_adipor1", U)
camkk2 = cell.stock(cytosol, "available_camkk2", U)
response = AdiponectinResponse(receptor=free, ligand=ligand, occupied=bound, outside=bath, inside=calcium)
recovery = CalciumAMPKRecovery(kinase=camkk2, signal=calcium, target=inactive,
                               product=active, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    response, recovery,
    synthesis(camkk2, 0.1 * U / T, source="Assumed steady competent kinase supply."),
    degradation(camkk2, 0.1 / T, source="Borrow illustrative AMPK lifetime of 10 T."),
)
# No extracellular hormone pulse initially. Other Ca inputs can also activate CaMKK2.
start: dict[Stock, Quantity] = {free: 1 * U, ligand: 0 * U, bound: 0 * U, camkk2: 1 * U}
