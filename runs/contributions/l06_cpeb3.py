"""Basal neuronal CPEB3 and GluA2-containing cargo.

Q8NE35, PMC1618119 mammalian neuronal GluR2 3' UTR binding and
translation assays. Assume the repression direction applies to human
GRIA2. Only the unoccupied template initiates. Count one 3' site per
stable message with already engaged ribosomes allowed to finish.
Exclude activity-dependent switching. Translation completion includes
ER insertion and folding with implicit translocation capacity.

Resolve a 2:2 GluA1/GluA2 cohort via heterodimer pairing. Count one
edited GluA2 per dimer, two per newly formed l12_rab39b cargo. Accessible
tails and this stoichiometry are assumptions for this selected subset.
GluA1 input is unassembled ER protein, separate from surface homomers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rab39b import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UtrOccupancy(CapPartner):
    source = "Reuse 2/(U T) encounter and 0.5/T release at the GRIA2 3' site, without cap binding."


class ReceptorAssembly(Component):
    source = (
        "Assume productive 1 T encounters at unit inputs, as for PICK1 "
        "selection. Pool any configurational factor in dimer pairing."
    )
    a1: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    associate = cycle(rate=binding * a1 * a2,
                      per_cycle=[spend(1, a1), spend(1, a2), form(1, dimer)])
    assemble = cycle(rate=binding * dimer * dimer,
                     per_cycle=[spend(2, dimer), form(1, channel)], publish_extent=True)


message, repressor, held, engaged, a1, a2, dimer = (
    cell.stock(cytosol, key, U) for key in (
        "gria2_message", "basal_cpeb3", "cpeb3_gria2", "gria2_engaged",
        "er_glua1_chain", "er_glua2_chain", "er_glua1_glua2_dimer",
    )
)
parts: tuple[Component, ...] = (
    UtrOccupancy(cap=message, partner=repressor, occupied=held),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=a2).named("translate_gria2"),
    ReceptorAssembly(a1=a1, a2=a2, dimer=dimer, channel=er).named("cpeb3_receptorassembly"),
    Access(pool=repressor).named("cpeb3_access"),
    synthesis(repressor, 0 * U / T, source="Optional basal neuronal fraction."),
    degradation(repressor, 0.05 / T, source="Borrow free LARP1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, repressor, held, engaged, a1, a2, dimer)}
