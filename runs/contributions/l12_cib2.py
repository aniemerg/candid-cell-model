"""O75838. doi:10.1038/s42003-025-07761-1 resolves CIB2 contacts
with cytosolic TMC1 regions and divalent ion binding. Use the TMC1
dimer model of Pan et al. Neuron S0896627318306317. Assume one
CIB2 per protomer, both acquired before TOMT transit. Supply folded
CIB2 with permissive divalent occupancy, without fixing metal identity
from crystallization conditions or assigning calcium-dependent gating.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_tomt import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HairCellAssembly(Component):
    source = (
        "Two independent capture opportunities with assumed 1 T "
        "encounters at unit CIB2 and 2 T initial residence. Retain "
        "both subunits after completion through channel retirement. "
        "Treat other accessory subunits as already present."
    )
    dimer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=2 * on * dimer * partner,
                  per_cycle=[move(1, dimer, partial), spend(1, partner)])
    release = cycle(rate=off * partial,
                    per_cycle=[move(1, partial, dimer), form(1, partner)])
    second = cycle(rate=on * partial * partner,
                   per_cycle=[move(1, partial, ready), spend(1, partner)], publish_extent=True)


dimer = cell.stock(cytosol, "somatic_tmc1_without_cib2", U)
partner = cell.stock(cytosol, "folded_cib2", U)
partial = cell.stock(cytosol, "somatic_tmc1_one_cib2", U)
parts: tuple[Component, ...] = (
    Access(pool=partner).named("cib2_access"),
    Access(pool=partial).named("tmc1_one_cib2_access"),
    HairCellAssembly(dimer=dimer, partner=partner, partial=partial, ready=cargo),
)
# Replace preloaded cargo with dimers. At matched TOMT and positive
# drive compare PMCA2 ATP use. Count one CIB2 in partial and two per
# cargo, closed, open and subsequently retired channel.
start: dict[Stock, Quantity] = {dimer: 0 * U, partner: 0 * U, partial: 0 * U}
