"""Reactome R-HSA-9982764, cytosolic DNAAF1 and CFAP298 (C21orf59).

doi:10.1371/journal.pgen.1010374 supports cytoplasmic dynein preassembly
by the algal homolog FBB18 independently of the R2TP complex. Treat
the association in the human event as a transient cytoplasmic cohort
distinct from the basal visit of l12_dnaaf1. Occupancy competition is
a hypothesis about localization, not exclusion at a shared interface.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnaaf1 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssemblyEncounter(Component):
    source = (
        "One available factor equivalent each per encounter. Assume "
        "exchange on the same 1 T timescale as basal visits. At 1 U "
        "CFAP298 choose capture equal to dissociation. Return both "
        "partners before recruitment to IFT88-bearing sites."
    )
    dnaaf1: Stock = reads_amount(U)
    cfap298: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(dnaaf1, capacity=ceiling * dnaaf1, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * dnaaf1 * cfap298,
                 per_cycle=[spend(1, dnaaf1), spend(1, cfap298), form(1, pair)])
    depart = cycle(rate=release * pair, publish_extent=True,
                   per_cycle=[spend(1, pair), form(1, dnaaf1), form(1, cfap298)])


cfap298 = cell.stock(cytosol, "free_cfap298", U)
pair = cell.stock(cytosol, "dnaaf1_cfap298", U)
binding = AssemblyEncounter(dnaaf1=factor, cfap298=cfap298, pair=pair)
parts: tuple[Component, ...] = (binding,)
# Compare basal visits with and without CFAP298 during a motile pulse.
# Free DNAAF1 + pair + basal engaged is fixed across the two encounters.
start: dict[Stock, Quantity] = {cfap298: 0 * U, pair: 0 * U}
