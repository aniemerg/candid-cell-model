"""Reactome 99 R-HSA-9969495. Cytosolic DNAAF11:ZMYND10 recruitment
to FKBP8 and an HSP90 dimer. PMC6044906, airway-cell and mouse work,
supports a transient chaperone relay. The event represents co-occupancy
during handoff, not a stable terminal complex. Choose HSP90AA1 from
the existing free cohort as an illustrative isoform. No PAQosome use.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_fkbp8 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyneinHandoff(Component):
    source = (
        "Use fully occupied dimers supplied by l12_fkbp8 "
        "and one preformed DNAAF11:ZMYND10 pair per encounter. Assume 1 T "
        "encounter and residence at unit inputs. Only mobile HSP90AA1 "
        "undergoes FBXL6 tagging and retirement. Hydrolysis competes in l12_hsp90."
    )
    paired: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    separation = parameter(1 / T, nonnegative=True)
    join = cycle(rate=capture * paired * loaded,
                 per_cycle=[spend(1, paired), move(1, loaded, relay)], publish_extent=True)
    split = cycle(rate=separation * relay,
                  per_cycle=[form(1, paired), move(1, relay, loaded)])


paired = cell.stock(cytosol, "dnaaf11_zmynd10", U)
relay = cell.stock(cytosol, "dnaaf11_zmynd10_hsp90_fkbp8", U)
handoff = DyneinHandoff(paired=paired, loaded=loaded, relay=relay)
parts: tuple[Component, ...] = (handoff,)
# Add FKBP8 and paired factors only for a motile-cilia assembly pulse.
# Include twice relay in both HSP90 and FKBP8 balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (paired, relay)}
