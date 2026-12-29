"""CPX-1285 1:1 extracellular nidogen-1 and laminin-221 (CPX-1773).

PMID 7781764, binding comparison of gamma1 and gamma2 laminins, supports
a high-affinity gamma1 site. Borrow the l12_laminin111 retention rates
because 111 and 221 both contain gamma1. Equal accessibility in these
matrices is an assumption. Exclude covalent crosslinking and do not
assign an integrin subtype to a new site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_laminin111 import nidogen
from runs.contributions.l12_laminin221 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenRetention221(Component):
    source = (
        "Assume 1 T recruitment at unit partners and 10 T residence. "
        "Count potential matrix contacts. Each complex retains one "
        "alpha2, beta2 and gamma1 chain and removes one free nidogen "
        "from the shared pool that supplies laminin-111 retention."
    )
    soluble: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    anchor = cycle(rate=association * soluble * linker,
                   per_cycle=[spend(1, soluble), spend(1, linker), form(1, retained)])
    release = cycle(rate=dissociation * retained,
                    per_cycle=[spend(1, retained), form(1, soluble), form(1, linker)])


sites = cell.stock(cytosol, "matrix_cpx1285", U)
retention = NidogenRetention221(soluble=secreted, linker=nidogen, retained=sites)
parts: tuple[Component, ...] = (retention,)
start: dict[Stock, Quantity] = {sites: 0 * U}
