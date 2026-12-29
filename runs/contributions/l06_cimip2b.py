"""Compare IFT74 direct repair at fixed vacancy and delivery with and
without CIMIP2B. Count delivered, assembling and both cumulative repair
extents for incoming tubulin. Free + assembling + retained counts CIMIP2B.
Exposed + protected + retired stays fixed for SAXO1 and beat demand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import cargo
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_saxo1 import exposed, lost
from runs.nuclear_inventory import cell


class InnerDoubletAssembly(Component):
    source = (
        "A8MTA8 GO:0005879, human UniProt A8MTA8 dynein-decorated "
        "doublet localization. Hypothesis for growing motile cilia only. "
        "An open repair site can transiently hold one track equivalent "
        "of cargo with its matching inner protein complement. This is a "
        "nucleation delay, no soluble dimer affinity or stoichiometry "
        "inferred. Borrow IFT74 repair scale and 1 T closure at unit vacancy. "
        "Assume 2/T access and 1/T abort. Retain protein in shed fragments."
    )
    delivered: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    abort = parameter(1 / T, nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    supply = share(delivered, capacity=ceiling * delivered, grant=proportional)
    sites = share(vacancy, capacity=ceiling * vacancy, grant=proportional)
    stage = cycle(rate=capture * delivered * vacancy * free,
                  per_cycle=[spend(1, delivered), move(1, free, intermediate)])
    release = cycle(rate=abort * intermediate,
                    per_cycle=[form(1, delivered), move(1, intermediate, free)])
    repair = cycle(rate=finish * intermediate * vacancy,
                   per_cycle=[move(1, vacancy, intact), move(1, intermediate, retained)],
                   publish_extent=True)


free = cell.stock(cilium, "free_cimip2b", U)
staged = cell.stock(cilium, "cimip2b_staged_tubulin", U)
retained = cell.stock(cilium, "doublet_cimip2b", U)
parts: tuple[Component, ...] = (
    InnerDoubletAssembly(delivered=cargo, free=free, intermediate=staged,
                         retained=retained, vacancy=lost, intact=exposed),
)
start: dict[Stock, Quantity] = {free: 0 * U, staged: 0 * U, retained: 0 * U}
