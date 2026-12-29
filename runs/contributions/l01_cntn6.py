"""PMID 15082708. NB-3/Notch1 interaction and intracellular
domain translocation in rodent neural cells. Test a corresponding
human precursor pulse with Delta processing disabled. Compare
APH1A input as a function of exposed axonal CNTN6. Deltex1 output
and differentiation remain unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import surface, adam10, shed, stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ContactinProcessing(Component):
    source = (
        "Assume access to the existing ADAM10 and gamma-secretase route "
        "before intracellular domain release. Protease identity for this "
        "ligand is provisional. Borrow Jagged 1 T unit capture and S2 "
        "event and 2 T residence. Return the GPI contact after shedding "
        "without assuming trans-endocytosis by the axon."
    )
    site: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=capture * site * receptor, per_cycle=[move(1, receptor, bound), spend(1, site)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, site)])
    shed_domain = cycle(rate=cleavage * enzyme * bound,
                        per_cycle=[move(1, bound, remaining), form(1, outside), form(1, site)],
                        publish_extent=True)


site = cell.stock(cytosol, "opposing_cntn6", U)
bound = cell.stock(cytosol, "cntn6_notch1_contact", U)
parts: tuple[Component, ...] = (
    ContactinProcessing(site=site, receptor=surface, bound=bound, enzyme=adam10,
                        outside=shed, remaining=stub),
    Access(pool=bound).named("cntn6_notch1_access"),
)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U}
