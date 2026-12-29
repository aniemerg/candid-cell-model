"""Q96I36 PMID 23260140, PMC5331208. Track newly translated COX1
at the inner membrane, indexed under matrix as in l03_timm23_sort.
COX14 and COA3 engage before imported COX4. Use the completed protein
pool so ribosome pausing and nascent-chain feedback are unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_timm23_sort import co1, inserted, extra, first
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MitracHandoff(Component):
    source = (
        "Assume one COX14:COA3 opportunity per COX1 and unit-input "
        "1 T steps as for COX18. Free COX1 remains available to AFG3L2 "
        "and lumped assembly. Pool later chaperone release at handoff "
        "into the same COX1 module with COX5A-containing partners."
    )
    site: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    available = share(site, capacity=limit * site, grant=proportional)
    allocation = share(partners, capacity=limit * partners, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * client * site,
                 per_cycle=[move(1, client, held), spend(1, site)])
    recruit = cycle(rate=join * held * imported,
                    per_cycle=[move(1, held, paired), spend(1, imported)])
    release = cycle(rate=transfer * paired * partners,
                    per_cycle=[move(1, paired, product), spend(1, partners), form(1, site)],
                    publish_extent=True)


free, held, paired = (
    cell.stock(matrix, name, U) for name in (
        "mitrac_cox14_coa3", "mitrac_cox14_coa3_co1", "mitrac_cox14_coa3_co1_cox4i1",
    )
)
parts: tuple[Component, ...] = (
    MitracHandoff(site=free, client=co1, held=held, imported=inserted,
                  paired=paired, partners=extra, product=first),
    synthesis(free, 0.05 * U / T, source="Assume unit steady availability before client arrival."),
    degradation(free, 0.05 / T, source="Borrow HIGD2A 20 T lifetime while free."),
)
# Vary COX4I1 delivery at fixed COX1 translation. Compare AFG3L2
# capture and PET100 precursor production. Both complexes hold one
# COX1 and one site, paired also holds one imported COX4I1.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U, paired: 0 * U}
