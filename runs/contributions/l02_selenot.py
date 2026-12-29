"""P62341, PMID 28928140. Pituitary-cell work links SELENOT to
KCP2-containing OST-A integrity and POMC glycosylation. Model a
conditional endocrine subset with one SELENOT per preassembled
partner set. Stoichiometry and ordering are assumed. Assign no
direct NADPH turnover from the inferred reductase annotation.
The assembled enzyme enters existing translocon recruitment and
its loss remains in l06_osta. Count SELENOT also in occupied forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_osta import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndocrineOstAssembly(Component):
    source = (
        "Assume rapid 1/T capture at unit partner compared with the "
        "20 T free OST-A lifetime. Keep intact assemblies together "
        "through cargo release. Permit two free SELENOT pools per T."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(subunit, capacity=limit * subunit, grant=proportional)
    assemble = cycle(rate=association * subunit * partners,
                     per_cycle=[move(1, partners, assembled), spend(1, subunit)],
                     publish_extent=True)


subunit = cell.stock(cytosol, "er_mature_selenot", U)
partners = cell.stock(cytosol, "er_kcp2_osta_partner_sets", U)
parts: tuple[Component, ...] = (
    EndocrineOstAssembly(subunit=subunit, partners=partners, assembled=active),
    synthesis(subunit, 0 * U / T, source="Optional endocrine pulse of mature SELENOT."),
    degradation(subunit, 0.05 / T, source="Borrow free OST-A mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {subunit: 0 * U, partners: 0 * U}
