"""MAR04440. Select MTHFD2L Q9H903 with NAD(H), Mg and
phosphate permissive as in l02_mthfd2l. That component owns
oxidation, cyclohydrolysis and protein renewal. Return the
intermediate before ring opening. No additional folate supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_mthfd2l import active, methenyl, methylene, nad, nadh
from runs.contributions.l09_turnover import Access


class MethenylReduction(Component):
    source = (
        "PMID 24733394 mammalian dual cofactor activity. Assume "
        "a symmetric dilute coefficient of 1/(U² T) as a neutral "
        "comparison, without a measured equilibrium constant. Buffer H+."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(rate=activity * enzyme * acceptor * donor,
                    per_cycle=[move(1, acceptor, product), move(1, donor, spent)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    MethenylReduction(enzyme=active, acceptor=methenyl, donor=nadh, product=methylene, spent=nad),
    Access(pool=methenyl).named("matrix_methenyl_access"),
)
# At equal initial C1 vary NADH. Each return diverts one
# methenyl group from formyl-THF supply for initiator tRNA and
# restores a methylene group for serine or wobble modification.
start: dict[Stock, Quantity] = {}
