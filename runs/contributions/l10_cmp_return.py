"""MAR04024 RHEA:11603. Keep l11_nt5c3a.charge as sole forward
CMP reaction. Compare NDP kinase CTP supply and NT5C3A cytidine
release at fixed CDP with rising ADP. Net CMP phosphorylation is
forward extent minus recovery. Conserve cytidine, adenylate and
total nucleotide phosphates across the two directions.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions.l11_nt5c3a import charge, cmpk1, cytosolic_cmp, cdp, atp_c, adp_c


class CytidylateReturn(Component):
    source = (
        "P30085 human UMP-CMP kinase. Assume dilute reversible transfer "
        "with unit equilibrium ratio at buffered Mg as for the matched "
        "dATP pair in l05_cmp_datp. Borrow the forward 1/(U² T) scale "
        "directly. Retain existing active fraction and lifetime."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    reverse_weight = parameter(1, nonnegative=True)
    recover = cycle(rate=reverse_weight * charge.activity * enzyme * donor * low,
                    per_cycle=[move(1, donor, spent), move(1, low, high)], publish_extent=True)


parts: tuple[Component, ...] = (
    CytidylateReturn(enzyme=cmpk1, donor=cdp, spent=cytosolic_cmp, low=adp_c, high=atp_c),
)
start: dict[Stock, Quantity] = {}
