"""MAR01768 and MAR01769. Compare matrix THCA and DHCA formation at fixed classical
precursor as a terminally hydroxylated C27 ketone pulse competes
for both AKRs. Count two cytosolic NADPH per reduced ring and only two
remaining matrix oxidation steps before the C27 acid. No second charge
for terminal hydroxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_akr1d1 import tetrol_27, reduced_27
from runs.contributions.l06_cyp27a1 import alcohol
from runs.contributions.l06_dhca_supply import alcohol as dhca_alcohol


class SterolHandoff(Component):
    source = (
        "Q02318 PMID 12077124. Assume compatible 25R alcohol "
        "and effective delivery to CYP27A1 at 1/T, matching its "
        "turnover scale. Transport machinery unresolved, net entry "
        "only under matrix trapping."
    )
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    entry = parameter(1/T, nonnegative=True)
    deliver = flow(source=cyt, target=local, rate=entry * cyt, publish_total=True)


parts: tuple[Component, ...] = (
    SterolHandoff(cyt=tetrol_27, local=alcohol).named("thca_alcohol_delivery"),
    SterolHandoff(cyt=reduced_27, local=dhca_alcohol).named("dhca_alcohol_delivery"),
)
start: dict[Stock, Quantity] = {}
