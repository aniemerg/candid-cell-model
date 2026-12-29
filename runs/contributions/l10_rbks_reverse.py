"""Human-GEM 2.2 MAR04350. Supply the reverse of l01_rbks.route.capture.

Keep its active sites, buffered proton and Mg pools, and Pi activation
(PMID 17585908). ADP and R5P jointly support ATP and free ribose formation,
competing with PRPS1, PGM2 and RPIA. One pentose and one adenylate on
each side. In the dilute limit and before allocation, net phosphorylation
vanishes at [R5P][ADP]/([ribose][ATP]) = 850 for matched unit scaling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_rbks import rbks, ribose
from runs.contributions.l05_adprm import r5p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c


class RiboseReturn(Component):
    source = (
        "Assume the equilibrium bias of primary alcohol phosphorylation by "
        "hexokinase (Garrett & Grisham, Biochemistry §19.3 eq 19.4, 25 C, "
        "K=850). This is a proxy, no human RBKS equilibrium measurement. "
        "Divide the l01_rbks default forward coefficient by that ratio."
    )
    enzyme: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    reverse = parameter(1 / (850 * U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recover = cycle(
        rate=reverse * enzyme * pentose * adp * pi / (half + pi),
        per_cycle=[move(1, pentose, sugar), move(1, adp, atp)],
        publish_extent=True,
    )


reaction = RiboseReturn(enzyme=rbks, pentose=r5p, sugar=ribose, pi=phosphate_c, adp=adp_c, atp=atp_c)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {}
