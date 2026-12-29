"""OmniPath P01133-P16144. PMID 20870721, EGF response of
keratinocytes. Resolve ERK and RSK downstream of the stimulus.
Select accessible, laminin-332-ligated alpha6beta4 before plectin
engagement. All states retain integrin and laminin. Plectin can
enter the existing hemidesmosomal linkage after reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_hemidesmosome import ligated
from runs.contributions.l06_rsk_riok2 import erk, rsk, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailMarking(Component):
    source = (
        "Assume ERK2 S1356 transfer precedes RSK S1364 transfer. "
        "Borrow l06_rsk_riok2 effective RSK response and transfer scale. "
        "Model reduced binding as a refractory period until excess "
        "phosphatases reset the tail. Assume 1 T for a single mark "
        "and 2 T for both, with ligand retained during this delay."
    )
    ligated: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    rsk: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=activity * erk * ligated * atp,
                  per_cycle=[move(1, ligated, first), move(1, atp, adp)])
    second = cycle(rate=activity * rsk * erk / (0.1 * U + erk) * first * atp,
                   per_cycle=[move(1, first, both), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=reset * first, per_cycle=[move(1, first, ligated), form(1, pi)])
    restore = cycle(rate=reset * both / 2, per_cycle=[move(1, both, ligated), form(2, pi)])


first = cell.stock(cytosol, "laminin332_itgb4_s1356p", U)
both = cell.stock(cytosol, "laminin332_itgb4_s1356p_s1364p", U)
parts: tuple[Component, ...] = (
    TailMarking(ligated=ligated, first=first, both=both, erk=erk, rsk=rsk,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=ligated).named("itgb4_plectin_access"),
    Access(pool=first).named("itgb4_s1356p_access"),
)
start: dict[Stock, Quantity] = {first: 0 * U, both: 0 * U}
