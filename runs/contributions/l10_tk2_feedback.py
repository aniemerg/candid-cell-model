"""Matrix dTTP and dCTP hold TK2, closing the salvage loop on its end products.

Reactome R-HSA-109759, mitochondrial matrix, TK2 O00142. l05_tk2
and l03_tk2_du carry the thymidine, deoxycytidine and deoxyuridine
transfers and left feedback out. PMID 1597187, enzyme purified from
human and other mammalian tissues: TK2 is feedback inhibited by both
end products, dCTP and dTTP. dTTP was crosslinked directly to the
monomer, each effector blocked labeling by the other, and the
phosphate donor ATP blocked labeling with dTTP.

Limits. Besides nucleoside and ATP, the free share of TK2, set by
matrix dTTP and dCTP against ATP. Next uses. dTMP and dCMP made by
TK2 are raised to the triphosphates by the matrix kinases and
SLC25A33 exchange. As those pools fill they hold TK2 and all three
salvage transfers slow together, sparing ATP. POLG use of dCTP or
export of dTTP releases the enzyme. A fall in matrix ATP weakens
competition at the donor site and deepens the hold.

One enzyme and one triphosphate per held unit, so each held unit
is withheld from the deoxynucleotide pool as well. Held TK2 retires
at the free rate and returns its nucleotide. Free plus both held
forms is the TK2 total. Compare dTMP output and held TK2 for a
thymidine pulse with 0 and 0.5 U matrix dTTP at 3 and 1 U ATP.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_polg2 import dctp
from runs.contributions.l05_tk2 import active
from runs.contributions.l08_pync1 import local as dttp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class EndProductHold(Component):
    source = (
        "PMID 1597187. Inhibition, mutual exclusion and the ATP effect "
        "are measured in vitro. No inhibition constant is transferred. "
        "Model a dead-end complex of one triphosphate across the "
        "nucleoside and donor sites. Assume 10/(U T) capture divided by "
        "1 + ATP at a 1 U ATP half scale, and 1/T release, which gives "
        "a 0.4 U half point at the default 3 U matrix ATP. Equal "
        "settings for dTTP and dCTP. Retirement of held enzyme at the "
        "0.1/T free rate of l05_tk2 returns the nucleotide. Fragments "
        "leave the inventory as for other losses."
    )
    enzyme: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    association = parameter(10 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    atp_half = parameter(1 * U, within=(0.001, 1000))
    retirement = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * effector / (1 + atp / atp_half),
                 per_cycle=[spend(1, enzyme), spend(1, effector), form(1, held)],
                 publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[spend(1, held), form(1, enzyme), form(1, effector)])
    retire = cycle(rate=retirement * held, per_cycle=[spend(1, held), form(1, effector)])


with_dttp = cell.stock(matrix, "tk2_dttp", U)
with_dctp = cell.stock(matrix, "tk2_dctp", U)
# Free TK2 gets its sharing policy in l05_tk2. Matrix dTTP and dCTP keep
# theirs in l03_dtdp and l08_pync1.
parts: tuple[Component, ...] = (
    EndProductHold(enzyme=active, effector=dttp, held=with_dttp,
                   atp=atp_m).named("l10_tk2_dttp_hold"),
    EndProductHold(enzyme=active, effector=dctp, held=with_dctp,
                   atp=atp_m).named("l10_tk2_dctp_hold"),
    Access(pool=with_dttp).named("l10_tk2_dttp_held_access"),
    Access(pool=with_dctp).named("l10_tk2_dctp_held_access"),
)
start: dict[Stock, Quantity] = {with_dttp: 0 * U, with_dctp: 0 * U}
