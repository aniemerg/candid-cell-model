'Human Complex Portal CPX-25786, complex-9606.tsv line 1771. SNARE priming complex STX17-SNAP29-YKT6. YKT6 O15498 x1, SNAP29 O95721 x1, STX17 P56962 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32817423, 29790818, 37848589, 23217709, 38534345.'

# Autophagosomal STX17 and SNAP29 can recruit mature YKT6 ahead of VAMP8 capture. Assume the
# doubly prenylated pool used for the Golgi SNARE route is accessible. YKT6 occupancy also
# excludes VAMP7 binding until release.
# Inferred CPX-25786 and PMID 32817423 motivate VAMP8 displacement of YKT6. Each displacement
# returns one YKT6 and adds one STX17, SNAP29 and VAMP8 set to the existing autophagic fusion
# route. The NSF cycle there retains the set as a unit and pays the ATP cost once.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_25783 import pair as pair
from runs.contributions.l09_phagophore import ready
from runs.contributions.l09_stx7 import vamp8
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ykt6 import double as ykt6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-25786, complex-9606.tsv line 1771. SNARE priming complex STX17-SNAP29-YKT6. YKT6 O15498 x1, SNAP29 O95721 x1, STX17 P56962 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 32817423, 29790818, 37848589, 23217709, 38534345. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Displacement(Component):
    source = 'Inferred CPX-25786 and PMID 32817423 motivate VAMP8 displacement of YKT6. Each displacement returns one YKT6 and adds one STX17, SNAP29 and VAMP8 set to the existing autophagic fusion route. The NSF cycle there retains the set as a unit and pays the ATP cost once.'
    primed: Stock = reads_amount(U)
    replacement: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    fusogenic: Stock = reads_amount(U)
    replacement_rate = parameter(0.12 / (U * T), nonnegative=True)
    substitute = cycle(
        rate=replacement_rate * primed * replacement,
        per_cycle=[spend(1, primed), spend(1, replacement), form(1, released),
                   form(1, fusogenic)], publish_extent=True,
    )


complete = cell.stock(cytosol, "cpx_25786_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_25786_complete_access"),
    Contact(left=pair, right=ykt6, joined=complete).named("cpx_25786_complete_contact"),
    Displacement(primed=complete, replacement=vamp8, released=ykt6,
                 fusogenic=ready).named("cpx_25786_displacement"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
