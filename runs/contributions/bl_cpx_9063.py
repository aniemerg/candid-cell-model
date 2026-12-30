'Human Complex Portal CPX-9063, complex-9606.tsv line 1558. PA200-20S-PA200 double-capped proteasome complex. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME4 Q14997 x2, PSMB7 Q99436 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 27003159, 31473102, 32134919, 36009043.'

# A second PA200 uses the remaining exposed 20S face and competes with return to bare 20S. Each
# two-cap unit holds one intact core plus two PA200 chains.
# One open face before binding, two equivalent caps after binding. Loss of either cap returns
# the singly capped cohort and one free PA200. The inferred assembly does not establish an
# activity ratio between cap states.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_8841 import complete as single
from runs.contributions.bl_cpx_8841 import psme4 as psme4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-9063, complex-9606.tsv line 1558. PA200-20S-PA200 double-capped proteasome complex. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME4 Q14997 x2, PSMB7 Q99436 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 27003159, 31473102, 32134919, 36009043. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.05 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=2 * off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(cytosol, "cpx_9063_complete", U)
parts: tuple[Component, ...] = (
    Contact(left=single, right=psme4, joined=complete).named("cpx_9063_complete_contact"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
