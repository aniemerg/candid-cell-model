'Human Complex Portal CPX-9022, complex-9606.tsv line 1556. PA28-gamma double-capped 20S proteasome complex. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME3 P61289 x14, PSMB7 Q99436 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33526472, 35858375, 35714770, 32935661, 35892577.'

# One PA28-gamma heptamer caps the free end of a singly capped nuclear core. Both caps stay on
# during processing of one unbound p21. Peptide amounts use p21 equivalents.
# Assume a constitutive 20S in each idle singly capped unit. Allow either cap to leave only
# when idle. The free p21 route follows the REG-gamma and 20S evidence in Mol Cell 2007, PII
# S1097276507003292. Activity in the double-capped state and all rate differences from the
# single-cap state are assumptions. No ATP cost or ubiquitin requirement is assigned for direct
# p21 capture.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_psme3 import capped as single
from runs.contributions.l09_psme3 import client, products
from runs.contributions.l09_psme3 import ring as ring
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_turnover import Capture, Process
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus


class Contact(Component):
    source = 'Human Complex Portal CPX-9022, complex-9606.tsv line 1556. PA28-gamma double-capped 20S proteasome complex. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME3 P61289 x14, PSMB7 Q99436 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 33526472, 35858375, 35714770, 32935661, 35892577. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=2 * off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(nucleus, "cpx_9022_complete", U)
busy = cell.stock(nucleus, "cpx_9022_p21", U)
parts: tuple[Component, ...] = (
    Access(pool=complete).named("cpx_9022_complete_access"),
    Contact(left=single, right=ring, joined=complete).named("cpx_9022_complete_contact"),
    Capture(protein=client, free=complete, bound=busy, eligibility=1,
            encounter=0.3 / (U * T)).named("cpx_9022_capture"),
    Process(bound=busy, free=complete, products=products,
            completion=0.2 / T).named("cpx_9022_processing"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
    busy: 0 * U,
}
