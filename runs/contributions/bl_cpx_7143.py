'Human Complex Portal CPX-7143, complex-9606.tsv line 1054. ESCRT-0 complex, STAM2 variant. HGS O14964 x1, STAM2 O75886 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19278655.'

# ESCRT-0 with STAM2 is inferred by paralogy with CPX-2825. R-HSA-917726 and PMID 19278655
# motivate the assembly. Treat endosomal HGS as exchangeable with its implicit STAM complement,
# restricting the explicit STAM2 branch to HGS outside committed complexes.
# Assume this variant can direct the same endosomal CDH1 into its internal lysosomal cohort as
# l09_cdh1_lysosome. No second ubiquitin charge or proteolysis. While paired, HGS is
# unavailable for other sorting routes and STAM2 cannot bind UBQLN2. Relative CDH1 sorting
# activity is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_cdh1_lysosome import arrived, internal
from runs.contributions.l09_cdh1_lysosome import hrs as hrs
from runs.contributions.l09_turnover import Access
from runs.contributions.partner_stam2 import free as stam2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-7143, complex-9606.tsv line 1054. ESCRT-0 complex, STAM2 variant. HGS O14964 x1, STAM2 O75886 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19278655. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Handoff(Component):
    source = 'Assume this variant can direct the same endosomal CDH1 into its internal lysosomal cohort as l09_cdh1_lysosome. No second ubiquitin charge or proteolysis. While paired, HGS is unavailable for other sorting routes and STAM2 cannot bind UBQLN2. Relative CDH1 sorting activity is assumed.'
    pair: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    lysosomal: Stock = reads_amount(U)
    sorting = parameter(0.08 / (U * T), nonnegative=True)
    dispatch = cycle(rate=sorting * pair * tagged,
                     per_cycle=[spend(1, tagged), form(1, lysosomal)], publish_extent=True)


complete = cell.stock(cytosol, "cpx_7143_complete", U)
parts: tuple[Component, ...] = (
    Contact(left=hrs, right=stam2, joined=complete).named("cpx_7143_complete_contact"),
    Handoff(pair=complete, tagged=arrived, lysosomal=internal).named("cpx_7143_handoff"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
