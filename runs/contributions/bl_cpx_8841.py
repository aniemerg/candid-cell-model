'Human Complex Portal CPX-8841, complex-9606.tsv line 1514. PA200-20S single-capped proteasome. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME4 Q14997 x1, PSMB7 Q99436 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31473102, 36009043, 27003159, 32134919.'

# PA200 and the PA28 or 19S assemblies compete for uncapped constitutive 20S. Each core
# represents two copies each of PSMA1-7 and PSMB1-7. Only one PA200 is spent per first cap.
# Allow an accessible cytosolic cohort. Assume two equivalent free faces and a single reverse
# event. No ATP cost for attachment. Proteolysis by the capped core, nuclear targeting and
# conversion of other caps remain unresolved.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for PSME4. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_pa28 import core as core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-8841, complex-9606.tsv line 1514. PA200-20S single-capped proteasome. PSMA7 O14818 x2, PSMB1 P20618 x2, PSMA1 P25786 x2, PSMA2 P25787 x2, PSMA3 P25788 x2, PSMA4 P25789 x2, PSMA5 P28066 x2, PSMB4 P28070 x2, PSMB6 P28072 x2, PSMB5 P28074 x2, PSMB3 P49720 x2, PSMB2 P49721 x2, PSMA6 P60900 x2, PSME4 Q14997 x1, PSMB7 Q99436 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31473102, 36009043, 27003159, 32134919. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=2 * on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


psme4 = cell.stock(cytosol, "free_psme4", U)
complete = cell.stock(cytosol, "cpx_8841_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=psme4).named("cpx_8841_psme4_access"),
    synthesis(psme4, 0.03 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(psme4, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=complete).named("cpx_8841_complete_access"),
    Contact(left=core, right=psme4, joined=complete).named("cpx_8841_complete_contact"),
)
start: dict[Stock, Quantity] = {
    psme4: 0.2 * U,
    complete: 0 * U,
}
