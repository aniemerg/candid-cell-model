'Human Complex Portal CPX-5151, complex-9606.tsv line 530. AP-4 Adaptor complex. AP4M1 O00189 x1, AP4E1 Q9UPM8 x1, AP4S1 Q9Y587 x1, AP4B1 Q9Y6B7 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23167973, 10436028, 10611976.'

# Assume complementary AP-4 pairs join before recruitment of a mature tetramer to the reusable
# pool. PMIDs 20230749 and 32073997 motivate shared APP sorting and HOOK1-dependent
# trafficking. ARF1 engagement, cargo transit and adaptor reuse remain with those routes.
# Niu et al., 2022, doi:10.15252/msb.202210947, EV2 Tab3 rows 10468 and 10140 (CC BY 4.0).
# Median whole-cell AP4B1 and AP4E1 estimates in three primary human hepatocyte samples were
# 8210 and 9552 copies. A diploid ruler and whole-cell totals cannot establish free amounts.
# Use 10000 copies per U as a local scale and the same assumed accessible fraction for these
# two chains. No abundance constraint is transferred to the smaller subunits.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume 0.5 of the median whole-cell estimates can enter. Set input of those chains equal to
# initial free loss in the absence of assembly. Use independent placeholders for the other two
# chains.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_ap4_app import free as destination
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-5151, complex-9606.tsv line 530. AP-4 Adaptor complex. AP4M1 O00189 x1, AP4E1 Q9UPM8 x1, AP4S1 Q9Y587 x1, AP4B1 Q9Y6B7 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 23167973, 10436028, 10611976. Reversible bookkeeping contacts, assumed rates in U and T.'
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
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Commitment(Component):
    source = 'Niu et al., 2022, doi:10.15252/msb.202210947, EV2 Tab3 rows 10468 and 10140 (CC BY 4.0). Median whole-cell AP4B1 and AP4E1 estimates in three primary human hepatocyte samples were 8210 and 9552 copies. A diploid ruler and whole-cell totals cannot establish free amounts. Use 10000 copies per U as a local scale and the same assumed accessible fraction for these two chains. No abundance constraint is transferred to the smaller subunits.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    dispatch = parameter(0.1 / T, nonnegative=True)
    commit = cycle(
        rate=dispatch * precursor,
        per_cycle=[spend(1, precursor), form(1, competent)], publish_extent=True,
    )


ap4b1 = cell.stock(cytosol, "free_ap4b1", U)
ap4m1 = cell.stock(cytosol, "free_ap4m1", U)
ap4e1 = cell.stock(cytosol, "free_ap4e1", U)
ap4s1 = cell.stock(cytosol, "free_ap4s1", U)
beta_mu = cell.stock(cytosol, "cpx_5151_beta_mu", U)
epsilon_sigma = cell.stock(cytosol, "cpx_5151_epsilon_sigma", U)
complete = cell.stock(cytosol, "cpx_5151_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=ap4b1).named("cpx_5151_ap4b1_access"),
    synthesis(ap4b1, 0.020525 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap4b1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap4m1).named("cpx_5151_ap4m1_access"),
    synthesis(ap4m1, 0.025 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap4m1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap4e1).named("cpx_5151_ap4e1_access"),
    synthesis(ap4e1, 0.023880000000000002 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap4e1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap4s1).named("cpx_5151_ap4s1_access"),
    synthesis(ap4s1, 0.025 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap4s1, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=beta_mu).named("cpx_5151_beta_mu_access"),
    Contact(left=ap4b1, right=ap4m1, joined=beta_mu).named("cpx_5151_beta_mu_contact"),
    Access(pool=epsilon_sigma).named("cpx_5151_epsilon_sigma_access"),
    Contact(left=ap4e1, right=ap4s1, joined=epsilon_sigma).named("cpx_5151_epsilon_sigma_contact"),
    Access(pool=complete).named("cpx_5151_complete_access"),
    Contact(left=beta_mu, right=epsilon_sigma, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_5151_complete_contact"),
    Commitment(precursor=complete, competent=destination).named("cpx_5151_commit"),
)
start: dict[Stock, Quantity] = {
    ap4b1: 0.4105 * U,
    ap4m1: 0.5 * U,
    ap4e1: 0.4776 * U,
    ap4s1: 0.5 * U,
    beta_mu: 0 * U,
    epsilon_sigma: 0 * U,
    complete: 0 * U,
}
