'Human Complex Portal CPX-5051, complex-9606.tsv line 473. Ubiquitous AP-3 Adaptor complex, sigma3a variant. AP3B1 O00203 x1, AP3D1 O14617 x1, AP3S1 Q92572 x1, AP3M1 Q9Y2T2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19497727, 23247405, 10611976.'

# Assemble ubiquitous AP-3 with AP3S1. Alternative sigma chains compete for one AP3D1 and the
# same AP3B1 and AP3M1 complement. Score each variant before it joins the endosomal AP-3 pool.
# Assume the completed tetramer becomes a reusable sorting site. PMID 25808614, mammary
# epithelial cell imaging and lysosomal zinc, supports AP-3-dependent redistribution of ZnT2.
# The proposed sigma equivalence in that route and the order of assembly are assumptions.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for AP3B1, AP3M1,
# AP3D1, AP3S1. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap3 import sites as destination
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-5051, complex-9606.tsv line 473. Ubiquitous AP-3 Adaptor complex, sigma3a variant. AP3B1 O00203 x1, AP3D1 O14617 x1, AP3S1 Q92572 x1, AP3M1 Q9Y2T2 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19497727, 23247405, 10611976. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class Commitment(Component):
    source = 'Assume the completed tetramer becomes a reusable sorting site. PMID 25808614, mammary epithelial cell imaging and lysosomal zinc, supports AP-3-dependent redistribution of ZnT2. The proposed sigma equivalence in that route and the order of assembly are assumptions.'
    precursor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    dispatch = parameter(0.1 / T, nonnegative=True)
    commit = cycle(
        rate=dispatch * precursor,
        per_cycle=[spend(1, precursor), form(1, competent)], publish_extent=True,
    )


ap3b1 = cell.stock(cytosol, "free_ap3b1", U)
ap3m1 = cell.stock(cytosol, "free_ap3m1", U)
ap3d1 = cell.stock(cytosol, "free_ap3d1", U)
ap3s1 = cell.stock(cytosol, "free_ap3s1", U)
beta_mu = cell.stock(cytosol, "cpx_5051_beta_mu", U)
delta_sigma = cell.stock(cytosol, "cpx_5051_delta_sigma", U)
complete = cell.stock(cytosol, "cpx_5051_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=ap3b1).named("cpx_5051_ap3b1_access"),
    synthesis(ap3b1, 0.1 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap3b1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap3m1).named("cpx_5051_ap3m1_access"),
    synthesis(ap3m1, 0.1 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap3m1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap3d1).named("cpx_5051_ap3d1_access"),
    synthesis(ap3d1, 0.1 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap3d1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=ap3s1).named("cpx_5051_ap3s1_access"),
    synthesis(ap3s1, 0.1 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(ap3s1, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=beta_mu).named("cpx_5051_beta_mu_access"),
    Contact(left=ap3b1, right=ap3m1, joined=beta_mu).named("cpx_5051_beta_mu_contact"),
    Access(pool=delta_sigma).named("cpx_5051_delta_sigma_access"),
    Contact(left=ap3d1, right=ap3s1, joined=delta_sigma).named("cpx_5051_delta_sigma_contact"),
    Access(pool=complete).named("cpx_5051_complete_access"),
    Contact(left=beta_mu, right=delta_sigma, joined=complete,
            on_rate=0.5 / (U * T)).named("cpx_5051_complete_contact"),
    Commitment(precursor=complete, competent=destination).named("cpx_5051_commit"),
)
start: dict[Stock, Quantity] = {
    ap3b1: 0.2 * U,
    ap3m1: 0.2 * U,
    ap3d1: 0.2 * U,
    ap3s1: 0.2 * U,
    beta_mu: 0 * U,
    delta_sigma: 0 * U,
    complete: 0 * U,
}
