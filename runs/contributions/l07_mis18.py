"""Optional centromere renewal cohort followed to a later mitotic interval.

CPX-3272 Description (ECO:0000353) and roster O43482(2), Q6P0N0(2),
Q9NYP9(4). Count intact Mis18 recruitment sets. Human HJURP-dependent
Mis18 removal (Mol Cell, S1097276516001234) motivates a single-use license.
A set moves to a refractory pool after deposition. These are closed
structural cohorts over one renewal episode, with optional soluble loading in l07_hjurp.

Supply 1 U of vacant centromere positions in the early G1 scenario.
Compare the licensed supply with a reduced Mis18 pool. Carry the resulting
stocks to a later interval with mitotic=1, skipping intervening phases.
Assume one cargo equivalent (HJURP carrying CENP-A/H4 material) per site.
After nuclear envelope breakdown, count the same occupied positions in
the shared mitotic site ledger. This is a change of accounting compartment,
not export or loss of histone. Background centromeres are outside scope.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_knl import sites
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CentromereRenewal(Component):
    source = (
        "CPX-3272 and PMID 28012276. Assume CENP-C coupling to one "
        "MIS12:NDC80 site per renewed unit. All delays set to 1 T at unit "
        "inputs for comparison with existing corona assembly. No phase clock."
    )
    vacancy: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    mitotic = parameter(0, within=(0, 1))
    recruitment = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    exposure = parameter(1 / T, nonnegative=True)
    license = cycle(
        rate=recruitment * vacancy * factor * (1 - mitotic),
        per_cycle=[spend(1, vacancy), spend(1, factor), form(1, licensed)],
    )
    deposit = cycle(
        rate=delivery * licensed * cargo * (1 - mitotic),
        per_cycle=[spend(1, licensed), spend(1, cargo), form(1, refractory), form(1, deposited), form(2, released)],
        publish_extent=True,
    )
    present = flow(
        source=deposited, target=competent, rate=exposure * mitotic * deposited,
        publish_total=True,
    )


vacancy = cell.stock(nucleus, "cenpa_renewal_positions", U)
mis18 = cell.stock(nucleus, "mis18_recruitment_sets", U)
licensed = cell.stock(nucleus, "mis18_licensed_positions", U)
cargo = cell.stock(nucleus, "hjurp_cenpa_h4_cargo", U)
# PMID 23771058. Count two released chains outside this loading window.
released = cell.stock(nucleus, "released_hjurp_chains", U)
refractory = cell.stock(nucleus, "mis18_refractory", U)
deposited = cell.stock(nucleus, "cenpa_renewed_positions", U)
start: dict[Stock, Quantity] = {
    released: 0 * U, vacancy: 0 * U, mis18: 1 * U, licensed: 0 * U, cargo: 1 * U,
    refractory: 0 * U, deposited: 0 * U,
}
renewal = CentromereRenewal(
    released=released, vacancy=vacancy, factor=mis18, licensed=licensed, cargo=cargo,
    refractory=refractory, deposited=deposited, competent=sites,
)
# Licensing here and the cyclin A2-CDK1 mark in l10_mis18bp1 both draw on free sets.
parts: tuple[Component, ...] = (renewal, Access(pool=mis18).named("mis18_recruitment_sets_access"))
