"""Lateral retention of ankyrin-bound E-cadherin by beta-II spectrin.

Q12955, PMID 17620337 implicates ankyrin-G and beta-II spectrin
in lateral E-cadherin accumulation in epithelial cells. Select an
epithelial ANK3 pulse and assume one accessible SPTBN1 site per
assembled contact. Use preassembled spectrin opportunity counts,
without assigning spectrin oligomer stoichiometry or adding actin.

At equal ANK3 vary local spectrin and compare CDH1 pair release
and nuclear CTNNB1 delivery. Retained holds one entire existing
CDH1–CTNNB1–ANK3 contact plus one spectrin opportunity. Require
spectrin release before ankyrin dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import anchored, ank3
from runs.contributions.l06_cdh1_cleavage import ready_beta
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralRetention(Component):
    source = "Borrow ankyrin capture 1/(U T) and 4 T mean residence."
    receptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * sites,
                 per_cycle=[move(1, receptor, occupied), spend(1, sites)])
    release = cycle(rate=dissociation * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, sites)])


class LateralExport(Component):
    source = (
        "PMID 17620337 epithelial trans-Golgi exit requires ankyrin G, "
        "beta-II spectrin and microtubules. Assume access to mobile "
        "spectrin sites before lateral capture. Model a parallel "
        "sorting fate to AP1B with permissive carrier machinery. "
        "Assume one contact each, 1 T unit assembly and a 1 U track "
        "midpoint. Borrow AP1B 0.8/T maximal delivery. Both partners "
        "remain attached after delivery, with no extra CTNNB1."
    )
    cargo: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    sort = cycle(rate=capture * cargo * adaptor * site,
                 per_cycle=[move(1, cargo, carrier), spend(1, adaptor), spend(1, site)])
    deliver = cycle(rate=transit * carrier * track / (1 * U + track),
                    per_cycle=[move(1, carrier, surface)], publish_extent=True)


sites = cell.stock(cytosol, "lateral_sptbn1_sites", U)
held = cell.stock(cytosol, "cdh1_ctnnb1_ank3_sptbn1", U)
carrier = cell.stock(cytosol, "tgn_cdh1_ctnnb1_ank3_sptbn1", U)
parts: tuple[Component, ...] = (
    Access(pool=anchored).named("cdh1_ank3_access"),
    Access(pool=sites).named("sptbn1_export_access"),
    Access(pool=ready_beta).named("tgn_cdh1_beta_export_access"),
    LateralRetention(receptor=anchored, sites=sites, occupied=held),
    LateralExport(cargo=ready_beta, adaptor=ank3, site=sites, carrier=carrier,
                  track=polymer, surface=held),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U, carrier: 0 * U}
