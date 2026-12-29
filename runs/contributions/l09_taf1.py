"""Optional CCND1 chromatin footprint using shared nuclear Sp1.

P21675 RHEA:45948, PMID 15870300. Borrow H3 acetylation and Sp1
recruitment dependence from ts13 cell complementation. Use one H3
lysine equivalent per site, without assigning a residue or changing
all H3 marks. Only acetylated sites bind Sp1 in this limiting case.
No implied downstream cyclin expression rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinPromoterAcetylation(Component):
    source = (
        "Active TAF1 sites in competent TFIID. Borrow l07_saga 0.3/T "
        "hazard at unit enzyme and donor, and l07_sp1 reversible capture. "
        "Assume accessible chromatin throughout, persistent acetylation "
        "and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=activity * enzyme * plain * donor,
                  per_cycle=[move(1, plain, marked), move(1, donor, spent)], publish_extent=True)
    recruit = cycle(rate=binding * factor * marked,
                    per_cycle=[move(1, marked, bound), spend(1, factor)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, marked), form(1, factor)])


active = cell.stock(nucleus, "active_tfiid_taf1", U)
plain = cell.stock(nucleus, "ccnd1_promoter_h3", U)
marked = cell.stock(nucleus, "ccnd1_promoter_h3ac", U)
bound = cell.stock(nucleus, "ccnd1_promoter_h3ac_sp1", U)
route = CyclinPromoterAcetylation(enzyme=active, plain=plain, marked=marked,
                                 donor=acetyl_coa, spent=coa, factor=sp1, bound=bound)
parts: tuple[Component, ...] = (
    route,
    # The acetylated promoter is drawn by the Sp1 contact above, by Sp3
    # in l05_sp3, by CTNNB1 in l07_fos_sumo and by the VENTX:TCF7L2
    # repressor of l07_ccnd1_ventx, so its one sharing policy sits here.
    Access(pool=marked).named("ccnd1_promoter_h3ac_access"),
    synthesis(active, 0.05 * U / T, source="Assume nuclear assembly balances one active unit."),
    degradation(active, 0.05 / T, source="Assume 20 T active site lifetime."),
)
# Supply a 0.001 U footprint as in PDGFA. Compare CDH1 occupancy.
# Count bound with both acetylated sites and redistributed Sp1.
start: dict[Stock, Quantity] = {active: 1 * U, plain: 0 * U, marked: 0 * U, bound: 0 * U}
