"""Cytosolic NADPH supports repeated thioredoxin use by an ADP sink.

CPX-26637 Description and Complex properties (ECO:0000353) support
one active FAD-loaded TXNRD1 dimer as the catalytic unit. UniProt
TXNRD1, EC 1.8.1.9, and class I RNR EC 1.17.4.1 supply the net redox
bookkeeping. Mouse RNR reconstitution (PMID 35655055, CDP substrate)
demonstrates alternative donor systems. Follow only the thioredoxin
branch, with a supplied ADP-selective fraction of active human RNR.
Its amount absorbs assembly and specificity effectors. No inference
of obligatory dependence or DNA synthesis. Water and protons implicit.

A finite pre-existing thioredoxin cohort cycles between two forms.
Active complexes turn over slowly relative to the assumed 1 T redox
timescale at 1 U enzyme and 1 U cosubstrate. All amounts illustrative.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c


class ThioredoxinReduction(Component):
    source = "CPX-26637. Transfer one electron pair per NADPH, retaining the dimer."
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    restore = cycle(
        rate=activity * enzyme * oxidized * nadph,
        per_cycle=[spend(1, oxidized), spend(1, nadph), form(1, reduced), form(1, nadp)],
        publish_extent=True,
    )


class ADPReduction(Component):
    source = "EC 1.17.4.1. ADP competes with pyruvate kinase and nucleotide exchange."
    enzyme: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * reduced * adp,
        per_cycle=[spend(1, adp), spend(1, reduced), form(1, dadp), form(1, oxidized)],
        publish_extent=True,
    )


dimer = cell.stock(cytosol, "active_txnrd1_dimer", U)
rnr = cell.stock(cytosol, "adp_selective_rnr", U)
oxidized = cell.stock(cytosol, "txn_disulfide", U)
reduced = cell.stock(cytosol, "txn_dithiol", U)
nadph = cell.stock(cytosol, "nadph", U)
nadp = cell.stock(cytosol, "nadp", U)
dadp = cell.stock(cytosol, "dadp", U)
restore = ThioredoxinReduction(enzyme=dimer, oxidized=oxidized, reduced=reduced,
                               nadph=nadph, nadp=nadp)
consume = ADPReduction(enzyme=rnr, oxidized=oxidized, reduced=reduced, adp=adp_c, dadp=dadp)
# The reduced thioredoxin declared here is spent by this ADP reduction and by
# every other reduction that runs on it: UDP in l10_rnr_udp, GDP in
# l05_rnr_gdp and the M1M2B form in l10_m1m2b_thioredoxin. It had no
# allocation policy; give it the one it needs here, where it is declared.
# The 2/T ceiling is synthetic, matching the Access default used elsewhere.
parts: tuple[Component, ...] = (
    restore, consume, Access(pool=reduced).named("txn_dithiol_access"),
    synthesis(dimer, 0.05 * U / T, source="Assume balanced delivery of assembled dimer at 0.5 U."),
    degradation(dimer, 0.1 / T, source="Assume 10 T active lifetime."),
    synthesis(rnr, 0.01 * U / T, source="Assume small 0.1 U ADP-selective steady pool."),
    degradation(rnr, 0.1 / T, source="Assume 10 T active lifetime."),
)
# Supply NADPH explicitly to turn on this branch in an oxidized cohort.
start: dict[Stock, Quantity] = {
    dimer: 0.5 * U, rnr: 0.1 * U, oxidized: 1 * U, reduced: 0 * U,
    nadph: 0 * U, nadp: 0 * U, dadp: 0 * U,
}
