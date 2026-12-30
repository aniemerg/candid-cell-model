"""Test a common glutathione budget at the ER luminal boundary.

As in l09_erad, cytosol indexes ER-boundary stocks. No mixing with soluble
cytosolic reductants. R03 O95881 rows 93669–70, RHEA:21064 and IDA.
PMID 12761212 reports peptide oxidation in vitro. PMC8944254 instead
supports ERp18 reduction of an ATF6α interchain bond in cells. Model only
this dimer cohort feeding l07_atf6. PMID 18628206 recombinant ERp16
redox potential about -165 mV supports reversible thiol chemistry.
No absolute potential or equilibrium is inferred for the ER pool.

PMC5751730 discusses alternative sources of reducing equivalents. Assigning
both enzyme cycles to GSH and omitting local GSSG regeneration is a restrictive pulse
hypothesis. GSH dependence of ERdj5 in vivo is unresolved.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l09_erad import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReductiveBudget(Component):
    source = (
        "PMID 21329881, ERdj5 reduction of incorrect disulfides in ERAD. "
        "Assume one accessible intrachain bond per pretrimmed client and "
        "immediate presentation after reduction. Per bond debit two GSH "
        "and return one GSSG. Treat second thiol transfer as rapid. Choose "
        "1/T opening at unit ERdj5 and 2 U donor, "
        "sharing at most one donor pool per T. Assume reduced ERp18 "
        "can make one cut before recharging. Use 1 T per cut at unit "
        "dimer and 1 T recovery at 2 U GSH with rapid second exchange."
    )
    erp18: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    erdj5: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    monomers: Stock = reads_amount(U)
    clients: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(reduced, capacity=limit * reduced, grant=proportional)
    active_access = share(erp18, capacity=2 * limit * erp18, grant=proportional)
    oxidized_access = share(inactive, capacity=2 * limit * inactive, grant=proportional)
    separation = parameter(1 / (U * T), nonnegative=True)
    restoration = parameter(0.5 / (U * T), nonnegative=True)
    opening = parameter(0.5 / (U * U * T), nonnegative=True)
    separate = cycle(
        rate=separation * erp18 * dimers,
        per_cycle=[spend(1, erp18), form(1, inactive), spend(1, dimers), form(2, monomers)],
        publish_extent=True,
    )
    recharge = cycle(
        rate=restoration * inactive * reduced,
        per_cycle=[spend(2, reduced), form(1, oxidized), spend(1, inactive), form(1, erp18)],
        publish_extent=True,
    )
    open_client = cycle(
        rate=opening * erdj5 * reduced * clients,
        per_cycle=[spend(2, reduced), form(1, oxidized), spend(1, clients), form(1, eligible)],
        publish_extent=True,
    )


erp18 = cell.stock(cytosol, "er_active_txndc12", U)
inactive = cell.stock(cytosol, "er_oxidized_txndc12", U)
erdj5 = cell.stock(cytosol, "er_active_erdj5", U)
gsh = cell.stock(cytosol, "er_gsh", U)
gssg = cell.stock(cytosol, "er_gssg", U)
dimers = cell.stock(cytosol, "er_atf6a_dimers", U)
monomers = cell.stock(cytosol, "er_atf6a_reduced_monomers", U)
clients = cell.stock(cytosol, "er_disulfide_locked_erad_clients", U)
budget = ReductiveBudget(erp18=erp18, inactive=inactive, erdj5=erdj5, reduced=gsh, oxidized=gssg,
                         dimers=dimers, monomers=monomers, clients=clients, eligible=presented)
parts: tuple[Component, ...] = (
    budget,
    # ERdj5 is DNAJC10. Its two processed cohorts arrive from bl_ost_dnajc10.
    synthesis(erp18, 0.1 * U / T, source="Assume ERp18 delivery including upstream reductant."),
    *(degradation(s, 0.1 / T, source="Illustrative 10 T lifetime, longer than the pulse.")
      for s in (erp18, inactive, erdj5)),
)
# Compare HRD1 extraction from 1 U clients with or without 1 U dimers.
# GSH + 2 GSSG is fixed. The default omits both tracer cohorts.
start: dict[Stock, Quantity] = {
    erp18: 1 * U, inactive: 0 * U, erdj5: 1 * U, gsh: 2 * U, gssg: 0 * U,
    dimers: 0 * U, monomers: 0 * U, clients: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_txndc12 = measured_lifetime("TXNDC12", erp18)
parts = life_txndc12.renew(parts)
start.update(life_txndc12.start)
