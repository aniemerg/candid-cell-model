"""Test a common glutathione budget at the ER luminal boundary.

As in l09_erad, cytosol indexes ER-boundary stocks. No mixing with soluble
cytosolic reductants. R03 O95881 rows 93669–70, RHEA:21064 and IDA.
PMID 12761212 reports peptide oxidation in vitro. PMC8944254 instead
supports ERp18 reduction of an ATF6α interchain bond in cells. Model only
this dimer cohort, without implying any stress response or expression.

PMC5751730 discusses alternative sources of reducing equivalents. Assigning
both enzyme cycles to GSH and omitting regeneration is a restrictive pulse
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
        "equal kinetics with 1/T hazard at 1 U enzyme and 2 U donor, "
        "sharing at most one donor pool per T."
    )
    erp18: Stock = reads_amount(U)
    erdj5: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    monomers: Stock = reads_amount(U)
    clients: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(reduced, capacity=limit * reduced, grant=proportional)
    separation = parameter(0.5 / (U * U * T), nonnegative=True)
    opening = parameter(0.5 / (U * U * T), nonnegative=True)
    separate = cycle(
        rate=separation * erp18 * reduced * dimers,
        per_cycle=[spend(2, reduced), form(1, oxidized), spend(1, dimers), form(2, monomers)],
        publish_extent=True,
    )
    open_client = cycle(
        rate=opening * erdj5 * reduced * clients,
        per_cycle=[spend(2, reduced), form(1, oxidized), spend(1, clients), form(1, eligible)],
        publish_extent=True,
    )


erp18 = cell.stock(cytosol, "er_active_txndc12", U)
erdj5 = cell.stock(cytosol, "er_active_erdj5", U)
gsh = cell.stock(cytosol, "er_gsh", U)
gssg = cell.stock(cytosol, "er_gssg", U)
dimers = cell.stock(cytosol, "er_atf6a_dimers", U)
monomers = cell.stock(cytosol, "er_atf6a_reduced_monomers", U)
clients = cell.stock(cytosol, "er_disulfide_locked_erad_clients", U)
budget = ReductiveBudget(erp18=erp18, erdj5=erdj5, reduced=gsh, oxidized=gssg,
                         dimers=dimers, monomers=monomers, clients=clients, eligible=presented)
parts: tuple[Component, ...] = (
    budget,
    *(synthesis(s, 0.1 * U / T, source="Assumed balanced arrival at the luminal boundary.")
      for s in (erp18, erdj5)),
    *(degradation(s, 0.1 / T, source="Illustrative 10 T lifetime, longer than the pulse.")
      for s in (erp18, erdj5)),
)
# Compare HRD1 extraction from 1 U clients with or without 1 U dimers.
# GSH + 2 GSSG is fixed. The default omits both tracer cohorts.
start: dict[Stock, Quantity] = {
    erp18: 1 * U, erdj5: 1 * U, gsh: 2 * U, gssg: 0 * U,
    dimers: 0 * U, monomers: 0 * U, clients: 0 * U,
}
