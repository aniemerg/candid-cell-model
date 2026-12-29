"""One boundary cohort of ER acetylation sites.

O00400 GO:0008521 and GO:0035348 (IEA). PMC9792894 describes free
CoA countertransport, and PMID 30051577 in mice places ATase1/2
downstream. Assume net inward acetyl transfer by 1:1 exchange with
a finite luminal CoA seed. Cytosol indexes ER-boundary quantities as in
l02_uggt2. Only the antiport touches the l01_naa80 donor and CoA pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ErAcetylExchange(Component):
    source = (
        "Pool luminal ATase1 and ATase2 active equivalents, assuming one "
        "acetyl group per eligible site. Match assumed 1 U/T exchange and "
        "consumption at unit reactants so either step may become limiting. "
        "No site turnover during this short comparison."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cyt_donor: Stock = reads_amount(U)
    cyt_coa: Stock = reads_amount(U)
    lumen_donor: Stock = reads_amount(U)
    lumen_coa: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    import_donor = cycle(
        rate=exchange * carrier * cyt_donor * lumen_coa,
        per_cycle=[spend(1, cyt_donor), spend(1, lumen_coa), form(1, lumen_donor), form(1, cyt_coa)],
        publish_extent=True,
    )
    acetylate = cycle(
        rate=activity * enzyme * lumen_donor * sites,
        per_cycle=[spend(1, lumen_donor), spend(1, sites), form(1, lumen_coa), form(1, modified)],
        publish_extent=True,
    )


carrier, enzyme, lumen_donor, lumen_coa, sites, modified = (
    cell.stock(cytosol, "er_" + name, U) for name in
    ("slc33a1", "atase_pool", "luminal_acetyl_coa", "luminal_coa", "acetyl_acceptors", "acetylated")
)
route = ErAcetylExchange(carrier=carrier, enzyme=enzyme, cyt_donor=donor, cyt_coa=coa,
                         lumen_donor=lumen_donor, lumen_coa=lumen_coa, sites=sites, modified=modified)
parts: tuple[Component, ...] = (route,) + tuple(
    part for stock in (carrier, enzyme)
    for part in (synthesis(stock, 0.1 * U / T, source="Balanced effective ER delivery at 1 U."),
                 degradation(stock, 0.1 / T, source="Assume mean lifetime 10 T."))
)
# Supply luminal free CoA and client sites together for the optional pulse.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, enzyme: 1 * U, lumen_donor: 0 * U,
    lumen_coa: 0 * U, sites: 0 * U, modified: 0 * U,
}
