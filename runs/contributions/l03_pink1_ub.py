"""Q9BXM7 RHEA:17989. PMID 24751536 supports Ser65 ubiquitin
phosphorylation and Parkin activation. PMID 26254305 supports
phosphoubiquitin recognition, Parkin phosphorylation and UbcH7
binding. Choose cytosolic face of a stalled TOM array with active
PINK1 and sufficient Mg. No catalytic claim for imported fragments.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_tom import dimer
from runs.contributions.l03_sqstm1 import patch
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2l3 import charged, idle
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterMembraneTagging(Component):
    source = (
        "Assume one accessible Ub on a pretagged patch. Follow one "
        "additional transfer sufficient for receptor access by hypothesis. "
        "Use one effective catalytic unit per array, ATP midpoint 1 U "
        "and 1/T per step at unit inputs and saturating ATP. Lump "
        "Parkin thioester transfer and chain extension. Buffer protons."
    )
    array: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    parkin: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    parkin_p: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _kinase = activity * array * atp / (1 * U + atp)
    mark = cycle(rate=_kinase * seed, per_cycle=[move(1, seed, marked), move(1, atp, adp)])
    recruit = cycle(
        rate=activity * marked * parkin,
        per_cycle=[move(1, marked, engaged), spend(1, parkin)],
    )
    activate = cycle(
        rate=_kinase * engaged, per_cycle=[move(1, engaged, activated), move(1, atp, adp)],
    )
    extend = cycle(
        rate=activity * activated * charged,
        per_cycle=[move(1, activated, product), move(1, charged, idle), form(1, parkin_p)],
        publish_extent=True,
    )


seed, marked, parkin, engaged, activated, parkin_p = (
    cell.stock(cytosol, name, U) for name in (
        "outer_patch_ub", "outer_patch_phosphoub", "free_parkin", "parkin_bound_phosphoub",
        "phosphoparkin_bound_phosphoub", "released_phosphoparkin",
    )
)
route = OuterMembraneTagging(array=dimer, seed=seed, marked=marked, parkin=parkin,
                             engaged=engaged, activated=activated, atp=atp_c, adp=adp_c,
                             charged=charged, idle=idle, product=patch, parkin_p=parkin_p)
# Closed recruitment pulse, no re-entry of released phosphoparkin.
# Vary stalled arrays with fixed seed, Parkin and E2 supply. Each
# completed patch costs two ATP at PINK1 and one E2-linked ubiquitin.
parts: tuple[Component, ...] = (route, Access(pool=charged).named("charged_ube2l3_access"))
start: dict[Stock, Quantity] = {
    key: 0 * U for key in (seed, marked, parkin, engaged, activated, parkin_p)
}
