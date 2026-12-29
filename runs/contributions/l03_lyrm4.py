"""Q9HD34, PMID 28634302. Human NFS1 and ISD11 structural
work motivates acyl-ACP binding. Use human NDUFAB1 for ACP.
Assume available carrier is acyl competent as in l10_acp.
Each dimeric core recruits two ISCU then two processed FXN
in the existing inducible assembly route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_iscu import partners
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acp import free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Isd11Recruitment(Component):
    source = (
        "Assume one T for unit ACP capture, 2 T residence and "
        "the 0.25/(U² T) pairing scale of l03_iscu. Represent "
        "stabilization by loss of unprotected NFS1 dimers only. "
        "No acyl transfer on commitment."
    )
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(0.25 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * adaptor * carrier,
                 per_cycle=[move(1, adaptor, pair), spend(1, carrier)])
    leave = cycle(rate=release * pair,
                  per_cycle=[move(1, pair, adaptor), form(1, carrier)])
    protect = cycle(rate=pairing * dimer * pair * pair,
                    per_cycle=[move(1, dimer, core), spend(2, pair)], publish_extent=True)


message = cell.stock(cytosol, "lyrm4_mrna", U)
engaged = cell.stock(cytosol, "lyrm4_ribosomes", U)
adaptor = cell.stock(matrix, "free_lyrm4", U)
pair = cell.stock(matrix, "lyrm4_ndufab1", U)
dimer = cell.stock(matrix, "unprotected_nfs1_dimer", U)
parts: tuple[Component, ...] = (
    # Assume rapid mitochondrial delivery after translation.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=adaptor).named("translate_lyrm4"),
    Isd11Recruitment(adaptor=adaptor, carrier=free, pair=pair, dimer=dimer, core=partners),
    Access(pool=pair).named("lyrm4_acp_access"),
    Access(pool=dimer).named("nfs1_dimer_access"),
    degradation(dimer, 0.2 / T, source="Choose 5 T orphan lifetime versus 20 T for assembled NIAUFX."),
)
# At fixed NFS1 vary LYRM4 and compare complex I reservation.
# Count one ACP per free pair and two per committed core.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, adaptor, pair, dimer)}
