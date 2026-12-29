"""O75439 PMPCB with Q10713 PMPCA: zinc as the limiting cofactor.

Complex Portal CPX-6243 (human table line 774, ECO:0005547): one
PMPCB, one PMPCA and one zinc. PMID 32443488, R-HSA-1299458. PMPCB
holds the catalytic zinc and PMPCA recognizes the presequence, as
l03_pmpca states. l03_pmpca pairs the chains and counts the metal as
part of mature PMPCB, so until now zinc could never limit the enzyme.

Here the active heterodimer exchanges its zinc with the matrix
exchangeable pool that ZnT9 exports in l03_slc30a9. The apo
heterodimer is a separate stock with no activity. When ZnT9 drains
matrix zinc, reloading slows, active enzyme falls, and every client
that reads or occupies it sees less: COX4I1 sorting, the ATP synthase
beta precursor, frataxin, TFAM, SIRT3 and PINK1. Chelators inhibit
the purified enzyme, which supports reversible metal loss in vitro.
The rate of loss inside mitochondria is not known.

New pairs still arrive loaded. That effective delivery absorbs zinc
entry into the matrix, which has no assigned carrier here. Zinc
leaves the enzyme only by exchange. Zinc on retired enzyme is not
returned to the pool.

Measured context, primary human hepatocytes, not mapped to U. Niu et
al. PMID 35579278 EV2 Tab3 row 5304: PMPCA 5.6e5 copies per cell, no
PMPCB estimate, which is unknown and not zero. Mathieson et al. PMID
29449567 Data 2 rows 3485 and 3484: PMPCB 39.33 and 40.712 h, PMPCA
62.796 and 61.8 h, gene level. The existing 20 T loss on the pair is
kept, as l03_timm23_sort owns it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_slc30a9 import inside as zinc
from runs.contributions.l03_timm23_sort import mpp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MppZincExchange(Component):
    source = (
        "Assumed. Zinc leaves a free active pair with a mean 1000 T and "
        "rebinds at 1/(U T). In a closed matrix with 1 U enzyme about "
        "3 percent rests apo. Pairs holding a precursor or leader keep "
        "their metal. One zinc per pair, as in CPX-6243."
    )
    holo: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    off = parameter(0.001 / T, nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    lose = cycle(rate=off * holo, per_cycle=[move(1, holo, apo), form(1, zinc)])
    reload = cycle(rate=on * apo * zinc,
                   per_cycle=[move(1, apo, holo), spend(1, zinc)], publish_extent=True)


apo = cell.stock(matrix, "apo_pmpca_pmpcb", U)
parts: tuple[Component, ...] = (
    MppZincExchange(holo=mpp, apo=apo, zinc=zinc).named("l03_mpp_zinc_exchange"),
    Access(pool=apo).named("l03_apo_mpp_access"),
    degradation(apo, 0.05 / T, source="Same 20 T loss as the loaded pair in l03_timm23_sort."),
)
# Illustrative. Pulse ZnT9 and compare active pairs, mature ATP5F1B
# and frataxin. Loaded plus apo pairs plus exchangeable zinc changes
# only by delivery, export and retirement.
start: dict[Stock, Quantity] = {apo: 0 * U}
