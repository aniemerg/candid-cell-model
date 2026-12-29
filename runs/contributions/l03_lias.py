"""MAR06403 RHEA:16586. LIAS retains its radical SAM cluster
but consumes a separate auxiliary cluster. Choose finite NFU1
delivery (PMID 31493409) and FDX1 support (PMID 37453661).
Follow the reduced GCSH product into the DLD step of l03_gldc.
Use the GEM allocation of four iron and two residual sulfides
as an effective return, not measured free ion release kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l01_sqor import sulfide
from runs.contributions.l03_gldc import dithiol
from runs.contributions.l03_lipt2 import acyl
from runs.contributions.l03_mettl8 import sam
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_star import fdx1
from runs.contributions.l04_alkbh1 import met
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_fdxr import charged
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipoylCompletion(Component):
    source = (
        "Assume rapid FDXR and FDX1 exchange and a single NADPH "
        "for two electrons. Read FDXR:FADH2 of l06_fdxr as the form "
        "that reduces FDX1. The direct NADPH debit stands for its "
        "immediate recharge. Use illustrative 1 U midpoints except "
        "2 U SAM per paired cleavage. One completion/T at saturation. "
        "Buffer protons and count one NFU1 carrier per cluster."
    )
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _supply = reductase / (1 * U + reductase) * carrier / (1 * U + carrier) * donor / (1 * U + donor)
    finish = cycle(
        rate=turnover * enzyme * _supply * loaded / (1 * U + loaded)
             * substrate / (1 * U + substrate) * sam / (2 * U + sam),
        per_cycle=[move(1, donor, spent), move(1, loaded, empty), move(1, substrate, product),
                   spend(2, sam), form(2, met), form(2, deoxy), form(4, iron), form(2, sulfur)],
        publish_extent=True,
    )


active, loaded, empty, deoxy = (
    cell.stock(matrix, name, U) for name in (
        "lias_with_radical_cluster", "nfu1_with_auxiliary_cluster", "apo_nfu1", "5_deoxyadenosine",
    )
)
parts: tuple[Component, ...] = (
    LipoylCompletion(enzyme=active, reductase=charged, carrier=fdx1, donor=nadph, spent=nadp,
                     loaded=loaded, empty=empty, substrate=acyl, product=dithiol,
                     sam=sam, met=met, deoxy=deoxy, iron=iron, sulfur=sulfide),
    # LIAS here and ferredoxin loading in l03_nfu1 both draw on the
    # loaded carrier.
    Access(pool=loaded).named("l03b_loaded_nfu1_access"),
    synthesis(active, 0.05 * U / T, source="Balance one U mature LIAS including retained cluster."),
    degradation(active, 0.05 / T, source="Borrow LIPT2 lifetime of 20 T."),
)
# Two auxiliary sulfur atoms remain on GCSH and two enter the
# SQOR pool. Count every apo, octanoyl and glycine-cycle H state.
start: dict[Stock, Quantity] = {active: 1 * U, loaded: 0 * U, empty: 0 * U, deoxy: 0 * U}
