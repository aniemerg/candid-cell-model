"""MAR06866, RHEA:29461. Choose intestinal apical SLC36A1,
separate from the lysosomal cohort. PMID 19074966 supports
beta-alanine uptake in PAT1-expressing oocytes at acidic pH.
Assume a permissive inward proton gradient in this short pulse,
competition among three alanine forms and a finite luminal input.

MAR07645, RHEA:28905. Boll et al. (2002), PAT1 oocyte
transport of D-alanine, supports D-isomer access. Count D-alanine
separately from L-alanine and beta-alanine. In a mixed pulse
D-alanine diverts PAT1 from beta-alanine and can supply Asc-1
exchange against glycine.

MAR05077. Select SLC36A1, retaining the proton omitted by the
reconstruction. PMID 7932648 human Caco-2 uptake supports proton
drive for L-alanine. Apply the PAT1 one-proton assumption to it.
At equal alanine input compare AARS1 and LAT2 delivery as exterior
protons vary. Include all three PAT1 extents in the proton balance.

Compare CARNS1 capture and ABAT delivery as exterior acid varies.
Use the common extracellular beta-alanine handle. Omit serum
CNDP1 in an intestinal scenario. Each entry transfers one proton
with one beta-alanine without changing totals across the two sides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_cndp1 import beta as bath
from runs.contributions.l08_asc1_ser import d_in, d_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import alanine, outside_ala
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaAlanineEntry(Component):
    source = (
        "Choose a low-affinity PAT1 comparison scale of 5 mM "
        "at 0.1 mM/U as in PAT2. Borrow lysosomal PAT1 1/T ceiling "
        "and assume independent proton activation at 1 U without pH mapping."
    )
    active: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    # Match assumed 5 mM beta-alanine scale at Asc-1's 20 µM/U.
    d_half = parameter(250 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(50 * U, within=(0.001, 1000))
    # Assume minimal stereoselectivity between alpha-alanine forms.
    _available = turnover * active * donor / (1 * U + donor) / (
        1 + external / half + (do + lo) / d_half
    )
    import_l = cycle(
        rate=_available * lo / d_half,
        per_cycle=[move(1, lo, li), move(1, donor, acceptor)], publish_extent=True,
    )
    import_d = cycle(
        rate=_available * do / d_half,
        per_cycle=[move(1, do, di), move(1, donor, acceptor)], publish_extent=True,
    )
    uptake = cycle(
        rate=_available * external / half,
        per_cycle=[move(1, external, internal), move(1, donor, acceptor)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "apical_pat1", U)
route = BetaAlanineEntry(active=carrier, external=bath, internal=beta, donor=h_out, acceptor=h_in,
                        di=d_in, do=d_out, li=alanine, lo=outside_ala)
parts: tuple[Component, ...] = (
    route, Access(pool=d_out).named("external_d_alanine_access"),
    synthesis(carrier, 0 * U / T, source="Optional brush-border pulse."),
    degradation(carrier, 0.05 / T, source="Assume PAT1 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
