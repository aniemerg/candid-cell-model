"""Q96Q42. PMID 12837691 links alsin VPS9 activity to early
endosome dynamics in cultured neurons. Assume prelocalized tetramers
(PMID 34243065, oligomerization in HeLa). Hepatocyte total copies
(PMID 35579278 EV2 row 8312) cannot set active neuronal abundance.
At fixed uncoated membrane, compare MCC input and Rabex5 throughput
with and without ALS2. One patch and one Rab5 plus incoming GTP stay
in early per GDP displaced, following l11_rabep1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_mcc import early
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gapvd1 import rab
from runs.contributions.l11_rabep1 import patch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlsinExchange(Component):
    source = (
        "Borrow Rab4-recruited Rabex5 exchange scale of 1/(U^3 T) "
        "per competent tetramer. Assume accessible uncoated patches "
        "and rapid fusion after nucleotide exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * U * T), nonnegative=True)
    activate = cycle(
        rate=exchange * enzyme * substrate * membrane * donor,
        per_cycle=[move(1, membrane, target), spend(1, substrate), move(1, donor, displaced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "endosomal_als2_tetramer", U)
parts: tuple[Component, ...] = (
    AlsinExchange(enzyme=active, substrate=rab, membrane=patch,
                  donor=gtp, displaced=gdp, target=early),
    Access(pool=patch).named("uncoated_rab5_patch_access"),
    synthesis(active, 0.05 * U / T, source="Assume assembled supply on GAPVD1 scale."),
    degradation(active, 0.1 / T, source="Borrow GAPVD1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U}
