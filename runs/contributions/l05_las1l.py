"""Supply the nuclease pair for TEX10-dependent 32S processing.

Q9Y4W2 PMID 22872859 and human rixosome PMID 42708412. Count
two LAS1L per partner set. Assume a scaffold including WDR18, PELP1
and the structural NOL9 pair. The existing l04_nol9 pool measures
kinase-active sites separately, so hold its activity constant and
within supplied site equivalents. No additional cut or kinase flux.

Move the same amount of l05_tex10.partners to incomplete in both
arms. Compare 5'-OH production and downstream XRN2 release with
different LAS1L supplies at positive TEX10. Count two LAS1L through
dimer, ready sets and assembled rixosome.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_tex10 as rix
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Las1lPair(Component):
    source = (
        "Assume 1/T chain capture at 1 U free LAS1L, stable loading "
        "and free pair dissociation as for TEX10. Effective order only."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dimerize = cycle(rate=association * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    split = cycle(rate=rix.reaction.off_rate * pair, per_cycle=[spend(1, pair), form(2, chain)])
    load = cycle(rate=rix.reaction.association * pair * incomplete,
                 per_cycle=[move(1, incomplete, ready), spend(1, pair)], publish_extent=True)


chain = cell.stock(nucleus, "free_las1l", U)
pair = cell.stock(nucleus, "las1l_dimer", U)
incomplete = cell.stock(nucleus, "rixosome_without_las1l_tex10", U)
parts: tuple[Component, ...] = (
    Las1lPair(chain=chain, pair=pair, incomplete=incomplete, ready=rix.partners),
    Access(pool=chain).named("las1l_access"),
    synthesis(chain, 0 * U / T, source="Optional nucleolar LAS1L delivery."),
    degradation(chain, 0.1 / T, source="Borrow NOL9 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, pair, incomplete)}
