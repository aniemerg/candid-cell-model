"""O75140. PMID 29590090 distinguishes a DEPDC5-mediated inhibitory
interaction from the NPRL2/3-dependent GAP mode. Resolve a reversible
nonproductive encounter of already assembled GATOR1 on the lysosomal
surface. Model the shared RagA/B stock as RagA for this comparison.
Count the pair in both Rag-GTP and GATOR1 totals. Compare mTORC1
recruitment at matched leucine with and without inhibitory docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1, gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_kicstor import kicstor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DEPDC5Contact(Component):
    source = (
        "Borrow KICSTOR recruitment half-scale and l09_raga_k63 "
        "unit docking and 2 T escape. Assume no nucleotide turnover "
        "or mTORC1 recruitment during contact. Productive GAP action "
        "stays in l06_gator. Inhibitory-state fraction is unknown. "
        "Use optional extra docking to avoid fitting it twice into "
        "the effective GAP law. Compare association 1/(U T) to zero."
    )
    gap: Stock = reads_amount(U)
    rag: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(0 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=association * gap * rag * scaffold / (0.25 * U + scaffold),
                 per_cycle=[move(1, gap, pair), spend(1, rag)], publish_extent=True)
    escape = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, gap), form(1, rag)])


pair = cell.stock(cytosol, "depdc5_gator1_inhibitory_ragagtp", U)
contact = DEPDC5Contact(gap=gator1, rag=gtp, scaffold=kicstor, pair=pair)
parts: tuple[Component, ...] = (contact, Access(pool=gtp).named("rag_gtp_depdc5_access"))
start: dict[Stock, Quantity] = {pair: 0 * U}
