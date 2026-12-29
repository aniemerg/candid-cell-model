"""Q9NPB0 PMID 36848233. Model SAYSD1 recognition of UFMylated
ribosomes at ER translocons with a stalled chain still present.
Use a tagged chain pulse matching a subset of the ER cohort. Assume
rapid local encounter, one chain per reader and available TRAPP
machinery. No TRAPP isoform assigned. Direct 60S release remains
available and does not move the chain.

Compare lysosomal delivery and UFSP2-dependent recovery across SAYSD1
supply. Count one UFM1 and one 60S while held. Both pass to the same
detached state. Count chains through clearance as cohort equivalents,
not individual amino acids. Reader return and ER recycling are pooled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ufsp2 import modified, detached
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Saysd1Recognition(Component):
    source = "Borrow UFSP2 1 T detachment scale for recognition, transport and clearance."
    reader: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    sorted: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    recognize = cycle(rate=binding * reader * ribosome * cargo,
                      per_cycle=[move(1, cargo, held), spend(1, reader), spend(1, ribosome)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, sorted), form(1, released)])
    deliver = cycle(rate=transit * sorted, per_cycle=[move(1, sorted, lumen), form(1, reader)], publish_extent=True)
    clear = flow(source=lumen, target=fragments, rate=cleavage * lumen, publish_total=True)


reader, cargo, held, sorted_chain = (cell.stock(cytosol, name, U) for name in (
    "er_available_saysd1", "sec61_stalled_chain", "saysd1_ufm1_60s_chain", "saysd1_sorted_chain",
))
lumen = cell.stock(lysosome, "taqc_chain", U)
fragments = cell.stock(lysosome, "taqc_chain_equivalents_cleared", U)
parts: tuple[Component, ...] = (
    Saysd1Recognition(reader=reader, ribosome=modified, cargo=cargo, held=held, released=detached,
                      sorted=sorted_chain, lumen=lumen, fragments=fragments),
    Access(pool=modified).named("ufm1_60s_access"),
    Access(pool=reader).named("saysd1_access"),
    synthesis(reader, 0 * U / T, source="Optional ER delivery."),
    degradation(reader, 0.1 / T, source="Borrow free UFSP2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (reader, cargo, held, sorted_chain, lumen, fragments)}
