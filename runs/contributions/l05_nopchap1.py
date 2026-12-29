"""Q9NWS0 and Q9Y2X3, PMID 17636026 and PMC7826282.
Resolve the NOPCHAP1-assisted fraction of NOP58 loading on RUVBL1/2.
PIH1D1 is counted within the shared R2TP-bearing PAQosome. No direct
PIH1D1 dependence of the loading chemistry is inferred. Assume the
early folding intermediate can use the cytosolic PAQosome before
nuclear delivery. Pool final import and other chaperones into release.

At fixed new NOP58 and U3 sets vary NOPCHAP1 and follow processome
supply and U5 arrival. Each occupied slot retains one PAQosome, one
NOPCHAP1 and one NOP58. Track the latter through SUMO and U3 states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_paq import paqosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nop58 import nop58
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nop58Folding(Component):
    source = (
        "Borrow RPAP3 1 T encounter and completion at unit partners. "
        "Assume one ATP budget per completion, with ATP-independent "
        "capture on permissive nucleotide states. True cost unknown."
    )
    chain: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * chain * factor * slot,
                 per_cycle=[spend(1, chain), spend(1, factor), spend(1, slot), form(1, occupied)])
    deliver = cycle(rate=release * occupied * atp,
                    per_cycle=[spend(1, occupied), spend(1, atp), form(1, ready), form(1, slot),
                               form(1, factor), form(1, adp), form(1, pi)], publish_extent=True)


chain, factor, occupied = (cell.stock(cytosol, name, U) for name in (
    "new_nop58", "free_nopchap1", "paqosome_nopchap1_nop58",
))
parts: tuple[Component, ...] = (
    Nop58Folding(chain=chain, factor=factor, slot=paqosome, occupied=occupied,
                 ready=nop58, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=chain).named("new_nop58_access"),
    Access(pool=factor).named("nopchap1_access"),
    synthesis(chain, 0 * U / T, source="Optional NOP58 supply before protection by loading."),
    synthesis(factor, 0.025 * U / T, source="Maintain assumed quarter-unit free cofactor."),
    degradation(chain, 0.1 / T, source="Assume only unloaded new NOP58 retires over 10 T."),
    degradation(factor, 0.1 / T, source="Assume same free lifetime."),
)
start: dict[Stock, Quantity] = {chain: 0 * U, factor: 0.25 * U, occupied: 0 * U}
