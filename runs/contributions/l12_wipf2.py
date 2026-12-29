"""WIPF2 Q8TF74. PMID 12213210 reports WIRE binding to Nckbeta
and N-WASP WH1, and PDGF-responsive WASP redistribution in cells.
Assume the latter extends to a mobile fraction of pit-available
N-WASP. Use pY1021-bearing PDGFRB as a signal proxy only, without
assigning NCK2 binding to this PLCG1 site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import destinations, l01_arp
from runs.contributions.l01_pdgfrb import marked, bound
from runs.contributions.l01_snx9 import wasl, PitBranchRecruitment
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nck2 import free as nck2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MarginRecruitment(Component):
    source = (
        "Assume one WIRE per N-WASP and one NCK2 for margin residence. "
        "Borrow SNX9 unit encounter in 1 T and 2 T residence. Assume "
        "half recruitment at 1 U active dimers including PLC-bound forms."
    )
    linker: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    margin: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _signal = receptor + occupied
    bind = cycle(rate=capture * linker * regulator,
                 per_cycle=[move(1, linker, pair), spend(1, regulator)])
    separate = cycle(rate=release * pair,
                     per_cycle=[move(1, pair, linker), form(1, regulator)])
    recruit = cycle(rate=capture * pair * adaptor * _signal / (half + _signal),
                    per_cycle=[move(1, pair, margin), spend(1, adaptor)], publish_extent=True)
    leave = cycle(rate=release * margin,
                  per_cycle=[move(1, margin, pair), form(1, adaptor)])


class MarginBranch(PitBranchRecruitment):
    source = "Assume permissive activation at the edge and borrow pit N-WASP recruitment of Arp2/3."


free, pair, margin = (cell.stock(cytosol, name, U) for name in (
    "free_wipf2", "wipf2_wasl", "margin_nck2_wipf2_wasl",
))
parts: tuple[Component, ...] = (
    MarginRecruitment(linker=free, regulator=wasl, pair=pair, adaptor=nck2,
                      margin=margin, receptor=marked, occupied=bound),
    MarginBranch(exposed=margin, filament=destinations.filament, free=l01_arp.free, bound=l01_arp.bound),
    Access(pool=nck2).named("wire_nck2_access"),
    Access(pool=pair).named("wire_wasl_access"),
)
# Compare SNX9 loading and filament incorporation across PDGF pulses.
# Count one WASL in pair and margin and one NCK2 only in margin here.
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, margin: 0 * U}
