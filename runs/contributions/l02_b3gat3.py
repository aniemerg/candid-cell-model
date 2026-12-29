"""R-HSA-1889955 PMID 10842173 recombinant human GlcAT-I.
Count l12_b3gat3 enzyme units as mature dimers. To isolate pair
formation, replace the assembled pulse with twice as much incoming
chain and set l12_b3gat3.supply to zero. That component remains
the sole continuing supply. Compare PXYLP1-coupled and plain
linker completion before EXTL3 or CSGALNACT1 recruitment. Each
existing dimer loss retires two chains. No parallel transfer added.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l12_b3gat3 import enzyme
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation


class GlcatPairing(Component):
    source = (
        "Assume 1 T chain capture scale at unit chain abundance, "
        "pair symmetry factor 1/2 and stable association in oxidizing "
        "Golgi. Select dimeric cohort without requiring that monomer "
        "activity vanishes for every enzyme preparation."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * chain * chain,
                     per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


chain = golgi_stock("b3gat3_unpaired")
parts: tuple[Component, ...] = (
    GlcatPairing(chain=chain, dimer=enzyme),
    Access(pool=chain).named("b3gat3_chain_access"),
    degradation(chain, 0.1 / T, source="Borrow assembled 10 T lifetime for unpaired chains."),
)
start: dict[Stock, Quantity] = {chain: 0 * U}
