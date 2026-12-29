"""NAF1 escorts the DKC1 core to nascent SNORA13 before GAR1 exchange.

Human H/ACA assembly (PMID 16618814, DKC1 O60832, NAF1 Q96HR8)
applied to the SNORA13 guide in R-HSA-6790905. As in l04_snora13,
count each protein pool in sets sufficient for one functional guide,
not individual copies. Core includes NHP2 and NOP10. Distinguish this
nascent guide from the generic PARN trimming cohort. In the absence of
free-subunit turnover, free plus escorted plus loaded NAF1 is constant.
Reducing escort availability delays replenishment of active guide and
changes the opportunity to modify 18S U1248 before transit.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move,
    parameter, reads_amount, spend,
)
from runs.contributions.l04_snora13 import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Snora13Escort(Component):
    source = (
        "Assume one T per encounter at unit partner, initial stage fluxes "
        "matching former 0.1 U/T mature supply. Buffer guide processing. "
        "Total hepatocyte DKC1 half-lives (PMID 29449567) do not specify "
        "free core loss or a mapping to T."
    )
    core: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    replacement: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    arrival = parameter(0.1 * U / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transcribe = flow(source=external("nascent_snora13"), target=guide, rate=arrival)
    bind = cycle(rate=encounter * core * escort,
                 per_cycle=[move(1, core, complexed), spend(1, escort)])
    recruit = cycle(rate=encounter * complexed * guide,
                    per_cycle=[move(1, complexed, loaded), spend(1, guide)])
    exchange = cycle(rate=encounter * loaded * replacement,
                     per_cycle=[move(1, loaded, assembled), spend(1, replacement),
                                form(1, escort)], publish_extent=True)


core, naf1, gar1, escorted, guide, loaded = (
    cell.stock(nucleus, "snora13_" + name, U) for name in (
        "dkc1_core", "naf1", "gar1", "naf1_core", "nascent", "pre_rnp",
    )
)
parts: tuple[Component, ...] = (
    Snora13Escort(core=core, escort=naf1, complexed=escorted, guide=guide,
           loaded=loaded, replacement=gar1, assembled=active),
    *(Access(pool=s).named("access_" + s.key.replace(".", "_")) for s in (core, naf1, gar1)),
    synthesis(naf1, 0.1 * U / T, source="Balance free NAF1 loss at 1 U."),
    synthesis(core, 0.11 * U / T, source="Replace incorporated sets and free loss at 0.1 U."),
    synthesis(gar1, 0.2 * U / T, source="Replace incorporated sets and free loss at 1 U."),
    *(degradation(s, 0.1 / T, source="Borrow illustrative 10 T guide lifetime for free sets.")
      for s in (core, naf1, gar1)),
)
start: dict[Stock, Quantity] = {
    core: 0.1 * U, naf1: 1 * U, gar1: 1 * U, escorted: 0.1 * U, guide: 1 * U, loaded: 0.1 * U,
}
