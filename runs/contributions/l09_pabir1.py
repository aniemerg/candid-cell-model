"""Q96E09. PMID 38123684 resolves FAM122A occlusion of B55
recruitment and catalytic access in the intact PP2A complex.
Represent the shared soluble pool as susceptible B55alpha for this
pulse. Compare PHAX recovery and GAPVD1-dependent endosomal entry
at fixed holoenzyme input and varying inhibitor. Bound holds one
of each partner. Keep PP2A production and free loss in l04_phax.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class B55Block(Component):
    source = (
        "Assume all-or-none inhibition by one PABIR1, with no PP2A "
        "retirement during occupancy. Match encounter to unit-input "
        "PHAX reset and allow a 2 T dwell. Illustrative affinity "
        "scale of 0.5 U without conversion of assay concentrations."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    occlude = cycle(rate=binding * enzyme * inhibitor,
                    per_cycle=[move(1, enzyme, held), spend(1, inhibitor)])
    recover = cycle(rate=off * held,
                    per_cycle=[move(1, held, enzyme), form(1, inhibitor)])


inhibitor = cell.stock(cytosol, "available_pabir1", U)
held = cell.stock(cytosol, "pabir1_inhibited_pp2a_b55", U)
parts: tuple[Component, ...] = (
    B55Block(enzyme=pp2a, inhibitor=inhibitor, held=held),
    Access(pool=pp2a).named("soluble_b55_access"),
)
start: dict[Stock, Quantity] = {inhibitor: 0 * U, held: 0 * U}
