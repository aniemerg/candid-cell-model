"""Q3KR37 RHEA:39747. PMID 33604931 supports recognition of
accessible PM cholesterol together with anionic lipids by the GRAM
domain. Use shared PM phosphatidylserine as a recruitment signal.
Restrict to net plasma membrane to ER return during the ORP2 pulse.
Keep NPC1-dependent endosomal egress separate (PMID 31537798).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolPickup(Component):
    source = (
        "One cholesterol per occupied transfer pocket. Assume all "
        "newly delivered surface sterol is accessible. PS is retained "
        "on the PM with 1 U half-recruitment. Unit-input pickup equals "
        "the 0.5 U/T ORP2 delivery scale. Assume 1 T ER release, "
        "with no phosphoinositide countertransport."
    )
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    source_pool: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * carrier * source_pool * signal / (1 * U + signal),
                 per_cycle=[spend(1, carrier), spend(1, source_pool), form(1, loaded)])
    unload = cycle(rate=release * loaded,
                   per_cycle=[spend(1, loaded), form(1, carrier), form(1, destination)])


carrier = cell.stock(cytosol, "er_gramd1b", U)
loaded = cell.stock(cytosol, "gramd1b_cholesterol", U)
parts: tuple[Component, ...] = (
    SterolPickup(carrier=carrier, loaded=loaded, signal=pm_ps, source_pool=surface, destination=cholesterol),
    Access(pool=carrier).named("gramd1b_access"),
    synthesis(carrier, 0.05 * U / T, source="Assume delivery matching ORP2."),
    degradation(carrier, 0.05 / T, source="Borrow 20 T ORP2 lifetime, loaded carrier protected."),
)
start: dict[Stock, Quantity] = {carrier: 1 * U, loaded: 0 * U}
