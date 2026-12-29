"""O43868 RHEA:69927. PMID 10087507 supports human CNT2-mediated
Na-dependent purine nucleoside uptake. Select apicolateral adenosine
and 1:1 sodium coupling. Omit other substrates for a short pulse.

Compare ADK activation flux and extracellular ADA2 turnover at fixed
CD73 delivery with and without CNT2. One Na and one adenosine enter
per forward cycle and leave together in reverse. ENT1 can return the
adenosine without returning Na. Free adenosine shares are in l08_ent1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ent1 import cyt, adenosine
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cnt2(Component):
    source = (
        "Dilute mass action at equal volumes and zero voltage. Net "
        "demand vanishes at equal sodium-adenosine products. Match "
        "ENT1 dilute hazard of 1/T at unit carrier and 3 U sodium "
        "before shared allocations. No extrapolation to saturation."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    activity = parameter(1 / (3 * U * U * T), nonnegative=True)
    enter = cycle(rate=activity * carrier * no * ao,
                  per_cycle=[move(1, no, ni), move(1, ao, ai)], publish_extent=True)
    leave = cycle(rate=activity * carrier * ni * ai,
                  per_cycle=[move(1, ni, no), move(1, ai, ao)], publish_extent=True)


carrier = cell.stock(cytosol, "apicolateral_cnt2", U)
route = Cnt2(carrier=carrier, no=sodium_out, ni=sodium_in, ao=adenosine, ai=cyt)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional epithelial surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow ENT1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
