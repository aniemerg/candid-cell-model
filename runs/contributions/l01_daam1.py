"""PMC2224188, Dishevelled binding relieves DAAM1 autoinhibition.
Assume the PCP FZD4:DVL3 cohort is eligible under permissive Wnt
signaling. Vary DAAM1 at matched PDZRN3. Compare internalization
and filament supply for branching. Count each held receptor pair
and DAAM1 dimer once. Only consumed ACTB enters the shared filament.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_pdzrn3 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_diaph2 import ForminGrowth, actb_protein, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DaamOpening(Component):
    source = (
        "Assume one FZD4:DVL3 per preformed DAAM1 dimer, unavailable "
        "for sorting until release. Borrow 1 T unit-input engagement "
        "and 2 T residence. Leave CELSR1-mediated GEF activation intact."
    )
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=binding * pair * dimer, per_cycle=[move(1, dimer, active), spend(1, pair)])
    release = cycle(rate=off * active, per_cycle=[move(1, active, dimer), form(1, pair)])


class DaamGrowth(ForminGrowth):
    source = "Borrow DIAPH2 0.5/(U T) monomer addition with profilin and nucleotide permissive."


dimer = cell.stock(cytosol, "closed_daam1_dimer", U)
active = cell.stock(cytosol, "fzd4_dvl3_daam1", U)
parts: tuple[Component, ...] = (
    DaamOpening(pair=bound, dimer=dimer, active=active),
    DaamGrowth(active=active, monomer=actb_protein, polymer=filament),
    Access(pool=dimer).named("daam1_access"),
    synthesis(dimer, 0 * U / T, source="Optional mature dimer supply."),
    degradation(dimer, 0.1 / T, source="Illustrative 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, active: 0 * U}
