"""PMC2224188, Dishevelled binding relieves DAAM1 autoinhibition.
Assume the PCP FZD4:DVL3 cohort is eligible under permissive Wnt
signaling. Vary DAAM1 at matched PDZRN3. Compare internalization
and filament supply for branching. Count each held receptor pair
and DAAM1 dimer once. Only consumed ACTB enters the shared filament.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pfn2 import free, bound as cargo
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_pdzrn3 import bound
from runs.contributions.l09_turnover import Access
from runs.contributions.destinations import filament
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


class DaamRecruitment(SkaPairing):
    source = ("R-HSA-3965450. Select DVL3 and PFN2. One effective "
              "profilin-actin docking site per opened DAAM1 dimer. "
              "Match opening kinetics, 1/(U T) capture and 2 T escape.")


class DaamGrowth(Component):
    source = ("Assume permissive barbed ends and 1 T handoff, matching "
              "unit-input EVL growth. Count loaded once in PFN2, ACTB, "
              "FZD4:DVL3 and dimer totals. Compare EVL access to PFN2:ACTB.")
    loaded: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    profilin: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    add_actin = cycle(rate=transfer * loaded,
                      per_cycle=[move(1, loaded, opened), form(1, profilin), form(1, polymer)],
                      publish_extent=True)


dimer = cell.stock(cytosol, "closed_daam1_dimer", U)
active = cell.stock(cytosol, "fzd4_dvl3_daam1", U)
loaded = cell.stock(cytosol, "fzd4_dvl3_daam1_pfn2_actb", U)
parts: tuple[Component, ...] = (
    DaamOpening(pair=bound, dimer=dimer, active=active),
    DaamRecruitment(first=active, second=cargo, pair=loaded),
    DaamGrowth(loaded=loaded, opened=active, profilin=free, polymer=filament),
    Access(pool=active).named("daam1_open_access"),
    Access(pool=loaded).named("daam1_loaded_access"),
    Access(pool=dimer).named("daam1_access"),
    synthesis(dimer, 0 * U / T, source="Optional mature dimer supply."),
    degradation(dimer, 0.1 / T, source="Illustrative 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, active: 0 * U, loaded: 0 * U}
