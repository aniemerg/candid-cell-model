"""P20936 UniProtKB 2026_04, PMID 2123878, Ras GAP activity.
Use a membrane-accessible RASA1 cohort and the NRAS substrate named
by UniProt. Match l07_shoc2's preloaded pulse. One GTP already on
NRAS becomes one retained GDP and one free Pi upon successful turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_spred2 import gdp
from runs.contributions.l07_shoc2 import nras
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RasEncounter(Component):
    source = (
        "Assume one accessible GTPase per GAP and no attack on assembled "
        "SHOC2. Borrow 1 T encounter at unit inputs and 2 T escape from "
        "SHOC2. Use the SPRED2-NF1 unit-input 1/T hydrolysis scale "
        "after capture. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    partition = share(occupied, capacity=limit * occupied, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * loaded,
                 per_cycle=[move(1, loaded, occupied), spend(1, enzyme)])
    detach = cycle(rate=off * occupied, per_cycle=[move(1, occupied, loaded), form(1, enzyme)])
    hydrolyze = cycle(rate=turnover * occupied,
                      per_cycle=[move(1, occupied, spent), form(1, enzyme), form(1, pi)],
                      publish_extent=True)


active = cell.stock(cytosol, "accessible_rasa1", U)
bound = cell.stock(cytosol, "rasa1_nras_gtp", U)
parts: tuple[Component, ...] = (
    RasEncounter(enzyme=active, loaded=nras, occupied=bound, spent=gdp, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional RASA1 pulse."),
    degradation(active, 0.05 / T, source="Match free neurofibromin lifetime of 20 T."),
)
# Compare RAF1 site clearance at fixed NRAS and NF1 inputs. Include
# bound in both RASA1 and GTP-loaded NRAS totals until hydrolysis.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
