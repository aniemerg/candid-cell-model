"""P02652. Follow the first PC and sterol captured by a finite pulse
of extracellular lipid-poor human apoA-II dimers. Compare ATP8B2
return and ABCG4 access as ABCA1 replenishes outer PC. Count PC
in either loaded state, sterol only in the second. Do not increment
mature HDL particles or assign their receptor effects.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l09_abca1 import outer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InitialLipidation(Component):
    source = (
        "PMC3483724 human plasma apoA-II dimers form particles from "
        "PC membranes with variable free cholesterol. Model an early "
        "surface capture window, assuming PC first and rapid sterol "
        "access. Match 1/T at unit available lipid as in ABCG4 capture. "
        "These are tracer loading events, not full particle composition. "
        "ABCA1 spends ATP in l09_abca1. No direct protein binding or "
        "transporter activation inferred from lipid association."
    )
    empty: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    addition = parameter(1 / (U * T), nonnegative=True)
    load_pc = cycle(rate=capture * empty * pc,
                    per_cycle=[move(1, empty, primed), spend(1, pc)], publish_extent=True)
    load_sterol = cycle(rate=addition * primed * sterol,
                        per_cycle=[move(1, primed, loaded), spend(1, sterol)], publish_extent=True)


empty, primed, loaded = (
    cell.stock(cytosol, name, U) for name in
    ("outside_apoa2_dimer", "outside_apoa2_pc", "outside_apoa2_pc_cholesterol")
)
parts: tuple[Component, ...] = (
    InitialLipidation(empty=empty, primed=primed, loaded=loaded, pc=outer, sterol=surface),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (empty, primed, loaded)}
