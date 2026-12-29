"""RalBP1 protects vesicular RalA until exocyst handoff.

Compare GLUT4 recycling and GAP phosphate production at fixed RalA
with or without REPS1. Count one active RalA and GLUT4 in protected
and locked states. RalBP1 leaves as exocyst joins. REPS1 is free
again after initial recognition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_myo1c import active, mobile, free, locked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RestingPair(SkaPairing):
    source = (
        "Q96D71 PMC9946360 binary REPS1-RalBP1 association. "
        "Closed scaffold pulse with 1/(U T) binding and 0.5/T escape."
    )


class VesicleProtection(Component):
    source = (
        "PMC9946360 sequential RalBP1 partners in mammalian exocytosis. "
        "Select the GLUT4 context. Lump vesicle localization with "
        "recognition, excluding GAP and MYO1C until release. Assume "
        "competitive exocyst displacement into the shared RalA-bound "
        "tether. Borrow unit-input MYO1C capture and half-speed "
        "spontaneous escape. No nucleotide exchange or motor step."
    )
    pair: Stock = reads_amount(U)
    reps: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    ral: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recognize = cycle(rate=capture * pair * ral * cargo,
                      per_cycle=[move(1, cargo, protected), spend(1, ral), move(1, pair, reps)])
    release = cycle(rate=escape * protected,
                    per_cycle=[move(1, protected, cargo), form(1, ral), form(1, effector)])
    deliver = cycle(rate=transfer * protected * tether,
                    per_cycle=[move(1, protected, locked), spend(1, tether), form(1, effector)],
                    publish_extent=True)


reps, effector, pair, protected = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_reps1", "free_ralbp1", "reps1_ralbp1", "ralbp1_rala_gtp_glut4"))
parts: tuple[Component, ...] = (
    RestingPair(first=reps, second=effector, pair=pair),
    Access(pool=pair).named("reps1_ralbp1_access"),
    Access(pool=protected).named("ralbp1_rala_access"),
    # REPS1 here and REPS2 in l12b_reps2_rala both draw on free RalBP1.
    Access(pool=effector).named("free_ralbp1_access"),
    VesicleProtection(pair=pair, reps=reps, effector=effector, ral=active,
                      cargo=mobile, protected=protected, tether=free, locked=locked),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
