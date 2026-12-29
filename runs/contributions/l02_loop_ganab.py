"""R-HSA-532667. Trim a sentinel loop glycan after either OST route.

Use the mature glycan delivered by OST-A or rescued by OST-B.
R-HSA-9932344 MOGS precedes glucosidase II. Model reversible G2
retention by malectin, requiring release before GANAB/PRKCSH
capture. Do not assume a stable ternary transfer complex. PMID
10929008 and PMC3316936 motivate successive cuts and the subsequent
calnexin window. Apply conditionally to a lectin-accessible loop.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mlec import free
from runs.contributions.l06_canx import canx, enzyme
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecondGlucoseWindow(Component):
    source = (
        "Use MLEC off rate from l02_mlec at 5 micromolar/U. "
        "Match CDH1 1 T unit encounter for both lectins and "
        "glucosidase II. Resolve 1 T occupied second cut, sharing "
        "enzyme with other clients and its free turnover. Q14697 "
        "requires a second glucose hydrolysis. Assume a separate "
        "1 T encounter at unit enzyme plus 1 T occupied residence. "
        "Buffer water and calcium. Retain existing free enzyme lifetime "
        "without mapping hepatocyte hours onto T."
    )
    g2: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    canx: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    last: Stock = reads_amount(U)
    g0: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter((1e6 / 1.97e5 / 5) / T, nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    trim = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(g2, capacity=limit * g2, grant=proportional)
    enzyme_access = share(hydrolase, capacity=limit * hydrolase, grant=proportional)
    retain = cycle(rate=capture * g2 * lectin,
                   per_cycle=[move(1, g2, retained), spend(1, lectin)])
    free = cycle(rate=off * retained, per_cycle=[move(1, retained, g2), form(1, lectin)])
    reserve = cycle(rate=capture * g2 * hydrolase,
                    per_cycle=[move(1, g2, engaged), spend(1, hydrolase)])
    cut = cycle(rate=processing * engaged,
                per_cycle=[move(1, engaged, g1), form(1, hydrolase), form(1, sugar)], publish_extent=True)
    bind = cycle(rate=capture * g1 * canx,
                 per_cycle=[move(1, g1, bound), spend(1, canx)], publish_extent=True)
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, after), form(1, canx)])
    recapture = cycle(rate=trim * after * hydrolase,
                      per_cycle=[move(1, after, last), spend(1, hydrolase)])
    finish = cycle(rate=processing * last,
                   per_cycle=[move(1, last, g0), form(1, hydrolase), form(1, sugar)], publish_extent=True)


g2, retained, engaged, g1, bound, after, last, g0 = states = tuple(
    cell.stock(cytosol, "er_loop_" + name, U)
    for name in ("g2", "g2_mlec", "g2_ganab", "g1", "g1_canx", "g1_released", "g1_ganab", "g0")
)
parts: tuple[Component, ...] = (
    SecondGlucoseWindow(g2=g2, lectin=free, retained=retained, hydrolase=enzyme,
                        engaged=engaged, g1=g1, canx=canx, bound=bound, after=after,
                        last=last, g0=g0, sugar=glucose),
)
# Vary skipped-site rescue and compare CANX availability for CDH1.
# Count engaged and last in hydrolase totals and two glucoses on retained
# or engaged loops. Three released glucoses per completed client.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
