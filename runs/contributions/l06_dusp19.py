"""At fixed DLK and MKK4 vary DUSP19. Follow JNK available to
MARCKSL1 and the primed JNK returned to MKK4. Each docked pair
retains one active MKK7 with both phosphates and one phosphatase.
Count one ATP per priming and one phosphate per hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_dusp16 import jnk, primed, unmarked, phosphate_c
from runs.contributions.l12_mlk3 import active as mkk7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldReset(Component):
    source = (
        "Q8WTR2 RHEA:10684. PMID 11959861 SKRP1 associates with "
        "MKK7 and inactivates JNK. Assume a 1:1 complex with active "
        "MKK7 at the MEKK2 encounter and release scales. Retain MKK7 "
        "priming at the free kinase rate. Model only the first reset "
        "step in DUSP16 order at unit dilute rate with buffered water. "
        "No direct stable JNK recruitment by isolated DUSP19."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * phosphatase * kinase,
                 per_cycle=[move(1, kinase, pair), spend(1, phosphatase)])
    detach = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, kinase), form(1, phosphatase)])
    prime = cycle(rate=transfer * pair * plain * atp,
                  per_cycle=[move(1, plain, mono), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=hydrolysis * pair * dual,
                  per_cycle=[move(1, dual, mono), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_dusp19", U)
pair = cell.stock(cytosol, "dusp19_active_mkk7", U)
parts: tuple[Component, ...] = (
    ScaffoldReset(phosphatase=active, kinase=mkk7, pair=pair, plain=unmarked,
                  mono=primed, dual=jnk, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=active).named("dusp19_access"),
    Access(pool=mkk7).named("active_mkk7_access"),
    synthesis(active, 0 * U / T, source="Optional SKRP1 input."),
    degradation(active, 0.1 / T, source="Borrow free MKK7 lifetime, both partners protected while docked."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pair: 0 * U}
