"""Pre-opening assembly and surface delivery for one inferred Cav1.2 variant.

CPX-8876 roster and Complex properties (ECO:0005610). Count the two
processed Q7Z3S7 products together as one mature alpha2delta4 equivalent.
PMC4813503 examines alpha2delta1 surface expression and CaV1.2 modulation.
Borrow a dependence on competent auxiliary subunits by analogy only.
No claim of cardiac expression or measured conductance for this variant.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l12_cav12 import conducting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CavAssembly(Component):
    source = (
        "Model the fully partnered cohort only. Assume beta-assisted folding "
        "precedes alpha2delta association. Count protected intermediates over "
        "one short pulse without synthesis or retirement. Route all delivered "
        "channels through one opening opportunity during sustained depolarization."
    )
    pore: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    # At unit partners, folding and completion each match the shared
    # 1/T closing hazard. Borrow 0.8/T transit from l11_copii. Opening
    # is off unless a depolarizing condition is supplied explicitly.
    folding = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    opening = parameter(0 / T, nonnegative=True)
    protect = cycle(rate=folding * pore * beta,
                    per_cycle=[spend(1, pore), spend(1, beta), form(1, folded)])
    complete = cycle(rate=completion * folded * auxiliary,
                     per_cycle=[spend(1, folded), spend(1, auxiliary), form(1, assembled)])
    deliver = flow(source=assembled, target=surface, rate=transit * assembled)
    activate = flow(source=surface, target=conducting, rate=opening * surface, publish_total=True)


pore = cell.stock(cytosol, "available_cacna1c", U)
beta = cell.stock(cytosol, "available_cacnb4", U)
auxiliary = cell.stock(cytosol, "processed_cacna2d4", U)
folded = cell.stock(cytosol, "cacna1c_cacnb4", U)
assembled = cell.stock(cytosol, "intracellular_cpx8876", U)
surface = cell.stock(cytosol, "closed_surface_cpx8876", U)
assembly = CavAssembly(pore=pore, beta=beta, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=conducting)
parts: tuple[Component, ...] = (assembly,)
# Use 1 U each partner with 1/T opening, shared bath and SR pulse.
# Conducting and inactive are pooled after opening. Add both to the
# upstream pore states, subtracting initial pooled channels if present.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pore, beta, auxiliary, folded, assembled, surface)}
