"""Q6Q788 extracellular pulse. Compare triolein cleavage and FATP4
input at fixed ANGPTL3/8 and variable free apoA5. Sum free and bound
heterotrimers, two ANGPTL3 and one ANGPTL8 per trimer. ApoA5 neither
reactivates unfolded LPL nor confers activity through PC binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lpl import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipaseProtection(Component):
    source = (
        "PMC8079461 recombinant human apoA5 binding suppresses human "
        "ANGPTL3/8 inhibition of LPL. PMID 40112106 2:1 trimer and "
        "catalytic unfolding. Assume one accessible monomer per trimer, "
        "complete suppression while bound, 1 U binding midpoint and "
        "1 T residence. Borrow ANGPTL4 0.5/T hazard at unit free trimer. "
        "Use finite extracellular inputs without replenishment during "
        "this pulse. Hepatocyte half-life cannot set plasma clearance."
    )
    inhibitor: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    lipase: Stock = reads_amount(U)
    unfolded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * inhibitor * protein,
                    per_cycle=[move(1, inhibitor, neutral), spend(1, protein)])
    release = cycle(rate=off * neutral,
                    per_cycle=[move(1, neutral, inhibitor), form(1, protein)])
    unfold = flow(source=lipase, target=unfolded, rate=activity * inhibitor * lipase, publish_total=True)


trimer, apo, bound = (
    cell.stock(cytosol, name, U) for name in
    ("outside_angptl3_3_8", "outside_apoa5", "outside_apoa5_angptl3_3_8")
)
parts: tuple[Component, ...] = (
    LipaseProtection(inhibitor=trimer, protein=apo, neutral=bound, lipase=active, unfolded=inactive),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trimer, apo, bound)}
