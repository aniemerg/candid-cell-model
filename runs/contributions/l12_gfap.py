"""OmniPath O75116 to P14136. PMID 9099667 reports direct Rho
kinase phosphorylation of GFAP at Thr7, Ser13 and Ser34 and loss
of filament formation in vitro. Apply to a separate assembly-ready
cohort in a dividing GFAP-positive cell. Do not assign these marks
to the pre-existing lysosomal GFAP species in l02_gfap.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_rock2 import gfap, gfap_p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntermediateFilament(Component):
    source = (
        "Assume ROCK2 access only before assembly, and equal apparent "
        "affinity with LIMK1. Treat fully marked units as assembly-incompetent "
        "until a pooled phosphatase reset over 4 T. Assume available ends, "
        "1 T assembly and 10 T residence. Share free GFAP at 3/T."
    )
    free: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    addition = parameter(1 / T, nonnegative=True)
    departure = parameter(0.1 / T, nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    grow = flow(source=free, target=polymer, rate=addition * free, publish_total=True)
    release = flow(source=polymer, target=free, rate=departure * polymer)
    reset = cycle(rate=recovery * blocked, per_cycle=[move(1, blocked, free), form(3, pi)])


polymer = cell.stock(cytosol, "assembled_gfap_subunits", U)
reaction = IntermediateFilament(free=gfap, blocked=gfap_p, polymer=polymer, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# All three states count once for GFAP and each blocked unit holds three phosphates.
start: dict[Stock, Quantity] = {polymer: 0 * U}
