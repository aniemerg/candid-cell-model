"""OmniPath P01308 to P51636. PMID 25667086 identifies INSR
as the kinase for acylated CAV2 Tyr19 and Tyr27. Insulin is the ligand.
PMID 20455999 reports CAV2-dependent transport of activated ERK to
the nuclear envelope. Track a Tyr19-positive subset only, leaving
Tyr27 unresolved. Assume subsequent access to nuclear ERK2 consumers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_insr import active as receptor
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_dusp1 import marked as nuclear
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EnvelopeDelivery(Component):
    source = (
        "Assume 1/T transfer at unit active surface receptor and ATP. "
        "Capture one preactivated ERK2 per marked carrier at 0.5/T "
        "at unit CAV2, matching l12_dusp1 basal import. Assume a "
        "1 T transfer delay, retaining marked CAV2 at the envelope. "
        "No new ERK phosphorylation or CAV2 reuse during this pulse."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    erk: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    envelope: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)])
    capture = cycle(rate=binding * marked * erk,
                    per_cycle=[move(1, marked, complexed), spend(1, erk)])
    deliver = cycle(rate=passage * complexed,
                    per_cycle=[move(1, complexed, envelope), form(1, nuclear)], publish_extent=True)


free = cell.stock(cytosol, "surface_acylated_cav2", U)
marked = cell.stock(cytosol, "cav2_py19", U)
complexed = cell.stock(cytosol, "cav2_py19_active_erk2", U)
envelope = cell.stock(nucleus, "envelope_cav2_py19", U)
reaction = EnvelopeDelivery(kinase=receptor, free=free, marked=marked, erk=active,
                            complexed=complexed, envelope=envelope, nuclear=nuclear, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (reaction,)
# Count complexed with active ERK2 and all four CAV2 states with the input pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, complexed, envelope)}
