"""Compare PAP return to BPNT1 during a fixed Golgi sulfation pulse.

Use a finite cytosolic PAPS supply with positive luminal PAP. Include
luminal AMP alongside PAP and PAPS in adenylate counts and one released
phosphate per AMP. Use the shared Golgi Pi pool. No AMP export assumed.

PMC8551643 mouse fibroblasts support a positive contribution of BPNT2
to glycosaminoglycan sulfation. Here PAP removal can instead restrict
PAPST exchange. The present model omits PAP inhibition of transferases
and alternative counterions, so use this comparison to isolate substrate
competition only. Do not infer the sign of cellular sulfation changes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_entpd6 import phosphate
from runs.contributions.l02_gal3st1 import pap
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.protein_turnover import degradation, synthesis


class LuminalPapHydrolysis(Component):
    source = (
        "Q9NX62 RHEA:10040. PMC8551643 PAP hydrolysis to 5'-AMP. "
        "Assume buffered water, pH and divalent ions. Borrow PAPST1 "
        "1 U PAP half-response and 2/T maximum per active enzyme to "
        "compare competing demands. Use PAPST2 shared allocation."
    )
    active: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * active * pap / (pap + 1 * U),
                      per_cycle=[move(1, pap, amp), form(1, phosphate)], publish_extent=True)


active = golgi_stock("active_bpnt2")
amp = golgi_stock("amp")
parts: tuple[Component, ...] = (
    LuminalPapHydrolysis(active=active, pap=pap, amp=amp, phosphate=phosphate),
    synthesis(active, 0 * U / T, source="Optional active Golgi enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow PAPST1 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, amp: 0 * U}
