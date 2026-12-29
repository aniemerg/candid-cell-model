"""P51810. PMC2553842 Fig 4 reports OA1-dependent arrestin
redistribution at the cell surface. PMC5482243 discusses conflicting
results for L-DOPA. Restrict to an optional responsive pigment cell
hypothesis, extrapolating recognition to luminal DOPA and recruitment
to cytosolic ARRB2. No constitutive signaling or calcium inference.
Both complexes hold one DOPA away from TYR. The ternary complex
also withholds one arrestin from simultaneous ADRB2 capture.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_tyr import dopa, melanosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_avpr2_arrb import arrestin
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OA1Binding(InhibitorBinding):
    source = (
        "Borrow 1/(U T) encounter from V2Recruitment. DOPA off rate "
        "uses the reported 9.35 micromolar Kd at the illustrative TYR "
        "scale 1 mM/U. Alternative 79.1 micromolar implies 0.0791/T. "
        "Assume 2 T arrestin residence and ordered dissociation."
    )


free, occupied, held = (cell.stock(melanosome, name, U) for name in (
    "available_gpr143", "dopa_gpr143", "dopa_gpr143_arrb2",
))
parts: tuple[Component, ...] = (
    OA1Binding(inhibitor=free, partner=dopa, bound=occupied,
               release=0.00935 / T).named("gpr143_dopa"),
    OA1Binding(inhibitor=occupied, partner=arrestin, bound=held).named("gpr143_arrb2"),
    Access(pool=dopa).named("melanosomal_dopa_access"),
    Access(pool=free).named("gpr143_access"),
    Access(pool=occupied).named("dopa_gpr143_access"),
    synthesis(free, 0 * U / T, source="Optional mature OA1 delivery."),
    degradation(free, 0.05 / T, source="Borrow 20 T unbound residence from TYR."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, occupied, held)}
