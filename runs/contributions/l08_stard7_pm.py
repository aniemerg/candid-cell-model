"""R-HSA-9856510. Cytosolic STARD7 (Q9NQZ5) carries coenzyme Q10
from the outer mitochondrial membrane to the plasma membrane.

l03_stard7 makes only the intermembrane-space carrier and
l03_stard7_q lets it pass oxidized Q10 to an outer membrane pool
that nothing drained. PMID 29301859: PARL cleaves STARD7 during
import and the mature protein is partly released to the cytosol,
sorted by negative charges after the cleavage site. PMID 36658222
(cultured cells): the cytosolic form is required to bring CoQ to
the plasma membrane and protects from ferroptosis, a CoQ variant
competes with phosphatidylcholine for purified STARD7, and
overexpressing the cytosolic form lowers mitochondrial CoQ.

A cytosol-directed precursor cohort is cut by the existing active
PARL and released as mature cytosolic carrier. A free carrier takes
one oxidized Q10 from the outer membrane pool, less often when
outer membrane PC is high, and gives it to the plasma membrane
ubiquinone of l10_aifm2, returning empty. Source and destination:
outer membrane Q10 falls and plasma membrane ubiquinone rises one
for one. There FSP1 and TXNRD1 reduce it with NADPH or NADH. With
the l03_stard7_q handoff switched on, respiratory ubiquinone
refills the outer pool, so more cytosolic carrier lowers
mitochondrial Q as measured. Without PARL no carrier is released.

At equal Q synthesis vary the cytosol-directed supply and compare
plasma membrane quinol formation, NADPH use and respiratory Q.
Counts: carrier is precursor + free + loaded. One Q10 per loaded
carrier. Q10 is respiratory, outer membrane, carried or at the
plasma membrane.

Measured: PARL dependence, dual location, the requirement for
plasma membrane CoQ and PC competition, none with a rate or
fraction. Assumed: a separate precursor cohort, whose fixed supply
absorbs the sorting decision at the import channel, the 1/(U T)
PARL step of l03_stard7, 1/(U T) capture and 1 T passage as in
l03_stard7_q, a 1 U PC midpoint with PC read and not moved, and no
return of Q10 in this pulse. Hepatocyte STARD7 at 1.36e4 copies
(PMID 35579278 EV2 Tab3 row 9355) has no cytosolic fraction or
copies per U and sets nothing. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1 import parl
from runs.contributions.l03_stard7 import outer as outer_pc
from runs.contributions.l03_stard7_q import outer as outer_q
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aifm2 import quinone
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicRelease(Component):
    source = (
        "PMID 29301859. PARL cuts the precursor and this cohort "
        "leaves for the cytosol. Borrow the 1/(U T) step of "
        "l03_stard7. PARL is retained."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    process = parameter(1 / (U * T), nonnegative=True)
    release = flow(source=precursor, target=carrier, rate=process * protease * precursor,
                   publish_total=True)


class SurfaceQDelivery(Component):
    source = (
        "PMID 36658222. One oxidized Q10 per carrier, PC competing "
        "for the same pocket. Assumed 1/(U T) capture, 1 U PC "
        "midpoint and 1 T passage to the plasma membrane, with no "
        "return. The carrier is given back empty."
    )
    carrier: Stock = reads_amount(U)
    source_q: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface_q: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    transit = parameter(1 / T, nonnegative=True)
    # midpoint stays positive, so the divisor is never zero.
    load = cycle(rate=capture * carrier * source_q * midpoint / (midpoint + competitor),
                 per_cycle=[move(1, carrier, loaded), spend(1, source_q)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, carrier), form(1, surface_q)],
                    publish_extent=True)


precursor = cell.stock(matrix, "imported_stard7_before_parl_cytosol_directed", U)
carrier = cell.stock(cytosol, "cytosolic_mature_stard7", U)
loaded = cell.stock(cytosol, "cytosolic_stard7_q10", U)
parts: tuple[Component, ...] = (
    CytosolicRelease(protease=parl, precursor=precursor,
                     carrier=carrier).named("l08b_stard7_cytosolic_release"),
    SurfaceQDelivery(carrier=carrier, source_q=outer_q, competitor=outer_pc, loaded=loaded,
                     surface_q=quinone).named("l08b_stard7_q10_to_plasma_membrane"),
    Access(pool=carrier).named("l08b_cytosolic_stard7_access"),
    synthesis(precursor, 0 * U / T, source="Optional cytosol-directed import cohort."),
    degradation(carrier, 0.05 / T, source="Borrow the 20 T residence of surface STARD7. Loaded form protected."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, carrier: 0 * U, loaded: 0 * U}
