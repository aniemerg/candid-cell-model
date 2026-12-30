"""MAR08677, optional nonpolarized SLC22A15 cohort.

Compare CPT1 access with increasing external creatine. Track intact
carnosine that escapes CNDP1 through CARNMT1 and creatine through
CKB. In this case each import removes one Na and one organic solute
from the bath. Keep OCTN2's renal filtrate separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carnitine
from runs.contributions.l05_cndp1 import peptide
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_creatine import outside, creatine
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.contributions.l11_carns1 import carnosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZwitterionEntry(Component):
    source = (
        "PMC7839234 Fig 3C human SLC22A15 in HEK293, apparent Km "
        "99 ± 94, 291 ± 124 and 510 ± 175 micromolar for carnitine, "
        "creatine and carnosine. Assume 1 mM/U, exclusive occupancy "
        "and equal 1/T turnovers. Na dependence does not establish "
        "stoichiometry (Q8IZD6). Select the reconstruction's one Na "
        "symport hypothesis for all three at 1 U Na midpoint."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    ro: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kc = parameter(0.099 * U, within=(0.001, 1000))
    kr = parameter(0.291 * U, within=(0.001, 1000))
    kp = parameter(0.510 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * carrier * no / (1 * U + no) / (1 + co / kc + ro / kr + po / kp)
    take_carnitine = cycle(rate=_rate * co / kc, per_cycle=[move(1, co, ci), move(1, no, ni)], publish_extent=True)
    take_creatine = cycle(rate=_rate * ro / kr, per_cycle=[move(1, ro, ri), move(1, no, ni)], publish_extent=True)
    take_carnosine = cycle(rate=_rate * po / kp, per_cycle=[move(1, po, pi), move(1, no, ni)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc22a15", U)
bath = cell.stock(cytosol, "carnitine_outside", U)
parts: tuple[Component, ...] = (
    ZwitterionEntry(carrier=active, no=sodium_out, ni=sodium_in, co=bath, ci=carnitine,
                    ro=outside, ri=creatine, po=peptide, pi=carnosine),
    Access(pool=peptide).named("external_carnosine_access"),
    synthesis(active, 0 * U / T, source="Optional mature surface pulse only."),
    degradation(active, 0.1 / T, source="Assume 10 T average residence as for MCT1."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bath: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=bath).named("bl_l08_slc22a15_bath_access"),
)
