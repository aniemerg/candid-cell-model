"""Optional enteroendocrine pulse with an explicitly loaded CCK cohort.

Q86SU0 rows 513442 and 513445 inferred from mouse. PMID 23863714
reported release from isolated intestinal cells with fatty acid plus HDL.
Use the shared external palmitate tracer as a proxy for permissive fatty
acid exposure. Extrapolate to human receptor. Do not assume direct binding
stoichiometry, measured affinity, or any extracellular action of the cargo.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_fabp1 import bath
from runs.contributions import l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IldrRecruitment(Component):
    source = (
        "Assume reversible recruitment of an existing receptor pool in "
        "response to simultaneous cues. At 1 U each, recruitment balances "
        "release for equal receptor amounts. Lump calcium signaling into "
        "an effective mobilization hazard matching unit exocyst capture. "
        "Count neither HDL nor palmitate as consumed by sensing."
    )
    receptor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    hdl: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    engage = flow(source=receptor, target=recruited, rate=association * hdl * lipid * receptor)
    return_free = flow(source=recruited, target=receptor, rate=departure * recruited)
    mobilize = flow(source=stored, target=mobile, rate=activation * recruited * stored)


receptor = cell.stock(cytosol, "available_ildr1", U)
recruited = cell.stock(cytosol, "recruited_ildr1", U)
hdl = cell.stock(cytosol, "offered_hdl", U)
stored = cell.stock(cytosol, "stored_cck_vesicles", U)
mobile = cell.stock(cytosol, "mobile_cck_vesicles", U)
held = cell.stock(cytosol, "tethered_cck_vesicles", U)
released = cell.stock(cytosol, "released_cck_loads", U)
signal = IldrRecruitment(receptor=receptor, recruited=recruited, lipid=bath, hdl=hdl,
                         stored=stored, mobile=mobile)
# One released peptide load per fusion. Assume competition with other
# vesicles for ready sites and exocyst. Count held in exocyst occupancy.
delivery = ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=released,
                      ready=ex.ready, cis=ex.cis).named("cck_release")
parts: tuple[Component, ...] = (signal, delivery)
# Seed 1 U each of hdl, bath, receptor and stored. The surface-indexed
# HDL and released cargo labels denote the external face.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (receptor, recruited, hdl, stored, mobile, held, released)
}
