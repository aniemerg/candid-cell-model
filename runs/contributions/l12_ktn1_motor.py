"""R-HSA-5672083, PMIDs 10913441 and 11689693. Select the RHOG:GTP
alternative and treat mobile kinesin as KIF5A dimers in this neuronal
pulse. Test outward movement of a kinectin-positive ER patch using
existing KLC2 and polymer. KTN1 contacts the heavy chain. Restrict
to a short pulse with preloaded RHOG and no nucleotide cycling.

Compare KLC2 availability for PLEKHM2 and perinuclear anchoring as
RHOG varies. Count one KTN1 in primed, moving and peripheral plus the
existing free and junction states. Primed and moving each retain one
RHOG and GTP. Moving also holds two KLC2 and one heavy dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_klc2_skip import OutwardTransit, mobile, chain, polymer, atp_c, adp_c, phosphate_c
from runs.contributions.l12_ktn1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KtnRho(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T residence on one accessible ER anchoring unit."


class ErTransit(OutwardTransit):
    source = (
        "Borrow PLEKHM2 encounter 1/(U³ T), transit 1/(U T), 1 U "
        "track midpoint and one effective ATP per trip. Return RHOG "
        "and motor at arrival. Keep moved ER outside anchor cohort."
    )


rho, primed, moving, peripheral = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("er_rhog_gtp", "rhog_ktn1", "rhog_ktn1_kif5a_klc2", "peripheral_ktn1")
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("er_ktn1_access"),
    Access(pool=primed).named("rhog_ktn1_access"),
    # Kinectin here and DOCK5/ELMO1 in l08_dock5 both draw RhoG-GTP.
    Access(pool=rho).named("rhog_gtp_access"),
    KtnRho(scaffold=free, partner=rho, assembled=primed),
    ErTransit(docked=primed, light=chain, motor=mobile, moving=moving, track=polymer,
              peripheral=peripheral, adaptor=rho, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
