"""CPX-2821 and PMC4276872 support a quaternary assembly with
both PDZ scaffolds. PMC6672440 supports MYO7A-dependent localization
in developing cochlear hair cells. Test transport of a preassembled
subset as a hypothesis. Treat available WHRN as full-length sites,
with TRPV1 and pigment pulses omitted in this hair-cell context.

Compare free MYO7A and delivered links across PDZD7 inputs. Assume
one functional equivalent of each component, unresolved copy numbers.
Both half-complexes and their assembled descendants count toward
their respective chains. Only moving holds one motor unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_myo10 import FilopodialTransit, atp_c, adp_c, phosphate_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_whrn import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_myo7a import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnkleContact(BAF45Binding):
    source = (
        "Choose WHRN with transmembrane USH2A and PDZD7 with ADGRV1 "
        "before joining. Assume 1/(U T) association and 2 T escape "
        "for each contact, including motor capture."
    )


class AnkleDelivery(FilopodialTransit):
    source = (
        "Transfer actin bundle transit 1/(U T), 1 U track half-scale "
        "and one effective ATP per trip to the lower stereociliary "
        "shaft. Assume rapid motor return at the ankle region."
    )


usherin, adgrv1, pdzd7, left, right, joined, moving, ankle = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "membrane_ush2a", "available_adgrv1", "free_pdzd7", "ush2a_whrn",
        "adgrv1_pdzd7", "assembled_ush2", "myo7a_ush2", "ankle_link_ush2",
    )
)
parts: tuple[Component, ...] = (
    *(Access(pool=s).named("ush2_access_" + str(i)) for i, s in enumerate((free, left, right, joined, moving))),
    *(AnkleContact(scaffold=x, partner=y, assembled=z).named(label) for x, y, z, label in (
        (usherin, free, left, "ush2_whrn"), (adgrv1, pdzd7, right, "ush2_pdzd7"),
        (left, right, joined, "ush2_join"), (joined, motor, moving, "ush2_myo7a"),
    )),
    AnkleDelivery(loaded=moving, tip=ankle, motor=motor, lattice=filament, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
