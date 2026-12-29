"""Q9NRG0. Histone-fold pairing partitions the shared SNF2H motor.

PMID 14759371 human reconstitution supports CHRAC1-POLE3 binding
to BAZ1A and enhancement of ACF-dependent nucleosome sliding.
Use one SMARCA5 per effective motor unit with assembly and loss
through the existing l06_norc free pool. Count only soluble POLE3
outside polymerase epsilon. Ignore subunit replacement in the pulse.

At fixed BAZ1A, POLE3 and nuclear myosin vary CHRAC1. Follow SNF2H
left for B-WICH and the shared 47S route. Compare sliding of a separate
array cohort, counting one repositioned site per effective ATP budget
with ADP and phosphate returned. Histones stay on DNA. No claim about
the sign of a transcriptional effect of spacing itself.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_norc import snf2h
from runs.contributions.l07_bwich import RdnaExposure, atp_c, adp_c, phosphate_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ChracContact(BAF45Binding):
    source = "Borrow B-WICH association 1/(U T) and release 0.5/T for all assembly steps."


class ArraySliding(RdnaExposure):
    source = (
        "Assume full CHRAC matches B-WICH 0.4/(U² T) and basal ACF "
        "has half this rate to represent qualitative enhancement. One "
        "effective ATP per step without modeling base-pair distances."
    )


baz, small, pole, pair, acf, chrac, before, after = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "free_baz1a", "free_chrac1", "free_pole3", "chrac1_pole3", "smarca5_baz1a",
        "smarca5_baz1a_chrac1_pole3", "array_before_spacing", "array_after_spacing",
    )
)
parts: tuple[Component, ...] = (
    ChracContact(scaffold=small, partner=pole, assembled=pair).named("chrac_histone_fold"),
    ChracContact(scaffold=snf2h, partner=baz, assembled=acf).named("acf_assembly"),
    ChracContact(scaffold=acf, partner=pair, assembled=chrac).named("chrac_assembly"),
    RemodelerAccess(pool=pair).named("chrac_pair_access"),
    RemodelerAccess(pool=acf).named("acf_access"),
    RemodelerAccess(pool=before).named("spacing_access"),
    *(ArraySliding(enzyme=motor, closed=before, opened=after, atp=atp_c, adp=adp_c,
                   phosphate=phosphate_c, activity=k / (U * U * T)).named(label)
      for motor, k, label in ((acf, 0.2, "acf_spacing"), (chrac, 0.4, "chrac_spacing"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
