"""PMID 15357836 reports low Rab27B expression in normal human
melanocytes and evidence for a Rab27B–MLPH–exon F MYO5A complex.
Transfer the contact to a minor melanosome cohort as a sensitivity
case. Supply preloaded Rab27B here in place of an equal contribution
to l11_rab27b. Do not draw GTP-Rab from secretory multivesicular
bodies. The liver MLPH estimate cannot calibrate melanocyte U.

At fixed Rab27A and MLPH compare peripheral pigment delivery and
MYO5A available for RAB11B. Engaged and moving contain one cargo,
MLPH and GTP-Rab27B each. Only moving carries the motor. Delivery
returns the adaptor, Rab and motor while preserving cargo identity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_mlph as pigment
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class MinorPigmentRoute(pigment.PigmentCapture):
    source = (
        "Borrow Rab27A unit capture and docking hazards, 2 T escape, "
        "one ATP step on actin, and no Rab reset during this pulse. "
        "Paralog efficiencies are unknown. Require the same cargo "
        "and shared exon F motor as for Rab27A."
    )


rab, engaged, moving = states = tuple(cell.stock(pigment.melanosome, name, U) for name in (
    "melanosomal_rab27b_gtp", "cargo_rab27b_mlph", "myo5a_rab27b_mlph_cargo",
))
parts: tuple[Component, ...] = (
    MinorPigmentRoute(cargo=pigment.delivered, rab=rab, adaptor=pigment.adaptor, engaged=engaged,
                      motor=pigment.free, moving=moving, tracks=pigment.filament,
                      peripheral=pigment.peripheral, atp=pigment.atp_c,
                      adp=pigment.adp_c, pi=pigment.phosphate_c),
    Access(pool=pigment.adaptor).named("melanosomal_mlph_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
