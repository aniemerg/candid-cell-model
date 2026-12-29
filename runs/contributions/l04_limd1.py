"""PMID 28683311. Human cell evidence for AKT3-dependent
AGO2 S387 phosphorylation and LIMD1-assisted TNRC6A recruitment.
Apply to the neuronal MECP2 message cohort as an optional effector
choice. Use the existing miR-132-loaded AGO2, with unmodified
material still eligible for TNRC6C. Assume one LIMD1 and TNRC6A
per phosphorylated unit, DDX6 permissive. Restrict to a short
pulse without phosphate or guide loss on this branch.

Compare TNRC6C demand and MECP2 translation at fixed AKT3 while
varying LIMD1. Include marked, paired, ready and bound in AGO2,
guide and phosphate totals. One message is withheld only during
the final contact. Do not debit ATP for repeated template binding.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_mir132 as target
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l05_mitf_gsk import MitfKinase, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ago2Mark(MitfKinase):
    source = "Borrow AKT1 scale of 1 T at unit kinase and ATP. One ATP per marked AGO2."


akt3, marked, limd1, paired, tnrc6a, ready, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "active_akt3", "ago2_ps387_mir132", "free_limd1", "limd1_ago2_ps387_mir132",
        "available_tnrc6a", "tnrc6a_limd1_ago2_mir132", "mecp2_tnrc6a_limd1_ago2_mir132",
    )
)
parts: tuple[Component, ...] = (
    synthesis(akt3, 0 * U / T, source="Optional active cytosolic AKT3 input."),
    degradation(akt3, 0.1 / T, source="Assume 10 T free lifetime as for AGO2."),
    Ago2Mark(enzyme=akt3, before=target.loaded, after=marked, atp=atp_c, adp=adp_c),
    Access(pool=paired).named("limd1_ago2_access"),
    Access(pool=ready).named("limd1_tnrc6a_access"),
    # The LIMD1 route here and direct AGO2:miR-26 pairing (l04_tnrc6a_ago2) both draw TNRC6A.
    Access(pool=tnrc6a).named("available_tnrc6a_access"),
    # Match the miR-132 unit encounter and 1 T residence per contact.
    *(CapPartner(cap=previous, partner=partner, occupied=joint, association=1 / (U * T),
                 dissociation=1 / T).named("limd1_" + name)
      for name, previous, partner, joint in (
          ("ago2", marked, limd1, paired), ("effector", paired, tnrc6a, ready),
          ("mecp2", ready, target.message, bound),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
