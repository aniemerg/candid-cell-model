"""Q9BYC8 PMIDs 25278503 and 28892042. Count one MRPL32
per mitochondrial 39S assembly. Preserve the incoming leader for
the m-AAA processing model in l03_afg3l2 (PMC6475807) and l03_spg7.
Do not also charge an MPP cleavage.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr, l03_p5cs as pam
from runs.contributions.l03_afg3l2 import precursor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


def preprotein(name, destination):
    """Assume TOM to TIM23-PAM, with one lower-bound HSPA9 ATP cycle."""
    message, inactive, engaged, cargo, outer = (
        cell.stock(cytosol, name + "_" + state, U)
        for state in ("mrna", "inactive", "ribosomes", "cargo", "tom_bound")
    )
    ims, inner, bound = (
        cell.stock(matrix, state + name, U) for state in ("ims_pre_", "timm23_pam_", "hspa9_adp_")
    )
    return (
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged,
                       product=cargo).named("translate_" + name),
        TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=ims).named(name + "_tom"),
        pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named(name + "_pam"),
        pam.MatrixMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=bound,
                        imported=destination, atp=pam.atp_m, adp=pam.adp_m,
                        pi=pam.phosphate).named(name + "_motor"),
    ), {s: 0 * U for s in (message, inactive, engaged, cargo, outer, ims, inner, bound)}


# Vary message at fixed scaffold. Each translated chain is either
# in transit, a free or protease-bound precursor, or counted by
# one leader release. Compare MTERF4 recruitment with EMRE competing
# for SPG7 and MRPL45 competing for matrix import.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = preprotein("mrpl32", precursor)
