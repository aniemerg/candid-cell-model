"""R-HSA-1592229 PMID 16911507. Model TFAM migration with
a generic matrix presequence route (R-HSA-1299478). Use the
ATP5B sequential handoff approximation with permissive potential.
Delay DNA binding and LONP1 access until processing is complete.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_p5cs as pam
from runs.contributions.l03_beta_import import BetaMotor
from runs.contributions.l03_mpp_beta import BetaProcessing, mpp
from runs.contributions.l03_tfam import free as mature
from runs.contributions.l03_tfam_promoter import precursor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


def matrix_delivery(name, cargo, product):
    outer = cell.stock(cytosol, "tom_engaged_" + name, U)
    ims, inner, held, incoming, bound, leader = (
        cell.stock(matrix, state + name, U) for state in (
            "ims_pre_", "timm23_pam_", "hspa9_adp_", "imported_pre_", "mpp_pre_", "released_leader_",
        )
    )
    return (
        TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=ims).named(name + "_tom"),
        pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named(name + "_pam"),
        BetaMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=held,
                  imported=incoming, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named(name + "_motor"),
        BetaProcessing(enzyme=mpp, precursor=incoming, occupied=bound, mature=product,
                       leader=leader).named(name + "_cleavage"),
    ), {s: 0 * U for s in (outer, ims, inner, held, incoming, bound, leader)}


# Compare free TFAM at matched translation with increasing P5CS
# transit. One released leader counts each new mature TFAM even
# after phosphorylation, packaging or LONP1 retirement.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("tfam", precursor, mature)
