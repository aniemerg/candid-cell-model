"""PMC2962477, mouse C2C12 data support Mef2D beta exon
repression by MBNL3. PMC3074124 reports increased INSR exon 11
inclusion by 38 and 44 percentage points with MBNL1 and MBNL3
in a reporter comparison. Borrow direction for a conditional human
myoblast cohort. Assume U2AF use as in the MBNL1 mechanism. Match
encounter rates to avoid fitting cellular kinetics to reporter shifts.

Vary nuclear MEF2D precursor at fixed MBNL3 and INSR for INSR long
template and U2AF availability. Count one MBNL3 per occupied RNA
and one U2AF on the committed INSR. Count each MEF2D through
either outcome and TAP transit. Stop at delivered templates.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_insr_mbnl1 as insr, l04_cd44_v10 as choice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class InsrThree(insr.InsrInclusion):
    source = "Assume 1 T unit commitment and 1 T resolution as for MBNL1."


class MefBeta(choice.V10Repression):
    source = "Assume 1 T unit capture and 1 T splicing for either outcome."


free, committed, precursor, bound, included, skipped, first, second = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_mbnl3", "insr_mbnl3_u2af", "mef2d_pre", "mef2d_mbnl3",
        "mef2d_plus_beta", "mef2d_minus_beta", "tap_mef2d_plus_beta", "tap_mef2d_minus_beta",
    )
)
long = cell.stock(cytosol, "mef2d_plus_beta_message", U)
short = cell.stock(cytosol, "mef2d_minus_beta_message", U)
parts: tuple[Component, ...] = (
    insr.Access(pool=free).named("mbnl3_access"),
    insr.Access(pool=precursor).named("mef2d_beta_access"),
    InsrThree(precursor=insr.insr.pre, factor=free, auxiliary=insr.af.free_u2af,
              bound=committed, long=insr.insr.long),
    MefBeta(precursor=precursor, factor=free, bound=bound, included=included, skipped=skipped),
    choice.export.HostDelivery(nuclear=included, receptor=choice.export.tap.pair,
                               loaded=first, message=long).named("mef2d_beta_export"),
    choice.export.HostDelivery(nuclear=skipped, receptor=choice.export.tap.pair,
                               loaded=second, message=short).named("mef2d_skip_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, long, short)}
