"""R-HSA-1592229 PMID 16911507. Model TFAM migration with
a generic matrix presequence route (R-HSA-1299478). Use the
ATP5B sequential handoff approximation with permissive potential.
Delay DNA binding and LONP1 access until processing is complete.

GP-Q5JRX3-0008237. Every cargo sent through matrix_delivery left its
cleaved presequence in a released_leader_<name> stock that nothing
read, so leaders accumulated without limit in each of the modules that
use the helper. PITRM1 is the matrix presequence peptidase (EXP
evidence, PMID 19962426), and l03_pitrm1 already digests the COX4I1
and ATP5F1B leaders. The helper now gives each leader it creates the
same clearance, so one protease pool serves every cargo and competes
across them. Fragments are counted in parent equivalents, as there.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_p5cs as pam
from runs.contributions.l03_beta_import import BetaMotor
from runs.contributions.l03_mpp_beta import BetaProcessing, mpp
from runs.contributions.l03_pitrm1 import active as pitrm1
from runs.contributions.l03_tfam import free as mature
from runs.contributions.l03_tfam_promoter import precursor
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class LeaderClearance(Component):
    """Digest one cleaved presequence with the shared matrix peptidase."""

    source = (
        "PMID 19962426 gives PITRM1 metallopeptidase activity on "
        "presequences. Borrow the 1/T turnover and 1 U midpoint that "
        "l03_pitrm1 uses for the COX4I1 and ATP5F1B leaders, with zinc "
        "and water buffered. Each leader saturates the enzyme on its "
        "own; competition between leaders is only through the shared "
        "enzyme amount, not through one common denominator, so a large "
        "backlog of one leader does not slow the others as strongly as "
        "it does in l03_pitrm1. The product inhibition of MPP that "
        "l03_pitrm1 resolves for its two leaders is not repeated here."
    )
    protease: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    digest = flow(source=leader, target=fragments,
                  rate=turnover * protease * leader / (half + leader), publish_total=True)


def matrix_delivery(name, cargo, product):
    outer = cell.stock(cytosol, "tom_engaged_" + name, U)
    ims, inner, held, incoming, bound, leader = (
        cell.stock(matrix, state + name, U) for state in (
            "ims_pre_", "timm23_pam_", "hspa9_adp_", "imported_pre_", "mpp_pre_", "released_leader_",
        )
    )
    fragments = cell.stock(matrix, "digested_" + name + "_leader_equivalents", U)
    return (
        TomTransit(pore=free, cargo=cargo, engaged=outer, delivered=ims).named(name + "_tom"),
        pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named(name + "_pam"),
        BetaMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=held,
                  imported=incoming, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named(name + "_motor"),
        BetaProcessing(enzyme=mpp, precursor=incoming, occupied=bound, mature=product,
                       leader=leader).named(name + "_cleavage"),
        LeaderClearance(protease=pitrm1, leader=leader,
                        fragments=fragments).named(name + "_leader_clearance"),
    ), {s: 0 * U for s in (outer, ims, inner, held, incoming, bound, leader, fragments)}


# Compare free TFAM at matched translation with increasing P5CS
# transit. One released leader counts each new mature TFAM even
# after phosphorylation, packaging or LONP1 retirement.
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("tfam", precursor, mature)
