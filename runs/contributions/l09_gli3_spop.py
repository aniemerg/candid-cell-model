"""R-HSA-5635856. PMID 19955409 supports multiple degrons for
SPOP recognition. Select full-length nuclear GLI3 and an intact
SPOP ligase unit. Supply the doubly phosphorylated pulse separately
from l12_stk36, which accounts for only one phosphorylation.
Compare DAXX tagging and nuclear UBE2D3 availability. Retain both
phosphates throughout, one Ub in recruited and modified, and one
ligase in bound, recruited and modified. No disposal inferred from
one modification.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_klhdc10 import TailCapture, TailTagging
from runs.contributions.l09_nosip import idle, loaded
from runs.contributions.l09_spop import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class GliThreeDock(TailCapture):
    source = (
        "Pool degron contacts into one productive binding at "
        "1/(U T) and assume dissociation 1 T after transfer. "
        "Borrow KLHDC10 timing without its tail specificity."
    )


class GliThreeTransfer(TailTagging):
    source = (
        "Use nuclear UBE2D3 as replaceable E2. Assume recruitment "
        "at 1/(U T), transfer at 1/T and retention of the initial "
        "product on CUL3-RBX1-SPOP before dissociation."
    )


client, bound, recruited, modified, released = states = tuple(cell.stock(nucleus, name, U) for name in (
    "two_p_gli3", "spop_two_p_gli3", "ube2d3_ub_spop_two_p_gli3",
    "spop_ub_two_p_gli3", "ub_two_p_gli3",
))
parts: tuple[Component, ...] = (
    GliThreeDock(client=client, ligase=active, bound=bound, finished=modified, product=released),
    GliThreeTransfer(occupied=bound, e2=idle, package=loaded, complexed=recruited, tagged=modified),
    Access(pool=active).named("crl3_spop_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
