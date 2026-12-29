"""Q8WVD5. PMID 24105792 and GO:0051865 IDA L575223 support
RNF141 autoubiquitination in a cellular assay. Follow the first
transfer on a membrane-associated cohort only. No external client,
subsequent chain topology, activity change or disposal inferred.
Compare RNF181 donor occupancy at matched UBA1 supply. Count one
RNF141 per state, one E2 in held and one Ub in held or modified.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_klhdc10 import TailTagging, charged, e2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RnfSelfTransfer(TailTagging):
    source = (
        "Use the shared cytosolic UBE2D pool as a replaceable donor "
        "proxy. Endogenous E2 and cis versus trans geometry unresolved. "
        "Assume one competent RNF141 site per encounter at 1/(U T) "
        "and first transfer at 1/T on the RNF181 scale."
    )


active, held, modified = states = tuple(cell.stock(cytosol, name, U) for name in (
    "membrane_rnf141", "rnf141_ube2d_ub", "rnf141_first_ub",
))
parts: tuple[Component, ...] = (
    RnfSelfTransfer(occupied=active, e2=e2, package=charged, complexed=held, tagged=modified),
    Access(pool=active).named("rnf141_access"),
    synthesis(active, 0 * U / T, source="Optional membrane pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T free lifetime from RNF181."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
