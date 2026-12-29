"""Resolve the partner nucleotide state of the shared 1 U Rag heterodimers.

Track two marginals of the same cohort: the A/B arm in l06_gator and C
here. Assume all partners are C, with no RagD contribution. Do not add
the two arm totals to infer the number of heterodimers.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l06_gator as rag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RagCState(Component):
    source = (
        "Q9HB90 row 693788 IMP, human RRAGC curated Function PMIDs "
        "31601708 and 31601764. Raptor recognition requires RagC-GDP "
        "with RagA/B-GTP. Assume FLCN-FNIP drives hydrolysis on membrane "
        "heterodimers at 1/T per unit active GAP. Borrow the A/B 0.4/T "
        "reload assumption and buffered nucleotides. Stable dimer amount "
        "during the pulse. No inference of downstream kinase turnover."
    )
    gap: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.4 / T, nonnegative=True)
    license = flow(source=gtp, target=gdp, rate=hydrolysis * gap * gtp, publish_total=True)
    reload = flow(source=gdp, target=gtp, rate=exchange * gdp)


class RaptorAccess(Component):
    source = (
        "Assume independent nucleotide occupancy across the two arms. "
        "Estimate double-positive amount as A/B-GTP times C-GDP fraction. "
        "Normalize to the reference 1 U C cohort. Cap the original request "
        "at its 2/(U T) recruitment coefficient times eligible pairs and "
        "soluble mTORC1. Keep the original release and message regulation."
    )
    ab_gtp: Stock = reads_amount(U)
    c_gdp: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    recruitment = parameter(2 / (U * U * T), nonnegative=True)
    gate = share(soluble, capacity=recruitment * ab_gtp * c_gdp * soluble, grant=proportional)


gap = cell.stock(cytosol, "lysosomal_active_flcn_fnip", U)
gtp = cell.stock(cytosol, "rag_c_gtp", U)
gdp = cell.stock(cytosol, "rag_c_gdp", U)
switch = RagCState(gap=gap, gtp=gtp, gdp=gdp)
access = RaptorAccess(ab_gtp=rag.gtp, c_gdp=gdp, soluble=rag.soluble)
supply = synthesis(gap, 0.025 * U / T, source="Match illustrative GATOR1 assembly scale.")
loss = degradation(gap, 0.05 / T, source="Assume 20 T mean active lifetime as for GATOR1.")
parts: tuple[Component, ...] = (switch, access, supply, loss)
start: dict[Stock, Quantity] = {gap: 0.5 * U, gtp: 0.5 * U, gdp: 0.5 * U}
