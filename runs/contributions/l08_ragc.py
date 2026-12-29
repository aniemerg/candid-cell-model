"""Resolve the partner side of the existing lysosomal Rag switch.

Q5VZM2 row 478383 (EXP, PMID 23723238). Treat the l06_gator RagA/B
cohort as RagB for this scenario. Its GATOR1 hydrolysis and reloading
remain the only owners of RagB state. PMC2475333 and PMC3867817 support
RagB-GTP with RagC-GDP for raptor binding, FLCN-FNIP GAP acting on RagC.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l06_gator as rag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PartnerSwitch(Component):
    source = (
        "Assume one persistent RagC per RagB. Track marginal nucleotide "
        "distributions and approximate joint occupancy by independence. "
        "Ignore intersubunit allostery. Use buffered nucleotide exchange "
        "as in RagSwitch. Both subunits stay on the cytosolic lysosome face."
    )
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    # Match partner hydrolysis at 0.5 U GAP to fully stimulated GATOR1
    # at its reference abundance. Use a separate borrowed reload scale.
    catalysis = parameter(2 / (U * T), nonnegative=True)
    exchange = parameter(0.4 / T, nonnegative=True)
    hydrolyze = flow(source=loaded, target=permissive, rate=catalysis * gap * loaded,
                     publish_total=True)
    reload = flow(source=permissive, target=loaded, rate=exchange * permissive)
    # Cap only the existing recruitment, using its own bound rate and
    # the fraction of the conserved 1 U partner cohort in GDP state.
    admission = share(soluble, capacity=rag.access.recruitment * signal * soluble
                      * permissive / (1 * U), grant=proportional)


gap = cell.stock(cytosol, "lysosomal_flcn_fnip2", U)
loaded = cell.stock(cytosol, "ragc_gtp", U)
permissive = cell.stock(cytosol, "ragc_gdp", U)
switch = PartnerSwitch(gap=gap, loaded=loaded, permissive=permissive, signal=rag.gtp, soluble=rag.soluble)
supply = synthesis(gap, 0.025 * U / T, source="Assume active supply on GATOR1 scale.")
loss = degradation(gap, 0.05 / T, source="Assume the same 20 T mean lifetime as GATOR1.")
parts: tuple[Component, ...] = (switch, supply, loss)
# The two marginal totals represent the same dimers, not extra Rag complexes.
start: dict[Stock, Quantity] = {gap: 0.5 * U, loaded: 0.5 * U, permissive: 0.5 * U}
