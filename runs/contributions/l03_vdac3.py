"""Q9Y277 RHEA:29823 PMID 31935282. Reconstituted VDAC3 gave
similar open conductance but lower blocker on-rates than VDAC1.
Borrow a tenfold on-rate difference for soluble tubulin during a
permissive voltage interval. Assume equal dissociation kinetics,
rapid exchange and negligible bulk tubulin depletion.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions import l03_vdac1 as v1
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubulinBlock(Component):
    source = (
        "PMID 31935282. Assume blocked chloride throughput negligible. "
        "Use 1 U tubulin midpoint for VDAC1 and 10 U for VDAC3, "
        "applying equal attenuation to both directions per isoform."
    )
    tubulin: Stock = reads_amount(U)
    in1: Flow = reads_flow(U / T)
    out1: Flow = reads_flow(U / T)
    in3: Flow = reads_flow(U / T)
    out3: Flow = reads_flow(U / T)
    _one = (1 * U) / (1 * U + tubulin)
    _three = (10 * U) / (10 * U + tubulin)
    attenuate1 = control(target=in1, replace=in1.baseline * _one)
    return1 = control(target=out1, replace=out1.baseline * _one)
    attenuate3 = control(target=in3, replace=in3.baseline * _three)
    return3 = control(target=out3, replace=out3.baseline * _three)


active = cell.stock(cytosol, "open_outer_membrane_vdac3", U)
route = v1.OuterPore(channel=active, bulk=v1.chloride_in, local=v1.local).named("vdac3_chloride")
original = v1.parts[0]
block = TubulinBlock(tubulin=soluble, in1=original.enter, out1=original.leave,
                     in3=route.enter, out3=route.leave)
# Measured: non-dividing primary human hepatocyte VDAC3 half-lives 165.179
# and 165.18 h (Mathieson et al., PMID 29449567, row 5318, gene-level).
# Mean on a 10 min per T clock, replacing the borrowed 20 T lifetime.
loss = 0.693147 / (165.1795 * 6 * T)
parts: tuple[Component, ...] = (
    route, block, Access(pool=v1.local).named("ims_chloride_access"),
    # Open pores are drawn by basal loss and by Parkin in l03_vdac3_prkn.
    Access(pool=active).named("open_vdac3_access"),
    synthesis(active, loss * (0.5 * U), source="Assume half-unit competent pore supply balance."),
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 5318."),
)
# At equal total pore amounts compare transient local chloride after
# tubulin release. Both channels preserve bulk plus local chloride.
start: dict[Stock, Quantity] = {active: 0.5 * U}
