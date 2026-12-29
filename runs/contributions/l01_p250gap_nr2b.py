"""A7KAX9 with Q13224. PMID 12857875, rodent brain and neurons:
p250GAP, the ARHGAP32 isoform without the PX domain, is a Rho
family GAP enriched in the postsynaptic density. It binds the
GluN2B tail, sits with PSD-95, and is dephosphorylated and
redistributed on NMDA receptor stimulation. Nakazawa 2008,
J Neurochem, reports more RhoA activity and wider spines after
p250GAP knockdown.

Anchor mobile p250GAP on PSD-retained GluN2B and let only the
anchored GAP reset membrane RhoA-GTP. More retained GluN2B then
means less RhoA-GTP for DIAPH1 growth, ROCK targets and the other
readers of that pool. GluN2B retention by DLG4, its uptake and the
CDK5 delivery delay now feed into RhoA through this anchor. The
route is off without p250GAP supply.

This isoform is separate from the ER PX-RICS pool of l11_pxrics,
which keeps its own turnover. The receptor is read as an anchor and
is not consumed, so GAP occupancy of GluN2B is neglected. This
holds at low GAP supply. The direction of the NMDA-driven
redistribution is not resolved here and is left out. Vary retained
GluN2B at fixed p250GAP and RhoA exchange and compare RhoA-GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_arhgap18 import membrane, phosphate_c, signal
from runs.contributions.l06_dlc1 import LocalHydrolysis
from runs.contributions.l08_dlg4 import retained
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorAnchoring(Component):
    source = (
        "PMID 12857875 gives the GluN2B association, no affinity. "
        "Assumed: saturable anchoring with half occupancy at 1 U "
        "retained GluN2B, 1/T capture at saturation and 2 T "
        "residence. The anchor is read without depletion."
    )
    mobile: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    association = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    dock = flow(source=mobile, target=local, rate=association * mobile * anchor / (half + anchor))
    leave = flow(source=local, target=mobile, rate=off * local)


class AnchoredRhoReset(LocalHydrolysis):
    source = (
        "PMID 12857875 GAP activity toward RhoA and Cdc42 in vitro. "
        "RhoA is selected and Cdc42 is left out, not set to zero. "
        "Borrow the ARHGAP18 1/(U T) dilute coefficient. Water "
        "buffered. The GAP is retained through every reset."
    )


mobile = cell.stock(cytosol, "postsynaptic_p250gap", U)
local = cell.stock(cytosol, "glun2b_anchored_p250gap", U)
parts: tuple[Component, ...] = (
    ReceptorAnchoring(mobile=mobile, anchor=retained, local=local).named("l01_p250gap_glun2b_anchor"),
    AnchoredRhoReset(local=local, loaded=signal, resting=membrane,
                     pi=phosphate_c).named("l01_p250gap_rhoa_reset"),
    Access(pool=mobile).named("l01_p250gap_mobile_access"),
    synthesis(mobile, 0 * U / T, source="Optional postsynaptic p250GAP supply. No Translation makes it."),
    degradation(mobile, 0.1 / T, source="Borrow the PX-RICS 10 T lifetime. Anchored form protected."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, local: 0 * U}
