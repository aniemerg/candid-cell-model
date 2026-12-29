"""R-HSA-9619666, PMID 11430802. Select a Schwann cell pulse
of extended matriglycan-bearing alpha/beta DAG1 without the muscle
sarcoglycan assembly. Use one L-periaxin homodimer docking position
and one DRP2 per patch. Assume beta-tail docking after extracellular
laminin-211 capture. Reverse-order escape limits simultaneous release.
Compare nidogen access to laminin and DAG1 anchoring as DRP2 varies.
One DAG1 pair and one laminin trimer per external contact or bridge.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_matriglycan_cap import long_out
from runs.contributions.l05_laminin211 import outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SchwannApposition(MatrixContact):
    source = (
        "Borrow laminin matrix 1/(U T) capture and 0.1/T escape "
        "for extracellular contact, assume 0.5/T release for each "
        "cytosolic interaction. Calcium permissive. Closed pulse."
    )


prx, drp2, pair, contact, bridge = states = tuple(cell.stock(cytosol, name, U) for name in (
    "l_periaxin_dimer", "available_drp2", "l_prx_drp2", "schwann_dag1_ln211", "prx_drp2_dag1_ln211",
))
parts: tuple[Component, ...] = (
    SchwannApposition(receptor=prx, matrix=drp2, bound=pair).named("periaxin_drp2"),
    SchwannApposition(receptor=long_out, matrix=outside, bound=contact,
                      release=0.1 / T).named("schwann_laminin"),
    SchwannApposition(receptor=contact, matrix=pair, bound=bridge).named("schwann_drp2_docking"),
    Access(pool=pair).named("periaxin_drp2_access"),
    Access(pool=contact).named("schwann_dag1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
