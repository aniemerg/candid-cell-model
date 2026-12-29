"""One KMT5B transfer changes the available H4K20 reader mode.

R-HSA-5651654 uses precursor K21. S0014579313007771 reports human
SUV420H1 and SUV420H2 preference for me1 substrates without detected
trimethylation in that assay. Select zinc-competent nuclear SUV420H1
and stop at me2. No SMYD3 assignment. Assume all free monomethyl
sites have the same nucleosome accessibility. Exclude bridges.

Compare absent and 0.5 U KMT5B at fixed L3MBTL1. Follow exchange
between two-site me1 bridges and one-site me2 occupancy, as well as
PHF8 competition. Count one site moved from me1 to me2 and one
SAM converted to SAH per transfer. A complete RSBN1 return recycles
the site but still costs the methyl donor and one 2-oxoglutarate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_aebp2 import AebpTransfer
from runs.contributions.l07_k20me2 import h4k20me2
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.nuclear_inventory import cell, nucleus


class K20Dimethylation(AebpTransfer):
    source = "S0014579313007771. Borrow dilute 0.3/(U² T) SAM transfer. Buffer protons."


active = cell.stock(nucleus, "active_kmt5b", U)
start: dict[Stock, Quantity] = {active: 0 * U}
parts: tuple[Component, ...] = (
    K20Dimethylation(enzyme=active, site=h4k20me1, product=h4k20me2, donor=sam, spent=sah),
    pt.synthesis(active, 0 * U / T, source="Optional nuclear KMT5B pulse."),
    pt.degradation(active, 0.05 / T, source="Borrow KMT2A 20 T mean active lifetime."),
)
