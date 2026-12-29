"""Human-GEM MAR04196, RHEA:10401. Use the existing PLP-loaded KYAT1
and SNAT1 glutamine. The alpha nitrogen moves to LAT2/GPT alanine,
while the amide nitrogen exits as ammonium on NIT2 hydrolysis. C5 enters
the same 2-oxoglutarate pool used for kynurenate production. Select the
cytosolic glutaminase II route (PMC3412270), separate from matrix NIT2.
Borrow its 0.003 reactive open fraction for total oxoglutaramate and
0.3/T effective clearance at unit enzyme with rapid ring equilibration.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_nit2 import OmegaAmidase
from runs.contributions.l02_afmid import kyat1
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_lat2 import alanine
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamineTransfer(Component):
    source = (
        "PMC2474740 recombinant human GTK supports glutamine donation with "
        "phenylpyruvate. For MAR04196 assume pyruvate a minor acceptor at "
        "one tenth the l02_afmid coefficient. Dilute independent rates, "
        "with ring closure suppressing back-transfer."
    )
    enzyme: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    kgm: Stock = reads_amount(U)
    k = parameter(0.05 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * gln * pyr,
                     per_cycle=[spend(1, gln), spend(1, pyr), form(1, ala), form(1, kgm)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_nit2", U)
kgm = cell.stock(cytosol, "total_oxoglutaramate", U)
reaction = GlutamineTransfer(enzyme=kyat1, gln=glutamine, pyr=pyruvate, ala=alanine, kgm=kgm)
hydrolysis = OmegaAmidase(enzyme=active, kgm=kgm, keto=keto, ammonium=ammonium).named("cyto_nit2")
parts: tuple[Component, ...] = (
    reaction,
    hydrolysis,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, kgm: 0 * U}
