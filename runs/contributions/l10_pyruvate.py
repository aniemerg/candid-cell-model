"""ENO1 and the starting PEP pulse supply cytosolic PKLR.

MAR04573, RHEA:30793. A finite optional dGDP pulse can divert PEP
from ATP regeneration. Each turn leaves one pyruvate for LDH and
preserves its nucleotide family. No dGDP synthesis assumed here.
Keep the distinct optional muscle PKM1 sites in l10_pkm.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyruvateKinase(Component):
    source = (
        "R03 P30613 GO:0004743 (EXP 234641,234643), cytosol GO:0005829 "
        "(TAS 234663-4). Assume PKLR is present in this illustrative cell, "
        "buffered protons and forward turnover only. Assume 1 U ADP "
        "midpoint and 1/10 weight for dGDP as for dADP in l10_pkm. "
        "Calibrate 0.3 U/T for reference 1 U each PEP, ADP and enzyme."
    )
    sites: Stock = reads_amount(U)
    dgdp: Stock = reads_amount(U)
    dgtp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(0.6 / (U * T), nonnegative=True)
    weight = parameter(0.1, nonnegative=True)
    _capacity = activity * sites * donor / (1 * U + adp + weight * dgdp)
    deoxy = cycle(
        rate=_capacity * weight * dgdp,
        per_cycle=[spend(1, donor), spend(1, dgdp), form(1, product), form(1, dgtp)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=_capacity * adp,
        per_cycle=[spend(1, donor), spend(1, adp), form(1, product), form(1, atp)],
        publish_extent=True,
    )


class CytosolicADPAccess(Component):
    source = "Split synthetic ADP turnover capacity in proportion to requests."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    sharing = share(available, capacity=capacity * available, grant=proportional)


pep = cell.stock(cytosol, "phosphoenolpyruvate", U)
pyruvate = cell.stock(cytosol, "pyruvate", U)
active = cell.stock(cytosol, "active_pklr_sites", U)
dgdp = cell.stock(cytosol, "dgdp", U)
dgtp = cell.stock(cytosol, "dgtp", U)
kinase = PyruvateKinase(donor=pep, product=pyruvate, adp=adp_c, atp=atp_c,
                        sites=active, dgdp=dgdp, dgtp=dgtp)
access = CytosolicADPAccess(available=adp_c)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


# Newly supplied PKLR must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_pklr
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as pklr_location
from runs.nuclear_inventory import cell as pklr_inventory
from runs.contributions.l09_turnover import Access as pklr_access
pklr_unloaded = pklr_inventory.stock(pklr_location, "pklr_unloaded", U)
pklr_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    access, kinase,
    synthesis(pklr_unloaded, 0.05 * U / T, source="Effective assembly balancing unit site supply."),
    degradation(pklr_unloaded, pklr_retirement, source="Borrow PGK1 active lifetime of 20 T."),
    SharedDraw(pool=dgtp).named("cytosol_dgtp_shared_draw"),
    # l03_pklr_fbp also draws free sites, into the ligand-bound form.
    SharedDraw(pool=active).named("cytosol_active_pklr_sites_shared_draw"),
    # Two dozen modules draw this product -- PDH, LDH, the transaminases,
    # the SMCT1 and SMCT2 symports in l11_smct1 and l08_smct2 -- and it
    # had no published split at all. Its one policy belongs here.
    SharedDraw(pool=pyruvate, ceiling=3 / T).named("cytosol_pyruvate_shared_draw"),
)
# Synthetic pulse, no preexisting product in this cohort. Rates above are illustrative.
start: dict[Stock, Quantity] = {pep: 2 * U, pyruvate: 0 * U, active: 1 * U, dgdp: 0 * U, dgtp: 0 * U}
start[pklr_unloaded] = 0 * U
parts = (*parts,
    pklr_access(pool=pklr_unloaded).named("bl_pklr_unloaded_access"),
)
