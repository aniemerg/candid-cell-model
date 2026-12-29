"""Reactome R-HSA-9023171. PMID 22993210, beta-cell granules:
MYRIP associates with BR-MyoVa under cAMP potentiation. Isolate this
incremental route with permissive rabphilin and shared MYO5A assigned
to BR in this context. Compare external insulin and INSR occupancy at
fixed calcium with varying PKA. Count one mature insulin equivalent
through each cargo state and receptor capture. No GLUT4 pulse here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_mlph import PigmentCapture, filament, atp_c, adp_c, phosphate_c
from runs.contributions.l03_pkig import active
from runs.contributions.l06_insr import insulin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab11b import free
from runs.contributions.l12_myo7a import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaGranuleTransit(PigmentCapture):
    source = ("Borrow ordered Rab27A-GTP and adaptor capture, 2 T escape, "
              "1 T motor loading and transit at unit partners. Assume one "
              "effective ATP step per cargo unit with Rab and marked "
              "MYRIP recycled. U normalizes occupancy per insulin equivalent.")


class BetaPotentiation(Component):
    source = ("Model PKA-dependent licensing as one effective phosphate "
              "retained on MYRIP through recycling. Assume 1/T modification "
              "and calcium-triggered fusion at unit inputs with available "
              "fusion machinery and rapid extracellular dispersal.")
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    trigger: Stock = reads_amount(U)
    cortical: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    fusion = parameter(1 / (U * T), nonnegative=True)
    license = cycle(rate=activity * kinase * plain * donor,
                    per_cycle=[move(1, plain, ready), move(1, donor, spent)])
    release = flow(source=cortical, target=outside, rate=fusion * trigger * cortical,
                   publish_total=True)


cargo, rab, ready, engaged, moving, cortical = (
    cell.stock(cytosol, "beta_granule_" + name, U) for name in (
        "mature_insulin", "rab27a_gtp", "phospho_myrip", "myrip_insulin",
        "myo5a_insulin", "cortical_insulin",
    )
)
# l11_insulin_exocytosis replaces the lumped release rate by fusion through assembled
# STX1A:SNAP25:VAMP2 sets. Its residual parameter at 1 restores the law written here.
potentiation = BetaPotentiation(kinase=active, plain=adaptor, ready=ready, donor=atp_c, spent=adp_c,
                                trigger=calcium, cortical=cortical, outside=insulin)
parts: tuple[Component, ...] = (
    Access(pool=adaptor).named("myrip_access"),
    Access(pool=cortical).named("beta_granule_cortical_access"),
    potentiation,
    BetaGranuleTransit(cargo=cargo, rab=rab, adaptor=ready, engaged=engaged, motor=free,
                       moving=moving, tracks=filament, peripheral=cortical,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, rab, ready, engaged, moving, cortical)}
