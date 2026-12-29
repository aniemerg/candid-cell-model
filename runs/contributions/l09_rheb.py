"""R-HSA-5672017. PMID 12869586 supports TSC2 GAP activity toward
Rheb in mammalian signaling. Distinguish intrinsic turnover during
mTORC1 encounters from GAP action on accessible Rheb. Treat encounters
as rapid on the cytosolic membrane face, with no stable ternary complex.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions import l06_gator as rag
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RhebSwitch(Component):
    source = (
        "Approximate the fraction of encounters with GTP-Rheb by "
        "the loaded fraction of a conserved 1 U cohort. Gate entry "
        "into active mTORC1, leaving l11_rragc recruitment capacity "
        "in place. Assume intrinsic hydrolysis disengages mTORC1 at "
        "one fifth of basal departure at 1 U loaded Rheb. Borrow "
        "RagC unit GAP and 0.4/T reload scales at unit GTP."
    )
    surface: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruitment: Flow = reads_flow(U / T)
    intrinsic = parameter(0.1 / (U * T), nonnegative=True)
    stimulated = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.4 / (U * T), nonnegative=True)
    activate = control(target=recruitment, replace=recruitment.baseline * loaded / (1 * U))
    disengage = cycle(rate=intrinsic * loaded * surface,
                      per_cycle=[spend(1, loaded), spend(1, surface), form(1, soluble),
                                 form(1, resting), form(1, pi)])
    hydrolyze = cycle(rate=stimulated * gap * loaded,
                      per_cycle=[spend(1, loaded), form(1, resting), form(1, pi)])
    reload = cycle(rate=exchange * resting * donor,
                   per_cycle=[spend(1, resting), spend(1, donor), form(1, loaded), form(1, displaced)])


loaded = cell.stock(cytosol, "rheb_gtp", U)
resting = cell.stock(cytosol, "rheb_gdp", U)
gap = cell.stock(cytosol, "active_tsc1_tsc2_tbc1d7", U)
parts: tuple[Component, ...] = (
    RhebSwitch(surface=rag.active, soluble=rag.soluble, loaded=loaded, resting=resting,
               gap=gap, donor=gtp, displaced=gdp, pi=phosphate_c, recruitment=rag.access.recruit),
    Access(pool=loaded).named("rheb_gtp_access"),
    synthesis(gap, 0.025 * U / T, source="Assume assembly at GATOR1 supply scale."),
    degradation(gap, 0.05 / T, source="Borrow GATOR1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {loaded: 0.5 * U, resting: 0.5 * U, gap: 0.5 * U}
