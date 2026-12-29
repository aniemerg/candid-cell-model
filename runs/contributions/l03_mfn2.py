"""O95140 RHEA:19669 PMID 28114303. Count a trans contact between
two accessible MFN2 molecules on apposed outer membranes. A completed
GTPase cycle releases both partners without asserting successful fusion.
PMID 21173115 supports Parkin-dependent mitofusin ubiquitination.
Follow initial tagging only, before extraction and degradation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_pink1_ub as ub
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitofusinContact(Component):
    source = (
        "Assume two GTP per paired cycle, unit half occupancy and "
        "1 T contact lifetime. Pairing coefficient absorbs apposition. "
        "Only unpaired molecules are available to locally retained "
        "phospho-Parkin. Assume one tag commits a molecule to the "
        "PINK1-accessible seed pool. Match existing UBE2L3 transfer scale."
    )
    free: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    tagging = parameter(1 / (U * U * T), nonnegative=True)
    _loaded = free * gtp / (1 * U + gtp)
    dock = cycle(rate=binding * _loaded * _loaded,
                 per_cycle=[spend(2, free), spend(2, gtp), form(1, pair)])
    release = cycle(rate=turnover * pair,
                    per_cycle=[spend(1, pair), form(2, free), form(2, gdp), form(2, pi)],
                    publish_extent=True)
    tag = cycle(rate=tagging * free * ligase * charged,
                per_cycle=[move(1, free, seed), move(1, charged, idle)], publish_extent=True)


active = cell.stock(cytosol, "outer_membrane_mfn2", U)
paired = cell.stock(cytosol, "mfn2_trans_pair_two_gtp", U)
route = MitofusinContact(free=active, pair=paired, gtp=gtp, gdp=gdp, pi=phosphate_c,
                         ligase=ub.parkin_p, charged=ub.charged, idle=ub.idle, seed=ub.seed)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("mfn2_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady delivery at unit free MFN2."),
    degradation(active, 0.05 / T, source="Assume 20 T unpaired lifetime."),
)
# Hold initial seed fixed and vary charged E2. Each new tag removes
# one free partner. Count two additional MFN2 per occupied pair.
start: dict[Stock, Quantity] = {active: 1 * U, paired: 0 * U}
