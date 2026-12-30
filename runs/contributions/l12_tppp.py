"""O94811 RHEA:19669. PMID 21316364 reports Mg-dependent TPPP
GTPase in vitro. PMID 21995432 indicates zinc sensitivity. Fix metal
availability in the catalytically competent regime. PMID 20308065
supports HDAC6 inhibition and enhanced tubulin K40 acetylation.
Test an optional oligodendrocyte pulse without assuming that hydrolysis
is required for inhibitory binding.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_hdac6 import mobile
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TPPPPartition(Component):
    source = (
        "Assume one TPPP per HDAC6 unit in a fully inhibited complex. "
        "For a limiting comparison only free TPPP hydrolyzes GTP. Use "
        "1/T capture at unit partner, 2 T residence and a 2/T free pool "
        "ceiling. Assume 1 U GTP half-scale and 0.2/T maximal turnover, "
        "slower than capture. Water implicit. l09_hsf1 allocates HDAC6."
    )
    free: Stock = reads_amount(U)
    hdac: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.2 / T, nonnegative=True)
    inhibit = cycle(rate=binding * free * hdac,
                    per_cycle=[move(1, free, bound), spend(1, hdac)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, hdac)])
    hydrolyze = cycle(rate=turnover * free * gtp / (half + gtp),
                      per_cycle=[move(1, gtp, gdp), form(1, pi)], publish_extent=True)


free = cell.stock(cytosol, "active_tppp", U)
bound = cell.stock(cytosol, "tppp_hdac6", U)
reaction = TPPPPartition(free=free, hdac=mobile, bound=bound, gtp=gtp, gdp=gdp, pi=phosphate_c)
# Newly supplied TPPP must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_tppp
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as tppp_location
from runs.nuclear_inventory import cell as tppp_inventory
from runs.contributions.l09_turnover import Access as tppp_access
tppp_unloaded = tppp_inventory.stock(tppp_location, "tppp_unloaded", U)
tppp_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(tppp_unloaded, 0 * U / T, source="Optional finite TPPP pulse."),
    degradation(tppp_unloaded, tppp_retirement, source="Borrow free HDAC6 lifetime."),
)
# Bound holds both proteins. Free GTP also drives TBCD dimer exchange.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
start[tppp_unloaded] = 0 * U
parts = (*parts,
    tppp_access(pool=tppp_unloaded).named("bl_tppp_unloaded_access"),
)
