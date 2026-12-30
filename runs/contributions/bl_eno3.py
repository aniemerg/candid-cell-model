"""A muscle beta-enolase cohort shares 2-PG and PEP with ENO1 and ENO2.

Human ENO3, UniProtKB P13929, RHEA:10164, Human-GEM 2.2.0 MAR04363.
Only the beta homodimer is represented here. Do not count unpaired chains
as active sites. Other mixed dimers and exchange with the Z line are omitted.
Enable with a chain supply or an initial enzyme amount in a muscle scenario.
"""

from cellmodel import Component, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_phgdh import pg2
from runs.contributions.l10_pyruvate import pep
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.oligomerization import Pair
from runs.protein_turnover import degradation, synthesis


class BetaEnolase(Component):
    source = (
        "Use the ENO1 dilute slope per site and the same PEP/2PG equilibrium "
        "ratio from l10_phgdh (PMID 31958502, 298 K). Assume two competent "
        "Mg-loaded sites per dimer, buffered water and low substrate occupancy."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    enol: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    pep_ratio = parameter(3.09, within=(0.001, 1000))
    forward = flow(source=acid, target=enol, rate=2 * activity * enzyme * acid, publish_total=True)
    reverse = flow(source=enol, target=acid, rate=2 * activity * enzyme * enol / pep_ratio,
                   publish_total=True)


chain = cell.stock(cytosol, "free_eno3_chain", U)
active = cell.stock(cytosol, "active_eno3_dimer", U)
parts = (
    synthesis(chain, 0 * U / T, source="Conditional muscle chain expression, off by default."),
    degradation(chain, 0.05 / T, source="Assume 20 T mean life for an unpaired chain."),
    degradation(active, 0.05 / T, source="Assume intact dimer retirement on the same timescale."),
    Access(pool=chain).named("bl_eno3_chain_access"),
    Access(pool=active).named("bl_eno3_dimer_access"),
    Pair(unit=chain, pair=active).named("bl_eno3_pair"),
    BetaEnolase(enzyme=active, acid=pg2, enol=pep).named("bl_eno3_interconversion"),
)
start = {chain: 0 * U, active: 0 * U}
