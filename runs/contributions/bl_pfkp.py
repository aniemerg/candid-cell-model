"""Human PFKP tetramers compete with PFKL for hexose and ATP.

UniProtKB Q01813, RHEA:16109, Human-GEM 2.2.0 MAR04379. Model a pure
platelet-type tetramer. Mixed PFK isoforms and proton balance
are outside this approximation. Assume two successive reversible pairings
and count one, two and four chains in each state. Only tetramers supply
activity. FBP2 hydrolysis and ALDOA cleavage draw from the same product.

Q01813, UniProt HAMAP rule MF_03184.
The human entry assigns activation by a family rule. No human
tetramer dose response is fitted. Use the free PFKFB product as
signal, distinct from the 1,6-bisphosphate formed here. Assume a
linear occupancy weight with midpoint 1 U. Divide the
apparent sugar midpoint by up to 2. At saturating sugar
the activation disappears. ATP and sugar remain obligatory.
The extra ATP and adenylate effects of this isoform are unresolved.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l01_pfkfb4 import f26bp as feedback_activator
from cellmodel import Component, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_fbp2 import f6p, fbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.oligomerization import Pair
from runs.protein_turnover import degradation, synthesis


class PlateletPFK(Component):
    source = (
        "Q01813, UniProt HAMAP rule MF_03184. Assume rapid regulatory occupancy. "
        "Assume one effective turnover per tetramer per T at saturation, "
        "independent half-occupancy at 1 U hexose and 0.5 U ATP (borrowed "
        "from l08_glycolysis), sufficient Mg and forward commitment."
    )
    enzyme: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    bisphosphate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    maximum_gain = parameter(2, within=(1, 100))
    _signal = activator / signal_half
    _weight = _signal
    _response = (1 + maximum_gain * _weight) / (1 + _weight)
    turnover = parameter(1 / T, nonnegative=True)
    sugar_half = parameter(1 * U, within=(0.001, 1000))
    atp_half = parameter(0.5 * U, within=(0.001, 1000))
    commit = cycle(
        rate=turnover * enzyme * hexose / (hexose + sugar_half / _response) * donor / (donor + atp_half),
        per_cycle=[move(1, hexose, bisphosphate), move(1, donor, spent)],
        publish_extent=True,
    )


chain = cell.stock(cytosol, "free_pfkp_chain", U)
dimer = cell.stock(cytosol, "pfkp_dimer", U)
active = cell.stock(cytosol, "active_pfkp_tetramer", U)
parts = (
    synthesis(chain, 0.05 * U / T, source="Replace initial total loss of one chain U per 20 T."),
    degradation(chain, 0.05 / T, source="Illustrative 20 T mean lifetime."),
    degradation(dimer, 0.05 / T, source="Assume intact dimer retirement at the chain hazard."),
    degradation(active, 0.05 / T, source="Assume intact tetramer retirement at the chain hazard."),
    Access(pool=chain).named("bl_pfkp_chain_access"),
    Access(pool=dimer).named("bl_pfkp_dimer_access"),
    Access(pool=active).named("bl_pfkp_tetramer_access"),
    Pair(unit=chain, pair=dimer).named("bl_pfkp_pair"),
    Pair(unit=dimer, pair=active).named("bl_pfkp_tetramerize"),
    PlateletPFK(
        activator=feedback_activator,
        enzyme=active,
        hexose=f6p,
        bisphosphate=fbp,
        donor=atp_c,
        spent=adp_c,
    ).named("bl_pfkp_commit"),
)
# One chain equivalent initially in active tetramers, no free reserve.
start = {chain: 0 * U, dimer: 0 * U, active: 0.25 * U}
