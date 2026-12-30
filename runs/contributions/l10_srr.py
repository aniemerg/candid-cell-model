"""Q9GZT4. Conditional neuronal serine racemase cohort.

PMID 25331425 reports human PLP-dependent dimers catalyze elimination
from either enantiomer. ATP is a retained regulator. Assume permissive
Mg and ATP occupancy. UniProt lists an L-serine Km of 6.6 mM (37 °C,
pH 8, PMID 29277459). Use it as a common illustrative saturation scale
of 6.6 U under l06_asct1's 1 U per mM. No extrapolation of turnover
or distinct D-serine kinetics. One C3 skeleton enters pyruvate and
one nitrogen enters ammonium per elimination. No receptor response
assumed from intracellular D-serine.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l06_asct1 import serine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineRacemase(Component):
    source = (
        "Assume a shared catalytic pocket, symmetric racemization "
        "and equal branch probabilities at 1/T total per loaded enzyme. "
        "Each direction competes with elimination from the same pool."
    )
    enzyme: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    eliminate = parameter(0.5 / T, nonnegative=True)
    _scale = enzyme / (6.6 * U + left + right)
    to_d = flow(source=left, target=right, rate=exchange * _scale * left)
    to_l = flow(source=right, target=left, rate=exchange * _scale * right)
    lose_l = cycle(
        rate=eliminate * _scale * left,
        per_cycle=[move(1, left, keto), form(1, nitrogen)],
        publish_extent=True,
    )
    lose_d = cycle(
        rate=eliminate * _scale * right,
        per_cycle=[move(1, right, keto), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_srr_dimer", U)
d_serine = cell.stock(cytosol, "d_serine", U)
reaction = SerineRacemase(
    enzyme=active, left=serine, right=d_serine, keto=pyruvate, nitrogen=ammonium,
)
# SRR forms a 2-chain enzyme. Mature SRR counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
srr_assembly = homomer(
    "SRR", cytosol, active, ((1, 1, 2),),
    particles=True, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9GZT4 (SRR), RHEA:10980. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=d_serine).named("d_serine_access"),
    synthesis(srr_assembly.chain, 2 * (0 * U / T), source="Optional pulse of preassembled holoenzyme."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime, ten turnover periods."),
)
start: dict[Stock, Quantity] = {active: 0 * U, d_serine: 0 * U}
parts = (*parts, *srr_assembly.parts)
start.update(srr_assembly.start)
