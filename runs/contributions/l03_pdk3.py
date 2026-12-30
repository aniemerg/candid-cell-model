"""Q15120 RHEA:23052. PMID 11486000 recombinant human E1
single-site substrates in phosphate buffer rank PDK3 below PDK4
at site 1 but above PDK4 at site 2. Assume sequential marking
for a common PDC inventory. Reuse the same two-mark state,
PDP1 and PDP2 exits and PDK1 third-site branch.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pdk4 import pdc, phosphorylated
from runs.contributions.l03_pdk4_second import double
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PDK3Marking(Component):
    source = (
        "Assume half the first and twice the second PDK4 coefficient "
        "to encode rank only. Count one accessible E1 alpha per unit "
        "and low combined occupancy. Buffer protons."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    first = parameter(0.05 / (U * U * T), nonnegative=True)
    second = parameter(0.1 / (U * U * T), nonnegative=True)
    inhibit = cycle(rate=first * kinase * free * atp,
                    per_cycle=[move(1, free, one), move(1, atp, adp)], publish_extent=True)
    reinforce = cycle(rate=second * kinase * one * atp,
                      per_cycle=[move(1, one, two), move(1, atp, adp)], publish_extent=True)


active = cell.stock(matrix, "active_pdk3", U)
mark = PDK3Marking(kinase=active, free=pdc, one=phosphorylated, two=double, atp=atp_m, adp=adp_m)
# PDK3 forms a 2-chain enzyme. Mature PDK3 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
pdk3_assembly = homomer(
    "PDK3", matrix, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q15120 (PDK3), RHEA:23052. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    mark,
    synthesis(pdk3_assembly.chain, 0 * U / T, source="Optional kinase cohort without replacement."),
    degradation(active, 0.05 / T, source="Assume PDP2-like 20 T lifetime."),
)
# Each event adds one bound phosphate and one ADP. Only the first
# removes resting PDC from immediate pyruvate decarboxylation.
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *pdk3_assembly.parts)
start.update(pdk3_assembly.start)
