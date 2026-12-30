"""Q16584 GO:0004674 and GO:0031434. PMC2423944 kinase assay:
active MLK3 can phosphorylate MKK7. PMID 11062067, complementary
JNK site preferences in vitro. Use a threonine-first path that feeds
the shared MKK4 relay. Alternative ordering remains unresolved.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l11_lzk import primed
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JnkPriming(Component):
    source = (
        "Mirror l11_lzk timescales and phosphate accounting. Lump two "
        "ATP transfers per MKK7 activation and one per JNK priming. "
        "At unit ATP assume 1 T per transfer. Phosphate stays on protein. "
        "No direct MLK3-to-JNK reaction or new active JNK supply."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activation = parameter(0.5 / (U * U * T), nonnegative=True)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activation * kinase * resting * atp,
                     per_cycle=[move(1, resting, active), move(2, atp, adp)])
    prime = cycle(rate=priming * active * unmarked * atp,
                  per_cycle=[move(1, unmarked, marked), move(1, atp, adp)], publish_extent=True)


mlk3 = cell.stock(cytosol, "active_map3k11", U)
resting = cell.stock(cytosol, "resting_mkk7", U)
active = cell.stock(cytosol, "active_mkk7", U)
unmarked = cell.stock(cytosol, "unmarked_jnk", U)
relay = JnkPriming(kinase=mlk3, resting=resting, active=active, unmarked=unmarked,
                   marked=primed, atp=atp_c, adp=adp_c)
# MAP3K11 forms a 2-chain enzyme. Mature MAP3K11 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
map3k11_assembly = homomer(
    "MAP3K11", cytosol, mlk3, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q16584 (MAP3K11), RHEA:17989, PMID 9829970. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(map3k11_assembly.chain, 0 * U / T, source="Optional activated MLK3 pulse only.")
loss = degradation(mlk3, 0.1 / T, source="Assume 10 T active lifetime as for LZK.")
retire = degradation(active, 0.1 / T, source="Assume stable MKK7 input, activated lifetime as MKK4.")
parts: tuple[Component, ...] = (relay, supply, loss, retire)
# Supply active MLK3 and resting MKK4 for a two-branch comparison.
start: dict[Stock, Quantity] = {mlk3: 0 * U, resting: 1 * U, active: 0 * U, unmarked: 1 * U}
parts = (*parts, *map3k11_assembly.parts)
start.update(map3k11_assembly.start)
