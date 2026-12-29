"""Q8N6L1. Assemble a translocon-recruitable OST-A cohort.

PMID 28860277 human cells distinguish DC2/KCP2-dependent Sec61
association from catalytic capacity of the remaining STT3A core.
Resolve one OSTC/DC2 and one KRTCAP2/KCP2 per selected core before
the SELENOT step of l02_selenot. Choose DC2-first assembly as an
approximation. Count only the fully coupled endocrine subset here.
No statement that isolated STT3A lacks transfer activity or that
all human OST-A must carry SELENOT.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_selenot import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TransloconAdaptorAssembly(Component):
    source = (
        "Assume unit 1/(U T) encounters matching SELENOT incorporation "
        "and retain adaptors after assembly. Auxiliary shared OST "
        "proteins supplied within the mature STT3A core."
    )
    core: Stock = reads_amount(U)
    dc2: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    kcp2: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=docking * dc2 * core, per_cycle=[move(1, core, intermediate), spend(1, dc2)])
    finish = cycle(rate=association * intermediate * kcp2,
                   per_cycle=[move(1, intermediate, complete), spend(1, kcp2)], publish_extent=True)


core, dc2, intermediate, kcp2 = states = tuple(cell.stock(cytosol, "er_" + name, U) for name in (
    "stt3a_core", "ostc", "stt3a_dc2", "krtcap2",
))
parts: tuple[Component, ...] = (
    TransloconAdaptorAssembly(core=core, dc2=dc2, intermediate=intermediate, kcp2=kcp2, complete=partners),
    *(part for tag, subunit in (("dc2", dc2), ("kcp2", kcp2)) for part in (
        Access(pool=subunit).named("osta_" + tag + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional ER adaptor supply."),
        degradation(subunit, 0.05 / T, source="Assume free adaptor lifetime like free OST-A."),
    )),
)
# Replace preloaded partners by subunits. Compare OST-B rescue demand
# across KCP2 pulses. Completed partners and downstream OST-A states
# each count one KCP2 and DC2, intermediate retains only DC2.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
