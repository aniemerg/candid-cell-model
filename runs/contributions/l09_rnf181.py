"""R-HSA-8939335, PMID 26711259. Select the cytosolic UBE2D
alternative and free BCL10 before CARD11 recruitment. Follow the
three-donor accounting for this K48 cohort only. Compare available
donor for RCHY1 and available proteasome capacity for ER clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_klhdc10 import TailCapture, TailTagging, e2, charged
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BclRecognition(TailCapture):
    source = (
        "Borrow KLHDC10 substrate encounter 1/(U T), 1 T release "
        "after the third transfer. Assume continuous RNF181 binding."
    )


class TriUbDisposal(Component):
    source = (
        "Assume 1 T slot occupancy with complete donor recycling "
        "through unresolved chain removal. Return three free Ub."
    )
    occupied: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    digest = cycle(rate=activity * occupied,
                   per_cycle=[move(1, occupied, peptides), form(1, free), form(3, ub)],
                   publish_extent=True)


active, client, tagged, occupied, peptides = states = tuple(
    cell.stock(cytosol, label, U) for label in
    ("active_rnf181", "free_bcl10", "k48_triub_bcl10", "proteasome_bcl10", "bcl10_peptide_sets")
)
stages = tuple(cell.stock(cytosol, f"rnf181_bcl10_{i}ub", U) for i in range(4))
bound = tuple(cell.stock(cytosol, f"rnf181_bcl10_{i}ub_donor", U) for i in range(3))
parts: tuple[Component, ...] = (
    BclRecognition(client=client, ligase=active, bound=stages[0], finished=stages[3], product=tagged),
    *(TailTagging(occupied=stages[i], e2=e2, package=charged, complexed=bound[i],
                  tagged=stages[i+1]).named(f"bcl10_ub_{i+1}") for i in range(3)),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("bcl10_delivery"),
    TriUbDisposal(occupied=occupied, free=free, ub=ubiquitin, peptides=peptides),
    Access(pool=active).named("rnf181_access"),
    synthesis(active, 0 * U / T, source="Optional active ligase pulse."),
    degradation(active, 0.1 / T, source="Borrow RCHY1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, *stages, *bound)}
