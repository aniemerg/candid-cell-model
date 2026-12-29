"""Q9UPZ9. PMID 32935890 identifies human KIF3A Thr672 and
limits evidence for an obligatory single-site effect in mouse cilia.
Follow a conditional tip encounter. Preserve normal train disassembly.
Test a short extra dwell for modified trains before phosphatase reset,
without changing kinesin velocity or making marking necessary for exit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_ift_train import distal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TipMark(Component):
    source = (
        "Assume one KIF3A per distal train. At unit kinase and ATP choose "
        "one third of the 3/T basal disassembly hazard. Pool unresolved "
        "phosphatases into 3/T first-order return, allowing re-entry to "
        "l08_ift_tip. Share trains at 6/T. Assume rapid nucleotide and "
        "phosphate exchange with cytosol, permissive Mg and buffered water."
    )
    kinase: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(6 / T, nonnegative=True)
    access = share(train, capacity=limit * train, grant=proportional)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(3 / T, nonnegative=True)
    mark = cycle(rate=turnover * kinase * train * atp,
                 per_cycle=[move(1, train, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=recovery * marked, per_cycle=[move(1, marked, train), form(1, pi)])


kinase = cell.stock(cilium, "active_tip_cilk1", U)
marked = cell.stock(cilium, "distal_train_kif3a_pt672", U)
reaction = TipMark(kinase=kinase, train=distal, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(kinase, 0 * U / T, source="Finite pulse of tip-localized active kinase."),
    degradation(kinase, 0.1 / T, source="Assume 10 T mean active residence."),
)
# Count marked with distal in kinesin, dynein, IFT-A and IFT-B inventories.
start: dict[Stock, Quantity] = {kinase: 0 * U, marked: 0 * U}
