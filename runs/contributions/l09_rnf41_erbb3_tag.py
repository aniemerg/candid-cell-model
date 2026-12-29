"""Docked RNF41 tags unliganded ERBB3 for the proteasome and is released.

Reactome R-HSA-1358790 (release 99): RNF41 (NRDP1) bound to ERBB3
ubiquitinates the receptor, which is then degraded. PMID 17210635
(cultured human breast cancer cells): Nrdp1 lowers ErbB3 and its
loss raises it. As recalled from the earlier Nrdp1 work, the loss is
proteasome dependent and uses UbcH5-family E2s. No rate is reported.

Continue from the docked stock of l09_rnf41_erbb3. One charged UBE2D
discharges on the docked pair and leaves as free E2. The transfer
frees RNF41 and leaves tagged ERBB3, one effective ubiquitin standing
for an unresolved chain. Tagged ERBB3 takes a shared cytosolic
proteasome slot and ends as peptide equivalents. Extraction of the
membrane receptor is pooled in the delivery coefficient.

Undocking in l09_rnf41_erbb3 is the reuse route and competes with
transfer for the same docked pair. Each transfer returns one RNF41
to a pool that decays quickly, so sustained loss of ERBB3 needs
sustained RNF41 supply. Charged UBE2D spent here is not available to
NOTCH1, GLI1, ERBB4 or PTEN tagging. ERBB3 gets its optional supply
and free loss in l01_erbb3. This route is a second, ligase-driven
loss beside that one. Silent without RNF41, ERBB3 and a ubiquitin
pulse that charges UBE2D.

Compare NRG1:HER3:HER2 pairs and PI3K docking at equal ERBB3 across
RNF41 and charged UBE2D. Count ERBB3 in tagged, proteasome and
peptide stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_rnf41_erbb3 import docked, rnf41
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l09_uba1 import charged, e2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NrdpReceptorTagging(Component):
    source = (
        "R-HSA-1358790. Assumed 1/(U T) transfer at unit charged "
        "UBE2D, the RING transfer value used for STUB1 on PTEN in "
        "l09_stub1_pten. One discharge per receptor. RNF41 is held "
        "from docking and released at transfer."
    )
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * docked * donor,
                per_cycle=[move(1, docked, tagged), move(1, donor, spent), form(1, ligase)],
                publish_extent=True)


class Erbb3Delivery(Delivery):
    source = (
        "Assumed. Borrow the shared 0.5/(U T) encounter with free "
        "proteasome slots. Membrane extraction is pooled here."
    )


tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "tagged_erbb3", "proteasome_erbb3", "erbb3_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    NrdpReceptorTagging(docked=docked, donor=charged, spent=e2, tagged=tagged,
                        ligase=rnf41).named("l09_rnf41_erbb3_tagging"),
    Erbb3Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_erbb3"),
    Process(bound=busy, free=free, products=products).named("l09_process_erbb3"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
