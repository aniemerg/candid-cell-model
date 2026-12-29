"""Neddylated CUL5 tags chaperone-held ERBB2 without an Elongin adaptor.

Reactome R-HSA-1918095 (release 99, Reaction, plasma membrane):
ERBB2:ERBIN:HSP90:CDC37 + Ub -> Ub-ERBB2:ERBIN:HSP90:CDC37, with CUL5
as ligase, HSP90-dependent and independent of Elongin B and C. PMID
19933325 (cultured human cells): Cul5 associates with HSP90 complex
members and ErbB2, is recruited to ErbB2 at the plasma membrane, and
induces its polyubiquitination and proteasomal loss. Much of that
evidence comes with an HSP90 inhibitor. No inhibitor is modeled, so
this is a basal route of unknown relative efficiency. No rate constant
is reported.

Reuse the chaperone-held receptor of l09_stub1_erbb2, where STUB1
competes for the same complex, and the neddylated CUL5:RBX2 core of
l09_ube2f, which SOCS, ASB and SPSB adaptors also draw on. The core
docks directly. Only ERBB2 is tagged, so HSP90 and CDC37 return
intact, unlike the STUB1 route. Use one ubiquitin from charged
cytosolic UBE2D as in the event, with chain extension unresolved.

Compare, at equal held receptor, HER2 left for ERBB3 pairing in
l01_erbb3, HSP90 dimers returned and CUL5 core left for its adaptor
ligases as UBE2F activation varies. Implemented without execution.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cdc37 import primed
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_stub1_erbb2 import chaperoned, receptor_products
from runs.contributions.l09_turnover import free as slots
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_ube2f import active as core
from runs.contributions.l12_fkbp8 import empty as hsp90_dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CullinFiveReceptor(Component):
    source = (
        "R-HSA-1918095, PMID 19933325. Assumed, replaceable values "
        "matched to the STUB1 route so that the comparison isolates "
        "ligase abundance: 1 T docking of one neddylated CUL5:RBX2 "
        "at unit core, 2 T escape returning the core, and transfer "
        "at 1/(U T) of one ubiquitin from charged UBE2D. The E2 "
        "pairing with RBX2 is assumed. The core is held from "
        "docking and released at transfer with its NEDD8."
    )
    chaperoned: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * chaperoned * core,
                 per_cycle=[move(1, chaperoned, docked), spend(1, core)])
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, chaperoned), form(1, core)])
    tag = cycle(rate=transfer * docked * donor,
                per_cycle=[move(1, docked, tagged), move(1, donor, spent), form(1, core)],
                publish_extent=True)


class HeldReceptorDelivery(Delivery):
    source = (
        "PMID 19933325. Borrow the shared 0.5/(U T) encounter with "
        "free cytosolic proteasome capacity, pooling extraction."
    )


class HeldReceptorDisposal(Component):
    source = (
        "PMID 19933325 proteasomal loss of ErbB2. Borrow the 0.75/T "
        "completion of l09_turnover.Process. Assume only ERBB2 is "
        "degraded. The HSP90 dimer and primed CDC37 return intact "
        "and the ubiquitin is recovered."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    finish = cycle(rate=completion * bound,
                   per_cycle=[spend(1, bound), form(1, free), form(1, products),
                              form(1, dimer), form(1, helper), form(1, ub)],
                   publish_extent=True)


docked, tagged, busy = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cul5_rbx2_her2_hsp90aa1_cdc37", "ub_her2_hsp90aa1_cdc37", "proteasome_ub_her2_hsp90aa1_cdc37",
))
parts: tuple[Component, ...] = (
    CullinFiveReceptor(chaperoned=chaperoned, core=core, docked=docked, donor=charged,
                       spent=e2, tagged=tagged).named("l09b_cul5_erbb2"),
    HeldReceptorDelivery(extracted=tagged, available=slots, occupied=busy).named("l09b_deliver_cul5_ub_erbb2"),
    HeldReceptorDisposal(bound=busy, free=slots, products=receptor_products, dimer=hsp90_dimer,
                         helper=primed, ub=ubiquitin).named("l09b_process_cul5_ub_erbb2"),
)
# Docked counts one held receptor (ERBB2, CDC37, HSP90 dimer) and one
# CUL5:RBX2 with NEDD8, protected from core retirement. Tagged and busy
# carry one ubiquitin. ERBB2 peptide equivalents join those of the STUB1
# route. The held receptor's policy is the one in l09_stub1_erbb2.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
