"""STUB1 (CHIP) tags chaperone-held ERBB2 and its HSP90 for proteasomal loss.

Reactome R-HSA-1918092 (release 99, Reaction, plasma membrane):
ERBB2:ERBIN:HSP90:CDC37 + 2 Ub -> Ub-ERBB2:ERBIN:Ub-HSP90:CDC37, with
STUB1 as ligase, reaching ERBB2 through HSP90 and independent of
receptor activation. PMID 12239347 (transfected and tumor cell lines,
in vitro ubiquitination): CHIP ubiquitinates ErbB2, needs a chaperone
intermediate to associate with it, and shortens the half-life of
nascent and mature receptor in a proteasome-dependent way. PMID
15568014 reports that HSP90 on the kinase domain limits ERBB2
heterodimer formation. No rate constant is reported in either.

The cell had no chaperone-held ERBB2, so build it from existing
pools: unmarked surface HER2 of l12_ptpn18, primed CDC37 of l02_cdc37
and the HSP90AA1 dimer of l12_fkbp8. ERBIN has no pool and stays
implicit in the basolateral receptor. The held receptor is outside
the pool that pairs with NRG1-bound ERBB3 in l01_erbb3. Reuse active
STUB1 of l02_dnaja2 and charged cytosolic UBE2D, one ubiquitin for
ERBB2 and one for HSP90 as in the event. STUB1 is an optional input
that starts empty, so the tagging route is silent by default.

Compare, at equal HER2 and NRG1, ERBB3 marking and PIP3 as STUB1
varies, and the HSP90 dimers and CDC37 left for CDK4 and other
clients. Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cdc37 import primed
from runs.contributions.l02_dnaja2 import ligase
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxl6 import client as hsp90_monomer
from runs.contributions.l09_turnover import Access, free as slots
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l12_fkbp8 import empty as hsp90_dimer
from runs.contributions.l12_ptpn18 import free as her2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChaperoneHold(Component):
    source = (
        "PMID 12239347 and 15568014. One ERBB2, one CDC37 and one "
        "HSP90 dimer per held receptor, the CDK4 client "
        "stoichiometry of l02_cdc37. Assumed, replaceable values: "
        "pooled CDC37 and HSP90 capture at 1/(U² T) and 2 T "
        "residence, with release returning all three intact. "
        "ATP-coupled remodeling of this resident client is not "
        "resolved. STUB1 docks on held HSP90 at 1/(U T) with 2 T "
        "escape, then two UBE2D discharges tag ERBB2 and HSP90 at "
        "1/(U T), limited by the first. STUB1 is released at "
        "transfer and discharged E2 returns to the free pool."
    )
    receptor: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    chaperoned: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * receptor * helper * dimer,
                 per_cycle=[move(1, receptor, chaperoned), spend(1, helper), spend(1, dimer)],
                 publish_extent=True)
    free_receptor = cycle(rate=release * chaperoned,
                          per_cycle=[move(1, chaperoned, receptor), form(1, helper), form(1, dimer)])
    dock = cycle(rate=docking * chaperoned * ligase,
                 per_cycle=[move(1, chaperoned, docked), spend(1, ligase)])
    undock = cycle(rate=escape * docked,
                   per_cycle=[move(1, docked, chaperoned), form(1, ligase)])
    tag = cycle(rate=transfer * docked * donor,
                per_cycle=[move(1, docked, tagged), move(2, donor, spent), form(1, ligase)],
                publish_extent=True)


class ReceptorDelivery(Delivery):
    source = (
        "PMID 12239347. Borrow the shared 0.5/(U T) encounter with "
        "free cytosolic proteasome capacity. Membrane extraction or "
        "endocytic steps before it are pooled in this coefficient."
    )


class ReceptorDisposal(Component):
    source = (
        "R-HSA-1918092 summation: both tagged proteins are lost to "
        "the proteasome. Borrow the 0.75/T completion of "
        "l09_turnover.Process. Assume one ERBB2 and the tagged "
        "HSP90 protomer are degraded, the other protomer returns "
        "as monomer, CDC37 returns primed and both ubiquitins are "
        "recovered. Peptides are counted in parent equivalents."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    receptor_products: Stock = reads_amount(U)
    chaperone_products: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    finish = cycle(rate=completion * bound,
                   per_cycle=[spend(1, bound), form(1, free), form(1, receptor_products),
                              form(1, chaperone_products), form(1, monomer), form(1, helper),
                              form(2, ub)], publish_extent=True)


chaperoned, docked, tagged, busy, receptor_products, chaperone_products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "her2_hsp90aa1_cdc37", "stub1_her2_hsp90aa1_cdc37", "ub_her2_ub_hsp90aa1_cdc37",
        "proteasome_ub_her2_ub_hsp90aa1_cdc37", "her2_peptide_equivalents",
        "stub1_route_hsp90aa1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ChaperoneHold(receptor=her2, helper=primed, dimer=hsp90_dimer, chaperoned=chaperoned,
                  ligase=ligase, docked=docked, donor=charged, spent=e2,
                  tagged=tagged).named("l09b_stub1_erbb2"),
    ReceptorDelivery(extracted=tagged, available=slots, occupied=busy).named("l09b_deliver_ub_erbb2"),
    ReceptorDisposal(bound=busy, free=slots, receptor_products=receptor_products,
                     chaperone_products=chaperone_products, monomer=hsp90_monomer,
                     helper=primed, ub=ubiquitin).named("l09b_process_ub_erbb2"),
    Access(pool=chaperoned).named("l09b_her2_hsp90_cdc37_access"),
)
# Chaperoned counts one ERBB2, one CDC37 and one HSP90 dimer (two
# protomers). Docked adds one STUB1, protected from its free loss.
# Tagged and busy carry two ubiquitins and busy withholds one
# proteasome slot. Surface HER2, primed CDC37, HSP90 dimer, STUB1,
# charged UBE2D and proteasome capacity keep their published policies.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
