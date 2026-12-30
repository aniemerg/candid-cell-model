"""Q86VQ6. Optional cytosolic TXNRD3 in a testis expression context.

PMC9352919 discusses both in vitro activities and mammalian expression.
Do not infer which substrate dominates in human cells. Each turnover
returns one NADP and either one reduced thioredoxin for PRDX1 or two
GSH for glutathione-dependent routes. Reuse l10_glo1 GSSG allocation.
"""
from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l05_txnrd1 import nadph, nadp, oxidized, reduced
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualReductase(Component):
    source = (
        "Assume a common electron delivery limit with equal 1 U effective "
        "acceptor scales. Match TXNRD1 dilute rate at unit isolated target "
        "and NADPH. Retain the mature flavin-loaded dimer. H+ implicit."
    )
    enzyme: Stock = reads_amount(U)
    txn_ss: Stock = reads_amount(U)
    txn_sh: Stock = reads_amount(U)
    gssg: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(txn_ss, capacity=limit * txn_ss, grant=proportional)
    _rate = activity * enzyme * donor / (half + txn_ss + gssg)
    thioredoxin = cycle(rate=_rate * txn_ss,
                        per_cycle=[move(1, txn_ss, txn_sh), move(1, donor, spent)],
                        publish_extent=True)
    glutathione = cycle(rate=_rate * gssg,
                        per_cycle=[spend(1, gssg), form(2, gsh), move(1, donor, spent)],
                        publish_extent=True)


active = cell.stock(cytosol, "active_txnrd3_dimer", U)
# TXNRD3 forms a 2-chain enzyme. Mature TXNRD3 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
txnrd3_assembly = homomer(
    "TXNRD3", cytosol, active, ((1, 1, 2),),
    particles=True, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q86VQ6 (TXNRD3), RHEA:20345, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    DualReductase(enzyme=active, txn_ss=oxidized, txn_sh=reduced, gssg=gssg,
                  gsh=gsh, donor=nadph, spent=nadp),
    synthesis(txnrd3_assembly.chain, 2 * (0 * U / T), source="Conditional preassembled dimer pulse."),
    degradation(active, 0.1 / T, source="Borrow TXNRD1 mean 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *txnrd3_assembly.parts)
start.update(txnrd3_assembly.start)
