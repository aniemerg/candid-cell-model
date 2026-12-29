"""P40337. doi:10.1038/sj.onc.1204602 describes VHL:ELOB:ELOC:
CUL2:RBX1 targeting HIF2A. Borrow the nuclear tagging and export
model from PMID 12101228. Begin at l06_egln1.occupied. Compare
free elongin B/C and proteasome availability at fixed oxygen with
and without active CUL2-RBX1. No removal of unhydroxylated HIF2A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_egln1 import occupied, bound
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class VhlCommitment(Component):
    source = (
        "Assume rapid recruitment of one competent core and borrow "
        "the 1/(U² T) CRL tagging scale. Return core after transfer. "
        "One tag package per client. Hold VHL-elongins through export "
        "and lump their re-entry with cargo release at 1/T as in SCF "
        "exchange. Transport fuel buffered. No recharging of tag."
    )
    complexed: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    tag = cycle(rate=transfer * complexed * core * package,
                per_cycle=[move(1, complexed, committed), spend(1, package)], publish_extent=True)
    export = cycle(rate=transit * committed,
                   per_cycle=[move(1, committed, exported), form(1, recycled)])


core = cell.stock(nucleus, "competent_cul2_rbx1", U)
committed = cell.stock(nucleus, "vhl_elongin_bc_tagged_hif2a", U)
exported = cell.stock(cytosol, "tagged_hif2a", U)
busy = cell.stock(cytosol, "proteasome_hif2a", U)
retired = cell.stock(cytosol, "hif2a_peptide_equivalents", U)
# Count committed in both VHL and hydroxylated HIF2A balances.
# Exported, busy and retired retain the hydroxylated target equivalent.
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("hif2a_vhl_access"),
    VhlCommitment(complexed=occupied, core=core, package=nuclear_donor,
                  committed=committed, recycled=bound, exported=exported),
    synthesis(core, 0 * U / T, source="Optional activated nuclear CUL2-RBX1 pulse."),
    degradation(core, 0.1 / T, source="Borrow 10 T assembled CRL lifetime."),
    Delivery(extracted=exported, available=free, occupied=busy).named("vhl_deliver_hif2a"),
    Process(bound=busy, free=free, products=retired).named("vhl_process_hif2a"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, committed, exported, busy, retired)}
