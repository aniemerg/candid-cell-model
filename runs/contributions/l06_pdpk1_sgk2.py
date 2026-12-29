"""OmniPath Q15118 to Q9HBY8 contains a PDK1 name collision.
PMID 10548550 identifies 3-phosphoinositide-dependent kinase
PDPK1 O15530. Keep mitochondrial Q15118 outside this reaction.
Compare Na/H exchange across cytosolic PDPK1 inputs at fixed
SGK2 precursor and NHE3 reserve. Count one ATP per activation
before the distinct ATP debit for carrier recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ins_eif4b import pdpk
from runs.contributions.l08_sgk2 import active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SgkActivation(Component):
    source = (
        "PMID 10548550 in vitro activation. Supply a finite SGK2 "
        "cohort already permissive for activation-loop phosphorylation. "
        "Leave prior hydrophobic motif state unresolved. Assume "
        "unit-input 1/T transfer as for NHE3 recruitment. Retain "
        "phosphate until retirement, no matrix kinase contribution "
        "or conversion of its hepatic abundance."
    )
    kinase: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activity * kinase * ready * atp,
                     per_cycle=[move(1, ready, product), move(1, atp, adp)], publish_extent=True)


ready = cell.stock(cytosol, "activation_ready_sgk2", U)
parts: tuple[Component, ...] = (
    SgkActivation(kinase=pdpk, ready=ready, product=active, atp=atp_c, adp=adp_c),
    Access(pool=ready).named("sgk2_ready_access"),
    degradation(ready, 0.05 / T, source="Borrow active SGK2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {ready: 0 * U}
