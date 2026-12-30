"""PMID 19208757, mammalian nucleolar USP36 deubiquitylates
fibrillarin. Resolve a pulse of deacetylated FBL carrying a
degradative chain, substituted for equal free FBL. Model competition
before commitment, not rescue of proteasome-bound clients. Borrow
four Ub per commitment from l09_fzr1 and assume rapid trimming and
exchange with cytosolic free Ub. Products retain Ub equivalents on
the disposal branch. No claim about specific linkage or chain size.

Compare U3 loading and Q104 methylation, counting FBL in tagged,
rescued, complexed, proteasome and product states. Assume 1/T rescue
at unit enzyme. Hepatocyte total copies and half-lives cannot set
nucleolar U or T."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_fbl import active
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_erad import Delivery
from runs.protein_turnover import synthesis, degradation


class FibrillarinRecovery(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    rescue = cycle(rate=activity * enzyme * tagged,
                   per_cycle=[move(1, tagged, free), form(4, ub)], publish_extent=True)


enzyme = cell.stock(nucleus, "active_nucleolar_usp36", U)
tagged = cell.stock(nucleus, "ub4_deacetylated_fbl", U)
busy = cell.stock(nucleus, "proteasome_fbl", U)
products = cell.stock(nucleus, "fbl_peptide_equivalents", U)
reaction = FibrillarinRecovery(
    enzyme=enzyme,
    tagged=tagged,
    busy=busy,
    products=products,
    free=active,
    ub=ubiquitin,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=tagged).named("fbl_recovery_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_fbl"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_fbl"),
    synthesis(enzyme, 0.1 * U / T, source="Assume unit steady active pool."),
    degradation(enzyme, 0.1 / T, source="Borrow FBL 10 T residence."),
)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U,
    tagged: 0 * U,
    busy: 0 * U,
    products: 0 * U,
}


# USP36 (UniProt Q9P275, GO:0004843) supplies the nucleus pool read by FibrillarinRecovery.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "USP36", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
