"""Q70CQ2, PMID 21383061. Axin deubiquitylation and K48
chain cleavage in human cell and biochemical studies. Assume a
mobile cytosolic AXIN1 cohort carrying one K48 tetramer. Chain
type, length, and distal removal order on this client are proxies.
Only the original four-tag cohort commits to degradation here.
Count each busy or retired AXIN1 with four Ub equivalents retained
outside the free pool. Recovered scaffold can recruit SMAD7 or
beta-catenin. No nuclear transcriptional effect assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AxinEditing(Component):
    source = (
        "Assume distributive hydrolysis with buffered water, "
        "one Ub per cleavage including final substrate release. "
        "Borrow 1 T unit-input cleavage from AMSH-LP at each "
        "position. Hepatocyte total 4120 copies (PMID 35579278) "
        "cannot set active cytosolic concentration."
    )
    enzyme: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=rate_constant * enzyme * before,
                 per_cycle=[move(1, before, after), form(1, monomer)], publish_extent=True)


active = cell.stock(cytosol, "active_usp34", U)
chain = (axin, *(cell.stock(cytosol, f"axin1_k48_ub_{n}", U) for n in range(1, 5)))
busy = cell.stock(cytosol, "proteasome_axin1", U)
retired = cell.stock(cytosol, "retired_axin1_four_ub", U)
parts: tuple[Component, ...] = (
    *(AxinEditing(enzyme=active, before=chain[i], after=chain[i-1],
                  monomer=ubiquitin).named(f"usp34_axin_{i}") for i in range(1, 5)),
    Access(pool=chain[4]).named("axin1_k48_access"),
    Delivery(extracted=chain[4], available=free, occupied=busy).named("deliver_axin1"),
    Process(bound=busy, free=free, products=retired).named("process_axin1"),
    synthesis(active, 0.1 * U / T, source="Synthetic unit steady USP34."),
    degradation(active, 0.1 / T, source="Borrow 10 T free lifetime from AMSH-LP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chain[1:], busy, retired)}
start[active] = 1 * U


# USP34 (UniProt Q70CQ2, GO:0004843) supplies the cytosol pool read by AxinEditing.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "USP34", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
