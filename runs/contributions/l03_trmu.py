"""Resolve a free, taurine-modified tRNA-Glu cohort awaiting U34 sulfur.

O75648 row 72405 (IMP), RHEA:47040. Treat the existing EARS2 glu and
loaded stocks as fully modified. In human cells translation could persist
after MTU1 depletion (PMID 21890497). Allow the unthiolated pool to charge
and decode with the same illustrative efficiencies. This isolates sulfur
occupancy and ATP competition without imposing an obligatory decoding block.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions import l03_ears2 as e, l03_mrps10 as m, l03_rars2 as arg
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WobbleSulfur(Component):
    source = (
        "RHEA:47040. Each donor unit combines one protein persulfide with "
        "one reductant equivalent. Spent units include the corresponding "
        "thiol and oxidized acceptor. Buffer protons. Choose 0.3/T initial "
        "thiolation at 3 U ATP and unit partners to match direct charging."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    # Shared illustrative ceilings for competing carrier and peptide routes.
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    peptides = share(acceptor, capacity=limit * acceptor, grant=proportional)
    modify = cycle(
        rate=activity * enzyme * donor * substrate * atp,
        per_cycle=[spend(1, substrate), spend(1, donor), spend(1, atp), form(1, spent),
                   form(1, modified), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    charge = cycle(
        rate=e.charging.activity * ligase * substrate * amino * atp,
        per_cycle=[spend(1, substrate), spend(1, amino), spend(1, atp),
                   form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_trmu", U)
donor = cell.stock(matrix, "persulfide_reductant_pairs", U)
spent = cell.stock(matrix, "spent_sulfur_donor_pairs", U)
substrate = cell.stock(matrix, "unthiolated_trna_glu", U)
loaded = cell.stock(matrix, "unthiolated_glu_trna_glu", U)
thiolation = WobbleSulfur(
    enzyme=active, donor=donor, spent=spent, substrate=substrate, modified=e.glu,
    ligase=e.active, amino=e.glutamate, loaded=loaded, atp=atp_m, amp=arg.amp,
    ppi=arg.ppi, acceptor=arg.extended,
)
elongation = e.GluElongation(ribosomes=m.small, donor=loaded, free=substrate,
                             acceptor=arg.extended, product=e.extended).named("unthiolated_glu")
supply = synthesis(active, 0.05 * U / T, source="Assume balanced TRMU import at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow EARS2 effective 20 T lifetime.")
parts: tuple[Component, ...] = (thiolation, elongation, supply, loss)
# Move a unit from e.glu to substrate for comparison at fixed carrier total.
start: dict[Stock, Quantity] = {
    active: 1 * U, donor: 1 * U, spent: 0 * U, substrate: 0 * U, loaded: 0 * U,
}


# TRMU (UniProt O75648, RHEA:47040) supplies the matrix pool read by WobbleSulfur.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TRMU", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
