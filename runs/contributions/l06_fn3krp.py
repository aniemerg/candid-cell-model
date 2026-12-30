"""At matched ribulosyl-lysine input compare FN3K extent and phosphate
return. Sum damaged, phosphorylated and repaired sites across both routes.
No inference from occupancy of unrelated lysine-containing proteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l12_fn3k import damaged, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class RibulosamineKinase(Component):
    source = (
        "Q9HA64 RHEA:48432. PMID 15137908 human erythrocyte FN3K-RP, "
        "protein ribulosamine 3-phosphate half-life 25 min at pH 7.1 "
        "and 37 C. Reuse l12_fn3k decay once with illustrative 1 T "
        "half-life. PMID 14633848 Km 160 and 270 micromolar concern "
        "deoxymorpholinopsicose and psicoselysine respectively. Instead "
        "match FN3K low-load 1/(U^2 T) and assume 2/T site access."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    transfer = cycle(rate=activity * enzyme * substrate * atp,
                     per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_fn3krp", U)
# FN3KRP (UniProt Q9HA64, RHEA:48432) supplies the cytosol pool read by RibulosamineKinase.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "FN3KRP", active, 0.05 * U / T,
    source='Assume matched kinase supply in a nucleated cell.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    RibulosamineKinase(enzyme=active, substrate=damaged, product=marked, atp=atp_c, adp=adp_c),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow FN3K 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
