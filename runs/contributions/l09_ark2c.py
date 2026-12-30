"""Partition nuclear SMAD trimers between SKI and CBP.

Q6ZSG1. PMC3627648 Fig 8 supports SKI loss in 293T cells with
Ark2C. PMC18929 supports Ski repression of BMP-dependent Smads.
Assume one SKI per mixed trimer excludes CBP. Compare l07_smad.bound
at fixed BMP and SKI pulse while varying active ARK2C. In repressed
count one SKI, two phospho-SMAD1 and one SMAD4. Committed SKI
remains in tagged, occupied or product material.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_smad import heterotrimer
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_erad import Delivery
from runs.contributions import l09_spop as n, l09_turnover as p
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SkiRepression(Component):
    source = (
        "Borrow CBP association and release from l07_smad. Assume ARK2C "
        "commits trimer-associated SKI at the l09_spop unit encounter "
        "scale. PMID 26656854 supports secondary ubiquitin docking by "
        "human ARK2C. Assume rapid equilibration with cytosolic ubiquitin, "
        "half enhancement at 1 U and twofold maximal gain. Noncovalent "
        "site occupancy is negligible against the free pool."
    )
    trimer: Stock = reads_amount(U)
    ski: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    repress = cycle(rate=binding * trimer * ski,
                    per_cycle=[spend(1, trimer), spend(1, ski), form(1, repressed)])
    detach = cycle(rate=release * repressed,
                   per_cycle=[spend(1, repressed), form(1, ski), form(1, trimer)])
    tag = cycle(
        rate=transfer * ligase * repressed * donor * (1 * U + 2 * ub) / (1 * U + ub),
        per_cycle=[spend(1, repressed), spend(1, donor), form(1, trimer), form(1, tagged)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_ark2c", U)
ski = cell.stock(nucleus, "free_ski", U)
repressed = cell.stock(nucleus, "smad1_smad4_ski", U)
tagged = cell.stock(nucleus, "tagged_ski", U)
occupied = cell.stock(nucleus, "proteasome_ski", U)
products = cell.stock(nucleus, "ski_peptide_equivalents", U)
switch = SkiRepression(trimer=heterotrimer, ski=ski, repressed=repressed, ligase=active,
                       donor=n.nuclear_donor, ub=ubiquitin, tagged=tagged)
delivery = Delivery(extracted=tagged, available=n.nuclear_slots, occupied=occupied).named("deliver_ski")
processing = p.Process(bound=occupied, free=n.nuclear_slots, products=products).named("process_ski")
parts: tuple[Component, ...] = (
    switch, delivery, processing, p.Access(pool=repressed).named("ski_smad_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady 0.5 U active ARK2C."),
    degradation(active, 0.1 / T, source="Borrow nuclear SCF lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, ski: 0 * U, repressed: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}


# ARK2C (UniProt Q6ZSG1, GO:0061630) supplies the nucleus pool read by SkiRepression.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ARK2C", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
