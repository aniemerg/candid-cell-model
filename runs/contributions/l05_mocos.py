"""Q96EN8 RHEA:42636, PMID 34356852. Optional hepatic maturation
of AOX1 sites, with PLP, reducing pair AH2/A and water buffered.
Treat sulfurated MoCo as transferable inventory including carrier-bound
material. Assume FAD and Fe-S already available and one cofactor per
apo site. Compare sulfite priming and methylated nicotinamide use at
equal gephyrin supply. Retain existing AOX1 loss. The hepatocyte
total estimate 14500 copies/cell (PMID 35579278 EV2) gives neither
active fraction nor U calibration. Borrow gephyrin loading scale
1/T at unit partners for both steps."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_gphn import cofactor
from runs.contributions.l06_cth import cysteine
from runs.contributions.l11_lat2 import alanine
from runs.contributions.l10_aox1 import active as mature


class SulfurDelivery(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    sulfurated: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    sulfurase = parameter(1 / (U * U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=sulfurase * active * cofactor * cysteine,
        per_cycle=[spend(1, cofactor), spend(1, cysteine), form(1, sulfurated), form(1, alanine)],
        publish_extent=True,
    )
    mature_site = cycle(
        rate=loading * sulfurated * apo,
        per_cycle=[spend(1, sulfurated), spend(1, apo), form(1, mature)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_mocos", U)
sulfurated = cell.stock(cytosol, "thio_moco", U)
apo = cell.stock(cytosol, "apo_aox1_sites", U)
reaction = SulfurDelivery(
    active=active,
    sulfurated=sulfurated,
    apo=apo,
    cofactor=cofactor,
    cysteine=cysteine,
    alanine=alanine,
    mature=mature,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=cofactor).named("moco_access"),
    Access(pool=apo).named("apo_aox1_access"),
    *(rule for protein in (active, apo) for rule in (
        synthesis(protein, 0 * U / T, source="Optional hepatic protein pulse."),
        degradation(protein, 0.05 / T, source="Assume existing AOX1 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    active: 0 * U,
    sulfurated: 0 * U,
    apo: 0 * U,
}


# MOCOS (UniProt Q96EN8, RHEA:42636) supplies the cytosol pool read by SulfurDelivery.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "MOCOS", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
