"""A conditional deuterosome route supplies mobile CPLANE-bearing bodies.

R03 A2IDD5 rows 3664 and 3673 (IDA). PMID 24075808, multiciliated
cell studies, motivates CCDC78-dependent recruitment of CEP152. Follow
one cohort of growth sites, expressed in nascent centriole equivalents.
This is one route to amplification. Do not infer that every centriole
requires a deuterosome or that human site occupancy is known.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_cplane import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeuterosomeGrowth(Component):
    source = (
        "PMID 24075808 and PMC4978421. Assume one reusable CCDC78 and "
        "CEP152 capacity unit per growing site. Return both after a "
        "centriole material set is incorporated. Pool maturation and "
        "association with a preassembled CPLANE unit before l12_cplane "
        "positioning. Copy counts, assembly delays and timing of release "
        "are unknown. Borrow the 1 T scale at unit inputs from positioning."
    )
    sites: Stock = reads_amount(U)
    organizer: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    cplane: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    targeting = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    growth = parameter(1 / (U * T), nonnegative=True)
    maturation = parameter(1 / (U * T), nonnegative=True)
    localize = cycle(
        rate=targeting * sites * organizer,
        per_cycle=[spend(1, sites), spend(1, organizer), form(1, localized)],
    )
    initiate = cycle(
        rate=recruitment * localized * recruiter,
        per_cycle=[spend(1, localized), spend(1, recruiter), form(1, growing)],
    )
    complete = cycle(
        rate=growth * growing * material,
        per_cycle=[spend(1, growing), spend(1, material), form(1, organizer),
                   form(1, recruiter), form(1, nascent)],
        publish_extent=True,
    )
    mature = cycle(
        rate=maturation * nascent * cplane,
        per_cycle=[spend(1, nascent), spend(1, cplane), form(1, competent)],
        publish_extent=True,
    )


sites = cell.stock(cytosol, "deuterosome_growth_sites", U)
ccdc78 = cell.stock(cytosol, "free_ccdc78", U)
localized = cell.stock(cytosol, "deuterosome_ccdc78", U)
cep152 = cell.stock(cytosol, "free_cep152", U)
growing = cell.stock(cytosol, "cep152_deuterosome_sites", U)
material = cell.stock(cytosol, "centriole_material_sets", U)
nascent = cell.stock(cytosol, "new_centrioles", U)
cplane = cell.stock(cytosol, "unassigned_cplane", U)
growth = DeuterosomeGrowth(sites=sites, organizer=ccdc78, localized=localized, recruiter=cep152,
                           growing=growing, material=material, nascent=nascent,
                           cplane=cplane, competent=mobile)
parts: tuple[Component, ...] = (growth,)
# Add growth sites to compare CPLANE positioning at fixed filament input
# and varied CCDC78. Free + localized + growing retains CCDC78. Consumed
# material equals nascent plus mature extent. All reserves are synthetic.
start: dict[Stock, Quantity] = {
    sites: 0 * U, ccdc78: 0.5 * U, localized: 0 * U, cep152: 1 * U,
    growing: 0 * U, material: 1 * U, nascent: 0 * U, cplane: 1 * U,
}
