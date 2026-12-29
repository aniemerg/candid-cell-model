"""R-HSA-1981120. Follow an early glycosylation-dependent VI cohort.

PMID 17873278 mouse cells link loss of hydroxylysine carbohydrates
to impaired intracellular collagen VI tetramerization. Select one
sentinel Hyl per alpha1(VI) equivalent before monomer assembly, as a
proxy for broader processing. No evidence for sufficiency of a single
site or for a specific alpha chain. Hold incompletely processed inputs
upstream of competent monomers and leave other chain supplies intact.
Use the separate COLGALT and LH3 sugar activities supported by
doi:10.1038/s41467-025-57768-9.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_col6 import one
from runs.contributions.l02_colgalt1 import active as first
from runs.contributions.l02_colgalt2 import active as second, AlternateGalactosylation
from runs.contributions.l02_plod3 import active as lh3
from runs.contributions.l02_uggt2 import donor as glucose, udp
from runs.contributions.l05_ugt8 import donor as galactose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeSixGlycanCompletion(Component):
    source = (
        "PMIDs 19075007, 20470363. Share Hyl between free COLGALT "
        "pools at two unit demands. Borrow type IV ER donor responses "
        "at 20 micromolar per U UDP-Gal and dilute LH3 glucosylation "
        "at 0.5/T with unit enzyme and UDP-Glc. Buffer protons and Mn."
    )
    site: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    finish = cycle(rate=activity * enzyme * donor * intermediate,
                   per_cycle=[move(1, intermediate, ready), move(1, donor, released)],
                   publish_extent=True)


hyl = cell.stock(cytosol, "er_col6a1_hyl", U)
gal_hyl = cell.stock(cytosol, "er_col6a1_gal_hyl", U)
shared = dict(site=hyl, donor=galactose, product=gal_hyl, released=udp)
parts: tuple[Component, ...] = (
    AlternateGalactosylation(active=first, half=(18.7 / 20) * U, **shared).named("col6a1_colgalt1"),
    AlternateGalactosylation(active=second, **shared).named("col6a1_colgalt2"),
    TypeSixGlycanCompletion(site=hyl, intermediate=gal_hyl, ready=one, enzyme=lh3,
                           donor=glucose, released=udp),
)
# Replace prepared alpha1 input with Hyl and vary ER UDP-Gal.
# Compare assembly and type VI export with equal alpha2/alpha3.
# Add Hyl and Gal-Hyl to alpha1 balance. Four completions and
# eight UDP per secreted tetramer from this cohort alone.
start: dict[Stock, Quantity] = {hyl: 0 * U, gal_hyl: 0 * U}
