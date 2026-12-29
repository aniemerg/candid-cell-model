"""UPB-Q07157-Q8N4S9. Docked ZO-1 anchors tricellulin at the junction.

PMID 17186462 (Riazuddin et al. 2006, Am J Hum Genet 79:1040; human
genetics with binding assays). The conserved C-terminal region of
tricellulin binds ZO-1, and the deafness alleles remove that region.
Read this as ZO-1 anchoring tricellulin in the junction.

Junction tricellulin, the product of USP53 in l09_usp53, takes one
docked ZO-1 of l02_tjp1. That docked ZO-1 is then unavailable to the
actin link, to claudin routes, to USP53 and to the bicellular Tuba
contact of l12_dnmbp. For a downstream use of the anchored state,
Oda et al. 2014 (J Cell Sci 127:4201, mouse epithelial cells) report
that the tricellulin N-terminal region binds Tuba and activates CDC42
at tricellular contacts. Anchored tricellulin therefore offers a
second Tuba site that loads the same CDC42 cohort.

Compare CDC42-GTP, the ZO-1 actin link and USP53 contact as junction
tricellulin varies at matched docked ZO-1 and Tuba. Barrier function,
hearing and tension are not inferred. Whether tricellulin can bind
Tuba without ZO-1 is unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tjp1 import docked
from runs.contributions.l09_usp53 import recovered
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.contributions.l12_dnmbp import free as tuba
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TricellularAnchor(Component):
    source = (
        "PMID 17186462 and Oda et al. 2014, qualitative. No rate or "
        "affinity was taken from either. Assumed on the illustrative "
        "U, T scale: one docked ZO-1 per tricellulin and one Tuba per "
        "anchored tricellulin, each with the 1 T unit encounter and "
        "2 T residence of l12_dnmbp. Borrow its 1/(U² T) exchange at "
        "unit GTP, one GDP released and one GTP loaded per CDC42. "
        "Recruited Tuba is retained. Hydrolysis stays with the "
        "existing GAPs and intrinsic reset."
    )
    tricellulin: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    exits = share(anchored, capacity=ceiling * anchored, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    anchor = cycle(rate=capture * tricellulin * scaffold,
                   per_cycle=[move(1, tricellulin, anchored), spend(1, scaffold)],
                   publish_extent=True)
    release = cycle(rate=off * anchored,
                    per_cycle=[move(1, anchored, tricellulin), form(1, scaffold)])
    dock = cycle(rate=capture * enzyme * anchored,
                 per_cycle=[move(1, anchored, recruited), spend(1, enzyme)])
    leave = cycle(rate=off * recruited,
                  per_cycle=[move(1, recruited, anchored), form(1, enzyme)])
    exchange = cycle(rate=activity * recruited * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, displaced)],
                     publish_extent=True)


anchored = cell.stock(cytosol, "junction_tjp1_marveld2", U)
recruited = cell.stock(cytosol, "tricellular_tjp1_marveld2_dnmbp", U)
parts: tuple[Component, ...] = (
    TricellularAnchor(tricellulin=recovered, scaffold=docked, anchored=anchored, enzyme=tuba,
                      recruited=recruited, inactive=resting, switched=active, donor=gtp,
                      displaced=gdp).named("l12_marveld2_tjp1_anchor"),
)
# Anchored and recruited each count one tricellulin, one ZO-1 and its
# junction site. Recruited also counts one Tuba. Measured hepatocyte TJP1
# half-lives (PMID 29449567: 37.4 and 34.9 h) have no mapping to T and
# set no rate here.
start: dict[Stock, Quantity] = {anchored: 0 * U, recruited: 0 * U}
