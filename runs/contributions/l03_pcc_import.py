"""R-HSA-3323111. Select separately imported P05165 and P05166.
PMID 2071602 supports both unmodified and biotin-loaded PCCA
precursor import in rat liver cells. Restrict the human comparison
to apo import followed by matrix HLCS loading. Preserve the
pre-existing mature alpha cohort separately from newly loaded sites.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_hlcs import apo
from runs.contributions.l03_pccb import beta
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# Let the free beta cohort partition between dimerization and loss.
# The 2/T cap exceeds their combined 1.05/T reference demand.
parts: tuple[Component, ...] = (Access(pool=beta).named("free_pccb_access"),)
start: dict[Stock, Quantity] = {}
# Name the cytosolic precursors so another module can act on a chain
# before import instead of declaring a parallel pool.
# l08_pcca_precursor_biotin loads biotin onto the PCCA chain here.
precursors: dict[str, Stock] = {}
for label, mature in (("pcca", apo), ("pccb", beta)):
    message, inactive, engaged, precursor = (
        cell.stock(cytosol, label + "_" + suffix, U)
        for suffix in ("mrna", "inactive", "ribosomes", "precursor")
    )
    precursors[label] = precursor
    # Borrow TFAM TOM, TIM23-PAM and MPP timing for each chain.
    # Treat folding after leader cleavage as fast. Gene-level PCC
    # lifetimes do not measure import kinetics or precursor residence.
    delivery, initial = matrix_delivery(label, precursor, mature)
    parts += delivery + (
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged,
                       product=precursor).named("translate_" + label),
    )
    start.update(initial)
    start.update({s: 0 * U for s in (message, inactive, engaged, precursor)})
# Cytosolic biotinylation in l08_pcca_precursor_biotin draws on the PCCA
# chain alongside its apo import, so this owner carries the allocation.
parts += (Access(pool=precursors["pcca"]).named("pcca_precursor_access"),)

# Withhold preloaded alpha and PCC. Vary PCCA message at fixed PCCB
# and compare propionyl-CoA use. Excess PCCA competes for import.
# Each new PCC requires six leaders of each type and six biotins.
# Include unassembled chains and free beta retirement in the tally.
