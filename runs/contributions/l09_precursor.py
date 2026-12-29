"""Can competition for cytosolic turnover change matrix assembly?

R03 P05091 row 125350 (TAS, GO:0005759) supports the matrix destination.
CPX-8842 and CPX-9082 Description fields motivate generic turnover. Neither
identifies ALDH2 as cargo. Apply the same hypothetical eligibility proxy as
ACTB only to the precursor still in the cytosol. Capture commits that unit
to turnover and takes it out of the import pool. Eligibility stays off in
the reference run and is varied separately for each cohort in comparisons.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access, Capture, Process, free
from runs.expression_inventory import aldh2_precursor, cytosol
from runs.nuclear_inventory import cell


precursor_bound = cell.stock(cytosol, "proteasome_aldh2_precursor", U)
precursor_products = cell.stock(cytosol, "aldh2_peptide_equivalents", U)

capture = Capture(
    protein=aldh2_precursor, free=free, bound=precursor_bound,
).named("capture_aldh2_precursor")
process = Process(
    bound=precursor_bound, free=free, products=precursor_products,
).named("process_aldh2_precursor")

access = Access(pool=aldh2_precursor).named("precursor_access")
parts: tuple[Component, ...] = (capture, process, access)
# Empty tracked cohort at entry. Products count precursor equivalents.
start: dict[Stock, Quantity] = {precursor_bound: 0 * U, precursor_products: 0 * U}
