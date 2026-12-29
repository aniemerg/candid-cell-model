"""R-HSA-8849908. Partition SALM4 between flotillin and SALM3.

PMID 20600927 connects flotillin-1 with SALM4 in hippocampal neurons.
PMID 27480238 reports SALM4 cis inhibition of SALM3-LAR adhesion.
Use two spatially separated surface cohorts with redistribution via
free SALM4. Mutual exclusion is a limiting spatial assumption, with
no inference of overlapping binding interfaces or altered branching.

Represent a single accessible FLOT1 docking opportunity per supplied
FLOT1/FLOT2 microdomain (human 44-mer, doi:10.1038/s41467-026-69197-3).
At fixed SALM4 compare SALM3-DLG4 recruitment and PTPσ bridges across
flotillin inputs. Count each occupied domain once, and both contacts
toward SALM4. The cis contact holds one SALM3 before DLG4 recruitment.
No hepatocyte turnover extrapolation to neuronal membranes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_salm_dlg4 import three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SalmPartition(TransContact):
    source = "Assume 1/(U T) capture and 2 T residence for both contacts as for SALM2."


four, domain, held, cis = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_lrfn3", "neuronal_flot1_flot2_domains", "salm4_flot1_domain", "salm4_salm3_cis",
))
parts: tuple[Component, ...] = (
    SalmPartition(receptor=four, sites=domain, occupied=held).named("salm4_flot1"),
    SalmPartition(receptor=four, sites=three, occupied=cis).named("salm4_salm3"),
    Access(pool=four).named("salm4_access"),
    Access(pool=three).named("salm3_surface_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
