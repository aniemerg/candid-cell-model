"""R-HSA-8849882. SALM1–4 compete for one RTN3C cohort.

PMID 19681166 identifies the 19 kDa RTN3C species with all four
SALMs. Exclude the unresolved 90 kDa material and l09_rtn3 ER
RTN3L clusters. Follow Reactome's membrane compartment and stronger
SALM2/3 association as a conditional surface pulse. Assume sorting
into a separate local pool until dissociation. No direction of ER
trafficking or direct occlusion of a cytosolic PDZ motif inferred.

At fixed RTN3C compare AMPA receptor capture and SALM3 bridges with
varying SALM4 supply. Count each complex toward the corresponding
SALM and common RTN3C amounts. Only unoccupied SALMs enter.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_salm4 import four
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_salm_dlg4 import one, two, three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReticulonContact(TransContact):
    source = (
        "Assume one local RTN3C per SALM at 1/(U T). Assign the "
        "scaffold residence 4 T to SALM2/3 versus 2 T to SALM1/4 "
        "to represent qualitative affinity ordering only."
    )


free = cell.stock(cytosol, "surface_rtn3c", U)
held = tuple(cell.stock(cytosol, f"rtn3c_salm{i}", U) for i in range(1, 5))
parts: tuple[Component, ...] = (
    Access(pool=free).named("rtn3c_access"),
    *(ReticulonContact(receptor=free, sites=site, occupied=pair,
                       dissociation=(0.25 if i in (2, 3) else 0.5) / T).named(f"rtn3c_salm{i}_contact")
      for i, (site, pair) in enumerate(zip((one, two, three, four), held), 1)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, *held)}
