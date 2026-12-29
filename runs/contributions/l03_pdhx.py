"""O00330 PMIDs 14638692, 20361979. PDHX binds E3. PMID 39018392
human core structural capacity is 48 DLAT, 12 PDHX, 12 E3 dimers
and 48 E1 tetramers. Use one twelfth of these amounts for inventory
only, without assigning a four-DLAT assembly intermediate or assuming
full E1 occupancy. PDHX is structural and does not transfer acetyl.

R-HSA-210342 p-lipo-PDH, R-HSA-204174. The phosphorylated complex
keeps its lipoylated DLAT and PDHX core and the E3 that PDHX holds.
PDK marks E1 alpha only (PMID 11486000). So the DLD recruited here
stays with a unit through phosphorylation in l03_pdk4 and
l03_pdha2, where it supports no pyruvate oxidation until PDP
restores E1. The DLD reserved for new cores was a separate stock
with no source. It is now the one free FAD-loaded DLD pool of
l03_dld, shared with BCKDH, OGDH, glycine cleavage and oxoadipate
units, so building PDC cores competes with them and a phosphorylated
complex withholds its DLD from all of them. One l03_dld unit is
taken as one E3 dimer here. That module does not resolve chains.
Niu PMID 35579278 EV2 Tab3 row 3334: 2.34e6 DLD copies per
hepatocyte, not mapped to U. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_dld import free as dimer
from runs.contributions.l03_pdha2 import vacant
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CoreCapacity(Component):
    source = (
        "Count imported lipoylated chains and FAD-replete DLD "
        "units drawn from the shared free pool of l03_dld. "
        "Assume one set per T at four DLAT, one PDHX and one "
        "E3 unit. E1 sites become available together on E3 "
        "reservation to ensure every new unit supports recycling."
    )
    e2: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    association = parameter(0.25 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * e2 * anchor * dimer,
                     per_cycle=[spend(4, e2), spend(1, anchor), spend(1, dimer), form(4, sites)],
                     publish_extent=True)


dlat, pdhx = (
    cell.stock(matrix, name, U) for name in ("unassembled_lipoyl_dlat", "unassembled_lipoyl_pdhx")
)
parts: tuple[Component, ...] = (
    CoreCapacity(e2=dlat, anchor=pdhx, dimer=dimer, sites=vacant),
)
# Replace pre-existing vacancies with this cohort and vary PDHX
# at fixed DLAT, E3 and PDHB. Compare acetyl-CoA supply to citrate
# synthase. Four times assembly equals added vacant plus occupied
# sites through phosphorylation and catalytic states before turnover.
# Ignore loss during short pulse relative to 154 and 161 h total
# PDHX half-lives in hepatocytes (PMID 29449567 row 3312).
start: dict[Stock, Quantity] = {s: 0 * U for s in (dlat, pdhx)}
