"""Q7L3B6 CDC37L1 (Harc). A CDC37 relative that takes HSP90 without
bringing a kinase.

PMID 11413142 (human cells, tagged protein): Harc is cytoplasmic,
binds HSP90 through a central domain shared with CDC37, does not
bind Src family kinases or Raf-1, and is found with HSP90, HSP70,
Hop and immunophilins but not p23. The authors propose that it
targets HSP90 to HSP70-client heterocomplexes. PMID 15850399 shows
Harc and CDC37 dimerize through their own domains. No affinity is
mapped to U. The chaperone annotations on the record are IBA.

Coded here: one Harc holds one empty HSP90 dimer from the pool that
CDC37 with CDK4, FKBP8 and RPAP3 draw on. The clients that depend on
that pool are theirs. While Harc holds a dimer, the CDC37:CDK4 pair
cannot recruit it, so fewer kinase passes complete. Harc returns the
dimer unchanged.

Not coded: the proposed handover to an HSP70-client complex. No
client of Harc itself is identified in these sources, so a
productive Harc route is unknown here, not zero, and only its
competition for HSP90 appears. Harc supply is an optional input at
zero. Count HSP90 dimers in the Harc hold with the existing forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fkbp8 import empty as hsp90
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HarcHold(SkaPairing):
    source = (
        "Assumed. Unit encounter, the scale of CDC37 pair "
        "recruitment in l02_cdc37, and a 2 T residence. ATP use by "
        "the held dimer is not billed."
    )


harc = cell.stock(cytosol, "free_cdc37l1", U)
held = cell.stock(cytosol, "hsp90_cdc37l1", U)
parts: tuple[Component, ...] = (
    Access(pool=harc).named("l02_cdc37l1_access"),
    HarcHold(first=hsp90, second=harc, pair=held).named("l02_cdc37l1_hsp90_hold"),
    synthesis(harc, 0 * U / T, source="Optional cytosolic Harc supply."),
    degradation(harc, 0.05 / T, source="Assume a 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {harc: 0 * U, held: 0 * U}
