"""OPM-O00238-O15198. PMID 10814522 reports mouse Smad8
phosphorylation and Smad4 association downstream of active ALK6.
Extrapolate to human SMAD9 in the conditional GDF5-responsive
smooth muscle receptor context of l09_bmpr1b (PMID 16716349).
No isoform preference or direct human site mapping inferred.

With exported SMAD9, GDF5 can divert SMAD4 into SMAD9 trimers
even without BMP9. ALK2 and ALK6 share a finite resting pool.
Each event retains the receptor, moves one chain and deposits
two phosphate equivalents from ATP on it.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l07_alk6_smad1 import Alk6SmadOne
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad9 import nine_free, marked
from runs.contributions.l09_bmpr1b import engaged, atp_c, adp_c


class Alk6SmadNine(Alk6SmadOne):
    source = (
        "Borrow ALK6-SMAD1 low substrate scale 1/(U² T) for two "
        "type I chains in the primed receptor unit. Assume shared "
        "SMAD9 access at 2/T as for other competing nuclear inputs."
    )


parts: tuple[Component, ...] = (
    Alk6SmadNine(kinase=engaged, resting=nine_free, marked=marked, atp=atp_c, adp=adp_c),
    RemodelerAccess(pool=nine_free).named("smad9_substrate_access"),
)
start: dict[Stock, Quantity] = {}
