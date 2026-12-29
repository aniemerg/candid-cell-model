"""R-HSA-375157. Contactin-2 chooses NCAM1 or tenascin-C.

JBC PII S0021925818361179 measured TAG-1/axonin-1 binding to
N-CAM and tenascin-C with apparent Kd about 1 and 9 nM, respectively.
Borrow the ratio for compatible human neural surfaces. Represent an
apposed CNTN2 site able to reach NCAM1 or a nearby matrix footprint.
Treat simultaneous binding as excluded for this comparison.

Vary TNC accessibility at fixed CNTN2 and compare NCAM1 availability
to agrin and TNC availability to syndecan-3. Count one CNTN2 per
contact, one NCAM1 only in the neural state and one TNC footprint
only in the matrix state. No oligomer counts inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_agrn_neural import ncam
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_tenascin import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TagOneChoice(TransContact):
    source = (
        "Assume NCAM1 matrix reference association 1/(U T) and loss "
        "0.1/T. Put all affinity contrast into TNC release without "
        "mapping solution nM to surface U."
    )


free, neural, matrix = states = tuple(cell.stock(cytosol, name, U) for name in (
    "apposed_cntn2", "cntn2_ncam1_contact", "cntn2_tnc_contact",
))
parts: tuple[Component, ...] = (
    TagOneChoice(receptor=free, sites=ncam, occupied=neural, dissociation=0.1 / T).named("cntn2_ncam"),
    TagOneChoice(receptor=free, sites=site, occupied=matrix, dissociation=0.9 / T).named("cntn2_tnc"),
    Access(pool=free).named("cntn2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
