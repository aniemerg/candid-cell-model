"""Connect the TTLL13 long-tail pool to mitotic NuMA allocation.

At equal spindle glutamylation compare spastin cutting and cortical
dynein recruitment as CCSAP varies. One junction and one CCSAP in
either complex, plus one NuMA dimer in the retained state. Include
five side-chain glutamates per complex for TTLL13-generated sites.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_spast import junctions
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_numa1 import numa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CsapRetention(SkaPairing):
    source = (
        "Q6IQ19 PMIDs 22493317 and 26562023, polyglutamylated spindle "
        "association and maintenance of pole NuMA. Assume long-chain "
        "sites represent eligible pole lattice, inaccessible to severing "
        "during residence. NuMA retention is effective colocalization, "
        "without requiring direct CCSAP contact. Borrow cortical NuMA "
        "1/(U T) encounter and 0.5/T release at both steps."
    )


free, coated, retained = states = tuple(cell.stock(cytosol, name, U) for name in
    ("mitotic_ccsap", "ccsap_long_glu_junction", "ccsap_long_glu_pole_numa"))
parts: tuple[Component, ...] = (
    CsapRetention(first=free, second=junctions, pair=coated).named("csap_lattice"),
    CsapRetention(first=coated, second=numa, pair=retained).named("csap_pole"),
    Access(pool=coated).named("csap_lattice_access"),
    Access(pool=numa).named("mitotic_numa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
