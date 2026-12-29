"""O75056 SDC3. A second matrix partner: pleiotrophin.

Rat brain work identified N-syndecan (syndecan-3) as a cell surface
receptor for the heparin-binding matrix factor HB-GAM, pleiotrophin
(PMID 8175719). Pleiotrophin also binds PTPRZ1 and inactivates its
catalytic activity (PMID 10706604, cell lines). Human SDC3 was cloned
in PMID 11527150, and PMID 27068509 finds it in matrix by proteomics
(HDA). Receptor identities are borrowed across species. No affinity
is mapped to U.

Partner at this location: extracellular pleiotrophin on the
heparan-bearing surface SDC3 that l05_sdc3_tnc offers to tenascin-C.
The same ligand occupies membrane PTPRZ1, and an occupied phosphatase
leaves the active pool that l06_ptprz1 uses on ARHGAP35 pY1105. More
SDC3 therefore soaks up pleiotrophin, spares PTPRZ1 activity and
speeds the p190A reset, while pleiotrophin takes SDC3 from tenascin.
Cortactin and Src signalling from occupied SDC3 are not modeled.

Pleiotrophin arrival is conditional at zero. Count it across free,
SDC3-held and PTPRZ1-held forms. Occupied PTPRZ1 is outside the
free-enzyme loss of l06_ptprz1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_sdc3_tnc import surface
from runs.contributions.l06_ptprz1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PleiotrophinHold(MatrixContact):
    source = (
        "Assumed rates. One ligand per receptor unit, 1/(U T) "
        "encounter and 2 T residence as for the tenascin contact, "
        "used for both receptors so the split follows abundance. "
        "Their real relative affinity is not set here. An occupied "
        "PTPRZ1 is treated as fully inactive."
    )


ptn, held, silenced = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_pleiotrophin", "sdc3_pleiotrophin", "ptprz1_pleiotrophin",
))
parts: tuple[Component, ...] = (
    Access(pool=ptn).named("l02_pleiotrophin_access"),
    PleiotrophinHold(receptor=surface, matrix=ptn, bound=held).named("l02_sdc3_pleiotrophin"),
    PleiotrophinHold(receptor=active, matrix=ptn, bound=silenced).named("l02_ptprz1_pleiotrophin"),
    synthesis(ptn, 0 * U / T, source="Conditional pleiotrophin release into the matrix."),
    degradation(ptn, 0.1 / T, source="Assume a 10 T unbound extracellular lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
