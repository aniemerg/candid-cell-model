"""P01242 PMID 1955498 placental growth hormone enters maternal
circulation. PMC3325480 distinguishes GH2 from placental lactogen.
Track a separate GH2 transcript and mature product. Borrow the CSH2
secretory path including SEC61 occupancy, COPII usage and pooled
processing. No isoform-specific glycosylation kinetics inferred.
Compare external lactogen at equal CSH2 message with and without
GH2 input. Include each loaded cohort in the common coat total.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_csh2 import secretion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


outside = cell.stock(cytosol, "outside_placental_gh2", U)
parts: tuple[Component, ...]
parts, states = secretion("gh2", outside)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, outside)}
