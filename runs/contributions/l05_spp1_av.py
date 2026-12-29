"""R-HSA-2752125. PMID 7592829, recombinant human osteopontin
binding. Borrow only the reported beta1 versus beta5 affinity ratio
(18 and 48 nM under activating divalent ion conditions). Assume
equal 1/(U T) association and scale dissociation from the 2 T
beta1 dwell. Use the same illustrative dwell for beta3. Restrict
to permissive ions and exposed intact SPP1. Beta1 and beta3 retain
talin. Beta5 competes directly with vitronectin uptake. Compare
osteocalcin binding and deposited fibronectin occupancy while
counting one osteopontin per contact.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_dspp import engaged as beta1
from runs.contributions.l02_tenascin import engaged as beta3
from runs.contributions.l02_vtn_uptake import receptor as beta5
from runs.contributions.l09_spp1 import intact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaVOsteopontin(MatrixContact):
    source = __doc__


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, receptor, ratio in (("b1", beta1, 1), ("b3", beta3, 1), ("b5", beta5, 48 / 18)):
    held = cell.stock(cytosol, "spp1_av" + label, U)
    parts += (
        AlphaVOsteopontin(receptor=receptor, matrix=intact, bound=held,
                          release=0.5 * ratio / T).named("spp1_av" + label),
    )
    start[held] = 0 * U
