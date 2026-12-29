"""CPX-8341, inferred stoichiometry. PMID 7489725 reports
homomer formation. Treat two FXR2 as unavailable to join FMRP
until dissociation. Compare matched total FXR2 delivered as free
protein or pairs for DLG4 initiation, FXR1 exchange and FMRP
allocation to MAP1B. Count two copies per pair. No direct
transcript specificity assigned to homomers.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_fmr1_dimer import FmrpPair
from runs.contributions.l05_fxr2 import fxr2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


pair = cell.stock(cytosol, "neuronal_fxr2_homodimer", U)
# Match FXR1-FXR2 kinetics of 2/(U T) before symmetry correction
# and 0.1/T dissociation. l04_fxr_exchange owns free FXR2 access.
parts: tuple[Component, ...] = (
    FmrpPair(free=fxr2, pair=pair, off_rate=0.1 / T).named("fxr2_dimerization"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
