"""R-HSA-4086200, PMID 21642437 human stromal cell and osteoblast
adhesion. ASBMR 2008 doi:10.1002/jbmr.5650231303 reports similar
attachment for intact and BMP1-processed 57 kDa DMP1. Select exposed
non-proteoglycan forms in an osteogenic matrix. Permit both to retain
talin-engaged alphaVbeta3. Omit downstream MAPK signaling.

Allow BMP1 cleavage of unoccupied ligand only. Compare collagen XXIV
and tenascin occupancy as DMP1 rises. Count a single C-terminal site
in either free or bound form. Each cut releases an N-terminal product
set, without adding another site. Share intact ligand at 2/T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l02_col24a1 import TypeXXIVContact
from runs.contributions.l02_tenascin import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DMP1Processing(Component):
    source = "Assume one effective cut per substrate at the pro-LOX BMP1 scale 1/(U T)."
    protease: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    carboxyl: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    cut = cycle(rate=activity * protease * substrate,
                per_cycle=[move(1, substrate, carboxyl), form(1, amino)], publish_extent=True)


class DMP1Contact(TypeXXIVContact):
    source = "PMID 21642437. Borrow 1/(U T) association and 2 T residence from tenascin."


intact, cterm, nterm, bound, processed = states = tuple(
    cell.stock(cytosol, "matrix_dmp1_" + label, U)
    for label in ("intact", "cterm", "nterm", "bound_beta3", "cterm_bound_beta3")
)
parts: tuple[Component, ...] = (
    DMP1Processing(protease=bmp1, substrate=intact, carboxyl=cterm, amino=nterm),
    DMP1Contact(matrix=intact, receptor=engaged, associated=bound).named("intact_dmp1_contact"),
    DMP1Contact(matrix=cterm, receptor=engaged, associated=processed).named("cterm_dmp1_contact"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
