"""P80303 NUCB2 (nesfatin-1) and P32245 MC4R. Vary extracellular
nesfatin-1 at fixed surface MC4R and compare Gs loading and the
cyclase signal with alpha-MSH, and the receptor left for alpha-MSH
and for the AGRP block, which use the same surface receptor.

PMID 39562740 (Geng 2025, EMBO J 44:54; rats, intestinal epithelial
cells and binding assays): NUCB2/nesfatin-1 binds MC4R directly
through its H-F-R segment and raises cAMP in intestinal epithelium.
Demonstrated: the direct contact and the cAMP rise through MC4R.
Assumed: one nesfatin-1 per receptor, the same encounter, residence
and Gs exchange as the alpha-MSH route of l01_mc4r, and that an
occupied receptor is closed to alpha-MSH and AGRP. No relative
potency was taken from the paper. The whole-animal steps after cAMP
(GLP-1 release, the gut to brain to liver circuit) are outside one
cell and are not modeled.

Nesfatin-1 is supplied as an extracellular pulse. Its release from
NUCB2 by prohormone convertase in the secretory pathway is not
resolved here, so the Golgi NUCB2 of the entry and its hepatocyte
half-life are not used. Count the peptide in free and MC4R-bound
forms. Gs follows the shared reset. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_vipr1 as vip
from runs.contributions.l01_mc4r import MC4Exchange, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NesfatinExchange(MC4Exchange):
    source = (
        "PMID 39562740 gives the contact and the direction of the "
        "cAMP change, no rate. Reuse the l01_mc4r values unchanged: "
        "1 T unit-input encounter, 1 T residence and the borrowed "
        "Gs exchange constant, so the two agonists differ only in "
        "amount."
    )


# Owned here: extracellular nesfatin-1 and the occupied receptor.
# Surface MC4R keeps its owner and its one policy (surface_mc4r_access
# in l01_mc4r). The Gs trimer keeps its owner. Each new stock has one
# route out and carries no policy.
nesfatin = cell.stock(cytosol, "extracellular_nesfatin1", U)
bound = cell.stock(cytosol, "mc4r_nesfatin1", U)
parts: tuple[Component, ...] = (
    NesfatinExchange(ligand=nesfatin, receptor=surface, bound=bound, assembled=vip.trimer,
                     alpha=vip.active, beta_gamma=vip.partner, donor=vip.gtp,
                     released=vip.gdp).named("l01_nesfatin1_mc4r_exchange"),
)
start: dict[Stock, Quantity] = {nesfatin: 0 * U, bound: 0 * U}
