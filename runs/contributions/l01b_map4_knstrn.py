"""UPB-P27816-Q9Y448. Interphase SKAP holds MAP4 off the lattice.

PMID 29180244 (Sharfe et al. 2018, J Allergy Clin Immunol; human
T cells that lack SKAP, KNSTRN, compared with controls): MAP4 is a
SKAP-binding partner, and without SKAP MAP4 relocalizes and forms
areas of microtubule hyperstabilization. Only the direction is taken:
SKAP present means less MAP4 engaged on microtubules. No affinity,
stoichiometry or rate was measured, and the clinical findings of the
paper are outside this model.

One soluble SKAP and one available MAP4 (l01_map4) form a reversible
pair. MAP4 in the pair cannot take a protected dimer footprint, so
SKAP supply lowers MAP4-protected polymer, returns dimers to the
pool that IFT74 loading and other polymer users draw on, and leaves
less MAP4 for MARK and the other MAP4 routes. SKAP starts at zero,
which is the SKAP-deficient case, so existing behavior is unchanged
until it is supplied.

Assumed: sequestration in solution as the mechanism behind the
reported relocalization. Soluble SKAP is a new interphase stock with
no exchange with the preassembled mitotic Astrin-SKAP complex of
l12_spag5, whose SKAP is not available to MAP4 here. Hepatocyte MAP4
half-lives of 47.55 and 45.727 h (PMID 29449567) set nothing in this
pulse. Count the pair once toward SKAP and once toward MAP4.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_map4 import free as map4
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SkapMapFourPair(TransContact):
    source = (
        "PMID 29180244 binding and direction. Rates assumed: 1/(U T) "
        "encounter at unit partners and 2 T residence, the values "
        "l01_map4 uses for MAP4 on polymer, so at equal SKAP and "
        "exposed polymer MAP4 splits evenly between them."
    )


skap = cell.stock(cytosol, "available_knstrn", U)
held = cell.stock(cytosol, "knstrn_map4", U)
parts: tuple[Component, ...] = (
    SkapMapFourPair(receptor=skap, sites=map4, occupied=held).named("l01b_map4_knstrn_pair"),
    Access(pool=skap).named("l01b_available_knstrn_access"),
    synthesis(skap, 0 * U / T, source="Optional interphase SKAP supply."),
    degradation(skap, 0.1 / T, source="Assumed 10 T free lifetime. Held SKAP is protected."),
)
# Compare MAP4-protected dimers and soluble dimer return across SKAP
# at fixed MAP4 and MARK1. Implemented and parse-checked only.
start: dict[Stock, Quantity] = {skap: 0 * U, held: 0 * U}
