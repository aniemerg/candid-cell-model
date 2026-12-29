"""P02818. Where does furin-processed osteocalcin partition?

PMID 9308908 found one reversible site per collagen I molecule
with bovine osteocalcin (association constant 4000 to 160000/M).
PMID 1442202 found roughly 10 nM binding to rat bone osteopontin
in a solid-phase assay. Assume both interactions transfer to human
secreted Gla-osteocalcin. Select intact SPP1 and mature collagen
before oxidation. Treat these binary contacts as mutually exclusive
over the pulse, withholding bound partners from protease capture.
No assumed binding by the uncleaved proprotein or mineral kinetics.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_spp1 import intact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bglap import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BoneContact(ProteoglycanRetention):
    source = (
        "Use unit association with one site on each partner. Trial "
        "2 T collagen versus 10 T SPP1 residence, borrowing matrix "
        "contact scales without equating species or assay formats."
    )


on_col = cell.stock(cytosol, "matrix_gla_bglap_collagen_i", U)
on_opn = cell.stock(cytosol, "matrix_gla_bglap_spp1", U)
parts: tuple[Component, ...] = (
    Access(pool=secreted).named("mature_bglap_access"),
    BoneContact(core=secreted, partner=collagen, bound=on_col, off=0.5 / T).named("bglap_i"),
    BoneContact(core=secreted, partner=intact, bound=on_opn, off=0.1 / T).named("bglap_spp1"),
)
# At equal ER proprotein vary furin access. Compare SPP1 first cuts
# and free collagen for LOX. Count each complex in mature BGLAP
# and once in its partner's intact protein total.
start: dict[Stock, Quantity] = {on_col: 0 * U, on_opn: 0 * U}
