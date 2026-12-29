"""Q96EK5. PMC6446846 reports mitotic buffering of KIF15 and
KIF18A. PMID 33252036 supports motor-domain occlusion of microtubule
attachment. Apply before spindle loading. No direct ATP consumption
by sequestration. Keep active motor supply and loss at their sources.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_kif18a import motor
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif15 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotorBuffer(TransContact):
    source = (
        "One inhibitory contact per motor assembly, assuming a single "
        "blocked head prevents initial productive landing even for the "
        "KIF15 tetramer. Assume equal association 1/(U T) and 2 T "
        "residence matching spindle contact. Release intact assemblies."
    )


available, fifteen, eighteen = (cell.stock(cytosol, key, U) for key in (
    "mitotic_kifbp", "kifbp_kif15_tetramer", "kifbp_kif18a",
))
parts: tuple[Component, ...] = (
    Access(pool=available).named("kifbp_access"),
    MotorBuffer(receptor=available, sites=free, occupied=fifteen).named("kifbp_kif15"),
    MotorBuffer(receptor=available, sites=motor, occupied=eighteen).named("kifbp_kif18a"),
)
# Compare KIF15 sliding and KIF18A tip occupancy across KIFBP inputs.
# Both complexes count once in KIFBP and retain their motor units.
start: dict[Stock, Quantity] = {available: 0 * U, fifteen: 0 * U, eighteen: 0 * U}
