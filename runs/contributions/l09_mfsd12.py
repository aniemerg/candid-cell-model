"""Q6NUT3 RHEA:29655, PMID 33208952. MFSD12 supports cysteine
entry and cystine accumulation in lysosomes. Count reduced cysteine
during transport. Use the formal uniport reaction without assigning
an ion ratio. CTNS transports the oxidized dimer separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import cysteine
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ctns import lumen
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LysosomalThiolExchange(Component):
    source = (
        "Assume an inward pulse driven by luminal trapping. Borrow "
        "the CTNS 0.25 U half-response as an illustrative transport "
        "scale only. Treat oxidation as net exchange with an optional "
        "protein disulfide, not intrinsic MFSD12 chemistry. Lump mixed "
        "intermediates at 1 U/T for unit reactants."
    )
    carrier: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    cystine: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    transport = flow(source=substrate, target=imported,
                     rate=turnover * carrier * substrate / (0.25 * U + substrate))
    oxidize = cycle(rate=exchange * disulfide * imported * imported,
                    per_cycle=[move(1, disulfide, reduced), spend(2, imported), form(1, cystine)])


active = cell.stock(lysosome, "active_mfsd12", U)
imported = cell.stock(lysosome, "free_cysteine", U)
disulfide = cell.stock(lysosome, "accessible_protein_disulfides", U)
reduced = cell.stock(lysosome, "reduced_protein_thiol_pairs", U)
parts: tuple[Component, ...] = (
    LysosomalThiolExchange(carrier=active, substrate=cysteine, imported=imported,
                           disulfide=disulfide, reduced=reduced, cystine=lumen),
    # Supply enters as the resting form and mTORC1 activates it in l09_mfsd12_t254.
    Access(pool=active).named("l09_active_mfsd12_access"),
    degradation(active, 0.1 / T, source="Borrow CTNS lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, imported: 0 * U, disulfide: 0 * U, reduced: 0 * U}
