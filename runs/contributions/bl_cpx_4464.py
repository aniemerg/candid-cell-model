'Human Complex Portal CPX-4464, complex-9606.tsv line 449. Matrilin-2 complex. MATN2 O00339 x4. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 10224097, 29310791.'

# An assembled MATN2 unit contains 4 chains. Assume stepwise commitment of ER precursors before
# COPII capture. Reverse only before export. Use cytosol-indexed ER and matrix bookkeeping as
# in other secretory traffic. No mixed oligomers are assumed.
# Only chains after the modeled oxidative exchanges enter the tetramer. Treat them as
# potentially assembly-competent, without assuming every native disulfide has formed. Mature
# matrix deposition competes with other secretion at shared COPII. Binding specificity is
# unresolved.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Count one reused coat unit only while loaded. Borrow l11_copii transit and dispatch rates,
# including all untracked post-Golgi movement in the secretion delay. Count all chains through
# every transport and extracellular state.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.bl_fold_matn2 import folding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Contact(Component):
    source = 'Human Complex Portal CPX-4464, complex-9606.tsv line 449. Matrilin-2 complex. MATN2 O00339 x4. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 10224097, 29310791. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


class SymmetricContact(Component):
    source = "Two identical units per assembled pair. Count unordered encounters once."
    single: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


chain = folding.endpoints[0]
pair = cell.stock(cytosol, "cpx_4464_pair", U)
complete = cell.stock(cytosol, "cpx_4464_complete", U)
loaded = cell.stock(cytosol, "cpx_4464_loaded", U)
outbound = cell.stock(cytosol, "cpx_4464_outbound", U)
golgi = cell.stock(cytosol, "cpx_4464_golgi", U)
matrix = cell.stock(cytosol, "cpx_4464_matrix", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_4464_pair_access"),
    SymmetricContact(single=chain, joined=pair).named("cpx_4464_pair_contact"),
    Access(pool=complete).named("cpx_4464_complete_access"),
    SymmetricContact(single=pair, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_4464_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_4464_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=matrix).named("cpx_4464_secretion"),
    degradation(matrix, 0.03 / T,
                source="Assume first-order loss of one intact extracellular oligomer when free."),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    matrix: 0 * U,
}
