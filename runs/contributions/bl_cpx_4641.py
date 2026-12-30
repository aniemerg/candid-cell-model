'Human Complex Portal CPX-4641, complex-9606.tsv line 454. Matrilin-4 complex. MATN4 O95460 x3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 29310791, 11279097.'

# An assembled MATN4 unit contains 3 chains. Assume stepwise commitment of ER precursors before
# COPII capture. Reverse only before export. Use cytosol-indexed ER and matrix bookkeeping as
# in other secretory traffic. No mixed oligomers are assumed.
# Use the cohort after the modeled oxidative exchanges without claiming completion of native
# folding. Human GO annotation 88571, IPI, PMID 15075323 supports MATN4 interaction with COMP.
# Assume one COMP pentamer per exposed trimer. COMP can instead bind MATN3 or type II collagen.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Count one reused coat unit only while loaded. Borrow l11_copii transit and dispatch rates,
# including all untracked post-Golgi movement in the secretion delay. Count all chains through
# every transport and extracellular state.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.bl_fold_matn4 import folding
from runs.contributions.l02_comp import active as partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Contact(Component):
    source = 'Human Complex Portal CPX-4641, complex-9606.tsv line 454. Matrilin-4 complex. MATN4 O95460 x3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 29310791, 11279097. Reversible bookkeeping contacts, assumed rates in U and T.'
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


class Retention(Component):
    source = 'Use the cohort after the modeled oxidative exchanges without claiming completion of native folding. Human GO annotation 88571, IPI, PMID 15075323 supports MATN4 interaction with COMP. Assume one COMP pentamer per exposed trimer. COMP can instead bind MATN3 or type II collagen.'
    oligomer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    retain = cycle(
        rate=binding * oligomer * partner,
        per_cycle=[spend(1, oligomer), spend(1, partner), form(1, held)], publish_extent=True,
    )
    detach = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, oligomer), form(1, partner)], publish_extent=True,
    )


chain = folding.endpoints[0]
pair = cell.stock(cytosol, "cpx_4641_pair", U)
complete = cell.stock(cytosol, "cpx_4641_complete", U)
loaded = cell.stock(cytosol, "cpx_4641_loaded", U)
outbound = cell.stock(cytosol, "cpx_4641_outbound", U)
golgi = cell.stock(cytosol, "cpx_4641_golgi", U)
matrix = cell.stock(cytosol, "cpx_4641_matrix", U)
held = cell.stock(cytosol, "cpx_4641_bound", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_4641_pair_access"),
    SymmetricContact(single=chain, joined=pair).named("cpx_4641_pair_contact"),
    Access(pool=complete).named("cpx_4641_complete_access"),
    Contact(left=pair, right=chain, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_4641_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_4641_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=matrix).named("cpx_4641_secretion"),
    Access(pool=matrix).named("cpx_4641_matrix_access"),
    degradation(matrix, 0.04 / T,
                source="Assume first-order loss of one intact extracellular oligomer when free."),
    Retention(oligomer=matrix, partner=partner, held=held).named("cpx_4641_matrix"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    matrix: 0 * U,
    held: 0 * U,
}
