'Human Complex Portal CPX-4469, complex-9606.tsv line 450. Matrilin-3 complex. MATN3 O15232 x4. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 29310791, 10660556, 9651330.'

# An assembled MATN3 unit contains 4 chains. Assume stepwise commitment of ER precursors before
# COPII capture. Reverse only before export. Use cytosol-indexed ER and matrix bookkeeping as
# in other secretory traffic. No mixed oligomers are assumed.
# Supply the existing cartilage MATN3 oligomer cohort with four-chain units. Its direct type IX
# collagen route competes with COMP-dependent retention. Keep the original extracellular loss
# and count one tetramer in each contact.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for MATN3. Bound
# copies are protected from free-chain turnover.
# Count one reused coat unit only while loaded. Borrow l11_copii transit and dispatch rates,
# including all untracked post-Golgi movement in the secretion delay. Count all chains through
# every transport and extracellular state.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_matn3 import free as matrix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-4469, complex-9606.tsv line 450. Matrilin-3 complex. MATN3 O15232 x4. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 15075323, 10367731, 29310791, 10660556, 9651330. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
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
    off_rate = parameter(0.08 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


chain = cell.stock(cytosol, "er_matn3", U)
pair = cell.stock(cytosol, "cpx_4469_pair", U)
complete = cell.stock(cytosol, "cpx_4469_complete", U)
loaded = cell.stock(cytosol, "cpx_4469_loaded", U)
outbound = cell.stock(cytosol, "cpx_4469_outbound", U)
golgi = cell.stock(cytosol, "cpx_4469_golgi", U)
parts: tuple[Component, ...] = (
    Access(pool=chain).named("cpx_4469_chain_access"),
    synthesis(chain, 0.08 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(chain, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=pair).named("cpx_4469_pair_access"),
    SymmetricContact(single=chain, joined=pair).named("cpx_4469_pair_contact"),
    Access(pool=complete).named("cpx_4469_complete_access"),
    SymmetricContact(single=pair, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_4469_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_4469_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=matrix).named("cpx_4469_secretion"),
)
start: dict[Stock, Quantity] = {
    chain: 0.5 * U,
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
}
