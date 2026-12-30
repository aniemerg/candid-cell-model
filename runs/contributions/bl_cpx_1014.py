'Human Complex Portal CPX-1014, complex-9606.tsv line 327. Tenascin-X complex. TNXB P22105 x3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 25793578, 17033827, 25793574.'

# An assembled TNXB unit contains 3 chains. Assume stepwise commitment of ER precursors before
# COPII capture. Reverse only before export. Use cytosol-indexed ER and matrix bookkeeping as
# in other secretory traffic. No mixed oligomers are assumed.
# Only the full-length extracellular TNXB product is represented. Assume two exposed collagen I
# contacts per trimer, using the C-cleaved cohort with implicit N processing in l02_adamts2.
# Count one collagen trimer equivalent per contact, unavailable for other matrix encounters.
# The second is a bridge proxy, without resolved fibril geometry. No fibronectin interaction is
# assigned.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for TNXB. Bound
# copies are protected from free-chain turnover.
# Count one reused coat unit only while loaded. Borrow l11_copii transit and dispatch rates,
# including all untracked post-Golgi movement in the secretion delay. Count all chains through
# every transport and extracellular state.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_pcolce2 import collagen as partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-1014, complex-9606.tsv line 327. Tenascin-X complex. TNXB P22105 x3. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 25793578, 17033827, 25793574. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.12 / T, nonnegative=True)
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
    off_rate = parameter(0.12 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class Retention(Component):
    source = 'Only the full-length extracellular TNXB product is represented. Assume two exposed collagen I contacts per trimer, using the C-cleaved cohort with implicit N processing in l02_adamts2. Count one collagen trimer equivalent per contact, unavailable for other matrix encounters. The second is a bridge proxy, without resolved fibril geometry. No fibronectin interaction is assigned.'
    oligomer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(0.3 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    retain = cycle(
        rate=2 * binding * oligomer * partner,
        per_cycle=[spend(1, oligomer), spend(1, partner), form(1, held)], publish_extent=True,
    )
    detach = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, oligomer), form(1, partner)], publish_extent=True,
    )
    bridge: Stock = reads_amount(U)
    geometry = parameter(0.35, within=(0.05, 1))
    span = cycle(
        rate=geometry * binding * held * partner,
        per_cycle=[spend(1, held), spend(1, partner), form(1, bridge)], publish_extent=True,
    )
    loosen = cycle(
        rate=2 * release * bridge,
        per_cycle=[spend(1, bridge), form(1, held), form(1, partner)], publish_extent=True,
    )


chain = cell.stock(cytosol, "er_tnxb", U)
pair = cell.stock(cytosol, "cpx_1014_pair", U)
complete = cell.stock(cytosol, "cpx_1014_complete", U)
loaded = cell.stock(cytosol, "cpx_1014_loaded", U)
outbound = cell.stock(cytosol, "cpx_1014_outbound", U)
golgi = cell.stock(cytosol, "cpx_1014_golgi", U)
matrix = cell.stock(cytosol, "cpx_1014_matrix", U)
held = cell.stock(cytosol, "cpx_1014_bound", U)
bridge = cell.stock(cytosol, "cpx_1014_bridge", U)
parts: tuple[Component, ...] = (
    Access(pool=chain).named("cpx_1014_chain_access"),
    synthesis(chain, 0.15 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(chain, 0.06 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=pair).named("cpx_1014_pair_access"),
    SymmetricContact(single=chain, joined=pair).named("cpx_1014_pair_contact"),
    Access(pool=complete).named("cpx_1014_complete_access"),
    Contact(left=pair, right=chain, joined=complete,
            on_rate=0.45 / (U * T)).named("cpx_1014_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1014_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=matrix).named("cpx_1014_secretion"),
    Access(pool=matrix).named("cpx_1014_matrix_access"),
    degradation(matrix, 0.025 / T,
                source="Assume first-order loss of one intact extracellular oligomer when free."),
    Access(pool=held).named("cpx_1014_held_access"),
    Retention(oligomer=matrix, partner=partner, held=held, bridge=bridge).named("cpx_1014_matrix"),
)
start: dict[Stock, Quantity] = {
    chain: 0.5 * U,
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    matrix: 0 * U,
    held: 0 * U,
    bridge: 0 * U,
}
