'Human Complex Portal CPX-436, complex-9606.tsv line 128. EMILIN-2 complex. EMILIN2 Q9BXX0 x3. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 22566882, 10821830.'

# An assembled EMILIN2 unit contains 3 chains. Assume stepwise commitment of ER precursors
# before COPII capture. Reverse only before export. Use cytosol-indexed ER and matrix
# bookkeeping as in other secretory traffic. No mixed oligomers are assumed.
# Assume an accessible alpha9-beta1 contact per secreted trimer. CPX-436 infers the interaction
# by paralogy. This competes with direct or fibre-mediated EMILIN1 attachment to the same
# talin-associated receptor.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Niu et al. 2022, doi:10.15252/msb.202210947 EV2 Tab3 row 8757 (CC BY 4.0). Whole-cell primary
# human hepatocyte median 4020 EMILIN2 copies, diploid ruler. Assume a local 10000 copies/U and
# 0.1 of the median available at the start. As an illustrative initial condition, input
# balances free loss absent assembly.
# Count one reused coat unit only while loaded. Borrow l11_copii transit and dispatch rates,
# including all untracked post-Golgi movement in the secretion delay. Count all chains through
# every transport and extracellular state.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l05_itga9 import attached as partner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-436, complex-9606.tsv line 128. EMILIN-2 complex. EMILIN2 Q9BXX0 x3. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 22566882, 10821830. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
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
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class Retention(Component):
    source = 'Assume an accessible alpha9-beta1 contact per secreted trimer. CPX-436 infers the interaction by paralogy. This competes with direct or fibre-mediated EMILIN1 attachment to the same talin-associated receptor.'
    oligomer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    release = parameter(0.08 / T, nonnegative=True)
    retain = cycle(
        rate=binding * oligomer * partner,
        per_cycle=[spend(1, oligomer), spend(1, partner), form(1, held)], publish_extent=True,
    )
    detach = cycle(
        rate=release * held,
        per_cycle=[spend(1, held), form(1, oligomer), form(1, partner)], publish_extent=True,
    )


chain = cell.stock(cytosol, "er_emilin2", U)
pair = cell.stock(cytosol, "cpx_436_pair", U)
complete = cell.stock(cytosol, "cpx_436_complete", U)
loaded = cell.stock(cytosol, "cpx_436_loaded", U)
outbound = cell.stock(cytosol, "cpx_436_outbound", U)
golgi = cell.stock(cytosol, "cpx_436_golgi", U)
matrix = cell.stock(cytosol, "cpx_436_matrix", U)
held = cell.stock(cytosol, "cpx_436_bound", U)
parts: tuple[Component, ...] = (
    Access(pool=chain).named("cpx_436_chain_access"),
    synthesis(chain, 0.001206 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(chain, 0.03 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=pair).named("cpx_436_pair_access"),
    SymmetricContact(single=chain, joined=pair).named("cpx_436_pair_contact"),
    Access(pool=complete).named("cpx_436_complete_access"),
    Contact(left=pair, right=chain, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_436_complete_contact"),
    coat.Budding(cargo=complete, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_436_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=matrix).named("cpx_436_secretion"),
    Access(pool=matrix).named("cpx_436_matrix_access"),
    degradation(matrix, 0.02 / T,
                source="Assume first-order loss of one intact extracellular oligomer when free."),
    Retention(oligomer=matrix, partner=partner, held=held).named("cpx_436_matrix"),
)
start: dict[Stock, Quantity] = {
    chain: 0.0402 * U,
    pair: 0 * U,
    complete: 0 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    matrix: 0 * U,
    held: 0 * U,
}
