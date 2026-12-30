'Human Complex Portal CPX-2503, complex-9606.tsv line 2260. ISCA2-IBA57 mitochondrial iron-sulfur protein assembly complex. IBA57 Q5T440 x2, ISCA2 Q86U28 x2, [2Fe-2S] CHEBI:49601 x2 bound on ISCA2+IBA57. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31831856.'

# PMID 31831856. Two ISCA2 and IBA57 pairs carrying one [2Fe-2S] each form the tetramer. Empty
# pairs compete with ISCA1 complex formation. Reversible cluster exchange returns the intact
# GLRX5 carrier in the opposite loading state, preserving BOLA identity.
# PMID 28483642 reports tighter retention on BOLA1. Use the tenfold difference in the
# illustrative release scales of l03_bola1 and l01_bola3, with equal reverse transfer. Four
# irons and four sulfurs are held per tetramer as two clusters. No coupled fusion, redox
# chemistry or direct transfer to a specific client is inferred. Glutathione is buffered.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_bola3 import empty
from runs.contributions.l01_bola3 import loaded as donor3
from runs.contributions.l01_niaufx import iba57 as iba57
from runs.contributions.l01_niaufx import isca2 as isca2
from runs.contributions.l03_bola1 import apo, holo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-2503, complex-9606.tsv line 2260. ISCA2-IBA57 mitochondrial iron-sulfur protein assembly complex. IBA57 Q5T440 x2, ISCA2 Q86U28 x2, [2Fe-2S] CHEBI:49601 x2 bound on ISCA2+IBA57. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31831856. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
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
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=on_rate * single * single / 2,
                 per_cycle=[spend(2, single), form(1, joined)], publish_extent=True)
    split = cycle(rate=off_rate * joined,
                  per_cycle=[spend(1, joined), form(2, single)], publish_extent=True)


class Relay(Component):
    source = 'PMID 28483642 reports tighter retention on BOLA1. Use the tenfold difference in the illustrative release scales of l03_bola1 and l01_bola3, with equal reverse transfer. Four irons and four sulfurs are held per tetramer as two clusters. No coupled fusion, redox chemistry or direct transfer to a specific client is inferred. Glutathione is buffered.'
    recipient: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    delivery = parameter(0.5 / (U * T), nonnegative=True)
    recovery = parameter(0.1 / (U * T), nonnegative=True)
    give = cycle(rate=delivery * donor * recipient,
                 per_cycle=[spend(1, donor), spend(1, recipient), form(1, empty), form(1, loaded)],
                 publish_extent=True)
    take = cycle(rate=recovery * loaded * empty,
                 per_cycle=[spend(1, loaded), spend(1, empty), form(1, donor), form(1, recipient)],
                 publish_extent=True)


pair = cell.stock(matrix, "cpx_2503_pair", U)
loaded = cell.stock(matrix, "cpx_2503_loaded", U)
complete = cell.stock(matrix, "cpx_2503_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("cpx_2503_pair_access"),
    Contact(left=isca2, right=iba57, joined=pair).named("cpx_2503_pair_contact"),
    Access(pool=loaded).named("cpx_2503_loaded_access"),
    SymmetricContact(single=loaded, joined=complete,
            on_rate=0.4 / (U * T)).named("cpx_2503_complete_contact"),
    Relay(recipient=pair, loaded=loaded, donor=donor3, empty=empty).named("cpx_2503_bola3"),
    Relay(recipient=pair, loaded=loaded, donor=holo, empty=apo,
          delivery=(0.1 * 0.5) / (U * T)).named("cpx_2503_bola1"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    loaded: 0 * U,
    complete: 0 * U,
}
