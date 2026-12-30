'Human Complex Portal CPX-1772, complex-9606.tsv line 515. Laminin-121 complex. LAMC1 P11047 x1, LAMA1 P25391 x1, LAMB2 P55268 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709.'

# Conditional laminin secretion. ER, Golgi and extracellular stages use cytosol-indexed
# bookkeeping as in l11_copii. Borrow beta and gamma association before alpha capture from
# laminin-111 work (PMID 9294185). The entry infers subunit identity and gives no cellular
# rate.
# Which partner or coat demand can affect laminin 221 and 521? Allow only intact trimers into
# shared COPII trafficking. Do not assign receptor preference or a matrix-binding rate.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# One alpha, beta and gamma chain enter each trimer. A single reusable coat capacity unit is
# occupied until uncoating. Transport and delivery borrow the l11_copii rates. Only secreted
# trimers leave by the assumed extracellular loss.
# Use the existing beta and gamma pair directly. Its formation rate remains with the owner.
# Assume finite encounter capacity at completion.
# Free LAMA1 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin221 import dimer as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1772, complex-9606.tsv line 515. Laminin-121 complex. LAMC1 P11047 x1, LAMA1 P25391 x1, LAMB2 P55268 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    scale = parameter(1 * U, within=(0.05, 5))
    completion = parameter(0.3 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, trimer)],
        publish_extent=True,
    )


right = cell.stock(cytosol, "er_lama1", U)
loaded = cell.stock(cytosol, "cpx_1772_loaded", U)
outbound = cell.stock(cytosol, "cpx_1772_outbound", U)
golgi = cell.stock(cytosol, "cpx_1772_golgi", U)
secreted = cell.stock(cytosol, "cpx_1772_secreted", U)
trimer = cell.stock(cytosol, "cpx_1772_er_trimer", U)
route = Assembly(
    left=left, right=right, trimer=trimer,
).named("cpx_1772_assembly")
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1772_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("cpx_1772_secretion"),
    degradation(secreted, 0.1 / T,
                source="Assumed first-order loss of extracellular trimer in 1/T."),
    Access(pool=right).named("cpx_1772_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    secreted: 0 * U,
    trimer: 0 * U,
}
