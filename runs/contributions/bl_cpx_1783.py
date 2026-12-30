'Human Complex Portal CPX-1783, complex-9606.tsv line 527. Laminin-522 complex. LAMA5 O15230 x1, LAMB2 P55268 x1, LAMC2 Q13753 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709.'

# Conditional laminin secretion. ER, Golgi and extracellular stages use cytosol-indexed
# bookkeeping as in l11_copii. Borrow beta and gamma association before alpha capture from
# laminin-111 work (PMID 9294185). The entry infers subunit identity and gives no cellular
# rate.
# Which partner or coat demand can affect laminin 221, 332 and 523? Allow only intact trimers
# into shared COPII trafficking. Do not assign receptor preference or a matrix-binding rate.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# One alpha, beta and gamma chain enter each trimer. A single reusable coat capacity unit is
# occupied until uncoating. Transport and delivery borrow the l11_copii rates. Only secreted
# trimers leave by the assumed extracellular loss.
# Assume dilute association at completion.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_laminin332 import gamma as right
from runs.contributions.l02_laminin523 import alpha as third
from runs.contributions.l12_laminin221 import beta as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-1783, complex-9606.tsv line 527. Laminin-522 complex. LAMA5 O15230 x1, LAMB2 P55268 x1, LAMC2 Q13753 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17453709. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    completion = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third,
        per_cycle=[spend(1, pair), spend(1, third), form(1, trimer)],
        publish_extent=True,
    )


loaded = cell.stock(cytosol, "cpx_1783_loaded", U)
outbound = cell.stock(cytosol, "cpx_1783_outbound", U)
golgi = cell.stock(cytosol, "cpx_1783_golgi", U)
secreted = cell.stock(cytosol, "cpx_1783_secreted", U)
pair = cell.stock(cytosol, "cpx_1783_er_lamb2_lamc2", U)
trimer = cell.stock(cytosol, "cpx_1783_er_trimer", U)
route = Assembly(
    left=left, right=right, third=third, pair=pair,
    trimer=trimer,
).named("cpx_1783_assembly")
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cpx_1783_copii"),
    coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("cpx_1783_secretion"),
    degradation(secreted, 0.2 / T,
                source="Assumed first-order loss of extracellular trimer in 1/T."),
)
start: dict[Stock, Quantity] = {
    loaded: 0 * U,
    outbound: 0 * U,
    golgi: 0 * U,
    secreted: 0 * U,
    pair: 0 * U,
    trimer: 0 * U,
}
