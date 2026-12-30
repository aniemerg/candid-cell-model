"""Return luminal PAP to BPNT1 while replenishing Golgi sulfation.

At fixed cytosolic PAPS compare Golgi sulfation with and without a PAP
seed. Cytosolic steroid sulfotransferases compete under l05_sult1e1.
Antiport preserves PAPS plus PAP on each face and transfers exactly one
activated sulfate into the Golgi without a second ATP charge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_gal3st1 import paps as lumen, pap as counter
from runs.contributions.l10_sult2b1 import paps, pap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfateDonorExchange(Component):
    source = (
        "Q8TB61 RHEA:76063 net 1:1 PAPS/PAP antiport. PMID 12716889 "
        "human PAPST1 in yeast Golgi fractions, apparent PAPS Km "
        "0.8 micromolar. Assume 1 U cytosolic donor represents 1 "
        "micromolar locally, 1 U luminal PAP half-response and net "
        "import during active sulfation. Assume 2/T maximum carrier "
        "turnover matching the Golgi donor allocation at unit amounts."
    )
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(0.8 * U, within=(0.001, 1000))
    _uptake = turnover * carrier * donor / (donor + half) * spent / (spent + 1 * U)
    exchange = cycle(rate=_uptake, per_cycle=[move(1, donor, inside), move(1, spent, returned)],
                     publish_extent=True)


carrier = cell.stock(cytosol, "golgi_active_slc35b2", U)
route = SulfateDonorExchange(carrier=carrier, donor=paps, inside=lumen, spent=counter, returned=pap)
supply = synthesis(carrier, 0.05 * U / T, source="Assume steady insertion balancing unit stock.")
loss = degradation(carrier, 0.05 / T, source="Borrow SLC35A1 mean lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_slc35b2 = measured_lifetime("SLC35B2", carrier)
parts = life_slc35b2.renew(parts)
start.update(life_slc35b2.start)
