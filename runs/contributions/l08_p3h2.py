"""Optional nascent collagen IV pulse, before the mature chain inventory.

Q8IVL5 row 526569 (IDA). PMID 18487197, recombinant human P3H2 and
collagen IV substrates. Extrapolate one accessible site to alpha5(IV)
for the existing alpha345/alpha556 comparison. Neither a specific site
nor a requirement for hydroxylation in trimer assembly is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l03_collagen_iv import a5, collagen
from runs.contributions.l10_maoa import oxygen
from runs.protein_turnover import degradation, synthesis


class ProcollagenSite(Component):
    source = (
        "Assume rapid ER exchange of 2-oxoglutarate, succinate, O2 and "
        "CO2 with cytosol. Active enzyme includes iron loading and ascorbate "
        "maintenance. Count the modified site by extent before pooling. "
        "Equal effective folding hazards avoid assigning a quality penalty."
    )
    enzyme: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    # Borrow JMJD4 scale and allow comparable escape by folding.
    catalytic = parameter(0.5 / (U * U * U * T), nonnegative=True)
    folding = parameter(0.5 / T, nonnegative=True)
    hydroxylate = cycle(
        rate=catalytic * enzyme * nascent * donor * oxygen,
        per_cycle=[move(1, nascent, modified), spend(1, donor), spend(1, oxygen),
                   form(1, acid), form(1, gas)], publish_extent=True,
    )
    bypass = flow(source=nascent, target=mature, rate=folding * nascent)
    complete = flow(source=modified, target=mature, rate=folding * modified, publish_total=True)


enzyme = collagen("er_active_p3h2")
nascent = collagen("er_nascent_alpha5")
modified = collagen("er_hydroxylated_alpha5")
route = ProcollagenSite(enzyme=enzyme, nascent=nascent, modified=modified, mature=a5,
                         donor=keto, oxygen=oxygen, acid=succinate, gas=gas)
supply = synthesis(enzyme, 0.05 * U / T, source="Balanced ER maturation at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow JMJD4 lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
# Add nascent instead of mature chains. Include both precursors in
# alpha5 balance. JMJD4 and BBOX1 see the resulting cosubstrate demand.
start: dict[Stock, Quantity] = {enzyme: 1 * U, nascent: 0 * U, modified: 0 * U}
