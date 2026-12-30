"""An optional cytoplasmic input to Pol II biogenesis.

P30876, human cytoplasmic assembly study doi:10.1038/s41467-026-76334-5.
The RPB2-containing subassembly includes RPB9, RPB3, RPB11, RPB10 and
RPB12. Reserve one RPB2 (POLR2B) and RPB9 (POLR2I) with a complete
remaining subunit allotment, including the RPB3 module. This is a
stoichiometric commitment before GPN-assisted assembly, without assuming
these two proteins form an isolated stable dimer. Other chaperones
buffered. GPN and RPAP3 still limit delivery of active nuclear polymerase.
Each committed unit retains one POLR2B through transcription and recycling.
Free POLR2B has no independent polymerization flux. No extra NTP debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l08_gpn3 as gpn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolIICommitment(Component):
    source = "Assume 1 T commitment at unit partners, 2/T availability as in RPAP3 assembly."
    second: Stock = reads_amount(U)
    ninth: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access_b = share(second, capacity=ceiling * second, grant=proportional)
    access_i = share(ninth, capacity=ceiling * ninth, grant=proportional)
    reserve = cycle(
        rate=association * second * ninth * remainder,
        per_cycle=[spend(1, second), spend(1, ninth), spend(1, remainder), form(1, client)],
        publish_extent=True,
    )


second = cell.stock(cytosol, "free_polr2b", U)
ninth = cell.stock(cytosol, "free_polr2i", U)
remainder = cell.stock(cytosol, "pol_ii_sets_missing_rpb2_rpb9", U)
parts: tuple[Component, ...] = (
    PolIICommitment(second=second, ninth=ninth, remainder=remainder, client=gpn.waiting),
    *(part for stock in (second, ninth) for part in (
        synthesis(stock, 0 * U / T, source="Optional subunit pulse alongside GPNs."),
        degradation(stock, 0.05 / T, source="Borrow 20 T GPN lifetime for unused subunits."),
    )),
)
start: dict[Stock, Quantity] = {second: 0 * U, ninth: 0 * U, remainder: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_polr2b = measured_lifetime("POLR2B", second)
parts = life_polr2b.renew(parts)
start.update(life_polr2b.start)
