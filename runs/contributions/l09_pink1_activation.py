"""R-HSA-9834076. Follow a supplied stalled but initially inactive
TOM:PINK1 pair with one VDAC2 dimer. Feed the existing active array
that phosphorylates Ub and Parkin. Use this pulse instead of supplying
cargo for the upstream lumped stabilization path, which already
produces competent arrays. Compare Ub phosphorylation at equal
array amount with the preactivated input.

PMID 24189060 supports dimer activation. PMID 25527497 found the two
phosphosites on truncated PINK1 in vitro and did not establish them on
full-length protein in that assay. Treat the curated full-length
dual-site state as a conditional assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pink1_tom import dimer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PinkTransPhosphorylation(Component):
    source = (
        "Within the retained array, count two S228 and two S402 "
        "phosphates. Partial states count marks without specifying "
        "order. Borrow 1/T at saturating ATP with 1 U midpoint "
        "from l03_pink1_ub. Assume stable marks over the contact pulse."
    )
    prior: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    phosphorylate = cycle(rate=activity * prior * atp / (1 * U + atp),
                          per_cycle=[move(1, prior, following), move(1, atp, adp)],
                          publish_extent=True)


partial = tuple(cell.stock(cytosol, f"tom_vdac2_pink1_pair_{n}p", U) for n in range(4))
states = (*partial, dimer)
parts: tuple[Component, ...] = tuple(
    PinkTransPhosphorylation(prior=states[i], following=states[i+1], atp=atp_c, adp=adp_c)
    .named(f"pink1_autophosphorylation_{i+1}") for i in range(4)
)
# Count two PINK1 and two TOM sites per state and one ADP per mark.
start: dict[Stock, Quantity] = {s: 0 * U for s in partial}
