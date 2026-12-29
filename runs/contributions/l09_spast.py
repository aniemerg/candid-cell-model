"""A finite cohort of susceptible lattice junctions competes with dynein.

Q9UBP0 GO:0008568 IDA rows 736274–5, 736277, 736280–1. PMID
17389232 supports ring assembly and tubulin engagement. PMID 20530212
supports long glutamate chains. Use a separate eligible cohort because
l08_ttll7 tracks only first branch addition. Count junctions converted
to paired cut ends with no loss of polymer in this coarse description.
No inference about access of motors to the remaining tracks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SpastinSevering(Component):
    source = (
        "Borrow l11_dynactin effective motor encounter and ATP accounting. "
        "One ATP equivalent per mechanical work unit absorbs unknown rounds "
        "of hydrolysis per cut. No measured ATP:cut ratio implied. Assume "
        "ATP limitation, abundant water, buffered protons and no repair."
    )
    ring: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    sever = cycle(
        rate=activity * ring * intact * donor,
        per_cycle=[spend(1, intact), form(2, ends), move(1, donor, spent), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_spastin_hexamers", U)
junctions = cell.stock(cytosol, "spastin_eligible_junctions", U)
ends = cell.stock(cytosol, "spastin_created_ends", U)
reaction = SpastinSevering(
    ring=active, intact=junctions, ends=ends, donor=atp_c, spent=adp_c, phosphate=phosphate_c,
)
supply = synthesis(active, 0.05 * U / T, source="Assume steady assembly at unit ring stock.")
loss = degradation(active, 0.05 / T, source="Borrow TTLL7 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Compare with zero junctions at fixed cargo. Follow intact + ends/2.
start: dict[Stock, Quantity] = {active: 1 * U, junctions: 0.25 * U, ends: 0 * U}
