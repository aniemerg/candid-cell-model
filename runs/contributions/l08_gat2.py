"""Two uptake routes supply one GABA pool available for ABAT metabolism."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_taut import outside, inside, chloride_out, chloride_in
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Gat2(Component):
    source = (
        "Q9NSD5 row 712342 (IDA, PMID 17502375) supports GABA symport. "
        "Use 2 Na and 1 Cl per GABA following the GAT2 entry in Alexander "
        "et al., Concise Guide 2017/18 Transporters, SLC6 table. The GO "
        "definition alone does not constrain sodium count. Assume favorable "
        "inward gradients, no leak or voltage feedback during the pulse."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    # Use TauT's assumed basal clearance and half point to isolate the
    # effect of added surface capacity at 3 U each external Na and Cl.
    turnover = parameter((0.1 / 3) / (U * U * T), nonnegative=True)
    # l05_gabaa owns the common GABA bath allocation.
    uptake = cycle(
        rate=turnover * carrier * na_o * cl_o * bath / (bath + 1 * U),
        per_cycle=[move(1, bath, cyt), move(2, na_o, na_i), move(1, cl_o, cl_i)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_gat2", U)
transport = Gat2(carrier=carrier, bath=outside, cyt=inside, na_o=sodium_out,
                 na_i=sodium_in, cl_o=chloride_out, cl_i=chloride_in)
supply = synthesis(carrier, 0 * U / T, source="No insertion after optional surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Illustrative mean 10 T lifetime as for TauT.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Add carrier with a GABA pulse. Twice its uptake extent contributes
# to the sodium load before the shared ATP-dependent pump acts.
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_gat2_carrier_access"),
)
