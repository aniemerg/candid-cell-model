"""Optional glycinergic uptake competes for extracellular coagonist.

Compare GRIN1 opening and SHMT1 substrate at the same glycine pulse.
Unlike SIT1, each GlyT2 uptake adds three cytosolic sodium equivalents,
plus one chloride. Use the existing glycine bath and ion allocations.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlyT2(Component):
    source = (
        "Q9Y345 RHEA:70695, human GlyT2 uptake in COS-7 cells PMID "
        "10381548. Use UniProt apparent glycine Km 10.4 micromolar "
        "at the SIT1 bath scale of 20 micromolar/U, giving 0.52 U. "
        "PMID 9845349 alternative 108 micromolar gives 5.4 U. Assume "
        "three equivalent Na occupancies and one chloride at SIT1 "
        "1 U scales, one cycle/T when saturated. Inward pulse only "
        "with permissive voltage. No direct ATP consumption."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(0.52 * U, within=(0.001, 1000))
    _na = na_o / (na_o + 1 * U)
    _ions = _na * _na * _na * cl_o / (cl_o + 1 * U)
    uptake = cycle(rate=capacity * carrier * bath / (bath + half) * _ions,
                   per_cycle=[move(1, bath, internal), move(3, na_o, na_i), move(1, cl_o, cl_i)],
                   publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc6a5", U)
route = GlyT2(carrier=carrier, bath=outside, internal=glycine, na_o=sodium_out,
              na_i=sodium_in, cl_o=chloride_out, cl_i=chloride_in)
supply = synthesis(carrier, 0 * U / T, source="Optional mature GlyT2 pulse only.")
loss = degradation(carrier, 0.1 / T, source="Borrow SIT1 10 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
