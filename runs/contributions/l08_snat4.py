"""SLC38A4-positive epithelial surface with a finite glycine pulse.

Q969I6, RHEA:68228 reversed. PMID 11342143 supports sodium-dependent
neutral amino acid transport and distinct cation handling. Use glycine
Km 1.6 mM = 80 U at the l07_sit1 bath scale of 20 micromolar/U. Exclude
arginine competition. Compare GAR production and Na/K pump demand at
equal bath pulses and varying carrier supply. One glycine and one sodium
leave their outside pools per uptake, without accompanying chloride.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SnatFour(Component):
    source = (
        "Assume favorable inward driving force and fixed permissive pH "
        "over initial uptake. Borrow SIT1 sodium half-scale of 1 U and "
        "illustrative saturated activity of 1/T per carrier."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    half = parameter(80 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    uptake = cycle(rate=activity * carrier * bath / (bath + half) * na_o / (na_o + 1 * U),
                   per_cycle=[move(1, bath, inside), move(1, na_o, na_i)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_snat4", U)
route = SnatFour(carrier=carrier, bath=outside, inside=glycine, na_o=sodium_out, na_i=sodium_in)
supply = synthesis(carrier, 0 * U / T, source="Optional membrane pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow SIT1 effective lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
