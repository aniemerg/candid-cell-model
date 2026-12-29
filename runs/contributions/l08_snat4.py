"""SLC38A4-positive epithelial surface with a finite glycine pulse.

Human-GEM 2.2.0 MAR05333, select SLC38A4. IUPHAR System A-like
family 225 ranks histidine above glycine for SNAT4. Model neutral
histidine only and assume 1:1 sodium coupling as reconstructed.
Leave sodium-independent cation transport outside this pulse.
Compare histidine available to CARNS1 as bath glycine rises.
Each entry subtracts the same histidine and sodium from the bath.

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
from runs.contributions.l08_snat5 import bath as hist_out, his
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
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    # Twofold apparent preference is a sensitivity assumption, not
    # an affinity measurement or calibration across the bath pools.
    hist_half = parameter(40 * U, within=(0.001, 1000))
    half = parameter(80 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    _available = activity * carrier * na_o / (na_o + 1 * U) / (1 + bath / half + ho / hist_half)
    histidine = cycle(rate=_available * ho / hist_half,
                      per_cycle=[move(1, ho, hi), move(1, na_o, na_i)], publish_extent=True)
    uptake = cycle(rate=_available * bath / half,
                   per_cycle=[move(1, bath, inside), move(1, na_o, na_i)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_snat4", U)
route = SnatFour(carrier=carrier, bath=outside, inside=glycine, na_o=sodium_out, na_i=sodium_in,
                 ho=hist_out, hi=his)
supply = synthesis(carrier, 0 * U / T, source="Optional membrane pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow SIT1 effective lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
