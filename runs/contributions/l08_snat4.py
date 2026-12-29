"""SLC38A4-positive epithelial surface with a finite glycine pulse.

Human-GEM 2.2.0 MAR05333, select SLC38A4. IUPHAR System A-like
family 225 ranks histidine above glycine for SNAT4. Model neutral
histidine only and assume 1:1 sodium coupling as reconstructed.
MAR05068 adds sodium-independent arginine entry. Use the IUPHAR
ranking between histidine and glycine to assume an intermediate
1.2 mM midpoint, or 12 U at CAT1's 100 micromolar/U bath scale.
Compare ARG1 supply and sodium demand during a mixed pulse.
Compare histidine available to CARNS1 as bath glycine rises.
Each entry subtracts the same histidine and sodium from the bath.

Q969I6, RHEA:68228 reversed. PMID 11342143 supports sodium-dependent
neutral amino acid transport and distinct cation handling. Use glycine
Km 1.6 mM = 80 U at the l07_sit1 bath scale of 20 micromolar/U. Compare GAR production and Na/K pump demand at
equal bath pulses and varying carrier supply. One glycine and one sodium
leave their outside pools per uptake, without accompanying chloride.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l08_cat1 import bath as arg_out, arginine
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
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    arg_half = parameter(12 * U, within=(0.001, 1000))
    hist_half = parameter(40 * U, within=(0.001, 1000))
    half = parameter(80 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    _vacant = activity * carrier / (1 + bath / half + ho / hist_half + ao / arg_half)
    _available = _vacant * na_o / (na_o + 1 * U)
    arg = cycle(rate=_vacant * ao / arg_half, per_cycle=[move(1, ao, ai)], publish_extent=True)
    histidine = cycle(rate=_available * ho / hist_half,
                      per_cycle=[move(1, ho, hi), move(1, na_o, na_i)], publish_extent=True)
    uptake = cycle(rate=_available * bath / half,
                   per_cycle=[move(1, bath, inside), move(1, na_o, na_i)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_snat4", U)
route = SnatFour(carrier=carrier, bath=outside, inside=glycine, na_o=sodium_out, na_i=sodium_in,
                 ho=hist_out, hi=his, ao=arg_out, ai=arginine)
supply = synthesis(carrier, 0 * U / T, source="Optional membrane pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow SIT1 effective lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
