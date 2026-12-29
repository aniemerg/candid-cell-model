"""GMNC monomers can choose a second GMNC or geminin.

R-HSA-9960755, PDB 5C9N and accompanying interaction study. The
human coiled-coil structure supports two chains. Higher thermal
stability of the heterodimer motivates longer assumed residence,
without converting isolated domain data to cellular kinetics.
Use one GMNN chain per available inhibitory equivalent. Assume
only the GMNC homodimer engages E2F4/5-DP1 in this airway context.

Compare 1 U GMNC chains and 0.5 U preformed dimers separately at
fixed geminin. Heterodimer formation can delay MCIDAS induction
while releasing its E2F complexes from geminin competition. Count
one GMNC in mixed, two in free or engaged homodimers. Count mixed
once with free GMNN and its two masked states. Assume stable
partners in assemblies, with turnover only of free GMNC chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, spend
from runs.contributions import l07_gmnc as g
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class GmncDimer(g.MulticilinPairing):
    source = "R-HSA-9960755. Borrow MCIDAS 1/(U T) pairing, assume 2 T free dimer residence."
    off = parameter(0.5 / T, nonnegative=True)
    split = cycle(rate=off * g.MulticilinPairing.pair,
                  per_cycle=[spend(1, g.MulticilinPairing.pair), form(2, g.MulticilinPairing.chain)])


class GmncGeminin(g.BAF45Binding):
    source = "5C9N study. Assume 1/(U T) capture and 4 T mixed dwell, twice the homodimer."


chain = cell.stock(nucleus, "free_gmnc_chain", U)
mixed = cell.stock(nucleus, "gmnc_gmnn", U)
parts: tuple[Component, ...] = (
    GmncDimer(chain=chain, pair=g.dimer),
    GmncGeminin(scaffold=chain, partner=g.gmnn, assembled=mixed, release=0.25 / T),
    g.RemodelerAccess(pool=chain).named("gmnc_chain_access"),
    synthesis(chain, 0 * U / T, source="Optional nuclear GMNC pulse in a multiciliated precursor."),
    degradation(chain, 0.1 / T, source="Borrow 10 T mean free nuclear protein lifetime."),
)
start: dict[Stock, Quantity] = {chain: 0 * U, mixed: 0 * U}
