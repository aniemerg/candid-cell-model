"""CSAD makes hypotaurine, and taurine from it feeds the wobble modification.

R-HSA-1655443 (Reactome release 99, Degradation of cysteine and homocysteine):
pyridoxal-phosphate-bound CSAD decarboxylates 3-sulfinoalanine to hypotaurine,
citing PMID 236774 and PMID 26327310, with CSAD (Q9Y600) as the catalyst
group. Hypotaurine is then oxidized to taurine, the last step of taurine
synthesis.

l03_got2_sulfinate makes 3-sulfinoalanine and transaminates it to
sulfinylpyruvate, and l03_mto1 spends taurine on the taurinomethyl-uridine
wobble modification of mitochondrial tRNA, with a starting pool and no
source. Add the missing arm: CSAD removes the carboxyl as CO2, and a lumped
oxidation gives the taurine that MTO1 draws on.

So the two fates of sulfinoalanine now compete, and a sulfinate load reaches
tRNA maturation instead of only the pyruvate and sulfite pools. Sulfinoalanine
starts at zero, so the default cell is unchanged and MTO1 keeps its 1 U pool.

Reactome places CSAD in the cytosol while the substrate here is in the
matrix. This step is written where the substrate is, which assumes the two
meet; no transport is resolved, and that is the main approximation. The
oxidizing enzyme, ADO or an FMO, has no stock, so that step is lumped and
effective. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_got2_sulfinate import amino
from runs.contributions.l03_mto1 import taurine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfinateDecarboxylation(Component):
    source = (
        "R-HSA-1655443 for the reaction and the cofactor. No rate is taken "
        "from the cited papers. Assume 1/(U T) at unit enzyme and substrate, "
        "the scale this cell uses for dilute matrix enzymes, with the "
        "pyridoxal phosphate on Lys305 implicit and retained, as l03_mpst "
        "treats its own cofactor. One CO2 per event, which no pool here "
        "consumes, so it is counted and left."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    decarboxylate = cycle(rate=activity * enzyme * substrate,
                          per_cycle=[spend(1, substrate), form(1, product), form(1, co2)],
                          publish_extent=True)


class HypotaurineOxidation(Component):
    source = (
        "The oxidation that follows is the last step of taurine synthesis. "
        "Its enzyme has no stock here, so assume an effective first-order "
        "conversion over 2 T, slower than the decarboxylation, with the "
        "oxidant and water implicit. Direction only, no rate measured."
    )
    hypotaurine: Stock = reads_amount(U)
    taurine: Stock = reads_amount(U)
    rate_out = parameter(0.5 / T, nonnegative=True)
    oxidize = flow(source=hypotaurine, target=taurine, rate=rate_out * hypotaurine,
                   publish_total=True)


enzyme = cell.stock(matrix, "active_csad", U)
hypotaurine = cell.stock(matrix, "hypotaurine", U)
co2 = cell.stock(matrix, "csad_released_co2", U)
# Sulfinoalanine keeps its declaration, start and policy in
# l03_got2_sulfinate, and taurine its own in l03_mto1.
parts: tuple[Component, ...] = (
    SulfinateDecarboxylation(enzyme=enzyme, substrate=amino, product=hypotaurine,
                             co2=co2).named("l09_csad_decarboxylation"),
    HypotaurineOxidation(hypotaurine=hypotaurine, taurine=taurine).named("l09_hypotaurine_oxidation"),
    Access(pool=hypotaurine).named("l09_hypotaurine_access"),
    synthesis(enzyme, 0.05 * U / T, source="Assume delivery balancing loss at 1 U active enzyme."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T matrix enzyme lifetime used in l03_got2_sulfinate."),
)
# One sulfur and one two-carbon amine per unit through hypotaurine into
# taurine, with the third carbon leaving as the counted CO2.
start: dict[Stock, Quantity] = {enzyme: 1 * U, hypotaurine: 0 * U, co2: 0 * U}
