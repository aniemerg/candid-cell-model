"""A surface NTPDase2 pulse diverts ATP from P2X toward CD73.

Follow opening versus delayed AMP hydrolysis and extracellular adenosine.
Each liberated phosphate is explicit. Include receptor-bound ATP and
all downstream nucleosides when counting extracellular adenine units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_nt5e import amp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EctoApyrase(Component):
    source = (
        "Q9Y5L3 RHEA:20988. PMC2096530 membrane enzymes in COS-7 "
        "extracts, preferential ATP hydrolysis. Use UniProt 70 micromolar "
        "ATP Km (PMID 18404504) at CD73 bath 1 mM/U. Alternative "
        "394 micromolar (PMID 10510450). Assume equal ADP affinity "
        "and tenfold lower ADP turnover at the conservative end of "
        "reported preferences. Match CD73 1/T maximal ATP turnover. "
        "Shared P2X ATP access. Divalent ions, water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.07 * U, within=(0.001, 1000))
    relative = parameter(0.1, within=(0, 1))
    _rate = turnover * enzyme / (half + triphosphate + diphosphate)
    first = cycle(rate=_rate * triphosphate,
                  per_cycle=[move(1, triphosphate, diphosphate), form(1, pi)], publish_extent=True)
    second = cycle(rate=relative * _rate * diphosphate,
                   per_cycle=[move(1, diphosphate, monophosphate), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "surface_entpd2", U)
adp = cell.stock(cytosol, "adp_outside", U)
route = EctoApyrase(enzyme=enzyme, triphosphate=atp, diphosphate=adp, monophosphate=amp, pi=phosphate)
supply = synthesis(enzyme, 0.001 * U / T, source="Match CD73 delivery at 0.01 U sites.")
loss = degradation(enzyme, 0.1 / T, source="Borrow CD73 effective lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0.01 * U, adp: 0 * U}
