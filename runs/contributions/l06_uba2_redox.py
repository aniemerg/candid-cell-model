"""Q9UBT2 UBA2. Peroxide crosslinks the E1 to UBC9 and withholds both.

l10_uba2 owns assembled SAE1:UBA2, its supply, loss and SUMO1 charging.
l06_sae1 assembles it from free subunits and l10_sumo2, l10_sumo3 and
l09_sumo5 charge the other paralogs. None of them lets the cell's redox
state reach the E1. Add that one step.

PMID 16455490 (Bossis and Melchior 2006, Mol Cell 21:349, human cell
lines, purified enzymes and macrophages): H2O2 reversibly inhibits SUMO
conjugation by inducing disulfide bond formation between the catalytic
cysteines of UBA2 and UBC9, and most SUMO conjugates then disappear
because deconjugation continues.

One free E1 and one free UBC9 use one H2O2 to form the crosslink. Only
free forms react, so a SUMO thioester protects its carrier. While
linked, neither enzyme charges any SUMO paralog, and the SENP routes run
unopposed. A thiol reductant restores both. Compare charged UBC9 and
SUMO-marked RXRalpha or PCNA with a peroxide pulse, with and without
NADPH for thioredoxin recycling. Without peroxide nothing forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_txnrd1 import oxidized, reduced
from runs.contributions.l09_arf import free as ubc9
from runs.contributions.l10_uba2 import e1
from runs.nuclear_inventory import cell, nucleus


class OxidativeCrosslink(Component):
    source = (
        "PMID 16455490. The abstract reports the bond, its reversibility "
        "and action at low peroxide, with no rate constant. Assumed: "
        "1/(U U T) at unit free E1, free UBC9 and peroxide, which absorbs "
        "the E1:E2 encounter and the sulfenic intermediate. The peroxide "
        "is the l05_catalase cytosolic pool, taken to equilibrate with the "
        "nucleus as l10_uba2 does for ATP. The reductant in cells is not "
        "identified by the paper. Assumed: reduced thioredoxin at "
        "1/(U T), standing in for cellular thiol reductants, one electron "
        "pair per bond. Water is implicit. The crosslinked pair has no "
        "loss of its own over the pulse."
    )
    e1: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    crosslink = cycle(
        rate=oxidation * e1 * e2 * peroxide,
        per_cycle=[spend(1, e1), spend(1, e2), spend(1, peroxide), form(1, linked)],
        publish_extent=True,
    )
    restore = cycle(
        rate=reduction * linked * reduced,
        per_cycle=[spend(1, linked), form(1, e1), form(1, e2), move(1, reduced, oxidized)],
        publish_extent=True,
    )


linked = cell.stock(nucleus, "sae1_uba2_ubc9_disulfide", U)
parts: tuple[Component, ...] = (
    OxidativeCrosslink(e1=e1, e2=ubc9, peroxide=peroxide, linked=linked,
                       reduced=reduced, oxidized=oxidized).named("l06_uba2_ubc9_crosslink"),
)
# The linked form counts once toward E1 and once toward UBC9 totals.
start: dict[Stock, Quantity] = {linked: 0 * U}
