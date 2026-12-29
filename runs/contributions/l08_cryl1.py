"""Optional free L-gulonate pulse in cytosol.

Q9Y2S2 rows 771821–3 and 771825, RHEA:12889. PMC12337341, recombinant
human enzymes and NMR, links CRYL1 oxidation to C11orf54-mediated
decarboxylation. The experimental use of LDH recycling motivates tracking
the l06_ldh4 pair directly. No conversion of UDP-glucuronate into free
substrate is implied. Keep xylulose separate from its phosphorylated form.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UronateOxidation(Component):
    source = (
        "NCBI Gene 51084 describes phosphate inhibition. Assume half "
        "activity at 1 U free Pi. Choose 1 T characteristic times for both "
        "steps at unit inputs without inhibition, lump cyclic and open "
        "keto-acid states, and neglect spontaneous loss and reverse flux "
        "over a short substrate pulse. Protons buffered."
    )
    dehydrogenase: Stock = reads_amount(U)
    decarboxylase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * dehydrogenase * substrate * oxidized / (1 + inhibition * inhibitor),
        per_cycle=[move(1, substrate, intermediate), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    cleave = cycle(
        rate=release * decarboxylase * intermediate,
        per_cycle=[spend(1, intermediate), form(1, pentose), form(1, carbon)],
        publish_extent=True,
    )


cryl1 = cell.stock(cytosol, "active_cryl1", U)
c11orf54 = cell.stock(cytosol, "active_c11orf54", U)
gulonate = cell.stock(cytosol, "l_gulonate", U)
keto = cell.stock(cytosol, "3_dehydro_l_gulonate", U)
xylulose = cell.stock(cytosol, "l_xylulose", U)
route = UronateOxidation(dehydrogenase=cryl1, decarboxylase=c11orf54, substrate=gulonate,
                         intermediate=keto, pentose=xylulose, carbon=gas,
                         oxidized=nad, reduced=nadh, inhibitor=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    *(p for enzyme in (cryl1, c11orf54) for p in (
        synthesis(enzyme, 0.1 * U / T, source="Illustrative balanced supply at 1 U activity."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime as for HSD17B13."),
    )),
)
# Add a 1 U gulonate pulse. Each C5 product contributes one CO2.
start: dict[Stock, Quantity] = {
    cryl1: 1 * U, c11orf54: 1 * U, gulonate: 0 * U, keto: 0 * U, xylulose: 0 * U,
}
