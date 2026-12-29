"""ITCH puts tricellulin into the K63-tagged state that USP53 clears.

Q8N4S9 with ITCH, PMID 28436082, epithelial and HEK-293 cells: ITCH binds
the tricellulin N-terminus and raises its ubiquitination. Proteasome
inhibition changes tagged tricellulin little in epithelial cells, and the
authors suggest a role in endocytosis or recycling. PMID 39587316, CaCo-2
cells: without USP53 a K63-diubiquitinated MARVELD2 builds up, mostly at
Lys412, while total MARVELD2 stays the same.

l09_usp53 started from tagged MARVELD2 given as a pulse. Supply that state
from junction MARVELD2 and let tagged protein cycle through an endosome
without loss, in line with the unchanged total. Tagged or internal
MARVELD2 cannot anchor on ZO-1 or offer a Tuba site in l12_marveld2_tjp1,
so ITCH lowers and USP53 restores that CDC42 input. ITCH held here is
withheld from NOTCH1 and Deltex sorting.

Conditional on epithelial MARVELD2 and an ITCH pulse. Compare anchored
MARVELD2 with USP53 on and off at equal ITCH. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_usp53 import recovered, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TricellulinTagging(Component):
    source = (
        "PMID 28436082 for contact and direction. Rates borrowed from "
        "l09_numb_itch and l09_itch_dtx: 1/(U T) docking, 0.5/T escape, "
        "1/(U T) loading from surrogate UBE2D and 1/T transfer. Assume "
        "ITCH stays on for two transfers. That ITCH builds the K63 "
        "linkage found by PMID 39587316 is an assumption, since neither "
        "paper assigns it."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    first_loaded: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    second_loaded: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[move(1, client, docked), spend(1, ligase)])
    leave = cycle(rate=escape * docked,
                  per_cycle=[move(1, docked, client), form(1, ligase)])
    load_first = cycle(rate=loading * docked * donor,
                       per_cycle=[move(1, docked, first_loaded), move(1, donor, discharged)])
    tag_first = cycle(rate=transfer * first_loaded, per_cycle=[move(1, first_loaded, single)])
    load_second = cycle(rate=loading * single * donor,
                        per_cycle=[move(1, single, second_loaded), move(1, donor, discharged)])
    tag_second = cycle(rate=transfer * second_loaded,
                       per_cycle=[move(1, second_loaded, tagged), form(1, ligase)],
                       publish_extent=True)


class TaggedTraffic(Component):
    source = (
        "Assume 2 T surface residence of the tagged form and equal return, "
        "so half is internal at rest without USP53. The tag stays on. "
        "Lysosomal loss and endosomal editing are left out."
    )
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=surface, target=internal, rate=uptake * surface, publish_total=True)
    revisit = flow(source=internal, target=surface, rate=recycling * internal)


docked, first_loaded, single, second_loaded, internal = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "itch_marveld2", "ub_itch_marveld2", "itch_marveld2_ub", "ub_itch_marveld2_ub",
        "endosomal_marveld2_k63_diub",
    )
)
# MARVELD2 policies sit in l09_usp53, ITCH in l09_arrdc1 and E2 with UBE2D.
parts: tuple[Component, ...] = (
    TricellulinTagging(ligase=itch, client=recovered, docked=docked, first_loaded=first_loaded,
                       single=single, second_loaded=second_loaded, tagged=tagged, donor=charged,
                       discharged=e2).named("l09_itch_marveld2_tagging"),
    TaggedTraffic(surface=tagged, internal=internal).named("l09_marveld2_tagged_traffic"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
