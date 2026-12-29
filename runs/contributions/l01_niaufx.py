"""Count iron and sulfur equivalents across mitochondrial cluster assembly.

Add apo METTL17 alongside l03_mettl17.immature. Newly loaded factor enters
the existing pool shared by METTL17 and NOA1. Each newly loaded factor
retains four Fe and four sulfur atoms even when particle-bound. The original
holo cohort already carries its cluster. No recycling of these atoms here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mettl17 import factor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EarlyCluster(Component):
    source = (
        "CPX-5641 Identifiers and Description. Count assembled dimeric "
        "machinery equivalents with two copies per listed participant. "
        "doi:10.1038/s41586-025-09822-1 human in vitro reconstitution. "
        "Average over FXN and FDX2 exchange, assuming sufficient reductant "
        "and prompt scaffold unloading. One alanine per cysteine sulfur. "
        "Assume independent availability of iron and cysteine with one "
        "cluster/T per complex at 2 U of each, no fitted rate."
    )
    active: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    cys: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    turnover = parameter(0.25 / (U * U * T), nonnegative=True)
    build = cycle(
        rate=turnover * active * iron * cys,
        per_cycle=[spend(2, iron), spend(2, cys), form(2, ala), form(1, small)],
        publish_extent=True,
    )


class LateCluster(Component):
    source = (
        "Molecular Cell S1097276523010353, human METTL17 spectroscopy "
        "supports a single [4Fe-4S] cluster. Pool late ISC coupling, "
        "reduction and transfer into one carrier-dependent step. Assume "
        "two [2Fe-2S] equivalents per recipient without losses. Quadratic "
        "pair availability, one completion/T at unit machinery, unit apo "
        "and 2 U precursor clusters. No direct NIAUFX binding inferred."
    )
    machinery: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * U * T), nonnegative=True)
    load = cycle(
        rate=transfer * machinery * small * small * apo,
        per_cycle=[spend(2, small), spend(1, apo), form(1, holo)], publish_extent=True,
    )


active = cell.stock(matrix, "niaufx_assembled", U)
machinery = cell.stock(matrix, "late_isc_active", U)
iron = cell.stock(matrix, "available_fe2", U)
cys = cell.stock(matrix, "cysteine", U)
ala = cell.stock(matrix, "alanine", U)
small = cell.stock(matrix, "transferable_2fe2s", U)
apo = cell.stock(matrix, "apo_mettl17", U)
early = EarlyCluster(active=active, iron=iron, cys=cys, ala=ala, small=small)
late = LateCluster(machinery=machinery, small=small, apo=apo, holo=factor)
# Synthetic assembly supplies balance slow retirement at one active unit.
parts: tuple[Component, ...] = (
    early, late,
    synthesis(active, 0.05 * U / T, source="Assume import, pairing and maturation as net assembly."),
    degradation(active, 0.05 / T, source="Assume assembled lifetime 20 T."),
    synthesis(machinery, 0.05 * U / T, source="Assume effective arrival of late ISC capacity."),
    degradation(machinery, 0.05 / T, source="Assume late machinery lifetime 20 T."),
)
# Matched elemental budgets for one new holo unit. Supply apo explicitly.
start: dict[Stock, Quantity] = {
    active: 1 * U, machinery: 1 * U, iron: 4 * U, cys: 4 * U, ala: 0 * U, small: 0 * U, apo: 0 * U,
}
