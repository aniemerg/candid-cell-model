"""Count iron and sulfur equivalents across mitochondrial cluster assembly.

Add apo METTL17 alongside l03_mettl17.immature. Newly loaded factor enters
the existing pool shared by METTL17 and NOA1. Each newly loaded factor
retains four Fe and four sulfur atoms even when particle-bound. The original
holo cohort already carries its cluster. No recycling of these atoms here.

GP-Q9BUE6-0051604. PMID 25347204 identifies the mitochondrial
[4Fe-4S] assembly complex of ISCA1, ISCA2 and IBA57 (IDA) and ISCA1 in
protein maturation. The late machinery below was one lumped pool with
an effective supply, so nothing upstream could limit it. It is now
built from one free ISCA1, one free ISCA2 and one free IBA57. The
paper gives the membership, not the copy counts, so 1:1:1 is assumed,
and the three are taken as the whole requirement. The scarcest of them
now limits [4Fe-4S] maturation of METTL17 here and of the clients that
read this machinery elsewhere: NFU1 and LIAS, NDUFS7 and NDUFS8,
aconitase through FDX2, and the early reduction route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mettl17 import factor
from runs.contributions.l09_turnover import Access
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


class MaturationComplex(Component):
    """Build the late [4Fe-4S] machinery from its three named subunits."""

    source = (
        "PMID 25347204 membership, assumed 1:1:1 and assumed 1/(U^2 T) "
        "joining, the three-body constant used elsewhere in this cell. "
        "No dissociation: a complex leaves only by the retirement below. "
        "The supplies are set so that 1 U of machinery and 0.3684 U of "
        "each free subunit rest together at that retirement, which keeps "
        "every rate that reads this machinery where it was."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    joining = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=joining * first * second * third,
        per_cycle=[spend(1, first), spend(1, second), spend(1, third), form(1, complete)],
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
isca1, isca2, iba57 = (
    cell.stock(matrix, "free_" + name, U) for name in ("isca1", "isca2", "iba57")
)
late = LateCluster(machinery=machinery, small=small, apo=apo, holo=factor)
# Synthetic assembly supplies balance slow retirement at one active unit.
parts: tuple[Component, ...] = (
    early, late,
    synthesis(active, 0.05 * U / T, source="Assume import, pairing and maturation as net assembly."),
    degradation(active, 0.05 / T, source="Assume assembled lifetime 20 T."),
    MaturationComplex(first=isca1, second=isca2, third=iba57,
                      complete=machinery).named("l03_late_isc_complex_assembly"),
    degradation(machinery, 0.05 / T, source="Assume late machinery lifetime 20 T."),
    # Retirement here and the scaffold fusion of l03_isca_cluster both draw
    # on the late machinery.
    Access(pool=machinery).named("late_isc_machinery_access"),
    # One per complex at 0.05 U/T plus 0.05/T loss of the 0.3684 U free pool.
    *(part for subunit, label in ((isca1, "isca1"), (isca2, "isca2"), (iba57, "iba57"))
      for part in (
        synthesis(subunit, 0.0684 * U / T,
                  source="Effective import of one late ISC subunit. Balances the rest point above."),
        degradation(subunit, 0.05 / T,
                    source="Assume free subunits share the assembled 20 T lifetime."),
        Access(pool=subunit).named("free_" + label + "_access"),
    )),
)
# Matched elemental budgets for one new holo unit. Supply apo explicitly.
start: dict[Stock, Quantity] = {
    active: 1 * U, machinery: 1 * U, iron: 4 * U, cys: 4 * U, ala: 0 * U, small: 0 * U, apo: 0 * U,
    isca1: 0.3684 * U, isca2: 0.3684 * U, iba57: 0.3684 * U,
}


# IBA57 (UniProt Q5T440, GO:1990229) supplies the matrix pool read by MaturationComplex.
# Combine matrix entry and maturation into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "IBA57", iba57, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# ISCA1 (UniProt Q9BUE6, GO:0051537) supplies the matrix pool read by MaturationComplex.
# Combine matrix entry and maturation into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_isca1 = expression_sources.replace_supply(
    parts, "ISCA1", isca1, route="matrix", existing_message=True,
)
parts = expression_birth_isca1.parts
start.update(expression_birth_isca1.start)


# ISCA2 (UniProt Q86U28, GO:0005506) supplies the matrix pool read by MaturationComplex.
# Combine matrix entry and maturation into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_isca2 = expression_sources.replace_supply(
    parts, "ISCA2", isca2, route="matrix", existing_message=True,
)
parts = expression_birth_isca2.parts
start.update(expression_birth_isca2.start)
