"""TRMT2B writes m5U54 on matrix tRNA(Gln) and competes for SAM.

R03 Q96GJ1 GO:0030697 IDA 611579 and matrix IDA 611588. Human mt-tRNA
mapping (doi:10.1038/s41467-020-18068-6, Fig 5f) reports 33% m5U54
on tRNA(Gln). Use that fraction as a reference starting state for the
existing 1 U Gln cohort. Cellular TRMT2B loss data (PMID 31948311)
do not justify reducing bulk translation directly. Accordingly EARS2
still sees all free Gln tRNA. Only competition for shared matrix SAM
can affect other writers such as METTL8.

Treat the mark as a subset spanning free and glutamylated Gln tRNA.
Estimate unmarked free sites by random mixing across the two states.
The glutamylated intermediate is not mature Gln-tRNA. No further
amidation is assumed here. Use the METTL8 teaching rate at unit donor
and enzyme. No steady-state or measured charging effect is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, function, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l03_ears2 as amino, l03_mettl8 as donor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


@function(units_of="free")
def available(free: Quantity, intermediate: Quantity, marked: Quantity) -> Quantity:
    total = free + intermediate
    return free * (total - marked) / total if total.value > marked.value else 0 * U


class Trmt2bTransfer(Component):
    source = "RHEA:42712. One shared SAM converted to SAH per previously unmarked site."
    free: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * sam * available.of(free, intermediate, marked),
        per_cycle=[spend(1, sam), form(1, sah), form(1, marked)], publish_extent=True,
    )


active = cell.stock(matrix, "active_trmt2b", U)
marked = cell.stock(matrix, "trna_gln_m5u54", U)
writer = Trmt2bTransfer(
    enzyme=active, free=amino.gln, intermediate=amino.intermediate,
    marked=marked, sam=donor.sam, sah=donor.sah,
)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.05 * U / T, source="Assume balanced matrix delivery as for METTL8."),
    degradation(active, 0.05 / T, source="Assumed mean lifetime 20 T as for METTL8."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0.33 * U}


# TRMT2B (UniProt Q96GJ1, RHEA:42712) supplies the matrix pool read by Trmt2bTransfer.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TRMT2B", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
