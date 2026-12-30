"""Track a second modification on the existing cytosolic His/Asn cohort.

Q7Z5W3 GO:0008175 IDA 510348–49. Recombinant human enzyme and cell
data (PMID 28119416) identify monomethylation of the 5′ monophosphate
of cytoplasmic histidine tRNA. Use that chemistry in place of the
suggested ribose modification. No aminoacylation advantage or cellular
lifetime change was established. Leave the existing decoding and wobble
exchange intact. Count eligible histidine carriers across both G34 and
Q34 pools. Each receives at most one label in this closed cohort.

Assume half the combined pool is histidine tRNA, initially unmarked for
this pulse. Rapid SAM exchange connects cytosol to the shared donor pool.
At four U donor and 0.25 U active enzyme assume 1/T nominal labeling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_fbll1 as labels, l06_queuine as q, l07_kmt2a as pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhosphateMethylation(Component):
    source = "PMID 28119416. SAM supplies the methyl group. No ATP debit."
    enzyme: Stock = reads_amount(U)
    g34: Stock = reads_amount(U)
    q34: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    histidine = parameter(0.5, within=(0, 1))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * sam * labels.vacant.of(histidine * (g34 + q34), marked),
        per_cycle=[spend(1, sam), form(1, sah), form(1, marked)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_bcdin3d", U)
marked = cell.stock(cytosol, "his_trna_methylphosphate", U)
transfer = PhosphateMethylation(
    enzyme=active, g34=q.g34, q34=q.q34, marked=marked, sam=pool.sam, sah=pool.sah,
)
parts: tuple[Component, ...] = (
    transfer,
    synthesis(active, 0.025 * U / T, source="Effective cytosolic BCDIN3D synthesis."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime, like other tRNA modifiers."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, marked: 0 * U}


# BCDIN3D (UniProt Q7Z5W3, RHEA:58656) supplies the cytosol pool read by
# PhosphateMethylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "BCDIN3D", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
