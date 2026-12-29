"""GP-Q86Y13-0000209. DZIP3 tags itself and goes to the proteasome.

PMID 12538761 (2003, abstract read, plus UniProt Q86Y13): the RING-H2
domain of this 1208-residue cytoplasmic ligase is needed for self- and
trans-ubiquitylation in vitro and for proteasome-mediated turnover of
the protein in vivo. The ligase is excluded from the nucleus.

Its one well-supported trans substrate is nuclear. PMID 24326307 (2013,
abstract read) has HOTAIR hold DZIP3 and ataxin-1 together so that DZIP3
ubiquitinates it, which would reach the ATXN1 pool of l07_atxn1, but that
pool sits in the nucleus and the cited paper puts the ligase outside it,
so no route to that pool is written here. Cyclin D1 (PMID 33067265) is
reported stabilized, not tagged, and is left alone.

So the substrate here is the ligase itself. One charged ubiquitin package
from the shared cytosolic pool of l09_fem1a converts free DZIP3 into
tagged DZIP3, which takes a slot in the shared proteasome of l09_turnover
and leaves as peptide equivalents, returning the slot. Packages and slots
are what other routes see: while a DZIP3 pulse lasts, fewer packages reach
FEM1A, MID2 and the other cytosolic ligases and fewer slots are free.

The catalyst is not retained, because catalyst and substrate are the same
molecule: each event spends one ligase. That is the point of the measured
activity, and it is why the ligase pool has no separate first-order loss
here, which would double the same disappearance.

DZIP3 starts at zero, so the default cell is unchanged. Supply a DZIP3
pulse and compare tagged DZIP3, free packages, free slots and FEM1A client
processing. Count each tagged or proteasome-bound unit as one ligase and
one package. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class SelfTagging(Component):
    source = (
        "PMID 12538761 for the activity and the turnover it drives; no rate "
        "is reported. Assume one package makes a degradation signal and "
        "borrow the 1/(U T) per-package transfer of l09_fem1a. Written as "
        "one molecule tagging itself, first order in ligase: the assay also "
        "showed trans activity between molecules, which would be second "
        "order, and which of the two dominates in a cell is unresolved. "
        "Chain type and length are not resolved either and are absorbed in "
        "the single package. The RNA binding that the paper maps to the "
        "Lys-rich region is not represented."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * donor,
                 per_cycle=[move(1, ligase, tagged), spend(1, donor)], publish_extent=True)


active, tagged, occupied, products = states = tuple(cell.stock(cytosol, key, U) for key in (
    "active_dzip3", "tagged_dzip3", "proteasome_dzip3", "dzip3_peptide_equivalents",
))
# Packages keep their policy in l09_fem1a and proteasome slots theirs in
# l09_turnover. Only self-tagging draws on the ligase pool, so it needs none.
parts: tuple[Component, ...] = (
    SelfTagging(ligase=active, donor=donor, tagged=tagged).named("l09_dzip3_self_tagging"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l09_dzip3_delivery"),
    p.Process(bound=occupied, free=p.free, products=products).named("l09_dzip3_processing"),
    synthesis(active, 0 * U / T, source="Optional cytoplasmic DZIP3 pulse; this route owns its loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
