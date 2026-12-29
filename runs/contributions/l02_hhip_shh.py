"""OPR-Q15465-Q96QV1. HHIP traps SHH as well as DHH, so less reaches
PTCH1.

PMID 10050855 (Chuang and McMahon 1999, Nature) identified HHIP as an
induced hedgehog-binding protein that modulates vertebrate hedgehog
signalling, and PMID 19561609 is the structural work on the HHIP
ectodomain with hedgehog. The step behind the edge is sequestration
of the ligand: HHIP binds SHH and withholds it from its receptor,
which is the negative regulation of signal transduction the entry
offers as context.

l12_hhip already partitions mature DHH between HHIP and apposed
PTCH1, from the same structural record. SHH had only the PTCH1 arm,
in l01_smo_entry. Coded here is the missing trap: one external HHIP
holds one dual-lipidated surface SHH of l11_shh and lets it go again,
with the capture and residence l12_hhip assumes for DHH.

What changes downstream of HHIP: shielded SHH is not available for
the PTCH1 recognition of l01_smo_entry, so fewer apposed receptors
are occupied, less SMO leaves the periciliary membrane for the
cilium, GPR161 export and GLI2 tip recruitment fall, and more SHH is
left for the GPC5 route. HHIP is in turn shared with the DHH
partition, so the two ligands compete for it; the HHIP pool had one
claim and now has two, so its one policy is added with its owner.

Assumed: one SHH per HHIP, equal affinity with DHH, and the 1/(U T)
capture and 2 T residence of that module, with permissive metals as
it also assumes. The induction of HHIP by hedgehog signalling, the
feedback the 1999 paper reports, is not coded: HHIP here is a
supplied cohort with no transcriptional route, so that loop is
unknown rather than closed. Nothing happens without both cohorts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_shh import surface
from runs.contributions.l12_hhip import hhip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShhTrap(SkaPairing):
    source = (
        "PMIDs 10050855 and 19561609, HHIP binding hedgehog ligands. "
        "Assume one SHH per HHIP and borrow the l12_hhip DHH values of "
        "1/(U T) capture and 2 T residence, with equal affinity for "
        "the two ligands assumed, not measured."
    )


shielded = cell.stock(cytosol, "hhip_dual_shh", U)
parts: tuple[Component, ...] = (
    ShhTrap(first=surface, second=hhip, pair=shielded).named("l02_hhip_shh_trap"),
)
# Shielded counts one SHH with its cholesterol and palmitoyl groups and
# one HHIP. Vary HHIP at matched SHH and DHH and compare occupied
# PTCH1, ciliary SMO and the shielded pools of both ligands.
start: dict[Stock, Quantity] = {shielded: 0 * U}
