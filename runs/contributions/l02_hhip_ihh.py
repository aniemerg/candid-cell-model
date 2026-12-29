"""OPR-Q14623-Q96QV1. HHIP traps IHH too, so less of it reaches GPC3.

PMID 10050855 (Chuang and McMahon 1999, Nature) identified HHIP as an
induced hedgehog-binding protein that binds the vertebrate hedgehog
ligands and modulates their signalling; PMID 11435703 is a later
report in the same system. The step is ligand sequestration, as for
the other two hedgehogs: l12_hhip partitions DHH between HHIP and
PTCH1 and l02_hhip_shh traps SHH on the same inhibitor. This is the
IHH arm.

Coded here: one external HHIP holds one dual-lipidated surface IHH of
l11_ihh and lets it go again, with the capture and residence that
module assumes for DHH.

What changes downstream of HHIP: shielded IHH is not available to
surface GPC3 in l02_ihh_gpc3, so fewer GPC3:IHH pairs form, less is
handed to LRP1 and less IHH is degraded in the lysosome there; and
the three hedgehogs now compete for one HHIP pool, which carries its
policy with its owner. The surface IHH pool is spent by that GPC3
route and now by this trap, and had no allocation policy; one is
added in its owner's file.

Assumed: one IHH per HHIP and equal affinity with the other two
ligands, which the record supports in direction only, with the
1/(U T) capture and 2 T residence of l12_hhip and permissive metals.
No PTCH1 arm is added for IHH, since this cell gives PTCH1 only the
DHH and SHH contacts and the apposed receptor is already allocated
there. Induction of HHIP by signalling is not coded, as l02_hhip_shh
also notes. Nothing happens without both cohorts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hhip_shh import ShhTrap
from runs.contributions.l11_ihh import surface
from runs.contributions.l12_hhip import hhip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IhhTrap(ShhTrap):
    source = (
        "PMIDs 10050855 and 11435703, HHIP binding hedgehog ligands. "
        "Assume one IHH per HHIP, with the l12_hhip DHH values of "
        "1/(U T) capture and 2 T residence and equal affinity across "
        "the ligands assumed, not measured."
    )


shielded = cell.stock(cytosol, "hhip_dual_ihh", U)
parts: tuple[Component, ...] = (
    IhhTrap(first=surface, second=hhip, pair=shielded).named("l02_hhip_ihh_trap"),
)
# Shielded counts one IHH with its cholesterol and palmitoyl groups and
# one HHIP. Vary HHIP at matched IHH and compare GPC3 pairs and
# lysosomal IHH with the shielded pools of the other two ligands.
start: dict[Stock, Quantity] = {shielded: 0 * U}
