"""PMID 37402368. Human biochemical evidence supports DHX15
as the ATPase partner of SUGP1 and a model of stalled early
spliceosome disassembly. Use a pulse of already stalled U2
particles in place of the same amount of free U2. Independent
of the RBM5-sensitive substrate. Count one U2 and one RNA in
each stalled state. Stop at intact RNA release, leaving its
subsequent fate unspecified. At equal stall input vary SUGP1
for U2 restored to early splicing and DHX15 available for ILS.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_rbm5 as recovery
from runs.nuclear_inventory import cell, nucleus


class StalledU2Release(recovery.BranchRejection):
    source = (
        "Borrow RBM5 0.5 T unit encounters and 0.5 T unit-ATP "
        "release, with one effective ATP per disassembly. Assume "
        "SUGP1 capture precedes DHX15 engagement on stalled U2."
    )


free, stalled, held, loaded, released = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_sugp1", "stalled_u2_rna", "sugp1_stalled_u2",
        "sugp1_dhx15_stalled_u2", "sugp1_released_precursor",
    )
)
parts: tuple[Component, ...] = (
    StalledU2Release(recognized=stalled, factor=free, arrested=held, enzyme=recovery.late.dhx15,
                     loaded=loaded, particle=recovery.early.free_u2, released=released,
                     atp=recovery.energy.atp_c, adp=recovery.energy.adp_c, pi=recovery.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
