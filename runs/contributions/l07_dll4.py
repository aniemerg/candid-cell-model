"""Q9NR61. Intrinsic Selectivity of Notch1 for Dll4 over Dll1
(JBC S0021925820491513) reports biolayer interferometry Kd 270
± 65 nM for Dll4 versus 3.4 ± 0.5 µM for Dll1 on N1(6–15).
Borrow only the ratio for opposing membrane contact at permissive
calcium. Use the unextended DLL1 kinetic reference of l02_notch_fringe.
Assume equal encounter rates and encode the difference in release.
No glycan specificity or relative Jagged affinity inferred.

In the finite-contact comparison set l05_mir449.processing cleavage
to zero and omit DTX4-dependent background Delta input. Hold JAG1
constant and vary available opposing DLL4. Compare surface NOTCH1
remaining for JAG1 and shared ADAM10 stub delivery to gamma-secretase.
One DLL4 persists with each exported ectodomain. One receptor chain
in each contact supplies one stub and one ectodomain. Pulling now follows the MIB1 mark
(l09_mib1_dll4) and stops before the opposing cell recycles the ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_jag1 import JaggedContact, surface, adam10, stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DllFourContact(JaggedContact):
    source = (
        "Borrow 1/(U T) capture and ADAM10 cleavage from JAG1 "
        "and scale 0.5/T release by 270/3400 versus DLL1. "
        "Fragment affinity need not predict intact-cell dwell."
    )


ligand, engaged, exported = (
    cell.stock(cytosol, key, U) for key in
    ("opposing_dll4", "dll4_notch1_trans", "neighbor_dll4_notch1_ectodomain")
)
parts: tuple[Component, ...] = (
    # S2 cleavage of this pair now needs the MIB1 mark on DLL4
    # (R-HSA-9980902) and lives in l09_mib1_dll4, which owns it. The
    # unmarked route is switched off here rather than left beside it.
    DllFourContact(ligand=ligand, receptor=surface, engaged=engaged, protease=adam10,
                   remaining=stub, exported=exported, off=(0.5 * 270 / 3400) / T,
                   cleavage=0 / (U * T)),
    Access(pool=engaged).named("dll4_notch1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, engaged, exported)}
