"""Where the Arp1 subunits enter the dynactin inventory, and what waits on them.

P61163 (ACTR1A, Arp1), a structural constituent of the cytoskeleton
(IBA) found at the centrosome by direct assay (PMID 21399614) and, by
its own function lead, part of the ACTR1A/ACTB filament around which
the dynactin complex is built.

Where the cargo enters, and what was lumped. l01_actr10 builds the
pointed end of that filament and says plainly what it leaves out: its
matched remainder set contains eight Arp1, a barbed-end capping
heterodimer and one p27/p25 pair, and it excludes ACTB, which
l12_dctn2 charges at completion. So in the cell as it stands the ACTB
side of the filament is accounted for and the Arp1 side is a single
lumped input with no source at all, starting at zero and set by hand.
This module resolves the Arp1 count: eight subunits leave a free pool
and enter one remainder set, which l01_actr10 then commits with ACTR10
and DCTN4 into the l12_dctn2 complement. The barbed-end cap and the
p27/p25 pair stay buffered inside that set exactly as that module
lumps them, so only the subunit this record is about becomes limiting.

Which downstream process responds, and what else is exchanged. Every
dynactin that completes now costs eight Arp1 as well as the ACTB that
l12_dctn2 already charges, so the free monomer pool and this pool are
spent together on the same complex. What waits on them is everything
the cell does with dynactin: the dynein, dynactin and BICD2 assembly of
l11_dynactin, the EB1 and CLIP-170 tip handoff of l12_mapre1, the EB3
route of l02_eb3_dctn1, the NuMA minus-end and astral routes, and the
cargo adaptors built on them. With Arp1 scarce, dynactin completion is
what gives way first, and that is the point of resolving it.

Entry only, and why. Filament disassembly is not modeled: no record
here gives a route for taking Arp1 back out of an assembled complex,
and the remainder set is consumed by l01_actr10 rather than
accumulating, so a one-way entry leaves no sink. What the free pool's
own loss absorbs is every fate of unincorporated Arp1 other than
assembly.

The copy number is not converted. The hepatocyte total of 3.62e5 copies
per cell (PMID 35579278) counts incorporated material, which is the
same objection l01_actr10 records for its own ACTR10 and DCTN4 totals,
so it cannot initialize a free supply; no ploidy, volume or active
fraction is available either. It is noted here so the next author does
not have to find it again. The centrosome localization is recorded and
not represented: this cell has no centrosomal dynactin pool distinct
from the cytosolic one.

Units and provenance. Measured: the centrosome localization (PMID
21399614, direct assay) and the ACTR1A/ACTB filament composition from
the entry; the eight-Arp1 stoichiometry through l01_actr10, which
takes it from the mammalian stoichiometry of PMID 25809162. Borrowed:
the 0.5/T, two-step-time completion that l12_katnb1 uses to turn
counted subunits into one assembled ring, reused here for a counted
filament; two uses per T for a shared pool from l09_turnover; a 20 T
free lifetime, the scale this cell gives free assembly subunits. The
IBA structural annotation adds no quantity. Assumed: that the eight
subunits commit together rather than in sequence, which approximates
cooperative assembly and is the same approximation l12_katnb1 states.

Illustrative comparison, not a prediction. Supply ACTR10, DCTN4 and
ACTB as l01_actr10 and l12_dctn2 describe, then give free Arp1 at 0, 4
and 8 U and compare remainder sets, completed dynactin, BICD2 delivery
and free monomer; the zero case should stop completion outright, which
the lumped input could not show. Implemented and parse-checked only;
not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_actr10 import remainder
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilamentCount(Component):
    source = (
        "The entry gives the ACTR1A/ACTB filament and l01_actr10 gives "
        "eight Arp1 per matched set, from the mammalian stoichiometry "
        "of PMID 25809162. Assume the eight commit together, which "
        "approximates cooperative assembly, and borrow the 0.5/T "
        "completion l12_katnb1 uses for the same kind of counted "
        "assembly. One way only: no record here takes Arp1 back out of "
        "an assembled complex, and the set is consumed rather than "
        "accumulating. The barbed-end cap and the p27/p25 pair stay "
        "buffered in the set, as that module lumps them, and ACTB stays "
        "charged at completion by l12_dctn2, so neither is counted "
        "twice here."
    )
    subunit: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=rate * subunit / 8,
                     per_cycle=[spend(8, subunit), form(1, sets)], publish_extent=True)


subunit = cell.stock(cytosol, "available_actr1a", U)
parts: tuple[Component, ...] = (
    # The free subunit pool is claimed by assembly and by its own loss, so it
    # takes the one policy of this file. The remainder set keeps its owner
    # l01_actr10, which spends it and sets its starting amount; this change
    # only gives it a source and adds no policy, supply or loss for it.
    Access(pool=subunit).named("l12b_available_actr1a_access"),
    FilamentCount(subunit=subunit, sets=remainder).named("l12b_actr1a_filament_count"),
    synthesis(subunit, 0 * U / T,
              source="No ACTR1A translation in the cell yet, and the hepatocyte total counts "
                     "incorporated material, so it cannot initialize this pool. Optional free "
                     "subunit pulse; zero unless a run supplies it."),
    degradation(subunit, 0.05 / T,
                source="No measured ACTR1A half-life. Borrow the 20 T free lifetime this cell "
                       "gives free assembly subunits. Incorporated Arp1 is not retired, so this "
                       "absorbs every fate of unincorporated subunit other than assembly."),
)
# Count eight Arp1 in each remainder set and in each dynactin built from one,
# alongside the ACTB that l12_dctn2 charges at completion.
start: dict[Stock, Quantity] = {subunit: 0 * U}
