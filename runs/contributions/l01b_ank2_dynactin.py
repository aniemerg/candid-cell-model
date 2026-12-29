"""Q01484 on Q9UJW0. Sarcolemmal ankyrin-B holds dynactin by its p62
subunit, which is the step behind the reported positive effect on
DCTN4: p62 at a membrane rather than free in the cytosol.

What the step is. Ayalon et al. 2011 (J Biol Chem, mouse skeletal
muscle with selectively binding-deficient mutants) report that
ankyrin-B binding to beta-2 spectrin and to dynactin-4 is needed to
keep dystrophin, dystroglycan and microtubules at costameres, and that
losing either binary interaction leaves fibers fragile. Lorenzo et al.
2014 (J Cell Biol 207:735, hippocampal neurons and fibroblasts) give
the same linkage a transport role: dynactin attaches to cargo through
ankyrin-B binding the p62 subunit and PtdIns(3)P, and an ankyrin-B
that cannot bind p62 does not restore organelle transport. Lorenzo et
al. 2013 (Mol Biol Cell) states the general form, ankyrin-B as the
membrane adaptor for dynactin. The record's own PMID 19109891 did not
resolve in the sources consulted, so this file rests on those reports
and not on the signed edge.

What changes for a downstream partner. p62 is one subunit of one
assembled dynactin: l12_dctn2 and l01_actr10 build the complex with a
single pointed-end set, and l01b_dctn6_dctn5 resolves its p27 and p25.
So ankyrin-B does not take a free DCTN4 chain here, it takes a whole
dynactin through that subunit. free_dynactin is shared: l11_dynactin
spends it on the BICD2 adaptor route, l01_knl on the kinetochore
corona, which owns its allocation, l01_bbs4_satellite on the satellite
bridge and l11_fhf on FHF loading. Every dynactin held at the
sarcolemma is one fewer for those, and the held cohort is the species
whose loss leaves costameres without dystrophin, dystroglycan and
microtubules. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_perm1 import ank
from runs.contributions.l11_dynactin import dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembraneAdaptor(Component):
    source = (
        "Measured: the ankyrin-B to dynactin-4 contact and the phenotype "
        "of mutants that lose only it (Ayalon et al. 2011; Lorenzo et al. "
        "2014). No affinity, occupancy or exchange rate is reported in "
        "either. Borrowed: 1/(U T) capture and a 4 T mean residence, the "
        "ankyrin capture scales l01_ank3_spectrin already uses for an "
        "ankyrin complex in this cell. Assumed: one ankyrin-B per "
        "dynactin, which follows the single p62 copy per complex that "
        "PMID 25809162 resolves; a reversible contact with both partners "
        "retained and counted once in each balance; and no consequence "
        "assigned here to the spectrin arm, which l11_sptbn1 holds on the "
        "same ankyrin pool, so the two contacts compete for it. Not "
        "represented: the PtdIns(3)P linkage that Lorenzo et al. 2014 "
        "require alongside p62 binding. This cell's PI3P pools are "
        "endosomal and autophagic while this ankyrin-B cohort is "
        "sarcolemmal, so reading one of those as the membrane here would "
        "misplace the compartment; the membrane stays implicit in the "
        "sarcolemmal state. Nothing is claimed about force, fiber "
        "integrity or microtubule anchoring from occupancy alone."
    )
    scaffold: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    hold = cycle(rate=bind * scaffold * complete,
                 per_cycle=[move(1, scaffold, pair), spend(1, complete)], publish_extent=True)
    let_go = cycle(rate=off * pair, per_cycle=[move(1, pair, scaffold), form(1, complete)])


pair = cell.stock(cytosol, "sarcolemmal_ank2_dynactin", U)
parts: tuple[Component, ...] = (
    MembraneAdaptor(scaffold=ank, complete=dynactin, pair=pair).named("l01b_ank2_dynactin_hold"),
)
# Compare held dynactin, BICD2 arrival and the PERM1 and spectrin
# contacts on the same ankyrin pool across sarcolemmal ANK2 inputs at a
# fixed dynactin supply. The ankyrin cohort is an optional muscle pulse
# and is zero in the reference cell, so nothing moves until it is added.
start: dict[Stock, Quantity] = {pair: 0 * U}
