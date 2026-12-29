"""QSOX1 oxidizes PDIA1 directly, an oxidizing route that needs no ERO1B.

O00391, PMID 17331072 (Chakravarthi et al. 2007, Biochem J): the long human
QSOX1a is a transmembrane protein localized mainly to the Golgi, it acts as an
oxidase in vivo, and overexpressing it rescues a complete ERO1 deletion in
yeast and restores disulfide bond formation in a secretory protein. The GO
rows give flavin-dependent sulfhydryl oxidase activity and Golgi membrane from
that study.

l02_qsox1 uses the Golgi enzyme on one substrate only, the reduced ST6GAL1 it
activates. l02_ero1b holds the reduced and oxidized PDIA1 sites that p4hb
assembly, fibronectin folding, FKBP2 and PRDX4 all read, with ERO1B as their
only oxidant and that enzyme absent by default. Add the second route: the same
Golgi QSOX1 takes one reduced PDIA1 site to the oxidized state, spending one
oxygen from the shared pool of l10_maoa and leaving one Golgi peroxide beside
the one its ST6GAL1 reaction already makes.

So oxidized PDIA1 can now appear without ERO1B, and the GSH-dependent
regeneration in l02_ero1b then draws on glutathione for it, while QSOX1 and
ST6GAL1 oxidation compete for oxygen. QSOX1 starts at 1 U and reduced PDIA1 at
1 U, so this adds a standing oxidizing flux to the default cell, which is the
point of the rescue experiment.

The ER lumen and the Golgi lumen are separate compartments in this cell. The
paper places the catalytic domain in the Golgi lumen and shows the rescue in a
cell, not a reconstitution, so this step stands for the sites that meet the
enzyme along the secretory path. Where that happens is not resolved here.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ero1b import oxidized, reduced
from runs.contributions.l02_qsox1 import oxidase, peroxide
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell


class ThiolOxidation(Component):
    source = (
        "PMID 17331072 for the activity, its compartment and the rescue. No "
        "rate is reported. Reuse the 1/(U² T) oxidation of l02_qsox1 and "
        "l02_ero1b at unit enzyme, substrate and oxygen, so one unit of "
        "either oxidase gives the same flux, which the rescue makes "
        "plausible but did not measure. One disulfide per site, one oxygen "
        "spent and one peroxide formed, with FAD retained and rapid oxygen "
        "exchange, as in both of those files. Peroxide still has no "
        "clearance in the Golgi pool, which l02_qsox1 already notes."
    )
    oxidase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * oxidase * reduced * oxygen,
                    per_cycle=[move(1, reduced, oxidized), move(1, oxygen, peroxide)],
                    publish_extent=True)


# Every stock here belongs to another file: QSOX1 and the Golgi peroxide to
# l02_qsox1, the PDIA1 sites to l02_ero1b and oxygen to l10_maoa. This change
# declares none of its own and adds the reaction that joins them.
parts: tuple[Component, ...] = (
    ThiolOxidation(oxidase=oxidase, reduced=reduced, oxidized=oxidized, oxygen=oxygen,
                   peroxide=peroxide).named("l09_qsox1_oxidizes_pdia1"),
)
# PDIA1 sites stay conserved over the reduced and oxidized stocks and their
# shared loss in l02_ero1b.
start: dict[Stock, Quantity] = {}
