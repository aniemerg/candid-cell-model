"""Q8NES3 LFNG and P78504 JAG1. The step behind the reported negative
effect is the other half of the Fringe switch. l02_notch_fringe gives
the Delta side: a GlcNAc-extended EGF12 O-fucose raises DLL1 capture
twofold. The Jagged side was missing, so this cell had Fringe with no
cost. Here the same two receptor cohorts also engage opposing JAG1,
and the extended form engages it less.

What changes downstream: less JAG1-driven S2 cleavage from the
Fringe-modified cohort, so fewer neighbor ectodomains and less NOTCH1
stub from that route, and more opposing JAG1 left for the unmodified
receptor of l01_jag1 and for DLL4 competition in l07_dll4. The
receptors themselves are shared with the DLL1 capture of
l02_notch_fringe, so the two ligands now compete for each cohort.

Record and reading. PMID 15574878 is the record for this signed edge
and was not read here. The step written is the documented Fringe
behavior that this cell already uses for the Delta side: glycan
extension of EGF12 favors Delta-type ligands and disfavors
Jagged-type ones. Borrowed, not measured: the direction for this pair.
Assumed: a twofold reduction in JAG1 capture on the extended form, the
mirror of the twofold DLL1 increase its neighbor assumes, with no
measured ratio transferred either way. The unmodified cohort keeps the
l01_jag1 capture unchanged.

Scope: the two forms the fringe module calls its selected comparison,
the fucose form and the GlcNAc form. The galactose and sialic acid
extensions keep DLL1 capture only, as that module says, so no JAG1
branch is written for them; that is an unknown and not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_jag1 import JaggedContact, adam10, ligand, stub
from runs.contributions.l02_notch_fringe import surfaces
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FringedJaggedContact(JaggedContact):
    source = (
        "PMID 15574878 is the record, not read here; the direction is "
        "the Fringe behavior l02_notch_fringe already applies to DLL1. "
        "Assumed 0.5/(U T) capture for the GlcNAc-extended form, half "
        "the l01_jag1 unit capture, mirroring that file's twofold DLL1 "
        "increase. Release and ADAM10 cleavage are unchanged."
    )


# Owned here: the JAG1-engaged states of the two cohorts and the
# ectodomains they export. Opposing JAG1 keeps its owner, l01_jag1,
# which gained its one policy for it; the receptor cohorts keep their
# owner, l02_notch_fringe, which gained one policy each. The ADAM10
# protease and the NOTCH1 stub keep their owners and are read as
# l01_jag1 reads them.
states: dict[str, tuple[Stock, Stock]] = {
    form: (cell.stock(cytosol, "notch1_egf12_" + form + "_jag1", U),
           cell.stock(cytosol, "notch1_egf12_" + form + "_jag1_neighbor_ectodomain", U))
    for form in ("fuc", "glcnac_fuc")
}
parts: tuple[Component, ...] = tuple(
    part
    for form, capture in (("fuc", 1 / (U * T)), ("glcnac_fuc", 0.5 / (U * T)))
    for part in (
        FringedJaggedContact(ligand=ligand, receptor=surfaces[form], engaged=states[form][0],
                             protease=adam10, remaining=stub, exported=states[form][1],
                             capture=capture).named("l01_" + form + "_jag1_capture"),
        Access(pool=states[form][0]).named("l01_" + form + "_jag1_access"),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for pair in states.values() for s in pair}
