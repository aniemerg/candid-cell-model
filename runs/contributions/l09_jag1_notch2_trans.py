"""MIB1 tags sender JAG1 held by opposing NOTCH2 and the ligand is pulled in.

Reactome R-HSA-2172172 (release 99, Reaction, inferred): DLL/JAG
bound to NOTCH2 in trans + Ub -> Ub-DLL/JAG:NOTCH2, catalysed by a
MIB or NEURL ligase in the ligand cell, followed by ligand
endocytosis. PMID 11823422 (mammalian cell assays): an intact
ligand intracellular domain is needed to release the NOTCH2
intracellular domain. PMID 18043734 (mouse): Mib1 is the ligase that
development requires. PMID 22658936: ligand endocytosis pulls on the
bound receptor and depends on dynamin. Fly references PMID 15829515,
11740940 and 15760269 support the ligase roles. No rate is reported.

l09_dll1_trans holds the NOTCH1 event with DLL1 and MIB2. Select a
different supported pair here: this cell's locally delivered JAG1 of
l12_hoxd3_jag1 as sender, an optional opposing NOTCH2 boundary pool,
and the surface MIB1 of l09_neurl1b. Reuse charged cytosolic UBE2D
and loaded dynamin. The opposing pool starts empty, so the route is
silent by default. This cell's own NOTCH2 precursor is not involved.

Reuse competes with commitment: an untagged contact returns JAG1 and
the receptor. The same local JAG1 is drawn by cis pairing with this
cell's NOTCH1. After tagging, entry carries the NOTCH2 ectodomain into
the sender and leaves the membrane remainder on the neighbor. Its S2
cleavage there is outside this cell and not assigned.

Compare, at equal local JAG1, cis-held NOTCH1 in l12_hoxd3_jag1,
loaded dynamin and charged UBE2D as opposing NOTCH2 and MIB1 vary.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_neurl1b import mib1
from runs.contributions.l09_serpinb13 import idle, loaded
from runs.contributions.l09_uba1 import charged
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_hoxd3_jag1 import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JaggedTransPull(Component):
    source = (
        "R-HSA-2172172 with its JAG1 binding step R-HSA-1980056. "
        "Borrow the l09_dll1_trans values: one trans contact at "
        "1/(U T) with 0.5/T escape before marking, a single "
        "UBE2D transfer at 1/(U² T) with MIB1 read as a retained "
        "catalyst, and entry at 1/(U T) on one dynamin GTP. "
        "Assumed and replaceable. One ubiquitin per ligand, chain "
        "extension unresolved. Epsin and actin are not resolved "
        "and are absorbed in the entry coefficient. All four "
        "steps sit in one component, so the new intermediates need "
        "no separate sharing policy."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ecto: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[move(1, ligand, pair), spend(1, receptor)])
    unbind = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, ligand), form(1, receptor)])
    mark = cycle(rate=transfer * pair * donor * ligase,
                 per_cycle=[move(1, pair, tagged), move(1, donor, spent)], publish_extent=True)
    enter = cycle(rate=uptake * tagged * dynamin,
                  per_cycle=[move(1, tagged, internal), move(1, dynamin, idle),
                             form(1, ecto), form(1, remainder), form(1, gdp), form(1, pi)],
                  publish_extent=True)


opposing, pair, tagged, internal, ecto, remainder = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "opposing_notch2", "sender_jag1_notch2", "sender_ub_jag1_notch2", "endosomal_ub_jag1",
        "sender_endosomal_notch2_ectodomain", "opposing_notch2_remainder",
    )
)
parts: tuple[Component, ...] = (
    JaggedTransPull(ligand=local, receptor=opposing, pair=pair, ligase=mib1, donor=charged,
                    spent=e2, tagged=tagged, dynamin=loaded, idle=idle, gdp=gdp, pi=phosphate_c,
                    internal=internal, ecto=ecto, remainder=remainder).named("l09b_jag1_notch2_trans"),
)
# Pair and tagged each hold one JAG1 and one opposing NOTCH2. Tagged and
# internal carry one ubiquitin. After entry the receptor is counted as
# ectodomain plus remainder. Local JAG1 keeps the policy published with
# its declaration in l12_hoxd3_jag1.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
