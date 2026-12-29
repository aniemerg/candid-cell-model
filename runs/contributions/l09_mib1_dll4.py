"""R-HSA-9980902. MIB1 marks DLL4 in the DLL4:NOTCH1 pair before S2 cleavage.

Reactome has MIB1 ubiquitinate DLL4 within the DLL4:NOTCH1 complex, in
sprouting angiogenesis, ahead of the related events R-HSA-9980928 and
R-HSA-9980951. Ligand ubiquitination by a Mind bomb is the step that lets
the sender pull on the receptor and expose the S2 site; the cell already
takes that as given.

l07_dll4 collapsed extraction and ADAM10 processing into one commitment
from the engaged pair, with its own note assuming external pulling
capacity, so nothing connected DLL4 signalling to a ligase or to the
ubiquitin economy. l09_neurl1b and l09_mib2 have the same MIB1 and MIB2
tagging for DLL1 on the sender surface, with NEURL1B marking it again
after entry, which is the pattern reused here.

The surface-accessible MIB1 of l09_neurl1b now spends one charged ubiquitin
package from the shared cytosolic pool of l09_fem1a on the DLL4 in an
engaged pair, keeping the ligase, and only the marked pair is cut by
ADAM10. The cleavage parameter of the unmarked route in l07_dll4 is set to
zero in that file, so this module owns the step rather than adding a second
one beside it.

How the amount available to the next consumer changes. The NOTCH1 stub of
l01_jag1 is what gamma-secretase acts on, and it now waits on MIB1 and on
free donor packages: a pair that is not marked escapes instead, returning
one opposing DLL4 and one surface NOTCH1 to the pools that JAG1 and the
Fringe-modified receptors of l01_lfng_jag1 also draw on. Upstream, the
packages are shared with FEM1A, MID2, KLHL41 and the DLL1 route, so a DLL4
load competes with all of them, and MIB1 itself is shared with DLL1
tagging. Released partners: the ligase at every transfer, the receptor and
ligand on escape, and the ectodomain which leaves with its DLL4 as before.

Not represented: dynamin-dependent transendocytosis of the marked pair,
which l09_mib2 resolves for DLL1 and which here stays inside the one
cleavage step, and any chain linkage or second marking.

Opposing DLL4, MIB1 and the packages all start at zero, so the default cell
is unchanged, and DLL4 signalling now needs MIB1 as well as a ligand.
Compare stub delivery, surface NOTCH1 left for JAG1 and free packages with
MIB1 present or absent. Count a marked pair as one ligand, one receptor
and one package. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_jag1 import adam10, stub
from runs.contributions.l07_dll4 import engaged, exported
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_neurl1b import mib1
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandMarking(Tagging):
    source = (
        "R-HSA-9980902 for the reaction. Reuse the l09_spop tagging law and "
        "the one package per client that l09_mib2 and l09_neurl1b use for "
        "MIB2 and MIB1 on DLL1: 1/(U U T), so one commitment per T at unit "
        "ligase, donor and client. No "
        "rate, site or chain length is reported for DLL4."
    )


class MarkedCleavage(Component):
    source = (
        "Keep the l01_jag1 S2 commitment exactly, 1/(U T) at unit ADAM10, "
        "now reading the marked pair only. Extraction by the sender and "
        "ADAM10 processing stay collapsed into this one step, so it absorbs "
        "the force the mark provides. Equal cleavage for marked DLL4 and "
        "for JAG1 is assumed, not measured."
    )
    protease: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * protease * marked,
                per_cycle=[move(1, marked, exported), form(1, remaining)], publish_extent=True)


marked = cell.stock(cytosol, "ub_dll4_notch1_trans", U)
# The engaged pair keeps its policy in l07_dll4, MIB1 its supply and loss in
# l09_neurl1b, the packages theirs in l09_fem1a and ADAM10 and the stub theirs
# in l01_jag1. Only the marked pair is declared here.
parts: tuple[Component, ...] = (
    LigandMarking(ligase=mib1, donor=donor, client=engaged, tagged=marked).named("l09_mib1_dll4"),
    MarkedCleavage(protease=adam10, marked=marked, remaining=stub,
                   exported=exported).named("l09_marked_dll4_s2_cleavage"),
    Access(pool=marked).named("l09_ub_dll4_notch1_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
