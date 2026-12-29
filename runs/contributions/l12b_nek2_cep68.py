"""Which step makes NEK2 negative for CEP68: a mark that sends it for disposal.

P51955 (NEK2) against Q76N32 (CEP68). PMID 25704143 (Man, Megraw and
Lim 2015, Eur J Cell Biol 94:162-172; cell line mapping, in vivo
phosphorylation and degradation assays) reports that CEP68 is needed
for centrosome cohesion and leaves centrosomes at mitotic onset, that
NEK2 phosphorylates CEP68 in vivo and that this promotes its
degradation during mitosis, and that the SCF complex degrades CEP68 in
mitosis through its beta-TrCP F-box receptor. The authors read the
result as how CEP68 controls centrosome separation.

So the negative step is not dispersal, it is disposal. The cell
already has the dispersal half and says so: l01_cntln builds the
proximal centlein:CEP68 linker, notes that both centlein and CEP68 are
in vitro NEK2A substrates, models the release through centlein alone,
and states in its own source that it omits the secondary CEP68
phosphorylation in that pulse. That omission is the step this record
supports and this module adds: NEK2 marks free CEP68, the marked form
cannot rejoin a linker, and SCF with beta-TrCP sends it to the
proteasome.

The route, all of it reused. The kinase is the NEK2 inventory that
l12_lrrc45 owns and l01_ccdc102b, l01_cep250 and l01_cntln already draw
on, used here as a catalyst that takes one ATP per mark. The ligase is
the active SCF:beta-TrCP of l09_btrc, which the record names, read as
an enzyme and not consumed. The ubiquitin package comes from the
charged pool of l09_fem1a and the proteasome capacity from l09_turnover,
through the same tagging, delivery and processing steps that l12_cdk10
uses for its own client, so no disposal chemistry is written twice and
the peptide equivalents are counted the same way.

What another component sees. Every CEP68 marked is one fewer for the
centlein linker of l01_cntln, so fewer intact pairs and fewer
NEK2-occupied pairs there, which is the loosening of cohesion the
record describes; and because the marked form is cleared rather than
returned, the loss is permanent within a pulse, unlike the reversible
release that module models. The disposal also spends one ubiquitin
package and one proteasome slot that every other client competes for,
and the slot is returned when processing finishes. The kinase itself
is shared with the LRRC45, CEP250, centlein, KIF24 and HEC1 routes, so
raising NEK2 to clear CEP68 raises those at the same time, which is
the comparison worth running.

Two CEP68 pools, and which one this uses. The cell carries two: the
linker-facing free pool of l01_cntln and the available pool of
l02_cep68_cdk5rap2, which holds its own CDK5RAP2. This module acts on
the linker-facing pool, because that is the cohesion role the record
concerns, and leaves the other untouched rather than merging them.
That the two exist separately is a pre-existing split, noted here so
the next author can decide whether one owner should hold both.

Units and provenance. Measured: the NEK2 phosphorylation of CEP68 in
vivo, the SCF and beta-TrCP dependence of its mitotic degradation, and
CEP68's requirement for cohesion and its departure at mitotic onset
(PMID 25704143); the in vitro substrate status, through l01_cntln.
Borrowed: the 1 T unit encounter and one ATP transfer per occupied
kinase of the l01_ccdc102b linker release, so marking here and there
share a scale; the one-package-per-client tagging, the delivery and
the processing of l09_spop, l09_erad and l09_turnover, unchanged; two
uses per T for a shared pool from l09_turnover, and the policy this
change adds to the free CEP68 pool in l01_cntln. Assumed: one phosphate
per CEP68 is enough to license tagging, since the record maps a region
rather than a residue, and that the marked form cannot rejoin a linker.
No rate, affinity or mitotic timing is converted to U or T, and the
mitotic restriction of the record is represented only by a run
supplying active NEK2.

Illustrative comparison, not a prediction. With the centlein and CEP68
pulse of l01_cntln, give active NEK2 at 0, 0.5 and 1 U and compare
intact linkers, free CEP68, marked CEP68, peptide equivalents and the
proteasome slots the other clients lose; the raised case stands for
mitotic onset. Then withhold the SCF ligase to separate the mark from
the disposal, which is the distinction the record draws. Implemented
and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_turnover as p
from runs.contributions.l01_ccdc102b import adp_c, atp_c, nek2
from runs.contributions.l01_cntln import second as cep68
from runs.contributions.l09_btrc import active as ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cep68Marking(Component):
    source = (
        "PMID 25704143 reports NEK2 phosphorylation of CEP68 in vivo "
        "that promotes its degradation, mapping a C-terminal region "
        "rather than a residue and giving no rate. Assume one "
        "effective phosphate per CEP68 is enough to license tagging, "
        "and borrow the l01_ccdc102b scale, a 1 T unit encounter with "
        "one ATP transferred per occupied kinase at unit ATP, so this "
        "mark and the linker-release mark share one scale. The kinase "
        "is a catalyst and is not consumed. The marked form does not "
        "return to the free pool: no phosphatase is reported for it "
        "and the record's outcome is disposal, so what this leaves out "
        "is any reversal before the ligase acts."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * client * atp,
                 per_cycle=[move(1, client, marked), move(1, atp, adp)], publish_extent=True)


marked, tagged, busy, fragments = states = tuple(cell.stock(cytosol, name, U) for name in (
    "phospho_cep68", "tagged_phospho_cep68", "proteasome_cep68", "cep68_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    # Free CEP68 keeps the policy this change adds to its owner l01_cntln,
    # the kinase and the ligase are read and not consumed, and the ubiquitin
    # packages and proteasome capacity keep the policies l09_fem1a and
    # l09_turnover hold. Each state declared here has a single claim, so none
    # needs one, and no stock gains a supply or loss.
    Cep68Marking(kinase=nek2, client=cep68, marked=marked, atp=atp_c,
                 adp=adp_c).named("l12b_nek2_cep68_marking"),
    Tagging(ligase=ligase, donor=donor, client=marked, tagged=tagged).named("l12b_tag_cep68"),
    Delivery(extracted=tagged, available=p.free, occupied=busy).named("l12b_deliver_cep68"),
    p.Process(bound=busy, free=p.free, products=fragments).named("l12b_process_cep68"),
)
# Count one CEP68 across the free pool, the centlein linker of l01_cntln, the
# marked and tagged forms, the occupied proteasome and the peptide
# equivalents, one ATP-derived phosphate on each marked unit, one ubiquitin
# package per tagging and one slot returned per unit processed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
