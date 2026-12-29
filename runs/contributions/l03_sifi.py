"""CPX-9141 human SIFI ligase. Clear released DELE1 to silence HRI.

Complex Portal CPX-9141 (ECO:0000353, human table line 1570): UBR4
Q5T4S7 x2, KCMF1 Q9P0J7 x2 and calmodulin x2. l09_ubr4 already
assembles this ligase in the cytosol from paired UBR4-calmodulin
scaffold and two KCMF1, with KCMF1 or scaffold supply limiting, and
uses it on nascent UBE2M. That active pool is reused here unchanged.

PMID 38297121 (Haakonsen 2024, human cells): SIFI degrades
unimported mitochondrial precursors and stress response components,
and turns the stress response off once the stress has resolved. The
components named in that paper are cleaved DELE1 and HRI. That
detail is recalled from the full text and was not re-read for this
change. PMIDs 40328314 and 40875847 give the cryo-EM architecture
and K48 chain extension. No rate is taken from any of them.

The shared substrate driven here is the released DELE1 octamer of
l03_dele1_cut, which had no exit and so kept HRI occupied in
l03_dele1_hri for good. SIFI commits free octamers to the proteasome
of l09_turnover. HRI-bound octamers are protected until they leave.
Cytosolic presequence precursors waiting for TOM occupy the same
ligase, so a backlog of unimported precursors delays DELE1 clearance
and prolongs eIF2 phosphorylation. That is the reported timing
logic, as competition only. Precursors are read and not debited
here, except the COX5A precursor, which l03_sifi_cox5a commits
through the same law. Import stays the dominant fate in this cell.

HRI itself keeps its one assumed 10 T loss in l01_hri, which absorbs
SIFI-dependent HRI turnover. Not split, to keep one owner.
Mathieson PMID 29449567 Data 2 row 5209, UBR4 half-life 85 h, is
not applied. Ligase loss stays with l09_ubr4.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l03_cox5a_import import precursor as cox5a_precursor
from runs.contributions.l03_dele1_hri import fragment
from runs.contributions.l03_glrx5 import precursor as glrx5_precursor
from runs.contributions.l03_slc25a36 import precursor as polrmt_precursor
from runs.contributions.l03_tfam_promoter import precursor as tfam_precursor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_ubr4 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StressSilencing(Component):
    source = (
        "Assumed. Borrow the l09_ubr4 commitment hazard of 0.5/T at "
        "unit ligase, unit donor package and dilute client. One "
        "saturable site with a 1 U midpoint shared by the octamer and "
        "four waiting presequence precursors, equal weights. TFAM, "
        "GLRX5, POLRMT and COX5A precursors stand in for all unimported "
        "precursors. Add others to the sum as they matter. One donor "
        "package per octamer unit, as the octamer is the counted unit "
        "in l03_dele1_hri. This undercounts ubiquitin by up to "
        "eightfold. Ligase retained."
    )
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    waiting1: Stock = reads_amount(U)
    waiting2: Stock = reads_amount(U)
    waiting3: Stock = reads_amount(U)
    waiting4: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    commitment = parameter(0.5 / (U * T), nonnegative=True)
    commit = cycle(
        rate=commitment * ligase * package * client
             / (1 * U + client + waiting1 + waiting2 + waiting3 + waiting4),
        per_cycle=[spend(1, client), spend(1, package), form(1, tagged)],
        publish_extent=True,
    )


tagged = cell.stock(cytosol, "sifi_tagged_dele1_octamer", U)
occupied = cell.stock(cytosol, "proteasome_dele1_octamer", U)
products = cell.stock(cytosol, "dele1_octamer_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    StressSilencing(ligase=active, package=donor, client=fragment, waiting1=tfam_precursor,
                    waiting2=glrx5_precursor, waiting3=polrmt_precursor,
                    waiting4=cox5a_precursor,
                    tagged=tagged).named("l03b_sifi_dele1_commitment"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03b_deliver_dele1_octamer"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03b_process_dele1_octamer"),
)
# The free octamer is now drawn by HRI binding and by SIFI. Its
# policy sits with its owner in l03_dele1_hri. Illustrative: after
# an OMA1 pulse compare phospho-eIF2 decay with and without active
# ligase, and with a TFAM precursor backlog. Octamers cleaved equal
# free plus HRI-bound plus tagged plus proteasome-bound plus products.
start: dict[Stock, Quantity] = {tagged: 0 * U, occupied: 0 * U, products: 0 * U}
