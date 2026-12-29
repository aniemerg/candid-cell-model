"""Gate ABCA1 transcript supply by PPARA coactivation and LXR:NCoR hold.

R-HSA-1989765. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex and negative regulation by the ABCA1 gene held
with unliganded NR1H2,3:RXR and NCOR. Its reference, PMID 19710929,
profiled Wy14643-treated primary human and mouse hepatocytes. Borrow
direction only. No fold change is taken from that profile.

One gene copy is vacant, PPARA occupied, coactivated or corepressor
held. The held state keeps one LXR alpha and one NCOR1 and admits no
PPARA. RXR, GPS2, TBL1 and HDAC3 are implicit and assumed permissive.
LXR ligand state is not resolved, so ligand-activated LXR output is
unknown here and left out, not set to zero. Pool MED1 and NCOA2
alternatives into the existing free NCOA1 choice used by FABP1.

Induced transcripts are a separate cohort entering the existing
SEC61 start, COPII slot and surface ABCA1 of l04_mir144. They take
ribosomes and channels from the basal message and raise outward PC
movement and its ATP use in l09_abca1. Their capture by miR-144,
miR-26a and miR-33a is unresolved and not represented. Compare a
PPARA pulse at low and high LXR alpha or NCOR1. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_mir144 as route, l06_secretory as entry
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import ncor, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CorepressorHold(Component):
    source = (
        "R-HSA-1989765 negative regulator. Assume receptor and corepressor "
        "pair on the gene in one step at 1/(U² T), with the 2 T residence "
        "used for PPARA masking in l10_ppara. One LXR alpha and one NCOR1 "
        "per held gene, both returned on release."
    )
    nuclear_receptor: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=capture * nuclear_receptor * corepressor * vacant,
                 per_cycle=[spend(1, nuclear_receptor), spend(1, corepressor), move(1, vacant, held)])
    free = cycle(rate=release * held,
                 per_cycle=[form(1, nuclear_receptor), form(1, corepressor), move(1, held, vacant)])


class AbcaOutput(MNTTemplate):
    source = "R-HSA-1989765. Borrow MNT productive weight and rapid export per coactivated gene."


site, bound, active, repressed = nuclear = tuple(cell.stock(nucleus, "abca1_" + k, U) for k in (
    "ppre", "ppara_rxr", "ppara_ncoa1", "lxr_ncor1",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, "abca1_ppara_" + k, U) for k in (
    "induced_mrna", "inactive_mrna", "sec61_80s",
))
parts: tuple[Component, ...] = (
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=site, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_abca1_ppara_contact"),
    CorepressorHold(nuclear_receptor=lxr, corepressor=ncor, vacant=site,
                    held=repressed).named("l04_abca1_lxr_ncor1_hold"),
    Access(pool=site).named("l04_abca1_gene_access"),
    Access(pool=bound).named("l04_abca1_ppara_access"),
    # The held gene is drawn by its own release and by oxysterol binding in l07_abca1_lxr_ligand.
    Access(pool=repressed).named("l04_abca1_lxr_ncor1_access"),
    Coactivation(reader=ncoa1, free=bound, bound=active).named("l04_abca1_coactivate"),
    AbcaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=active, message=message).named("l04_abca1_induced_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_abca1_induced_decay"),
    # Templates stay catalytic. One 80S and one SEC61 per chain, then the shared COPII route.
    route.AbcaInsertion(template=message, channel=entry.site, ribosome=entry.free,
                        complex_=busy, lumen=route.er).named("l04_abca1_induced_start"),
)
# Assume the DHCR7 template scale of 0.001 U. All occupied states start empty.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
start[site] = 0.001 * U
