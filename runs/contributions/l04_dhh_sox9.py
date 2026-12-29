"""SOX9 on a DHH promoter supplies the Desert hedgehog precursor.

Reactome R-HSA-9692146 (release 99): expression of DHH in testis
differentiation, with SOX9 as the regulator. Rahmoun et al. 2017
(Nucleic Acids Res 45:7191, PMID 28472341), mammalian foetal testes:
SOX9 regulates expression of its target genes by binding genomic
regions with conserved signatures. The abstract gives the binding
and the regulation, not an element position, an occupancy, a fold
change or a rate.

DHH had no source. l02_dhh takes an intact ER precursor through the
cholesterol transfer that splits it into a cholesteryl N-terminal
fragment and a C fragment, then COPII export and surface delivery,
but the precursor itself was a supplied pulse. This file gives it a
promoter.

Reused stocks. Nuclear SOX9 is the pool of l05_foxd3_expression,
whose one policy is in l02_hapln1_supply and which the HAPLN1 site
and the AMH promoter assembly of l07_amh_promoter also draw on. The
product is the ER precursor of l02_dhh. Shared ribosomes and SEC61
sites carry the chain.

Model, for an optional foetal testis context. Supply 0.001 U of DHH
promoter equivalents, the background locus weight, inert without
SOX9. One SOX9 takes the promoter with the open-chromatin gate, the
occupied promoter takes twice the background completion share, and
the message decays through the shared route and is translated at
SEC61 into the intact ER precursor.

What its output feeds. Each precursor made here enters the existing
route: the sterol transfer debits one cholesterol and yields one
cholesteryl-modified N fragment and one C fragment, or the intact
chain leaves through COPII and reaches the surface. So SOX9 now sets
how much hedgehog ligand the cell presents, and the route's demand
for cholesterol and for COPII capacity follows it. Each occupied
promoter is one SOX9 withheld from the HAPLN1 site and from the AMH
promoter, where it is the subunit that must bind first, so DHH and
AMH compete for the same factor: both are SOX9 targets in the same
tissue, which is the arrangement the paper describes. Sum vacant and
occupied for the promoter.

Assumed. One SOX9 per promoter, with the open-dependent 1/(U T)
encounter and 2 T residence used for other promoters, and twice the
background weight for the occupied state, the value other induced
promoters use: the regulation is measured, these are not. The
conserved genomic signatures of the paper are not resolved as an
element here. Signal peptide removal and folding are inside the
SEC61 transit. No loss is added to the precursor beyond the existing
transfer and export, as before. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, transcription as tx, translation as tr
from runs.contributions.l02_dhh import precursor
from runs.contributions.l04_apoa5_ppara import SolubleEntry
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_foxd3_expression import sox9
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Sox9Site(PromoterBinding):
    source = (
        "R-HSA-9692146; PMID 28472341: SOX9 binds and regulates its "
        "target genes in foetal testes. One SOX9 per promoter. Borrow "
        "the open-dependent 1/(U T) encounter and 2 T residence used "
        "for other promoters. No measured affinity."
    )


class DhhOutput(Component):
    source = (
        "PMID 28472341, direction only. Assume twice the background "
        "completion share for the occupied promoter, the value other "
        "induced promoters use, with processing and export implicit."
    )
    bound: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=gain * ac.elongation.turnover * pol * bound / (actb + aldh2 + 1 * U),
                   publish_total=True)


vacant, occupied = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "dhh_promoter", "dhh_promoter_sox9",
))
message, inactive, busy = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "dhh_mrna", "dhh_inactive_mrna", "dhh_sec61_80s",
))
# Nuclear SOX9 keeps its one policy in l02_hapln1_supply and the ER
# precursor its own draws in l02_dhh; this module only adds to it.
# Every stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    Sox9Site(free=sox9, vacant=vacant, bound=occupied, opened=ac.opened,
             closed=ac.closed).named("l04_dhh_sox9_binding"),
    DhhOutput(bound=occupied, pol=ac.productive, actb=tx.actb_available,
              aldh2=tx.aldh2_available, rna=message).named("l04_dhh_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_dhh_message_decay"),
    SolubleEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy,
                 lumen=precursor).named("l04_dhh_er_entry"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
