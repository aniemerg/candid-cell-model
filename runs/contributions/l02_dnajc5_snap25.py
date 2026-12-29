"""Q9H3Z4. CSP with HSPA8 returns monomeric SNAP25 to SNARE assembly.

PMID 21151134 (Sharma, Burre, Sudhof 2011, mouse brain, cultured
neurons, recombinant proteins): the CSP, Hsc70 and SGT complex binds
monomeric SNAP25 and keeps it assembly-competent. Without CSP an
abnormal SNAP25 conformer is ubiquitylated and removed by the
proteasome. The abstract gives the direction only, no rates.
PMID 11580898 (Tobaben 2001, rat brain): the vesicle-surface complex
is an ATP-dependent chaperone. PMID 11604405 (Evans 2001): Ser10
phosphorylation lowers syntaxin binding about tenfold with little
effect on HSC70, so both free CSP forms of l02_dnajc5 serve here and
syntaxin-held CSP does not.

Follow the client. Monomeric terminal SNAP25 lapses to a non-native
form that no assembly route reads. One CSP, one recruitable HSPA8 and
one ATP lock it. Nucleotide exchange returns native SNAP25, both
chaperones and ADP. A lumped ligase route competes for the same
non-native pool and sends it through shared ubiquitin packages and
proteasome capacity. Compare terminal_snap25, SNARE bundles, free
HSPA8 for CMA and uncoating, and proteasome slots at matched SNAP25
delivery with and without CSP supply or active PKA.

Context. All of this stays at zero unless the neuronal SNAP25 pulse
of l11_zdhhc17 is supplied. CSP supply and loss stay with l02_dnajc5.
The packet's hepatocyte abundance (9.62e4 copies per cell, median of
3 donors, Niu et al. PMID 35579278, often polyploid cells) is measured
for another cell type and is not used to scale this terminal cohort.
Implemented without execution. No behavior has been exercised.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l02_dnajc5 import free as csp, marked as csp_p10
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free as proteasome
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_zdhhc17 import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SnapLapse(Component):
    source = (
        "PMID 21151134 reports activity-dependent SNAP25 loss in wild-type "
        "terminals. Assumed: only the monomer lapses, at 0.05/T (20 T "
        "conformational lifetime, the free lifetime used for terminal "
        "proteins here). Assembled and amisyn-held SNAP25 are protected. "
        "The coefficient absorbs activity level and the unknown fraction "
        "of NSF-released monomers that misfold. No measured rate."
    )
    native: Stock = reads_amount(U)
    nonnative: Stock = reads_amount(U)
    lapse = parameter(0.05 / T, nonnegative=True)
    unfold = flow(source=native, target=nonnative, rate=lapse * native)


class CspHscCycle(Component):
    source = (
        "PMID 21151134 and 11580898. One CSP J domain, one HSPA8 and one "
        "ATP per captured SNAP25. Hydrolysis on capture releases phosphate "
        "and leaves ADP on the engaged HSPA8 until exchange. Borrowed: "
        "1/(U3 T) capture at unit partners and 1/T exchange, as for "
        "DNAJB1 and DNAJC7 here. Assumed: every release is productive, so "
        "one ATP per restored SNAP25 is a lower bound with retries "
        "collapsed. SGT is taken as non-limiting and exchange factors "
        "are absorbed in the exchange coefficient."
    )
    client: Stock = reads_amount(U)
    cochaperone: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    lock = cycle(rate=capture * client * cochaperone * carrier * atp,
                 per_cycle=[move(1, client, engaged), spend(1, cochaperone),
                            spend(1, carrier), spend(1, atp), form(1, pi)],
                 publish_extent=True)
    release = cycle(rate=exchange * engaged,
                    per_cycle=[move(1, engaged, folded), form(1, cochaperone),
                               form(1, carrier), form(1, adp)],
                    publish_extent=True)


class SnapTagging(Component):
    source = (
        "PMID 21151134: the abnormal conformer is ubiquitylated and "
        "degraded by the proteasome. The ligase is not identified, so "
        "its abundance is absorbed in an effective 0.2/(U T) transfer "
        "from one precharged package. Assumed slower than chaperone "
        "capture at unit partners so rescue dominates when CSP and "
        "HSPA8 are free. Chain length is pooled as elsewhere."
    )
    client: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(0.2 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * client * donor,
                per_cycle=[spend(1, client), spend(1, donor), form(1, tagged)],
                publish_extent=True)


nonnative, engaged, engaged_p10, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "terminal_nonnative_snap25", "terminal_dnajc5_hspa8_adp_snap25",
        "terminal_dnajc5_p10_hspa8_adp_snap25", "tagged_nonnative_snap25",
        "proteasome_snap25", "snap25_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    SnapLapse(native=available, nonnative=nonnative).named("l02b_snap25_lapse"),
    # Three draws on the non-native pool: two CSP forms and tagging.
    Access(pool=nonnative).named("l02b_nonnative_snap25_access"),
    *(CspHscCycle(client=nonnative, cochaperone=form_, carrier=hspa8, engaged=held,
                  folded=available, atp=atp_c, adp=adp_c, pi=phosphate_c).named(label)
      for form_, held, label in ((csp, engaged, "l02b_csp_hspa8_snap25"),
                                 (csp_p10, engaged_p10, "l02b_csp_p10_hspa8_snap25"))),
    SnapTagging(client=nonnative, donor=donor, tagged=tagged).named("l02b_tag_snap25"),
    Delivery(extracted=tagged, available=proteasome, occupied=busy).named("l02b_deliver_snap25"),
    Process(bound=busy, free=proteasome, products=retired).named("l02b_process_snap25"),
)
# Every state keeps one SNAP25 with its palmitate. Engaged states also
# hold one CSP of the stated form, one HSPA8 and one ADP. Tagged,
# proteasome and peptide equivalents keep one ubiquitin package, and
# the occupied state counts in proteasome capacity until processing.
# No depalmitoylation or ubiquitin recovery is assigned.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
