"""Optional RORA arm of the clock draws on the shared EP300 supply.

R-HSA-9911560, Poliandri et al. PMID 21628546. Borrow the positive
NRIP1 context from promoter studies and mouse orthology. Choose RORA
alone among the alternative receptors. Count competent RORA, PGC-1α
and NRIP1 in matched sets, with no inference of a stable soluble
trimer. Assume one set per accessible response element and one p300
per induced promoter. Resolve recruitment only. Do not add an
independent acetylation flux. Other expression outside this branch
is implicit. Allocate up to 0.001 U of background Pol II weight.

Supply 1 U competent sets with 1 U free CLOCK. Compare finite p300
with and without competing sites. The induced transcript loads common
ribosomes. CK2-modified BMAL1 enters the nucleus and pairs with CLOCK
(CPX-3229) to supply l07_clock and l04_bmal1. Allow reversible heterodimer exchange
on the short observation window. Each dimer counts once against each
partner, including any pre-existing active pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_auts2, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation
from runs.contributions import l06_cdh1_ck2 as ck2


class ROREBinding(PromoterBinding):
    source = "R-HSA-9911560. Borrow AFP accessibility and 2 T mean residence."


class RORCoactivation(l07_auts2.Auts2Recruitment):
    source = "PMID 21628546. Borrow AUTS2 p300 exchange at 1/(U T) and 0.5/T."


class ArntlOutput(MNTTemplate):
    source = "R-HSA-9911560. Assume rapid export of the p300-dependent share."


class ClockPairing(Component):
    source = "CPX-3229. Assume mean pairing time 1 T at 1 U available CLOCK."
    clock: Stock = reads_amount(U)
    arntl: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * clock * arntl,
                 per_cycle=[spend(1, clock), spend(1, arntl), form(1, pair)], publish_extent=True)


class Bmal1Entry(ck2.CadherinTailTransfer):
    source = (
        "R-HSA-9922990. PMID 19330005 links CK2alpha-dependent Ser90 "
        "phosphorylation to mammalian BMAL1 nuclear accumulation. Treat "
        "cytosolic CK2 as alpha competent. Borrow its 1/T unit-kinase "
        "ceiling and 1 U ATP midpoint. Keep the product cytosolic "
        "for l07_clock_import. Nuclear arntl denotes "
        "phosphorylated monomer. Existing CLOCK pairs are already active."
    )


nascent = cell.stock(cytosol, "new_bmal1", U)
phospho = cell.stock(cytosol, "cytosolic_s90_bmal1", U)
partners = cell.stock(nucleus, "rora_ppargc1a_nrip1_sets", U)
vacant = cell.stock(nucleus, "arntl_rore", U)
bound = cell.stock(nucleus, "arntl_rora_sets", U)
active = cell.stock(nucleus, "arntl_rora_p300", U)
clock = cell.stock(nucleus, "free_clock", U)
arntl = cell.stock(nucleus, "free_arntl", U)
message = cell.stock(cytosol, "arntl_mrna", U)
inactive = cell.stock(cytosol, "arntl_inactive_mrna", U)
engaged = cell.stock(cytosol, "arntl_ribosomes", U)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, partners: 0 * U, bound: 0 * U, active: 0 * U, clock: 0 * U,
    arntl: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
    nascent: 0 * U, phospho: 0 * U,
}
parts: tuple[Component, ...] = (
    ROREBinding(free=partners, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=bound).named("arntl_rora_access"),
    RORCoactivation(available=l07_auts2.p300, complex_site=bound, recruited=active),
    ArntlOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("arntl_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=nascent).named("translate_arntl"),
    # New BMAL1 can pair with either CLOCK or NPAS2.
    # Lower CK2 leaves new protein exposed to loss before pairing.
    Bmal1Entry(kinase=ck2.active, before=nascent, after=phospho, atp=ck2.atp_c, adp=ck2.adp_c),
    RemodelerAccess(pool=nascent).named("nascent_bmal1_access"),
    degradation(nascent, 0.1 / T, source="Assume the same lifetime as nuclear free BMAL1."),
    RemodelerAccess(pool=arntl).named("arntl_access"),
    degradation(arntl, 0.1 / T, source="Borrow free MNT 10 T lifetime."),
    ClockPairing(clock=clock, arntl=arntl, pair=clock_bmal1),
)
