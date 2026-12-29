"""The NANOG promoter: OCT4/SOX2 with KLF4, against NANOG autorepression.

R-HSA-480204 names OCT4, SOX2, NANOG, KLF4, PBX1 and SMAD2 on the
NANOG promoter. The event name alone gives no element, occupancy,
direction or rate, so the form here comes from two primary papers.

Measured direction, human. Chan 2009 (PMID 19522013, human ES cells)
places KLF4 on the NANOG proximal promoter and PBX1 on a new upstream
enhancer and the proximal promoter by chromatin immunoprecipitation
and gel shift. KLF4 or PBX1 overexpression raises NANOG promoter
activity and endogenous NANOG protein; knockdown or motif mutation
lowers promoter activity; and KLF4 and PBX1 "cooperated with OCT4 and
SOX2, and transactivated synergistically" that promoter. Reporter
activity is not an occupancy or an elongation rate, so only the sign
and the synergy are taken.

Measured direction, mouse. Navarro 2012 (PMID 23178592, mouse ES
cells, inducible NANOG gain and loss) reports that Nanog activity is
autorepressive and OCT4/SOX2-independent, that autorepression is a
major regulator of Nanog transcription switching, and that NANOG's
influence on Oct4 and Sox2 expression is minimal. That last point is
why no NANOG term is added to the POU5F1 element of l07_oct4_autoloop,
which had left it unknown. Transferring mouse autorepression to a
human promoter is a borrowed direction, not a measured human result.

Context from the same network. Boyer 2005 (PMID 16153702, human ES
cells) has OCT4, SOX2 and NANOG co-occupying their own promoters;
Babaie 2007 (PMID 17068183) places SOX2 and NANOG under OCT4. Brown
2011 (PMID 21630377, human ES cells and endoderm progenitors) has
Activin/Nodal SMAD2/3 controlling the network but gives no direction
at this promoter, so nuclear SMAD2 is left out of the element even
though the Activin/Nodal branch supplies it. PBX1 likewise has no
stock. Both are unknown here, not zero. The one KLF4 step absorbs the
SP/KLF and PBX redundancy that Chan 2009 reports at this promoter.

What changes and what sees it. Reuse free OCT4 of l06_oct4, available
SOX2 of l05_sox2 and free KLF4 of l07_klf4, each with its own policy
and turnover in its owner. One OCT4 and one SOX2 take the element in
one concerted step, as at the POU5F1 element; KLF4 then joins that
state and doubles its completion weight. So an element occupied here
is OCT4 withheld from the POU5F1 element of l07_oct4_autoloop, SOX2
withheld from the MITF-M promoter of l05_sox2, and KLF4 withheld from
the proximal CDH1 promoter of l07_klf4. Output draws the shared
productive Pol II allocation against the ACTB and ALDH2 background,
and the new message draws the shared ribosome pool, so CDH1, OCT4 and
MITF-M routes all answer to NANOG promoter occupancy.

Then NANOG itself returns to the element and silences it. Treat the
promoter as one footprint, as l07_foxa2 does for CDH1: NANOG and the
OCT4/SOX2 pair cannot hold it at once, which is how an OCT4/SOX2-
independent repressor is expressed with one site. The loop is
negative, and NANOG output limits itself.

Amounts and rates. Allocate 0.001 U of the 1 U background locus
weight, the figure other single promoters here use; it absorbs the
unmeasured share of Pol II this gene takes. Borrow the ternary
1/(U**2 T) capture and 2 T residence of the POU5F1 element, the
1/(U T) capture and 2 T residence of the open-gated single-factor
promoters for the KLF4 and NANOG steps, and the twofold activated
weight of l07_foxa2 for the synergy; the twofold figure is borrowed,
only its sign is measured. Assume the same encounter for the
repressor as for the activators; a slower escape would deepen the
switch and is the first replaceable number here. Assume 20 T free
nuclear NANOG, as l06_oct4 does for OCT4. The existing translation
supplies NANOG, so it gets a loss and no effective synthesis.

Conditional on a pluripotent nucleus: the element and all three
factors start at zero supply, so the branch is silent in the generic
baseline. Compare an OCT4 and SOX2 pulse with and without KLF4 at
matched element weight, and follow NANOG message, free NANOG, the
silenced fraction, and the CDH1 and OCT4 outputs that lose their
factors. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_klf4 as klf, l06_oct4 as pou, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_sox2 import free as sox2
from runs.contributions.l07_foxa2 import ActivatedCadherin
from runs.contributions.l07_oct4_autoloop import CompositeBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CoreBinding(CompositeBinding):
    source = (
        "PMIDs 16153702 and 19522013 for co-occupancy of OCT4 and SOX2 "
        "at this promoter. Borrow the concerted ternary capture and 2 T "
        "residence of the POU5F1 element. The one step absorbs the order "
        "of binding and the cooperativity of the pair on DNA."
    )


class Klf4Join(PromoterBinding):
    source = (
        "PMID 19522013. KLF4 occupies the NANOG proximal promoter and "
        "synergizes with OCT4 and SOX2. Borrow open-gated 1/(U T) "
        "encounter and 2 T residence. Entry onto the already occupied "
        "state stands for the cooperative complex, not an ordered path."
    )


class NanogAutorepression(PromoterBinding):
    source = (
        "PMID 23178592, mouse ES cells. NANOG autorepression is "
        "OCT4/SOX2-independent, so NANOG takes the vacant element "
        "itself. Assume the activator encounter and residence; a slower "
        "escape would deepen the switch."
    )


class NanogOutput(ActivatedCadherin):
    source = (
        "PMID 19522013 for the sign only. Borrow the l07_foxa2 weight "
        "per occupied promoter and fold processing and export into "
        "template arrival, as at the POU5F1 and MNT promoters. Only "
        "activator-bound states transcribe; the NANOG-bound state is "
        "silent."
    )


vacant, core, with_klf4, silenced, nanog = (cell.stock(nucleus, key, U) for key in (
    "nanog_promoter_vacant", "nanog_promoter_oct4_sox2",
    "nanog_promoter_oct4_sox2_klf4", "nanog_promoter_nanog", "free_nanog",
))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "nanog_mrna", "nanog_inactive_mrna", "nanog_ribosomes",
))
# OCT4, SOX2 and KLF4 each keep their one policy with their owner
# (l06_oct4, l05_sox2, l07_klf4) and are only drawn here. The vacant
# element is drawn by two routes, the OCT4/SOX2 state by its own escape
# and by KLF4 entry, and free NANOG by the element and by its loss, so
# those three get their one policy each here, their owner.
parts: tuple[Component, ...] = (
    CoreBinding(first=pou.oct4, second=sox2, vacant=vacant, bound=core,
                opened=ac.opened, closed=ac.closed).named("l07_nanog_core_binding"),
    Klf4Join(free=klf.factor, vacant=core, bound=with_klf4,
             opened=ac.opened, closed=ac.closed).named("l07_nanog_klf4_join"),
    NanogAutorepression(free=nanog, vacant=vacant, bound=silenced,
                        opened=ac.opened, closed=ac.closed).named("l07_nanog_autorepression"),
    NanogOutput(bound=core, opened=ac.opened, closed=ac.closed, pol=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, rna=message,
                gain=1).named("l07_nanog_core_output"),
    NanogOutput(bound=with_klf4, opened=ac.opened, closed=ac.closed, pol=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, rna=message,
                gain=2).named("l07_nanog_klf4_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_nanog_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=nanog).named("l07_translate_nanog"),
    Access(pool=vacant).named("l07_nanog_promoter_access"),
    Access(pool=core).named("l07_nanog_core_access"),
    Access(pool=nanog).named("l07_free_nanog_access"),
    degradation(nanog, 0.05 / T, source="Assume 20 T nuclear residence, as for OCT4 in l06_oct4."),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Unoccupied element, no message and no NANOG at the start.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (core, with_klf4, silenced, nanog, message, inactive, engaged)},
}
