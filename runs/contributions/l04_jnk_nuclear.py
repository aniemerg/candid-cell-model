"""Active JNK enters the nucleus and phosphorylates c-Jun.

Reactome R-HSA-193666 (release 99): active JNK moves to the nucleus
and phosphorylates transcription factors. Derijard et al. 1994 (Cell
76:1025, PMID 8137421): JNK1 binds and phosphorylates the c-Jun
activation domain. Musti et al. 1997 (Science 275:400, PMID
8994040): phosphorylation by MAP kinases reduces ubiquitin-dependent
degradation of c-Jun. Angel et al. 1988 (Cell 55:875, PMID 3142689):
the jun gene is positively autoregulated by Jun/AP-1. The event's
own reference (PMID 12097334) concerns p75-mediated neuronal death,
a context not modelled here. No rate or fold change is taken from
these.

Model. Active JNK (l01_marcksl1, the pool the MLK, LZK and MEKK2
routes feed and the DUSPs reset) exchanges with a new nuclear
active pool. Nuclear JNK is a retained catalyst that moves one
phosphate from ATP onto accessible nuclear c-Jun (l09_cop1). The
phospho form is a new stock outside the reach of the COP1 and
RNF187 ligases, the measured stabilisation. It binds the c-Jun
promoter of l07_smad3_jun and writes the existing JUN message, or
is reset with release of phosphate.

What changes. More active JNK now lowers accessible c-Jun, so COP1
and RNF187 tagging and FOS, Fra-1 and MAFB pairing see less, while
phospho-c-Jun and JUN message rise and translation returns new
c-Jun to the accessible pool: a positive loop limited by promoter
sites, ATP and the reset. The phospho form competes with the
SMAD3:SMAD4:AP-1 occupancy for the same promoter. Sum accessible,
phospho and promoter-bound forms for c-Jun, and cytosolic plus
nuclear for active JNK.

Assumed. Entry 0.1/T and return 0.5/T, so a fifth as much active
JNK is nuclear as cytosolic. Supply and loss stay cytosolic with
l01_marcksl1, so the cytosolic steady state is unchanged, and the
nuclear pool starts at its matching 0.2 U. One tracked phosphate
per c-Jun, Ser63 and Ser73 unresolved, at the borrowed 1/(U U T)
kinase scale with cytosolic ATP as other nuclear kinases use. Reset
at 0.5/T absorbs an unnamed phosphatase. Promoter contact and
template share are those of l07_smad3_jun. Nuclear DUSP action on
JNK, ATF2, ELK1 and death-gene targets are not represented:
unknown, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_smad3_jun as gene, transcription as tx
from runs.contributions.l01_marcksl1 import jnk
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_cop1 import client as jun
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class JnkShuttle(Component):
    source = (
        "R-HSA-193666. Assume first-order entry at 0.1/T and return at "
        "0.5/T. Carrier, docking partners and Ran are implicit. Not "
        "measured."
    )
    cytosolic: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    entry = parameter(0.1 / T, nonnegative=True)
    back = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=cytosolic, target=nuclear, rate=entry * cytosolic, publish_total=True)
    leave = flow(source=nuclear, target=cytosolic, rate=back * nuclear)


class JunPhosphorylation(MitfKinase):
    source = (
        "PMID 8137421: JNK1 phosphorylates the c-Jun activation "
        "domain. One ATP per marked c-Jun, sites unresolved. Borrow "
        "the 1/(U U T) unit-input transfer of l05_mitf_gsk."
    )


class JunReset(Component):
    source = (
        "Assume first-order removal at 0.5/T, a 2 T phospho lifetime, "
        "absorbing an unnamed nuclear phosphatase. One phosphate freed."
    )
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    removal = parameter(0.5 / T, nonnegative=True)
    reset = cycle(rate=removal * marked,
                  per_cycle=[spend(1, marked), form(1, plain), form(1, pi)], publish_extent=True)


class AutoSite(PromoterBinding):
    source = (
        "PMID 3142689: Jun/AP-1 positively autoregulates jun. One "
        "phospho-c-Jun unit per promoter, partner unresolved. Borrow "
        "the open-dependent 1/(U T) encounter and 2 T residence."
    )


class AutoOutput(gene.JunOutput):
    source = (
        "PMIDs 3142689 and 8137421, direction only. Promoters held by "
        "phospho-c-Jun take the same completion share as the "
        "SMAD3:SMAD4:AP-1 state."
    )


nuclear_jnk, marked, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_jnk_active", "phospho_c_jun", "jun_promoter_phospho_c_jun",
))
parts: tuple[Component, ...] = (
    JnkShuttle(cytosolic=jnk, nuclear=nuclear_jnk).named("l04_jnk_nuclear_shuttle"),
    JunPhosphorylation(enzyme=nuclear_jnk, before=jun, after=marked, atp=atp_c,
                       adp=adp_c).named("l04_jnk_jun_phosphorylation"),
    JunReset(marked=marked, plain=jun, pi=phosphate_c).named("l04_phospho_jun_reset"),
    AutoSite(free=marked, vacant=gene.site, bound=held, opened=ac.opened,
             closed=ac.closed).named("l04_jun_promoter_phospho_jun_binding"),
    AutoOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=held, message=gene.message).named("l04_jun_auto_output"),
    # Reset and promoter binding both draw phospho-c-Jun, owned here.
    # Active JNK, c-Jun and the promoter keep their policies in
    # l11_dusp16, l09_rnf187 and l07_smad3_jun.
    RemodelerAccess(pool=marked).named("l04_phospho_c_jun_access"),
)
start: dict[Stock, Quantity] = {nuclear_jnk: 0.2 * U, marked: 0 * U, held: 0 * U}
