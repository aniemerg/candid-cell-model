"""ATAD2 on active ESR1 loads CBP at the estrogen-responsive MYC site.

R-HSA-8937369. PMID 17998543 (human breast cancer cells) found
ANCCA, now ATAD2, associating directly with estrogen-bound ERalpha,
recruited after estrogen to a subset of targets including cyclin
D1, c-myc and E2F1, required for their induction, binding and
hydrolyzing ATP, and required for CBP recruitment and histone
hyperacetylation there. ATP-binding mutants failed as coactivator.
The abstract gives no affinity, rate or ATP stoichiometry.

ATAD2 had no stock. Add an optional nuclear cohort, absent by
default. Its own estrogen and SRC-3 dependent induction is not
modeled. One ATAD2 binds one active ESR1 dimer, at the encounter
and residence used for SRC1 and NCOA5. The pair takes the existing
estrogen-responsive MYC slot of l12_ncoa5, the one named target
with a site here. On the occupied site ATAD2 loads one CBP from
the shared pool at one ATP per loading, an assumed stoichiometry.
Only the CBP-bound state is productive, into the existing MYC
message. Histone acetyl transfer is not charged. Cyclin D1 and
E2F1 sites are not included.

ATAD2 starts absent, so it limits unless supplied. With ATAD2
present the active ESR1 dimer limits. TFF1 loading, SRC1, NCOA5,
PIAS1, the ERBB4 fragment and CUEDC2 see less free dimer. The MYC
slot is shared with TCF7L2, LEF1, NICD and the SMAD repressor, and
CBP with H3K18 writing and CREB1. Compare an ESR1 pulse with 0 and
1 U ATAD2. Count ATAD2 free, paired and on the site, and one ADP
and phosphate per CBP loading. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import l12_ncoa5 as myc, transcription as tx
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_ncoa1 import SRC1Recruitment
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Atad2Contact(SRC1Recruitment):
    source = (
        "PMID 17998543 for direct association with estrogen-bound ERalpha. Borrow the "
        "SRC1 1/(U T) encounter and 2 T residence. One ATAD2 per active dimer, assumed."
    )


class Atad2MycSite(PromoterBinding):
    source = "PMID 17998543 for recruitment to c-myc. Borrow AFP chromatin gating for one contact."


class CbpLoading(Component):
    source = (
        "PMID 17998543 for ATP hydrolysis and the CBP requirement. Assume one ATP "
        "per CBP loaded, 1/(U² T) at unit CBP and ATP, and 1 T CBP residence."
    )
    occupied: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    load = cycle(rate=loading * occupied * cbp * atp,
                 per_cycle=[spend(1, occupied), spend(1, cbp), form(1, active),
                            move(1, atp, adp), form(1, phosphate)], publish_extent=True)
    unload = cycle(rate=off * active, per_cycle=[spend(1, active), form(1, occupied), form(1, cbp)])


class Atad2MycOutput(myc.MycOutput):
    source = "PMID 17998543 for direction. Same template weight as the NCOA5-bound MYC site."


atad2, pair, occupied, active = (cell.stock(nucleus, key, U) for key in (
    "available_atad2", "atad2_esr1_dimer", "myc_site_esr1_atad2", "myc_site_esr1_atad2_crebbp",
))
# Active ESR1, the MYC slot, CBP and ATP keep their one policy each with
# their owners. Free ATAD2, the pair and the occupied site are each drawn
# by two components here.
parts: tuple[Component, ...] = (
    synthesis(atad2, 0 * U / T, source="Optional estrogen-stimulated or proliferating cohort."),
    degradation(atad2, 0.05 / T, source="Assume the 20 T free lifetime used for SRC1 and p300."),
    RemodelerAccess(pool=atad2).named("l07_atad2_access"),
    Atad2Contact(scaffold=esr1, partner=atad2, assembled=pair).named("l07_atad2_esr1_contact"),
    RemodelerAccess(pool=pair).named("l07_atad2_esr1_access"),
    Atad2MycSite(free=pair, vacant=myc.vacant, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named("l07_myc_atad2_esr1_site"),
    RemodelerAccess(pool=occupied).named("l07_myc_atad2_esr1_access"),
    CbpLoading(occupied=occupied, cbp=crebbp, active=active, atp=atp_c, adp=adp_c,
               phosphate=phosphate_c).named("l07_myc_atad2_cbp_loading"),
    Atad2MycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=active, message=myc.message).named("l07_myc_atad2_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (atad2, pair, occupied, active)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_atad2 = measured_lifetime("ATAD2", atad2)
parts = life_atad2.renew(parts)
start.update(life_atad2.start)
