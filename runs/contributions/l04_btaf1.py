"""PMID 9488487, human TAF-172 biochemistry and PMID 14557059.
Model ATP-dependent TBP displacement from a supplied nonproductive
TATA cohort. Restrict to TBP outside TFIID. Released nuclear TBP can
rebind or enter the existing BRF2 route. Its subsequent dissociation
into the mobile pool follows the rapid exchange convention of l07_brf2.
No direct action on Pol III promoters inferred.

At matched TBP and BRF2 compare U6 and RPPH1 template loading
with varying BTAF1. Count one TBP and site in each occupied or
engaged state, one BTAF1 per engaged site. One effective ATP per
displacement, ignoring futile cycles and buffering water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_brf2 import brf2, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TbpRecovery(Component):
    source = "Assume tight DNA retention and BRF2-like 1 T encounters at unit input. Unit ATP gives 1 T release."
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tbp: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    brf: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * site * tbp, per_cycle=[move(1, site, occupied), spend(1, tbp)])
    recruit = cycle(rate=capture * occupied * enzyme,
                    per_cycle=[move(1, occupied, engaged), spend(1, enzyme)])
    displace = cycle(rate=capture * engaged * atp,
                     per_cycle=[move(1, engaged, site), form(1, tbp), form(1, enzyme),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)
    handoff = cycle(rate=capture * brf * tbp, per_cycle=[move(1, tbp, paired), spend(1, brf)])


enzyme, site, tbp, occupied, engaged = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "active_btaf1", "unproductive_tata", "released_nuclear_tbp", "tata_tbp", "tata_tbp_btaf1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("btaf1_access"),
    Access(pool=brf2).named("brf2_tbp_choice"),
    Access(pool=tbp).named("released_tbp_access"),
    synthesis(enzyme, 0 * U / T, source="Optional nuclear BTAF1 input."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T free lifetime as for DHX15."),
    TbpRecovery(enzyme=enzyme, site=site, tbp=tbp, occupied=occupied, engaged=engaged,
                brf=brf2, paired=pair, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# BTAF1 (UniProt O14981, GO:0003712) supplies the nucleus pool read by TbpRecovery.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_btaf1 = measured_lifetime("BTAF1", enzyme)
parts = life_btaf1.renew(parts)
start.update(life_btaf1.start)
expression_birth = expression_sources.replace_supply(
    parts, "BTAF1", life_btaf1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
