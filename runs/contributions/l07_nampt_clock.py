"""BMAL1 K538 acetylation on an optional NAMPT promoter subset.

R-HSA-9961796 infers the human transfer from mouse work (PMID
18075593, PMID 19299583). Count only the BMAL1 S90 and CLOCK
T451/T461/S440/S441 phosphorylated fraction as eligible upon binding.
No additional phosphate or kinase flux. Reuse the intradimer cycle
with the existing CRY, donor and SIRT1 pools. The site cohort samples
the l04_bmal1 NAMPT allocation. No second RNA source. Free repressors
already affect all targets. Only promoter-bound CRY adds local exclusion.

With 0.001 U eligible sites and fixed PRPP compare finite acetyl-CoA
with zero transfer. Follow promoter CRY, NAMPT RNA, NMN and NAD return
to SIRT1. Total sites are conserved. Count all occupied forms in the
dimer balance and blocked also in CRY. One full acetylation/reset
spends one acetyl-CoA and one NAD. No period inferred.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, function, reads_amount, reads_flow
from runs.contributions import l07_clock as c, l07_clockac as ca, l07_sirt1 as s
from runs.contributions.l04_bmal1 import allocation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_ac
from runs.contributions.l07_tftc import k14_ac
from runs.nuclear_inventory import cell, nucleus


@function(units_of="baseline")
def unblocked(baseline: Quantity, available: Quantity, blocked: Quantity,
              modified: Quantity, k9: Quantity, k14: Quantity,
              local: Quantity, acetyl: Quantity, reserved: Quantity) -> Quantity:
    total = available + blocked
    if not total.value:
        return baseline
    tail = local + acetyl + reserved
    if not tail.value:
        return baseline * (available / total)
    # R-HSA-9961792. Match l07_nampt_reset independent sampling of
    # K9ac and K14ac among four U. Local K16ac held by SIRT1 is unavailable.
    # K538ac CLOCK-bound promoter equivalents sample these probabilities.
    competent = modified * (k9 / (4 * U)) * (k14 / (4 * U)) * (acetyl / tail)
    return baseline * ((available + competent) / (2 * total))


class NamptExclusion(Component):
    source = (
        "R-HSA-9961792. With local H4 specified, assume half the existing "
        "unblocked allocation depends on all four acetyl marks. Compare "
        "local K16ac and free K16 at equal K538ac dimer and H3 marks. "
        "No extra acetyl transfer. Omitted H4 leaves the CRY-only gate."
    )
    template: Flow = reads_flow(U / T)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ac9: Stock = reads_amount(U)
    ac14: Stock = reads_amount(U)
    free16: Stock = reads_amount(U)
    ac16: Stock = reads_amount(U)
    attenuate = control(target=template, replace=unblocked.of(
        template.baseline, site + occupied + modified + held + primed, blocked,
        modified, ac9, ac14, free16, ac16, held + primed,
    ))


local = cell.stock(nucleus, "nampt_h4k16", U)
local_ac = cell.stock(nucleus, "nampt_h4k16ac", U)
site, occupied, modified, blocked = (
    cell.stock(nucleus, f"nampt_clock_{state}", U) for state in ("site", "bound", "k538ac", "cry")
)
held = cell.stock(nucleus, "nampt_clock_ac3_sirt1_k538ac", U)
primed = cell.stock(nucleus, "nampt_clock_ac3_sirt1", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (site, occupied, modified, blocked, held, primed, local, local_ac)}
writer = ca.ClockTransfer(occupied=occupied, modified=modified, substrate=ca.donor,
                          product=ca.coa).named("nampt_clock_transfer")
parts: tuple[Component, ...] = (
    ca.ClockSite(reader=c.clock_bmal1, free=site, bound=occupied).named("nampt_clock_binding"),
    writer,
    ca.ClockRepression(reader=c.cry, free=modified, bound=blocked).named("nampt_clock_cry"),
    ca.ClockReset(enzyme=s.sirt1, modified=modified, available=occupied, cofactor=s.nad,
                  released=s.nicotinamide, acetyl_product=s.acetyl_adpr).named("nampt_clock_reset"),
    RemodelerAccess(pool=occupied).named("nampt_clock_access"),
    RemodelerAccess(pool=modified).named("nampt_clock_ac_access"),
    NamptExclusion(template=allocation.transcribe, site=site, occupied=occupied,
                   modified=modified, blocked=blocked, held=held, primed=primed,
                   ac9=k9_ac, ac14=k14_ac, free16=local, ac16=local_ac),
)
