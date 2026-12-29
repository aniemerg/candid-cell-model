"""An optional nuclear TERC pulse competes with SNORA13 for H/ACA
assembly. Follow free, tailed, PARN-held, exosome-held, cleared,
escort-bound and stable RNA once each. No telomerase activity inferred.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_zcchc7 import rrp6
from runs.contributions.l06_naf1 import naf1, escorted, gar1
from runs.contributions.l07_tent4b import GuideMaturation, papd5, parn, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TercTail(GuideMaturation):
    source = (
        "doi:10.1038/nsmb.3184 human hTR surveillance. Unprotected RNA "
        "can receive a short PAPD5 tail. PARN trimming returns the input "
        "form. Borrow two AMP residues per tail and unit-input hazards "
        "1/T from l07_tent4b. Ignore cytoplasmic decay in this cohort."
    )


class TercSelection(Component):
    source = (
        "PMID 27510903 NAF1 and human telomerase RNA stability. "
        "PMC6223129 two H/ACA modules per RNA, counted as one matched "
        "set as in l06_naf1. Assume protection on recruitment, followed "
        "by GAR1 exchange. EXOSC10 competes with PARN on tailed RNA. "
        "Borrow 1/(U T) encounters and 1/T clearance from l04_zcchc7. "
        "Count core RNA as fragments and release only tail AMP explicitly."
    )
    precursor: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    replacement: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    protect = cycle(rate=binding * precursor * escort,
                    per_cycle=[move(1, precursor, loaded), spend(1, escort)])
    mature = cycle(rate=binding * loaded * replacement,
                   per_cycle=[move(1, loaded, stable), spend(1, replacement), form(1, recycled)],
                   publish_extent=True)
    accept = cycle(rate=binding * nuclease * tailed,
                   per_cycle=[move(1, tailed, bound), spend(1, nuclease)])
    clear = cycle(rate=turnover * bound,
                  per_cycle=[move(1, bound, cleared), form(1, nuclease), form(2, amp)], publish_extent=True)


rna, tail, trimming, loaded, stable, bound, cleared = (
    cell.stock(nucleus, "terc_" + state, U) for state in (
        "unprotected", "oligo_a", "parn", "naf1_rnp", "haca_rnp", "exosc10", "fragments",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=escorted).named("naf1_core_access"),
    Access(pool=rna).named("terc_access"),
    Access(pool=tail).named("terc_tail_access"),
    TercTail(writer=papd5, nuclease=parn, precursor=rna, tailed=tail,
             engaged=trimming, trimmed=rna, atp=atp_c, ppi=ppi, amp=amp),
    TercSelection(precursor=rna, escort=escorted, loaded=loaded, replacement=gar1, recycled=naf1,
                  stable=stable, nuclease=rrp6, tailed=tail, bound=bound, cleared=cleared, amp=amp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rna, tail, trimming, loaded, stable, bound, cleared)}
