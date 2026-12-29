"""Connect TGFBR1 signaling and nuclear SMAD7 to SERPINE1 secretion.

O15105 PMID 17438144 supports SMAD7 occupancy and disruption of
SMAD-DNA assembly at PAI-1. PMID 9606191 identifies SMAD3 and SMAD4
binding on the human promoter. Collapse the three elements to a single
effective footprint. Share the existing SERPINE1 transcription slot
with CLOCK as an allocation limit, without claiming steric overlap.
Use only in a TGF-responsive context with permissive cofactors.

Compare nuclear residence at fixed total SMAD7. Entry relieves
cytosolic receptor inhibition while opposing nuclear activation.
Follow SERPINE1 RNA, secretory channel use and vitronectin capture.
Each productive site holds two SMAD3, four phosphates and one SMAD4.
Count one SMAD7 per excluded footprint. No extra protein synthesis
or second promoter weight. Ignore SMAD3 reset during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_serpine1 as pai, l10_tgfbr1 as receptor
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_tgfb1i1 import smad7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SmadThreeMark(MitfKinase):
    source = "Match SMAD2 1/(U² T) nonordered C-terminal phosphate transfers."


class SmadTraffic(Component):
    source = (
        "Borrow SMAD1 2:1 heterotrimer entry at 1/(U² T), 2 T dwell "
        "and rapid partner return. Assume free SMAD7 exchange at 0.5/T "
        "as for SMAD2, with transport machinery implicit."
    )
    dual: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    enter = cycle(rate=k * dual * dual * partner,
                  per_cycle=[spend(2, dual), spend(1, partner), form(1, complex_)])
    leave = cycle(rate=off * complex_,
                  per_cycle=[spend(1, complex_), form(2, dual), form(1, partner)])
    import_inhibitor = flow(source=inhibitor, target=local, rate=entry * inhibitor)
    return_inhibitor = flow(source=local, target=inhibitor, rate=off * local)


plain, mono, dual = (cell.stock(cytosol, key, U) for key in ("smad3", "smad3_mono_p", "smad3_dual_p"))
trimer, local, occupied, blocked = (
    cell.stock(nucleus, key, U) for key in (
        "smad3_smad4_trimer", "nuclear_smad7", "serpine1_smad3_smad4", "serpine1_smad7",
    )
)
parts: tuple[Component, ...] = (
    # SMURF2 monoubiquitination in l09_smurf2_smad3 draws on the
    # dual-phosphorylated factor beside the trimer entry below.
    RemodelerAccess(pool=dual).named("smad3_dual_p_access"),
    *(SmadThreeMark(enzyme=receptor.active, before=x, after=y, atp=receptor.atp_c,
                    adp=receptor.adp_c).named(f"smad3_mark_{i}")
      for i, (x, y) in enumerate(((plain, mono), (mono, dual)))),
    SmadTraffic(dual=dual, partner=receptor.smad4, complex_=trimer, inhibitor=smad7, local=local),
    *(pai.PaiSite(free=x, vacant=pai.vacant, bound=y, opened=ac.opened,
                  closed=ac.closed).named(f"pai_smad_{i}")
      for i, (x, y) in enumerate(((trimer, occupied), (local, blocked)))),
    pai.PaiOutput(productive=ac.productive, actb=pai.tx.actb_available, aldh2=pai.tx.aldh2_available,
                  available=occupied, message=pai.message).named("pai_smad_output"),
    *(RemodelerAccess(pool=s).named(f"pai_smad_access_{i}")
      for i, s in enumerate((trimer, local, pai.vacant, plain))),
)
# Free SMAD3 has a second draw from STUB1 docking in l09_stub1_smad3, so
# its one policy is published here with the declaration.
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, mono, dual, trimer, local, occupied, blocked)}
