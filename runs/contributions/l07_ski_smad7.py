"""SKI gates basal SMAD7 production on the same SBE used for induction.

P12755 PMID 15128733 supports basal repression of endogenous SMAD7
via SKI and SMAD4. PMID 10753944 supports SMAD3 and SMAD4 dependence
of human promoter induction. Assume one mutually exclusive footprint
in a permissive cell. Pool SMAD4 import and export with SKI pairing,
and treat one SMAD4 as sufficient per effective SKI contact. Resolve
neither additional corepressors nor direct SKI recognition of DNA.

With a small promoter cohort (0.001 U), vary SKI at fixed SMAD4 and
TGFBR1 input. Follow SMAD7 inhibition of TGFBR1 and SERPINE1 occupancy.
Count one SMAD4 in each repressor and inducer, one SKI in each repressor,
one site across vacant, induced and blocked states. AXIN1 and USP26
already handle cytosolic SMAD7 turnover and rescue.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad import smad4
from runs.contributions.l07_smad7_pai import trimer, smad7
from runs.contributions.l09_ark2c import ski
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SkiSmadFour(BAF45Binding):
    source = "Borrow ARK2C branch 1/(U T) capture and 2 T residence including nuclear exchange."


class InhibitorSite(PromoterBinding):
    source = "Assume SERPINE1 1/(U T) accessible binding and 2 T dwell for either regulator."


class SmadSevenTemplate(Component):
    source = (
        "Assume vacant site has one tenth the weight of induced to allow "
        "basal feedback. Borrow MNT background allocation and rapid export."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    induced: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * (0.1 * basal + induced) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


pair, vacant, blocked, induced = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "ski_smad4", "smad7_sbe", "smad7_ski_smad4", "smad7_smad3_smad4",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "smad7_mrna", "smad7_inactive_mrna", "smad7_ribosomes",
))
parts: tuple[Component, ...] = (
    SkiSmadFour(scaffold=ski, partner=smad4, assembled=pair),
    *(InhibitorSite(free=x, vacant=vacant, bound=y, opened=ac.opened, closed=ac.closed)
      .named(f"smad7_sbe_contact_{i}") for i, (x, y) in enumerate(((pair, blocked), (trimer, induced)))),
    RemodelerAccess(pool=pair).named("ski_smad4_access"),
    RemodelerAccess(pool=vacant).named("smad7_sbe_access"),
    SmadSevenTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      basal=vacant, induced=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("smad7_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=smad7).named("translate_smad7"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
