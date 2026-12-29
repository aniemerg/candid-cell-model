"""Q8NC24. RELL2 as an OXSR1 substrate that can feed MKK6 and p38.

PMID 16389068 (Cusick 2006, in vitro coimmunoprecipitation and
kinase assay): OSR1 interacts with RELT, RELL1 and RELL2 and
phosphorylates each. The three colocalize at the plasma membrane.
PMID 28688764 (Moua 2017, HEK-293, overexpression): RELL1 or RELL2
activates the p38 pathway, and dominant-negative OSR1 or
dominant-negative TRAF2 blocks it. The abstracts give no sites,
stoichiometry or rates and identify no MAP3K.

Physical step. A supplied surface RELL2 cohort docks WNK-primed
active OXSR1, holding it away from NCC and NKCC marking, and
receives one phosphate from ATP. Phospho-RELL2 reversibly takes one
active TRAF2 from the pool shared with MLST8 marking. That complex,
retained, converts resting MKK6 to active MKK6 with two ATP, and
the existing MKK6 step of l10_map3k3 restores active p38 for KHSRP.

Assumed: the order OXSR1 phosphorylation, TRAF2 contact, MKK6. The
evidence shows only that both are required. The MKK6 coefficient
absorbs the unidentified kinase between TRAF2 and MKK6. No direct
TRAF2 binding has been shown. The reported cell death is not
represented. The effect is conditional. Supply is zero by default
because the activation is reported for overexpressed protein, and it
also needs active OXSR1 from l05_wnk1. Compare active p38, NKCC
marking and free TRAF2 at matched OXSR1 as the RELL2 cohort varies.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_wnk1 import kinase
from runs.contributions.l09_traf2 import traf2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_map3k3 import mkk6, six
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rell2Relay(Component):
    source = (
        "PMID 16389068 and 28688764. Assumed throughout: 1/(U T) "
        "encounters and 2 T residence for both contacts, one phosphate "
        "per RELL2 at 1/(U T) with ATP, first-order removal at 0.25/T "
        "standing for an unidentified phosphatase, and MKK6 conversion "
        "at the MEKK3 dilute scale 0.5/(U2 T) with its two ATP. OXSR1 "
        "and the TRAF2 complex are retained as catalysts."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    relay = parameter(0.5 / (U * U * T), nonnegative=True)
    dock = cycle(rate=encounter * kinase * receptor,
                 per_cycle=[move(1, receptor, docked), spend(1, kinase)])
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, receptor), form(1, kinase)])
    phosphorylate = cycle(rate=transfer * docked * atp,
                          per_cycle=[move(1, docked, marked), form(1, kinase),
                                     move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, receptor), form(1, pi)])
    recruit = cycle(rate=encounter * marked * adaptor,
                    per_cycle=[move(1, marked, signal), spend(1, adaptor)])
    part = cycle(rate=off * signal,
                 per_cycle=[move(1, signal, marked), form(1, adaptor)])
    activate = cycle(rate=relay * signal * resting * atp,
                     per_cycle=[move(1, resting, active), move(2, atp, adp)],
                     publish_extent=True)


rell2, docked, marked, signal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_rell2", "surface_rell2_oxsr1", "surface_phospho_rell2", "phospho_rell2_traf2",
))
parts: tuple[Component, ...] = (
    synthesis(rell2, 0 * U / T, source="Optional RELL2 cohort. Reported effects use overexpression."),
    degradation(rell2, 0.05 / T, source="Assume a 20 T lifetime for the free unmarked form."),
    *(Access(pool=s).named("l02b_" + label) for s, label in (
        (rell2, "surface_rell2_access"), (docked, "rell2_oxsr1_access"),
        (marked, "phospho_rell2_access"),
    )),
    Rell2Relay(kinase=kinase, receptor=rell2, docked=docked, marked=marked, adaptor=traf2,
               signal=signal, resting=six, active=mkk6, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l02b_rell2_relay"),
)
# Docked holds one RELL2 and one active OXSR1. Marked and signal each
# hold one RELL2 phosphate. Signal also holds one TRAF2. Each active
# MKK6 made here carries two phosphates as in l10_map3k3.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
