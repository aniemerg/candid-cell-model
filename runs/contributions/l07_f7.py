"""Alternative hepatic BMAL1 dimers share one F7 promoter weight.

R-HSA-5663127. PMID 18316400 mouse liver and reporter data support
overlapping CLOCK and NPAS2 inputs with comparable fourfold reporter
activation. Assume equal occupancy kinetics and full induction per
occupied unit. Collapse the E-boxes to one functional footprint and
reserve 0.001 U residual transcription weight. Restrict to an active
phase with low PER and CRY. No new dimer phosphorylation.

At equal total pairs vary CLOCK versus NPAS2. Follow competing PER2
occupancy and ER GDP-fucose available to other cargo. Each contact
retains its own dimer. One targeted chain per completion and one
signal per Sec61 release. Assume rapid EGF domain folding. One GDP
per modified chain. Stop at the ER glycoform without inferring Fringe
acceptance, further maturation, secretion or protease activity.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr, l05_preprogip as er, l02_pofut1 as fuc
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_npas2 import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class F7Contact(PromoterBinding):
    source = "PMID 18316400. Borrow 1/(U T) accessible capture and 2 T dwell for both dimers."


class F7Transcript(Component):
    source = "PMID 18316400. Assume quarter basal weight from reporter ratio and rapid export."
    vacant: Stock = reads_amount(U)
    clock: Stock = reads_amount(U)
    npas: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    basal = parameter(0.25, within=(0, 1))
    transcript = flow(source=external("implicit_nucleotides"), target=message,
                      rate=ac.elongation.turnover * pol * (clock + npas + basal * vacant)
                      / (1 * U + actb + aldh2), publish_total=True)


class F7Transit(er.GipSignalRemoval):
    source = "Borrow preproGIP Sec61 capture and SPC processing at 1/T and 1 U midpoint."


class F7Fucose(fuc.EGFFucosylation):
    source = "PMID 11524432. Use shared POFUT1 6 and 4 µM domain and donor scales at 10 µM/U."


vacant, clock, npas = (cell.stock(nucleus, "f7_" + x, U) for x in ("vacant", "clock", "npas2"))
stocks = tuple(cell.stock(cytosol, "f7_" + x, U) for x in (
    "mrna", "inactive_mrna", "ribosomes", "targeted", "sec61", "signal", "er", "er_o_fucose",
))
message, inactive, engaged, cargo, occupied, signal, processed, modified = stocks
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, clock, npas, *stocks)}
parts: tuple[Component, ...] = (
    *(F7Contact(free=x, vacant=vacant, bound=y, opened=ac.opened, closed=ac.closed).named(label)
      for x, y, label in ((clock_bmal1, clock, "f7_clock_binding"), (pair, npas, "f7_npas_binding"))),
    RemodelerAccess(pool=vacant).named("f7_promoter_access"),
    F7Transcript(vacant=vacant, clock=clock, npas=npas, pol=ac.productive,
                 actb=tx.actb_available, aldh2=tx.aldh2_available, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("f7_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_f7"),
    F7Transit(cargo=cargo, channel=er.site, occupied=occupied, enzyme=er.active,
              processed=processed, signal=signal),
    F7Fucose(active=fuc.active, repeat=processed, donor=fuc.lumen, modified=modified, released=fuc.gdp),
)
