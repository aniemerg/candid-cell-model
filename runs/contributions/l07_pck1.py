"""PCK1 competes with MDH1 for cytosolic oxaloacetate after priming.

R-HSA-9944714 and PMID 29042441. Reuse the conditional hepatic
TCF19, H3K4me3 and CHD4 occupancy model of FBP1. Assume the remaining
expressed enzyme is in the low-glucose PEP-producing form (PMID
30193097). Compare persistence after differing prior promoter inputs.
Do not apply this direction to an acetylated high-glucose cohort.
Hepatocyte core totals do not specify promoter occupancy.

Use 0.001 U PCK1 sites and 0.1 U/T optional supply. Compare equal
incoming ACLY flux with and without competing FBP1 sites. Follow
MDH1 turnover, GTP partition and PEP available to pyruvate kinase.
One occupied site holds a reader and one trimethyl tail. Only the
blocked state retains NuRD. Per turnover one GTP becomes GDP and
four substrate carbons appear as three in PEP and one in CO2.
"""
from cellmodel import Component, Flow, Quantity, control, reads_flow, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import l07_tcf19 as h
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_acly import oaa
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_pyruvate import pep
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class PckSupply(Component):
    source = (
        "PMIDs 29042441 and 11557972. Retain the FBP1 repression rule. "
        "Assume a twofold maximum for the PGC-1alpha-dependent increment "
        "with 1 U half response, limited to available regulated sites."
    )
    supply: Flow = reads_flow(U / T)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    _open = free + neutral + occupied + 0.0001 * U
    _extra = (free + neutral) * coactivator / (1 * U + coactivator)
    repress = control(target=supply, replace=supply.baseline * (_open + _extra) / (_open + blocked + silenced))


class PepFormation(Component):
    source = (
        "P35558, PMID 30193097. Assume saturating metal ions, buffered "
        "protons and negligible reverse flux at low products. Borrow "
        "FBP1 0.5/T capacity with 1 U midpoints. No conversion of "
        "cell-derived turnover in seconds to T or kinase assay Km."
    )
    enzyme: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    pep: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=turnover * enzyme * oaa / (1 * U + oaa) * gtp / (1 * U + gtp),
                     per_cycle=[move(1, oaa, pep), move(1, gtp, gdp), form(1, gas)],
                     publish_extent=True)


vacant, held, bound = (
    cell.stock(nucleus, "pck1_" + key, U)
    for key in ("vacant", "tcf19_k4me3", "tcf19_k4me3_nurd")
)
# Both ZNF692 states bind, only the S470-marked state represses.
neutral = cell.stock(nucleus, "pck1_znf692", U)
silenced = cell.stock(nucleus, "pck1_znf692_ps470", U)
competent = cell.stock(nucleus, "hepatic_sr_unmarked_ppargc1a", U)
active = cell.stock(cytosol, "active_cataplerotic_pck1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, held, bound, active, competent, neutral, silenced)}
supply = pt.synthesis(active, 0 * U / T, source="Optional hepatic delivery of active PCK1.")
parts: tuple[Component, ...] = (
    h.HepaticReader(reader=h.factor, free=vacant, mark=h.me3, occupied=held).named("pck1_reader"),
    h.HepaticContact(reader=h.assembled, free=held, bound=bound).named("pck1_nurd"),
    PckSupply(supply=supply.produce, free=vacant, occupied=held, blocked=bound, coactivator=competent,
              neutral=neutral, silenced=silenced),
    Deacetylation(catalyst=bound, substrate=acetylated, recovered=unmarked).named("pck1_nurd_erase"),
    RemodelerAccess(pool=held).named("pck1_tcf19_access"),
    RemodelerAccess(pool=oaa).named("cytosolic_oxaloacetate_access"),
    PepFormation(enzyme=active, oaa=oaa, pep=pep, gtp=gtp, gdp=gdp, gas=gas),
    supply, pt.degradation(active, 0.1 / T, source="Borrow FBP1 mean active lifetime of 10 T."),
)
