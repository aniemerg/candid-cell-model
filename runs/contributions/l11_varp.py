"""Compare available talin sites and CORVET delivery after a
GDP-RAB21 pulse. Count captured as one GTP-Rab and one integrin.
Keep the existing ARF5 branch. Track bound guanine nucleotides
with soluble forms and return one phosphate at each hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_vps8 import early
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntegrinExchange(Component):
    source = (
        "R-HSA-8876837 PMID 16525121 VARP/ANKRD27 early endosomal "
        "RAB21 exchange. PMID 21768288 supports integrin recruitment "
        "and displacement before recycling. Assume a rapidly accessible "
        "membrane Rab cohort after GDI release. Model productive capture "
        "of free alpha5-beta1 by GTP-Rab without asserting nucleotide "
        "specificity of binding. Lump displacement and GAP reset at "
        "entry. Borrow BLOC3 unit exchange and basal 0.25/T hydrolysis, "
        "ARF5 0.5/T unit capture and 1 T delivery. Share above two "
        "pools/T. Buffer water and protons."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    activate = cycle(rate=exchange * gef * resting * gtp,
                     per_cycle=[move(1, resting, active), move(1, gtp, gdp)], publish_extent=True)
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, resting), form(1, pi)])
    recruit = cycle(rate=capture * active * tail, per_cycle=[move(1, tail, captured), spend(1, active)])
    enter = cycle(rate=transit * captured,
                  per_cycle=[move(1, captured, early), form(1, resting), form(1, pi)], publish_extent=True)


gef, resting, active, captured = (
    cell.stock(cytosol, label, U) for label in
    ("endosomal_varp", "rab21_gdp", "rab21_gtp", "rab21_gtp_alpha5_beta1")
)
parts: tuple[Component, ...] = (
    IntegrinExchange(gef=gef, resting=resting, active=active, captured=captured, tail=tail,
                     early=early, gtp=gtp, gdp=gdp, pi=phosphate_c),
    synthesis(gef, 0 * U / T, source="Optional endosome-localized GEF cohort."),
    degradation(gef, 0.1 / T, source="Borrow IQSEC1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, resting, active, captured)}
