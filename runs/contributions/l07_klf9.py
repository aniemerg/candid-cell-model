"""Two CDH1 GT boxes share one promoter and one RNA output budget.

R-HSA-9764866, PMID 34354866 Fig 3, human cell reporter data implicate
GT boxes 1 and 3. Assume independent equivalent occupancy in an optional
epithelial cohort. The first KLF9 reserves the shared promoter, a second
occupies the remaining box. Count each occupied promoter once and KLF9
twice in the double state. No claim that both sites must be occupied.

Each occupied box adds half the basal promoter weight. Thus double
occupancy recovers the existing FOXA2 twofold ceiling. Include basal
output once for either bound state, feeding the same CDH1 transcript.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Klf9Boxes(Component):
    source = "Q13886. Borrow per-box ZEB2 encounter and release rates with statistical multiplicities."
    free: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(0.5, nonnegative=True)
    first = cycle(rate=2 * k * free * ac.recruitable.of(vacant, opened, closed),
                  per_cycle=[spend(1, free), spend(1, vacant), form(1, single)])
    second = cycle(rate=k * free * ac.recruitable.of(single, opened, closed),
                   per_cycle=[spend(1, free), spend(1, single), form(1, double)])
    partial = cycle(rate=2 * off * double,
                    per_cycle=[spend(1, double), form(1, single), form(1, free)])
    release = cycle(rate=off * single,
                    per_cycle=[spend(1, single), form(1, vacant), form(1, free)])
    _weight = (1 + gain) * single + (1 + 2 * gain) * double
    output = flow(source=external("implicit_nucleotides"), target=message,
                  rate=ac.elongation.turnover * pol * ac.recruitable.of(_weight, opened, closed)
                  / (actb + aldh2 + 1 * U), publish_total=True)


factor = cell.stock(nucleus, "free_klf9", U)
single = cell.stock(nucleus, "cdh1_one_klf9", U)
double = cell.stock(nucleus, "cdh1_two_klf9", U)
parts: tuple[Component, ...] = (
    Klf9Boxes(free=factor, vacant=cdh.vacant, single=single, double=double, opened=ac.opened,
              closed=ac.closed, pol=ac.productive, actb=tx.actb_available,
              aldh2=tx.aldh2_available, message=cdh.rna),
    RemodelerAccess(pool=factor).named("klf9_access"),
    RemodelerAccess(pool=single).named("cdh1_single_klf9_access"),
    synthesis(factor, 0 * U / T, source="Optional epithelial pulse."),
    degradation(factor, 0.1 / T, source="Borrow KLF4 free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, single: 0 * U, double: 0 * U}
