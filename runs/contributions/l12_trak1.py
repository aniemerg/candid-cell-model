"""Q9UPV9. PMID 18675823 reports TRAK1 association with Hrs and
a trafficking block at both low and high TRAK1. Restrict to the
limiting-adaptor regime, without extrapolating to excess protein.
Use l09_epsin_egfr cargo already marked by c-Cbl. Assume uncoating
and pit reuse rapid, retaining membrane adaptors as one assembly.

Compare Hrs access for CDH1 and lysosomal EGFR arrival as TRAK1
increases from zero. Count bound once in Hrs, TRAK1 and receptor
totals. Hrs release now leaves cargo for the ESCRT-I step of
l09_vps28_egfr, which is where luminal arrival is decided. Retain one phosphotyrosine and the ubiquitin package in the
residual ledger. Release one tracer leucine as in l09_cdh1_lysosome.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_cdh1_lysosome import hrs, protease, lumen
from runs.contributions.l09_epsin_egfr import bound as selected, competent
from runs.contributions.l09_serpinb13 import loaded, idle, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalTransit(Component):
    source = __doc__
    selected: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    hrs: Stock = reads_amount(U)
    trak: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    sorted_cargo: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    # Borrow one dynamin GTP equivalent per uptake with unit hazard.
    # Split 2 T CDH1 sorting into equal capture and transfer intervals
    # at unit partners and use the same low-load proteolysis law.
    uptake = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=uptake * selected * dynamin,
                  per_cycle=[move(1, selected, early), form(1, empty), move(1, dynamin, idle),
                             form(1, gdp), form(1, pi)])
    sort = cycle(rate=capture * early * hrs * trak,
                 per_cycle=[move(1, early, bound), spend(1, hrs), spend(1, trak)])
    deliver = cycle(rate=transit * bound, publish_extent=True,
                    per_cycle=[move(1, bound, sorted_cargo), form(1, hrs), form(1, trak)])
    digest = cycle(rate=cleavage * late * enzyme,
                   per_cycle=[move(1, late, remnants), form(1, leucine)], publish_extent=True)


trak = cell.stock(cytosol, "endosomal_trak1", U)
early = cell.stock(cytosol, "early_endosomal_ub_egfr", U)
bound = cell.stock(cytosol, "hrs_trak1_ub_egfr", U)
# Hrs passes cargo to ESCRT-I here. l09_vps28_egfr carries it into the lumen.
sorted_cargo = cell.stock(cytosol, "hrs_sorted_ub_egfr", U)
late = cell.stock(lysosome, "luminal_ub_egfr", U)
remnants = cell.stock(lysosome, "ub_egfr_residual_equivalents", U)
parts: tuple[Component, ...] = (
    Access(pool=selected).named("egfr_scission_access"),
    Access(pool=hrs).named("endosomal_hrs_access"),
    EndosomalTransit(selected=selected, empty=competent, dynamin=loaded, idle=idle,
                     gdp=gdp, pi=phosphate_c, early=early, hrs=hrs, trak=trak, bound=bound,
                     sorted_cargo=sorted_cargo, late=late, enzyme=protease, remnants=remnants, leucine=lumen),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (trak, early, bound, sorted_cargo, late, remnants)}
