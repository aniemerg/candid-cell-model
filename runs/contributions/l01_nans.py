"""A ManNAc-6-P pulse competes with ATP regeneration for PEP.

One phosphate leaves at condensation and the other at hydrolysis. Count
the precursor cohort across ManNAc-6-P, Neu5Ac-9-P and free Neu5Ac.
CMP activation, Golgi entry and transfer to acceptors remain downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_pyruvate import pep
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SialicPrecursor(Component):
    source = (
        "Q9NR45 GO:0047444 and GO:0006055, select N-acetyl substrate. "
        "Q8TBE9 PMID 16237198 supports a distinct human phosphatase. "
        "Use sequential water-dependent steps with water buffered. "
        "Assume 1 T per stage at unit reactants and 2/T shared PEP "
        "mobilization for concurrent pyruvate kinase and NANS demands."
    )
    synthase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    condensation = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(
        rate=condensation * synthase * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, intermediate), form(1, phosphate)],
        publish_extent=True,
    )
    free = cycle(rate=hydrolysis * phosphatase * intermediate,
                 per_cycle=[spend(1, intermediate), form(1, product), form(1, phosphate)],
                 publish_extent=True)


nans = cell.stock(cytosol, "active_nans", U)
nanp = cell.stock(cytosol, "active_nanp", U)
mannac6p = cell.stock(cytosol, "mannac_6p", U)
neu9p = cell.stock(cytosol, "neu5ac_9p", U)
neu5ac = cell.stock(cytosol, "neu5ac", U)
path = SialicPrecursor(synthase=nans, phosphatase=nanp, substrate=mannac6p,
                       donor=pep, intermediate=neu9p, product=neu5ac, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    path,
    *(rule for catalyst in (nans, nanp) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {nans: 1 * U, nanp: 1 * U, mannac6p: 0 * U, neu9p: 0 * U, neu5ac: 0 * U}
