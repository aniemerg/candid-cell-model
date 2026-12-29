"""At fixed nectin-3 and long afadin, compare a short isoform pulse.

Only long afadin links these sites to F-actin. Track the occupied ACTB
equivalent inside the tether, unavailable for adducin and IPP engagement
until release. Count tether toward long afadin and nectin totals as well.
This optional coexpression scenario excludes free cytosolic afadin
attachment and imposes no change on cadherin production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AfadinChoice(Component):
    source = (
        "R-HSA-433725. PMID 29431241 supports nectin localization and "
        "F-actin engagement by long afadin. PMID 25263091 supports short "
        "isoform preference and absence of its actin-binding domain. "
        "Assume 1:1 nectin-3 tail binding with a twofold short dwell "
        "advantage, one accessible polymer unit per tether, and reverse "
        "order of dissociation. Borrow l12_kindlin attachment scales."
    )
    tail: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    linkable: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    tails = share(tail, capacity=ceiling * tail, grant=proportional)
    sites = share(linkable, capacity=ceiling * linkable, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off_long = parameter(1 / T, nonnegative=True)
    off_short = parameter(0.5 / T, nonnegative=True)
    attach = parameter(1 / (U * T), nonnegative=True)
    detach = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=binding * tail * long,
                    per_cycle=[spend(1, tail), spend(1, long), form(1, linkable)])
    leave = cycle(rate=off_long * linkable,
                  per_cycle=[spend(1, linkable), form(1, tail), form(1, long)])
    compete = cycle(rate=binding * tail * short,
                    per_cycle=[spend(1, tail), spend(1, short), form(1, occupied)])
    release = cycle(rate=off_short * occupied,
                    per_cycle=[spend(1, occupied), form(1, tail), form(1, short)])
    anchor = cycle(rate=attach * linkable * polymer,
                   per_cycle=[spend(1, linkable), spend(1, polymer), form(1, tether)], publish_extent=True)
    return_site = cycle(rate=detach * tether,
                        per_cycle=[spend(1, tether), form(1, linkable), form(1, polymer)])


tail, long, short, linkable, occupied, tether = (
    cell.stock(cytosol, name, U) for name in (
        "nectin3_tail", "long_afadin", "short_afadin", "nectin3_long_afadin",
        "nectin3_short_afadin", "nectin3_long_afadin_actb",
    )
)
route = AfadinChoice(tail=tail, long=long, short=short, linkable=linkable,
                     occupied=occupied, polymer=filament, tether=tether)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, long, short, linkable, occupied, tether)}
