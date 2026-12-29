"""Compare MDH2 mRNA localization after a GAPVD1 cargo pulse. Count
loaded early endosomes in the existing early plus peripheral plus central
balance. Return RNA and FERRY as Rab5 identity is lost. No stimulation
of translation or alteration of intrinsic maturation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l08_mcc as m
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FerryLocalization(Component):
    source = (
        "PMIDs 37267905 and 37267906 human FERRY, Fy2/PPP1R21 Rab5 "
        "recognition and MDH2 RNA binding. Count preassembled competent "
        "complexes, one effective RNA slot per Rab5-positive patch. Assume "
        "unit capture at 1 U inputs and 2 T residence. Reproduce MCC "
        "exchange and conversion on occupied patches. Assume 2/T access."
    )
    early: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(early, capacity=ceiling * early, grant=proportional)
    rab_access = share(inactive, capacity=ceiling * inactive, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * early * complexed * message,
                 per_cycle=[move(1, early, localized), spend(1, complexed), spend(1, message)])
    detach = cycle(rate=release * localized,
                   per_cycle=[move(1, localized, early), form(1, complexed), form(1, message)])
    exchange = flow(source=inactive, target=active, rate=m.conversion.activity * gef * localized * inactive)
    depart = cycle(rate=m.conversion.progression * active * localized,
                   per_cycle=[move(1, localized, late), form(1, complexed), form(1, message)],
                   publish_extent=True)


ferry = cell.stock(cytosol, "ppp1r21_ferry", U)
message = cell.stock(cytosol, "mdh2_mrna", U)
localized = cell.stock(cytosol, "early_ferry_mdh2_mrna", U)
parts: tuple[Component, ...] = (
    FerryLocalization(early=m.early, complexed=ferry, message=message, localized=localized,
                      late=m.peripheral, gef=m.mcc, inactive=m.gdp, active=m.gtp),
)
start: dict[Stock, Quantity] = {ferry: 0 * U, message: 0 * U, localized: 0 * U}
