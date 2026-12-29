"""R-HSA-9944456. CHD8 can capture WDR5 during WRAD exchange.

PMID 18378692, coimmunoprecipitation and pulldown support WDR5
association. PMIDs 16878130 and 15960975 motivate a competing MLL1
context. Do not place CHD8 in an intact methyltransferase. Assume
dissociation followed by rapid capture and collapse intervening free
WDR5 into a reversible exchange. RBBP5, ASH2L and DPY30 stay together
as one RAD equivalent. The direct transfer rate is unknown.

At equal initial KMT2A compare CHD8 pulses. Capture reduces K4 writing
and leaves less CHD8 for CTCF and long-linker binding. Include occupied
in total WDR5 and CHD8. Include released RAD separately in its own
balance. Recovery needs both RAD and available WRAD-free KMT2A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_chd8 import chd8
from runs.contributions.l07_kmt2b import free_a, kmt2a
from runs.nuclear_inventory import cell, nucleus


class WdrExchange(Component):
    source = "Assume 1 T exchange in either direction at 1 U each partner as for KMT2B."
    original: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rad: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(1 / (U * U * T), nonnegative=True)
    partition = cycle(rate=capture * original * motor,
                      per_cycle=[spend(1, original), spend(1, motor), form(1, occupied),
                                 form(1, released), form(1, rad)], publish_extent=True)
    recover = cycle(rate=return_rate * occupied * released * rad,
                    per_cycle=[form(1, original), form(1, motor), spend(1, occupied),
                               spend(1, released), spend(1, rad)])


bound = cell.stock(nucleus, "chd8_wdr5", U)
rad = cell.stock(nucleus, "free_rbbp5_ash2l_dpy30_sets", U)
parts: tuple[Component, ...] = (
    WdrExchange(original=kmt2a, motor=chd8, occupied=bound, released=free_a, rad=rad),
)
start: dict[Stock, Quantity] = {bound: 0 * U, rad: 0 * U}
