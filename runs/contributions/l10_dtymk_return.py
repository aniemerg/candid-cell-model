"""At equal dTDP, compare high and low ADP availability. Reverse
DTYMK can restore dTMP at the expense of NDPK supply, returning ATP.
Count one thymidylate and one adenylate on either side. Leave forward
DTYMK, site supply and site loss with l01_dctd.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dtymk
from runs.contributions.l01_mthfr import dtmp
from runs.contributions.l10_exchange import adp_c, atp_c


class ReverseThymidylateKinase(Component):
    source = (
        "Human-GEM MAR04637, P23919 RHEA:13520. Human TMPK complexes "
        "PMID 10873853 support coupled transfer. Assume buffered Mg "
        "and unit equilibrium ratio by matching l01_dctd dilute forward "
        "coefficient. Retain illustrative 1 U initial enzyme. Hepatocyte "
        "325000 copies/cell PMID 35579278 includes unknown inactive fraction."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * sites * donor * acceptor,
        per_cycle=[move(1, donor, released), move(1, acceptor, product)], publish_extent=True,
    )


reverse = ReverseThymidylateKinase(
    sites=dtymk, donor=dtdp, released=dtmp, acceptor=adp_c, product=atp_c,
)
parts: tuple[Component, ...] = (reverse,)
start: dict[Stock, Quantity] = {}
