"""At equal dTDP, compare high and low ADP availability. Reverse
DTYMK can restore dTMP at the expense of NDPK supply, returning ATP.
Count one thymidylate and one adenylate on either side. Leave forward
DTYMK, site supply and site loss with l01_dctd.

R-HSA-73635 and R-HSA-75126 additions. dTTP slows both directions by
the same factor, and dATP serves the cytosolic sites as a second donor.
With dATP, one dTMP and one dATP give one dTDP and one dADP, and back.
A dATP pulse can then raise dTDP for NDPK while lowering the dATP that
holds RNR inactive in l02_rrm1. Implemented and parse-checked only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp, dtymk
from runs.contributions.l01_mthfr import dtmp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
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


class FeedbackTransfer(Component):
    source = (
        "P23919. Lee and Cheng 1977 (PMID 18469): dTTP competes with "
        "both substrates, measured Ki 0.75 mM, and ATP and dATP are the "
        "better donors, with lower Km and higher Vmax than GTP and "
        "dGTP. A competitive inhibitor slows both directions alike, so "
        "this class repeats the l01_dctd term 1/(1 + dTTP/7.5 U) at the "
        "borrowed 100 micromolar per U. "
        "Borrowed: 0.5/(U² T) for the dATP pair in both directions, "
        "the half-as-effective choice of l10_nuclear_dtymk. The 1977 "
        "abstract gives no ATP to dATP ratio. Dilute substrates, "
        "buffered Mg. The nuclear sites keep the law without feedback."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    half_inhibition = parameter(7.5 * U, within=(0.001, 1000))
    transfer = cycle(
        rate=activity * sites * donor * acceptor / (1 + inhibitor / half_inhibition),
        per_cycle=[move(1, donor, released), move(1, acceptor, product)], publish_extent=True,
    )


# The explicit name is the default name the earlier class gave this instance.
reverse = FeedbackTransfer(
    sites=dtymk, donor=dtdp, released=dtmp, acceptor=adp_c, product=atp_c, inhibitor=dttp,
).named("reversethymidylatekinase")
parts: tuple[Component, ...] = (
    reverse,
    FeedbackTransfer(sites=dtymk, donor=datp, released=dadp, acceptor=dtmp, product=dtdp,
                     inhibitor=dttp, activity=0.5 / (U * U * T)).named("l10_dtymk_datp_forward"),
    FeedbackTransfer(sites=dtymk, donor=dtdp, released=dtmp, acceptor=dadp, product=datp,
                     inhibitor=dttp, activity=0.5 / (U * U * T)).named("l10_dtymk_dadp_reverse"),
)
start: dict[Stock, Quantity] = {}
