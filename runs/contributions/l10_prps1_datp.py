"""R-HSA-111215. PRPS1 takes the diphosphoryl group from dATP.

At matched ribose 5-phosphate compare PRPP made per ATP with a dATP
pulse present, and follow dATP left for RNR feedback in l02_rrm1 and
dAMP offered to AK1 and NT5C. The dATP route releases dAMP where the
ATP route in l01_rbks releases AMP. One R5P and one dATP give one PRPP
and one dAMP. Both donors use the same competent PRPS1 sites and the
same R5P. Cellular dATP is normally far below ATP, so this branch is
minor unless dATP is raised. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_rbks import prps1
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_adprm import r5p
from runs.contributions.l10_ak1 import damp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_nampt import prpp


class DeoxyDonorActivation(Component):
    source = (
        "Reactome R-HSA-111215, P60891. Fox and Kelley 1971 J Biol Chem "
        "246:5739 (PMID 4328836), purified human erythrocyte enzyme, as "
        "summarized by Reactome and Hove-Jensen et al. 2016 (PMID "
        "28031352): ATP and dATP both serve well in vitro. The extent in "
        "cells is unclear because dATP is low. "
        "Borrowed: the l01_rbks dilute 1/(U² T) coefficient and its 1 U "
        "phosphate half-response, so the two donors are equivalent per "
        "unit amount. No relative rate is taken from the paper. "
        "Assumed: phosphate read and not consumed, buffered Mg and "
        "protons, no nucleotide feedback, and no exclusion between "
        "donors in the dilute limit. ADP-held and S180-marked sites of "
        "l10_rpia and l06_prps1_s180 are outside the competent pool."
    )
    synthetase: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activation = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activation * synthetase * pentose * donor * pi / (half + pi),
        per_cycle=[move(1, pentose, product), move(1, donor, spent)], publish_extent=True,
    )


route = DeoxyDonorActivation(
    synthetase=prps1, pentose=r5p, product=prpp, pi=phosphate_c, donor=datp, spent=damp,
).named("l10_prps1_datp_donor")
# PRPS1 supply and loss stay in l01_rbks. No new stock is declared here.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
