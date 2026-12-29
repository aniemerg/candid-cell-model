"""Hepatic HNF4A can intercept the PER2 CLOCK footprint before loading.

P41235 PMC6310821 reports association with CLOCK-BMAL1 and reduced
Per2 reporter activation in HEK293T cells. Use the reporter effect
to set direction only. In an HNF4A-positive hepatic context test
one DNA-competent homodimer temporarily excluding KMT2A and CREBBP
capture on the already occupied tandem site. This is an effective
mechanism, without evidence of direct steric competition or a
measurement of stoichiometry. Do not generalize to NPAS2 or F7.

At equal total HNF4A vary AMPK and compare the pre-feedback PER2
transcription pulse and F7 output. Dimer loss can relieve PER2
inhibition while impairing F7 activation. Count one promoter unit,
two CLOCK-BMAL1 dimers and two HNF4A chains per silent state. No
second repression multiplier or change to CRY and PER turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_hnf4a import dimer
from runs.contributions.l07_per2 import clock
from runs.nuclear_inventory import cell, nucleus


class HnfTransrepression(BAF45Binding):
    source = "PMC6310821. Match F7 HNF4A encounter at 1/(U T) and 2 T residence."


silent = cell.stock(nucleus, "per2_two_clock_bmal1_hnf4a", U)
parts: tuple[Component, ...] = (
    HnfTransrepression(scaffold=clock, partner=dimer, assembled=silent),
)
start: dict[Stock, Quantity] = {silent: 0 * U}
