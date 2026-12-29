"""R-HSA-981814. ST6GALNAC2 can also act before ST3GAL1.

PMID 15466199, human enzyme expression in MKN45 cells supported
sialyl-6T formation. Use the mucin-eligible core 1 pulse. GalNAc C6
accepts the sialic acid instead of the GCNT1 branch. Keep this isomer
separate from l06_st6galnac2.mono with sialic acid on galactose.
Both the acceptor and CMP-Neu5Ac use l10_st3gal1 allocations.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dystroglycan import cmp, golgi_stock
from runs.contributions.l06_st6galnac2 import donor, enzyme
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l10_st3gal1 import core1


class MucinSixTransfer(CoreM3Step):
    source = (
        "Borrow one-site transfer stoichiometry. Match existing ST6GALNAC2 "
        "activity 1/(U² T) on the other acceptor in the dilute limit. "
        "Assume comparable accessibility within this pulse. Existing "
        "enzyme supply and turnover cover both reactions."
    )


six = golgi_stock("sialyl_6t")
parts: tuple[Component, ...] = (
    MucinSixTransfer(active=enzyme, site=core1, donor=donor, product=six, released=cmp),
)
start: dict[Stock, Quantity] = {six: 0 * U}
