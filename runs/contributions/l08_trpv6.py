"""Q9H1D0 RHEA:29671. PMC3581402 compares CaM and PIP2
regulation of human TRPV6. Use the shared exchangeable CaM cohort
and separate intestinal lumen from the PMCA1 bath. Compare bath
delivery and pump ATP use across matched luminal pulses at varying
apical channel abundance. One CaM with four Ca is held per blocked
tetramer. Include that calcium and other intracellular buffers when
counting lumen, cytosol and bath. No channel renewal in this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_trpv5 import Trpv5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntestinalEntry(Trpv5):
    source = (
        "Borrow TRPV5 effective CaM association 1/(U² T), release "
        "0.5/T and permeability 1/(U T) during sustained inward drive. "
        "Assume independent PIP2 permission at 0.5 U midpoint, without "
        "explicit lipid displacement or direct Ca block."
    )


surface = cell.stock(cytosol, "apical_trpv6", U)
blocked = cell.stock(cytosol, "apical_trpv6_ca4_cam", U)
lumen = cell.stock(cytosol, "intestinal_lumen_calcium", U)
route = IntestinalEntry(available=surface, blocked=blocked, lipid=pip2, cam=repaired,
                        outside=lumen, inside=calcium)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {surface: 0 * U, blocked: 0 * U, lumen: 0 * U}
