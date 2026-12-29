"""Correct MAR03965 substrate handling with PDB 1Q5H and
PMC3167503. At matched UDP reduction, dUDP occupancy withdraws free
DUT from CDADC1 product and free dUDP from NDP kinase. DUT produces
dUMP through dUTP only. Include bound dUDP in pyrimidine accounting.
Assume rapid nuclear dUDP exchange, as for dUTP in l10_rnr_udp.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cdadc1 import dut
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_rnr_udp import dudp
from runs.nuclear_inventory import cell, nucleus


class DiphosphateOccupancy(Component):
    source = (
        "PMC3167503 Table 1 human DUT WT series, fluorescence "
        "Kd 12 ± 1 µM dUDP. Assume 100 µM/U as for CDADC1 and "
        "1/T dissociation. Protect bound sites from free-site "
        "turnover over this pulse. No phosphate released."
    )
    free: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kd = parameter(0.12 * U, within=(0.001, 1000))
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=release * free * nucleotide / kd,
                 per_cycle=[move(1, free, bound), spend(1, nucleotide)], publish_extent=True)
    unbind = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, free), form(1, nucleotide)], publish_extent=True)


complexed = cell.stock(nucleus, "dut_site_with_dudp", U)
parts: tuple[Component, ...] = (
    DiphosphateOccupancy(free=dut, nucleotide=dudp, bound=complexed),
    Access(pool=dut).named("nuclear_dut_site_access"),
    Access(pool=dudp).named("exchangeable_dudp_access"),
)
start: dict[Stock, Quantity] = {complexed: 0 * U}
