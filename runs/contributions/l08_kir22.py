"""Q14500 RHEA:29463. Optional sarcolemmal Kir2.2.
PMID 20921230 supports PIP2 dependence of purified human Kir2.2.
Use the Kir2.2 binding architecture (doi:10.1038/nature10370) to
track one lipid per protomer. Select a fully occupied conducting
state as an approximation. No claim that fewer cannot activate.

At equal tetramer supply vary PLC demand and follow K return to
the pump and IP3 production. Count four PIP2 per loaded tetramer
alongside free lipid and PLC extent. Channel number is conserved
over the gating pulse. Each moved K remains in the two-sided sum.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_kir21 import Kir21, potassium_in, potassium_out, spermine, spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kir22(Kir21):
    source = (
        "Transfer Kir2.1 permeability and outward polyamine block at "
        "zero voltage. Lump four lipid encounters into first-contact "
        "limited loading. Choose 1 T dwell and half occupation at 1 U "
        "free PIP2 as for KCNQ1. Intermediate occupancies omitted."
    )
    available: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * available * lipid,
                 per_cycle=[move(1, available, Kir21.channels), spend(4, lipid)], publish_extent=True)
    unload = cycle(rate=release * Kir21.channels,
                   per_cycle=[move(1, Kir21.channels, available), form(4, lipid)], publish_extent=True)


available = cell.stock(cytosol, "sarcolemmal_kir22", U)
active = cell.stock(cytosol, "sarcolemmal_kir22_pip2x4", U)
route = Kir22(available=available, lipid=pip2, channels=active, inside=potassium_in,
              outside=potassium_out, spm=spermine, spd=spermidine)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {available: 0 * U, active: 0 * U}
