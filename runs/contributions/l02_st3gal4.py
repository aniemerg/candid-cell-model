"""R-HSA-1022129, PMC4304113 human ST3GAL4 on type II LacNAc.
Follow the terminal site cohort fed by l02_antennae and Golgi
galactosylation. Select a pulse in which these are N-glycan sites.
Keep the separate l11_b4galt1 secretory glycopeptide reporter intact.
Share its active ST3GAL4 and donor in the low-occupancy regime.

Each alpha2,3 cap consumes one terminal LacNAc and returns one CMP
to the SLC35A1 exchange pool. At fixed MGAT5 supply compare remaining
sites for FUT6 and B3GNT2. Count one incorporated Neu5Ac per cap
without counting the whole glycoprotein again.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_st8sia3 import prime
from runs.contributions.l12_lactose import GalTransfer, modified


class AntennaSialylation(GalTransfer):
    source = (
        "PMC4304113. Assume 1/(U² T) as for the glycopeptide reporter, "
        "using the existing terminal and donor allocations. Buffer protons."
    )


capped = golgi_stock("n_antenna_23_sialyl_lacnac")
route = AntennaSialylation(active=prime, donor=donor, acceptor=modified, product=capped, released=cmp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {capped: 0 * U}
