"""An explicit donor for the Rab15 and Rab12 recycling-endosome pool.

Keep SlowRecycling.diversion at zero to avoid duplicating entry. Follow
diversion of iron-depleted TFRC with apo-transferrin, comparing Rab15
surface recovery against Rab12 lysosomal delivery. Count one receptor
and one apo ligand in each complex. Rab22A retains its nucleotide.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_tfr2 import returning1
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab27b import PeripheralDelivery
from runs.contributions.l11_tbc1d3 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab22Sorting(PeripheralDelivery):
    source = (
        "Q9UL26 RHEA:19669. PMC1430328 mammalian transferrin sorting "
        "from early to recycling endosomes. PMID 17450153 VPS9 domain "
        "exchange on Rab22. Assume access to active Rabex5-Rabaptin5, "
        "rapid GTP capture and dilute competing Rab substrates. Borrow "
        "Rab27B unit exchange rate and effective 0.1/T hydrolysis "
        "with buffered water. Match Rab15 reference diversion of 1/T "
        "at unit active Rab22A. Fixed Rab total during trafficking."
    )


inactive = cell.stock(cytosol, "rab22a_gdp", U)
active = cell.stock(cytosol, "sorting_endosomal_rab22a_gtp", U)
parts: tuple[Component, ...] = (
    Rab22Sorting(exchange_factor=gef, off=inactive, on=active, donor=gtp,
                 displaced=gdp, pi=phosphate_c, internal=returning1, ready=waiting),
)
start: dict[Stock, Quantity] = {inactive: 0 * U, active: 0 * U}

parts = (*parts, *shared_draws(active))
