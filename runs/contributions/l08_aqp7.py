"""O14520 RHEA:29675. Human adipocyte AQP7 mobility and PKA,
PMID 27832861. Human glycerol pore structure, PMID 31831212.
Assume a retained pool with permissive perilipin 1 and one effective
ATP-dependent phosphorylation per mobilized pore. Pool release and
surface insertion. Restrict to the glycerol component, without assigning
a urea or water flux from the glycerol evidence.

Compare GK trapping after a LIPE pulse at equal PKA with or without
retained AQP7. Track cytosol plus bath glycerol, correcting for LIPE,
PGP and GK. Each retired surface pore removes a marked protomer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l08_aqp3 import GlycerolPore, outside, glycerol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Aqp7Delivery(Component):
    source = (
        "Assume 1 T delivery at unit active PKA and ATP. Buffer Mg "
        "and protons. Count assembled pores in protomer equivalents. "
        "Omit dephosphorylation and return during the mobilization pulse."
    )
    kinase: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mobilize = cycle(rate=activity * kinase * reserve * atp,
                     per_cycle=[move(1, reserve, surface), move(1, atp, adp)], publish_extent=True)


reserve = cell.stock(cytosol, "retained_aqp7", U)
surface = cell.stock(cytosol, "surface_marked_aqp7", U)
delivery = Aqp7Delivery(kinase=pka, reserve=reserve, surface=surface, atp=atp_c, adp=adp_c)
# Assume the AQP3 per-pore permeability and 2/T access on both sides.
route = GlycerolPore(pore=surface, external=outside, internal=glycerol).named("aqp7_exchange")
parts: tuple[Component, ...] = (
    route, delivery, Access(pool=outside).named("external_glycerol_access"),
    synthesis(reserve, 0 * U / T, source="Optional retained adipocyte pulse."),
    degradation(surface, 0.1 / T, source="Borrow AQP3 10 T residence."),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, surface: 0 * U}
