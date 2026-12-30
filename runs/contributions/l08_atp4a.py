"""P20648 RHEA:22044. Conditional gastric ATP4A:ATP4B pairs.
PMC6706254 supports single-K occupancy. Use ATP12A's RHEA accounting:
one K enters, one H leaves and a second external proton equivalent
accompanies ATP hydrolysis, with one ADP and Pi. This bookkeeping
cannot infer pH or current. Count pump pairs across reserve, surface
and retirement. The beta subunits are already assembled in each pair.

PMID 12840026 and PMC5625048 support PKA-dependent ezrin S66
phosphorylation and pump targeting. Isolate membrane-docked ezrin
before T567 marking. Each S66-marked unit retains one PIP2 and one
ATP-derived phosphate. Assume permissive ACAP4 machinery. Compare
luminal potassium use with equal reserve and varied PKIG. Separate
canalicular contents from the basolateral NHE4 and Na/K pump bath.
Assume an initial 2 U luminal K pulse and count only new acid.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_ezrin import docked
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l08_atp12a import (
    ApicalPotassiumPump, adp_c, atp_c, h_in, phosphate_c, potassium_in,
)
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GastricTargeting(Component):
    source = (
        "Assume access to the gastric scaffold scales with adjacent "
        "vesicle supply, half at unit reserve. Use ezrin unit marking "
        "scale and unit delivery rate per marked scaffold. Neglect "
        "retrieval and S66 loss over this short pulse."
    )
    kinase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    _access = reserve / (1 * U + reserve)
    prime = cycle(rate=activity * kinase * scaffold * donor * _access,
                  per_cycle=[move(1, scaffold, marked), move(1, donor, spent)], publish_extent=True)
    insert = flow(source=reserve, target=surface, rate=delivery * marked * reserve, publish_total=True)


reserve = cell.stock(cytosol, "tubulovesicular_atp4a_atp4b", U)
surface = cell.stock(cytosol, "apical_atp4a_atp4b", U)
marked = cell.stock(cytosol, "ezrin_pip2_pser66", U)
targeting = GastricTargeting(kinase=pka, scaffold=docked, marked=marked, donor=atp_c,
                             spent=adp_c, reserve=reserve, surface=surface)
h_out = cell.stock(cytosol, "gastric_lumen_secreted_protons", U)
potassium_out = cell.stock(cytosol, "gastric_lumen_potassium", U)
pump = ApicalPotassiumPump(sites=surface, hi=h_in, ho=h_out, ki=potassium_in, ko=potassium_out,
                           atp=atp_c, adp=adp_c, pi=phosphate_c).named("gastric_atp4a")
parts: tuple[Component, ...] = (
    targeting, pump, Access(pool=reserve).named("atp4a_reserve_access"),
    # The apical cohort is now drawn by retirement below and by the
    # PI(4,5)P2 binding of l08b_atp4a_ppi at the same time. Its one
    # allocation policy belongs here with the declaration.
    Access(pool=surface).named("atp4a_surface_access"),
    # Owner policy for secreted acid, which l05_pgc activation and digestion take up.
    Access(pool=h_out).named("gastric_lumen_proton_access"),
    synthesis(reserve, 0 * U / T, source="Optional pulse of heterodimers."),
    *(degradation(state, 0.1 / T, source="Borrow ATP12A turnover for both pump locations.")
      for state in (reserve, surface)),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, surface: 0 * U, marked: 0 * U,
                                h_out: 0 * U, potassium_out: 2 * U}

parts = (*parts, *shared_draws(potassium_out))
