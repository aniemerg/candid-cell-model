"""Adrenal cortical pulse of ACTH with ER MC2R and limiting MRAP1.

Compare Gs exchange and cAMP at equal ligand and varying MRAP1.
Count one accessory unit per paired receptor through COPII, Golgi,
surface and occupied states. Each occupied receptor holds one ACTH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenalDelivery(Component):
    source = (
        "Q8TCY5 PMID 15654338 MRAP-dependent MC2R trafficking. Human "
        "ACTH-MC2R-Gs-MRAP1 cryo-EM PDB 8GY7. Count the single resolved "
        "MRAP1 interface without inferring total oligomer size. Assume "
        "stable pairing, generic COPII export, 2 T post-Golgi transit "
        "and 2 T ligand residence. Use 1 T unit encounters and GPR161 "
        "unit-input Gs exchange. Neglect receptor renewal in this pulse."
    )
    receptor: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=binding * receptor * accessory,
                 per_cycle=[move(1, receptor, paired), spend(1, accessory)])
    arrive = flow(source=golgi, target=surface, rate=transit * golgi)
    bind = cycle(rate=binding * surface * ligand,
                 per_cycle=[move(1, surface, occupied), spend(1, ligand)])
    release = cycle(rate=escape * occupied,
                    per_cycle=[move(1, occupied, surface), form(1, ligand)])
    signal = cycle(rate=exchange * occupied * gs * donor,
                   per_cycle=[move(1, gs, alpha), form(1, partners), move(1, donor, displaced)],
                   publish_extent=True)


receptor, accessory, paired, loaded, outbound, golgi, surface, ligand, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_mc2r", "er_mrap1_sites", "er_mc2r_mrap1", "copii_mc2r_mrap1", "outbound_mc2r_mrap1",
        "golgi_mc2r_mrap1", "surface_mc2r_mrap1", "acth_outside", "acth_mc2r_mrap1",
    )
)
parts: tuple[Component, ...] = (
    AdrenalDelivery(receptor=receptor, accessory=accessory, paired=paired, golgi=golgi, surface=surface,
                    ligand=ligand, occupied=occupied, gs=trimer, alpha=active, partners=partner,
                    donor=gtp, displaced=gdp),
    Budding(cargo=paired, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("mc2r_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
