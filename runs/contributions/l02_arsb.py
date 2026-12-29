"""P15848. Expose chondroitin-4-sulfate termini for HexA.

PMID 18285341 and NBK1934 motivate ordered lysosomal exo-cleavage.
Select short fragments ending in nonsulfated beta-GlcA followed
by GalNAc4S. GUSB exposes the GalNAc terminus, mature ARSB removes
the C4 sulfate, then the same desulfated pool as for GALNS becomes
available to HexA. Do not infer the C6-specific direct HexA bypass
for this C4 substrate. Count only the terminal sulfate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_arsk import gusb, sugar
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_galns import exposed, sulfate
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChondroitinFour(Component):
    source = (
        "Use GALNS dilute 1/(U T) hydrolytic scale for both steps. "
        "Assume acidic lumen, water buffered and formylglycine "
        "maturation completed before delivery."
    )
    glucuronidase: Stock = reads_amount(U)
    sulfatase: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    glucuronate: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    desulfation = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=hydrolysis * glucuronidase * fragment,
                   per_cycle=[move(1, fragment, capped), form(1, glucuronate)], publish_extent=True)
    release = cycle(rate=desulfation * sulfatase * capped,
                    per_cycle=[move(1, capped, plain), form(1, sulfate)], publish_extent=True)


active = cell.stock(lysosome, "active_arsb", U)
fragment = cell.stock(lysosome, "chondroitin_glca_galnac4s_ends", U)
capped = cell.stock(lysosome, "chondroitin_galnac4s_ends", U)
parts: tuple[Component, ...] = (
    ChondroitinFour(glucuronidase=gusb, sulfatase=active, fragment=fragment, glucuronate=sugar,
                    capped=capped, plain=exposed, sulfate=sulfate),
    synthesis(active, 0.1 * U / T, source="Assume balanced mature lysosomal delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow GALNS 10 T lifetime."),
)
# Compare HexA-derived GalNAc salvage across GUSB inputs. From
# fragment alone, GUSB extent minus ARSB extent equals capped.
start: dict[Stock, Quantity] = {active: 1 * U, fragment: 0 * U, capped: 0 * U}
