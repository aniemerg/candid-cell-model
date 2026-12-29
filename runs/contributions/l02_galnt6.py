"""Q8NCL4, RHEA:23956. Conditional fibronectin glycoform pulse.

PMID 10464263, human GALNT6 fibronectin peptide assay, Km 2.46 mM
and Vmax 3.64 nmol/min/µg. Select one accessible threonine per FN
equivalent in a compatible splice form. Do not convert peptide kinetics
to rates on folded cargo. Export both forms to the mobile fibronectin
inventory, recording modified output separately by extent. No change
to TGM2 recognition assumed. GALNT1 sees the reduced donor supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_tgm2 import free
from runs.protein_turnover import degradation, synthesis


class FibronectinGalNAc(Component):
    source = (
        "Assume 1 U apparent half scale and linear UDP-GalNAc dependence. "
        "At unit inputs match the 0.5/T export hazard borrowed from "
        "collagen dispatch. Buffer metal and H+."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * bare / (half + bare),
                     per_cycle=[move(1, bare, marked), move(1, donor, udp)],
                     publish_extent=True)
    direct = flow(source=bare, target=external, rate=delivery * bare, publish_total=True)
    modified = flow(source=marked, target=external, rate=delivery * marked, publish_total=True)


active = golgi_stock("active_galnt6")
bare = golgi_stock("fibronectin_eligible")
marked = golgi_stock("fibronectin_galnac")
parts: tuple[Component, ...] = (
    FibronectinGalNAc(enzyme=active, bare=bare, marked=marked, donor=donor, udp=udp, external=free),
    synthesis(active, 0.05 * U / T, source="Assume unit active supply as for GALNT1."),
    degradation(active, 0.05 / T, source="Borrow GALNT1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, marked: 0 * U}
