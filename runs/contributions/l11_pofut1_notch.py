"""ER POFUT1 puts O-fucose on pre-NOTCH1 EGF12 and feeds the Golgi cohort.

The Golgi NOTCH1 cohort of l02_notch_fringe had no ER source. At a
matched ER pre-NOTCH1 pulse vary ER GDP-fucose or active POFUT1.
Compare Golgi O-fucose NOTCH1 for Fringe and furin, DLL1 capture at
the surface, the receptor that arrives without O-fucose, and GDP-fucose
left for other ER fucosyltransferases. Each transfer uses one
GDP-fucose and leaves one luminal GDP. Count the receptor once across
the ER, COPII, Golgi and surface forms. Entry from translated NOTCH1
is off by default. Implemented without execution. No behavior here
has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_notch_fringe import plain
from runs.contributions.l02_pofut1 import EGFFucosylation, active
from runs.contributions.l05_mir449 import new
from runs.contributions.l06_pofut4 import gdp, lumen
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PreNotchRouting(Component):
    source = (
        "PMID 18347015 (measured, CHO Lec13 and mouse ES cells): "
        "Pofut1 is not required for stable surface Notch, while "
        "receptors without O-fucose bind ligand poorly or not at all "
        "and signal weakly or not at all. PMID 21464368 (mouse marrow): "
        "Pofut1 loss slightly lowers surface Notch1 and abolishes "
        "binding to Delta-like ligands. So unmodified receptor leaves "
        "the ER into a surface form that no DLL1 contact uses. Lump "
        "its export, S1 cleavage and delivery at an assumed 0.05/T, "
        "one tenth of the l05_mir449 arrival, so that at unit POFUT1 "
        "and ample donor nearly all receptor is fucosylated first. "
        "The surface form is a terminal tracer with no loss assigned. "
        "Entry of translated NOTCH1 defaults to 0/T, a modeling "
        "choice. l05_mir449 pools maturation and assumes saturating "
        "Delta, whereas the resolved route needs furin and opposing "
        "DLL1, which starts empty. A nonzero default would drain the "
        "receptor that every NICD reader uses. Compare 0.5/T to match "
        "the lumped arrival, or supply the ER cohort directly."
    )
    nascent: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    inert: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    bypass = parameter(0.05 / T, nonnegative=True)
    resolve = flow(source=nascent, target=folded, rate=entry * nascent, publish_total=True)
    escape = flow(source=folded, target=inert, rate=bypass * folded, publish_total=True)


class NotchFucosylation(EGFFucosylation):
    source = (
        "R-HSA-1912349 POFUT1 Q9H488 on pre-NOTCH1 P46531 in the ER. "
        "PMID 12486116 (measured, mouse Notch1 in CHO cells): EGF12 "
        "in the ligand-binding site carries O-fucose that Fringe "
        "extends. PMID 11524432 human enzyme. Keep the l02_pofut1 "
        "law and its borrowed F7 EGF half-points, 0.6 U site and "
        "0.4 U GDP-fucose, with 1/T turnover. One reporter site per "
        "receptor as in l02_notch_fringe. The enzyme is read and "
        "retained. Its occupancy by other EGF clients is not coupled, "
        "so competition runs through ER GDP-fucose only, whose "
        "sharing stays in l02_fut10. The O-glucose of the same "
        "repeats in l02_poglut1 is not tied to this cohort."
    )


folded, modified, loaded, outbound, inert = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_pre_notch1_folded_egf12", "er_notch1_egf12_fuc", "copii_notch1_egf12_fuc",
        "outbound_notch1_egf12_fuc", "surface_notch1_without_egf12_fucose",
    )
)
parts: tuple[Component, ...] = (
    PreNotchRouting(nascent=new, folded=folded, inert=inert).named("l11_pofut1_notch1_routing"),
    NotchFucosylation(active=active, repeat=folded, donor=lumen, modified=modified,
                      released=gdp).named("l11_pofut1_notch1_transfer"),
    # POFUT1 and the unmodified exit both draw on the folded ER receptor.
    Access(pool=folded).named("l11_pofut1_notch1_folded_access"),
    # COPII capacity sharing stays in l03_collagen_iv. Arrivals join the Fringe and furin substrate.
    Budding(cargo=modified, capacity=free, loaded=loaded, outbound=outbound,
            arrived=plain).named("l11_pofut1_notch1_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
