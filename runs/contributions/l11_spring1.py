"""At matched additional ER MBTPS1 input vary Golgi SPRING. Follow
SREBP2 cleavage, SCAP return and PCSK9 transcription. Count one
SPRING and one protease in each new licensed unit until joint loss.
Each displacement releases one A domain. Existing active enzyme and
supply represent a prelicensed background, omit both to isolate this
supplemental route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l07_srebp1_release import s1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiLicensing(Component):
    source = (
        "Q9H741 PMID 32111832 SCAP localization, PMID 38977690 "
        "human ectodomain studies and SREBP2 cleavage support a "
        "stable SPRING-S1P heterodimer lacking inhibitory A domain. "
        "Assume prior autocleavage with A retained through COPII "
        "delivery, one SPRING displacing A at unit-input 1/T. "
        "Retain the existing MBTPS1 pool and lifetime for the licensed "
        "form, extending activity to SREBP1 as in PMID 38747374. "
        "Use cleavage-coupled SCAP return, no direct retrograde motor."
    )
    latent: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    license = cycle(rate=association * factor * latent,
                    per_cycle=[move(1, latent, active), spend(1, factor), form(1, released)],
                    publish_extent=True)


er, loaded, outbound = (
    cell.stock(cytosol, name, U) for name in ("er_inhibited_mbtps1", "copii_mbtps1", "outbound_mbtps1")
)
latent, factor, released = (
    golgi_stock(name) for name in ("inhibited_mbtps1", "available_spring1", "displaced_mbtps1_a")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=latent).named("mbtps1_export"),
    GolgiLicensing(latent=latent, factor=factor, active=s1p, released=released),
    *(part for protein, name in ((er, "mbtps1_precursor"), (factor, "spring1")) for part in (
        Access(pool=protein).named(name + "_access"),
        synthesis(protein, 0 * U / T, source="Optional supplemental unassembled protein supply."),
        degradation(protein, 0.1 / T, source="Assume lifetime as for active MBTPS1."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, latent, factor, released)}
