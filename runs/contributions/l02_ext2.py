"""Q93063, PMID 36402845 human EXT1-EXT2 heterodimer. Follow a
Golgi linker cohort compatible with EXTL3 (doi:10.1038/s41467-023-42236-z)
as well as CSGALNACT1. Each beta1,4 GlcA addition makes one previously
terminal GlcNAc internal and available to NDST3. Alpha1,4 GlcNAc
restores the end for further extension. Count chain ends separately
from internal sites. After priming, each repeat consumes one of each
UDP sugar and releases two UDP. Compare chondroitin initiation and
PAPS use at fixed linker input. No claim of full site accessibility.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l06_csgalnact1 import linker
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_ndst3 import acetylated
from runs.protein_turnover import degradation, synthesis


class HeparanBackbone(Component):
    source = (
        "Assume stable 1:1 assembly with 1 T unit encounter. Borrow "
        "CSGALNACT1 dilute transfer scales and effective access to "
        "cytosolic UDP-GlcA via implicit transport. Use explicit "
        "luminal UDP-GlcNAc and buffer divalent ions."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    hex: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    amino_end: Stock = reads_amount(U)
    acid_end: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=binding * first * second,
                     per_cycle=[move(1, first, active), spend(1, second)])
    prime = cycle(rate=transfer * initiator * core * hex,
                  per_cycle=[move(1, core, amino_end), move(1, hex, released)], publish_extent=True)
    extend = cycle(rate=transfer * active * amino_end * acid,
                   per_cycle=[move(1, amino_end, acid_end), move(1, acid, released), form(1, site)],
                   publish_extent=True)
    restore = cycle(rate=transfer * active * acid_end * hex,
                    per_cycle=[move(1, acid_end, amino_end), move(1, hex, released)])


first, second, active, initiator, amino, acid = states = tuple(golgi_stock(name) for name in (
    "free_ext1", "free_ext2", "ext1_ext2", "active_extl3", "hs_glcnac_end", "hs_glca_end",
))
parts: tuple[Component, ...] = (
    HeparanBackbone(first=first, second=second, active=active, initiator=initiator,
                    core=linker, hex=lumen, acid=uronate, amino_end=amino, acid_end=acid,
                    site=acetylated, released=udp),
    Access(pool=linker).named("hs_cs_linker_partition"),
    Access(pool=first).named("ext1_access"),
    Access(pool=second).named("ext2_access"),
    *(part for stock in (first, second, initiator) for part in (
        synthesis(stock, 0 * U / T, source="Optional Golgi subunit delivery."),
        degradation(stock, 0.05 / T, source="Assume 20 T free lifetime like NDST3."),
    )),
    degradation(active, 0.05 / T, source="Assume 20 T assembled lifetime with joint retirement."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ext1 = measured_lifetime("EXT1", first)
parts = life_ext1.renew(parts)
start.update(life_ext1.start)
