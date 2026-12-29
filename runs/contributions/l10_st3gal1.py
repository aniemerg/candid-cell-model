"""Competing early Golgi fates of one eligible core 1 site per glycopeptide.

Q11201 GO:0003836, GO:0016266. PMID 11118434, MUC1 O-glycans in T47D
cells, supports lower GlcNAc incorporation when ST3GAL1 competes with
C2GnT1. Approximate the first additions as mutually exclusive in this
window. No universal block on later extension or sialylation of core 2.
Supply Golgi UDP-GlcNAc through l11_slc35a5 with a UMP seed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_dystroglycan import golgi_stock, cmp, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l06_st6galnac2 import donor, mono
from runs.protein_turnover import degradation, synthesis


class CoreOneChoice(Component):
    source = (
        "Illustrative equal hazards at equal donor and active enzyme amounts, "
        "0.5/T at unit inputs. Assume proportional access to one site pool per T."
    )
    capper: Stock = reads_amount(U)
    brancher: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    sialic: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    cap_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    branch_rate = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    sites = share(site, capacity=ceiling * site, grant=proportional)
    sialic_access = share(sialic, capacity=ceiling * sialic, grant=proportional)
    glcnac_access = share(glcnac, capacity=ceiling * glcnac, grant=proportional)
    cap = cycle(
        rate=cap_rate * capper * site * sialic,
        per_cycle=[spend(1, site), spend(1, sialic), form(1, capped), form(1, cmp)],
        publish_extent=True,
    )
    branch = cycle(
        rate=branch_rate * brancher * site * glcnac,
        per_cycle=[spend(1, site), spend(1, glcnac), form(1, branched), form(1, udp)],
        publish_extent=True,
    )


st3gal1 = golgi_stock("active_st3gal1")
gcnt1 = golgi_stock("active_gcnt1")
core1 = golgi_stock("o_glycan_core1")
core2 = golgi_stock("o_glycan_core2")
choice = CoreOneChoice(capper=st3gal1, brancher=gcnt1, site=core1, sialic=donor,
                       glcnac=lumen, capped=mono, branched=core2, cmp=cmp, udp=udp)
parts: tuple[Component, ...] = (
    choice,
    *(part for enzyme in (st3gal1, gcnt1) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced Golgi delivery."),
        degradation(enzyme, 0.05 / T, source="Match l06_st6galnac2 residence scale."),
    )),
)
# Initially unmodified core 1 pulse. Supply CMP-Neu5Ac via l06_st6galnac2.
start: dict[Stock, Quantity] = {st3gal1: 1 * U, gcnt1: 1 * U, core1: 1 * U, core2: 0 * U}
