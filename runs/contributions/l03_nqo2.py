"""A cytosolic quinone pulse links reduced riboside to NMN supply.

R03 P16083 rows 182265 and 182288 (IDA), RHEA:12364. Use NRH as
the donor, excluding NAD(P)H from this pulse per UniProt P16083. Track generic
quinone separately from mitochondrial Q. Treat active NQO2 as a
FAD-loaded dimer. One reduction makes one available NR. Its endogenous
supply and the fraction routed to salvage are unknown.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_nampt import nmn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibosideOxidation(Component):
    source = (
        "GO:0001512. PMID 27725675 implicates NRK1 in mammalian NR salvage. "
        "Assume endogenous NR feeds the same kinase and NMN equilibrates "
        "rapidly with the nucleus. Choose successive 1 T waits at unit "
        "substrate and enzyme to resolve intermediate accumulation."
    )
    reductase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    nrh: Stock = reads_amount(U)
    nr: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    quinol: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=reduction * reductase * nrh * quinone,
        per_cycle=[spend(1, nrh), spend(1, quinone), form(1, nr), form(1, quinol)],
        publish_extent=True,
    )
    salvage = cycle(
        rate=activation * kinase * nr * atp,
        per_cycle=[spend(1, nr), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nqo2", U)
kinase = cell.stock(cytosol, "active_nmrk1", U)
nrh = cell.stock(cytosol, "dihydronicotinamide_riboside", U)
nr = cell.stock(cytosol, "nicotinamide_riboside", U)
quinone = cell.stock(cytosol, "quinone", U)
quinol = cell.stock(cytosol, "hydroquinone", U)
route = RibosideOxidation(reductase=active, kinase=kinase, nrh=nrh, nr=nr, quinone=quinone,
                          quinol=quinol, atp=atp_c, adp=adp_c, product=nmn)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (active, kinase) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced enzyme maturation at 1 U."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T functional lifetime."),
    )
))
# Pulse NRH at fixed quinone. NR plus salvage extent counts donor oxidized.
start: dict[Stock, Quantity] = {
    active: 1 * U, kinase: 1 * U, nrh: 0 * U, nr: 0 * U, quinone: 1 * U, quinol: 0 * U,
}
