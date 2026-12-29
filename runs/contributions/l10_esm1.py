"""A finite extracellular ESM1 pulse can redistribute a VEGF-A165 cohort.

R03 Q9NQ30 GO:0031012 HDA 703335. doi:10.1161/CIRCRESAHA.115.304718
reports ESM1 binding fibronectin and displacing VEGF-A165 in a study
including mouse retinal vessels. Borrow the ligand-specific displacement,
not an affinity or a direct ESM1-VEGFR2 interaction. Assume the accessible
fibronectin subset is initially loaded. Free ligand binds the existing
surface VEGFR2 units, with l05_cadm4 supplying basal activation and uptake.

Compare equal surface and loaded matrix pulses at varied ESM1. Include
the receptor-bound ligand in both ligand and receptor balances. The two
matrix states count a closed set of VEGF-binding sites, distinct from
the integrin contact epitopes. Neglect matrix renewal over the short pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l05_cadm4 import marked, surface
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandDisplacement(Component):
    source = (
        "Assume one ESM1 per displaced VEGF dimer and no rebinding during "
        "the pulse. Use one ligand per receptor unit. Assume release upon "
        "phosphorylation of the representative site at twice the basal rate. "
        "No uptake during this transient encounter. Synthetic 1 T capture "
        "and displacement scales at unit inputs."
    )
    esm: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    displacement = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    phosphorylation = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(receptor, capacity=ceiling * receptor, grant=proportional)
    liberate = cycle(
        rate=displacement * esm * loaded,
        per_cycle=[spend(1, esm), spend(1, loaded), form(1, retained), form(1, ligand)],
    )
    bind = cycle(
        rate=capture * ligand * receptor,
        per_cycle=[spend(1, ligand), spend(1, receptor), form(1, occupied)],
    )
    activate = cycle(
        rate=phosphorylation * occupied * atp,
        per_cycle=[move(1, occupied, activated), form(1, ligand), move(1, atp, adp)],
        publish_extent=True,
    )


esm1, loaded, retained, vegf, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "external_esm1", "fn_bound_vegfa165", "fn_bound_esm1", "external_vegfa165", "vegfa165_vegfr2",
    )
)
binding = LigandDisplacement(
    esm=esm1, loaded=loaded, retained=retained, ligand=vegf, receptor=surface, occupied=occupied,
    activated=marked, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (binding,)
# No external ligand pulse selected by default.
start: dict[Stock, Quantity] = {x: 0 * U for x in (esm1, loaded, retained, vegf, occupied)}
