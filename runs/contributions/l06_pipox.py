"""Hepatic GNMT to PIPOX return. Compare catalase demand and AGXT
glycine export at fixed GNMT sites. The methyl carbon exits separately
from the glycine skeleton. Leave mitochondrial DMGDH sarcosine alone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_selenbp1 import carbon
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide
from runs.contributions.l08_gnmt import product
from runs.contributions.l12_agxt import gly
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SarcosineOxidase(Component):
    source = (
        "Q9P0Z9, RHEA:13313, PMID 10642506 human PIPOX, R-HSA-6783880. "
        "Assume rapid sarcosine access and formaldehyde equilibration, "
        "buffered water and retained FAD. Borrow HAO1 oxygen midpoint "
        "1 U and turnover 1/T. Assume 1 U sarcosine midpoint and no "
        "competing pipecolate for this tracer cohort."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(rate=turnover * enzyme * substrate / (half + substrate) * acceptor / (1 * U + acceptor),
                   per_cycle=[move(1, substrate, glycine), form(1, aldehyde), move(1, acceptor, peroxide)],
                   publish_extent=True)


active = cell.stock(peroxisome, "fad_loaded_pipox", U)
# PMID 35579278 EV2 Tab3 ~1.2e6 copies/hepatocyte and PMID 29449567
# Data 2 half-lives 154.5 and 166.4 h do not resolve active FAD fraction,
# U per cell or T in hours. Use the matching HAO1 reference scenario.
parts: tuple[Component, ...] = (
    synthesis(active, 0.05 * U/T, source="Assume steady supply of imported holoenzyme at 1 U."),
    degradation(active, 0.05/T, source="Borrow peroxisomal HAO1 20 T lifetime."),
    SarcosineOxidase(enzyme=active, substrate=product, acceptor=oxygen,
                     glycine=gly, aldehyde=carbon, peroxide=peroxide),
)
start: dict[Stock, Quantity] = {active: 1 * U}
