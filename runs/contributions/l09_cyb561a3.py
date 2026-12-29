"""Q8NBI2 RHEA:30403 by similarity. Couple one cytosolic ascorbate
oxidation to one luminal Fe(III) reduction. Supply free lysosomal Fe
separately from the already recovered SCARA5 and ferritin cohorts.
PMID 18794901 supports endolysosomal Fe(II) release by TRPML1.
Express cytosolic delivery in l01_iron two-ion load equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_clic1 import dha
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_ferritin import iron
from runs.contributions.l11_svct1 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysosomalIron(Component):
    source = (
        "Assume 1 T per step at unit partners to split the SCARA5 "
        "2 T recovery scale. Channel flux linear in ferrous ions, "
        "paired only for unit conversion. Assume inward-to-cytosol "
        "gradient and buffered charge. Buettner, The Antioxidant "
        "Chemistry of Ascorbate, motivates radical dismutation. "
        "Use fast 5/(U T) illustrative event rate and buffered H+."
    )
    reductase: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    dismutation = parameter(5 / (U * T), nonnegative=True)
    exit_rate = parameter(0.5 / (U * T), nonnegative=True)
    reduce = cycle(rate=reduction * reductase * ferric * donor,
                   per_cycle=[move(1, ferric, ferrous), move(1, donor, radical)])
    recycle = cycle(rate=dismutation * radical * radical,
                    per_cycle=[spend(2, radical), form(1, donor), form(1, oxidized)])
    release = cycle(rate=exit_rate * channel * ferrous,
                    per_cycle=[spend(2, ferrous), form(1, available)], publish_extent=True)


reductase = cell.stock(lysosome, "holo_cyb561a3", U)
channel = cell.stock(lysosome, "open_trpml1", U)
ferric = cell.stock(lysosome, "accessible_ferric_ions", U)
ferrous = cell.stock(lysosome, "accessible_ferrous_ions", U)
radical = cell.stock(cytosol, "monodehydroascorbate", U)
parts: tuple[Component, ...] = (
    LysosomalIron(reductase=reductase, channel=channel, ferric=ferric, ferrous=ferrous,
                  available=iron, donor=inside, radical=radical, oxidized=dha),
    *(rule for protein in (reductase, channel) for rule in (
        synthesis(protein, 0.1 * U / T, source="Assume 1 U mature active equivalents at balance."),
        degradation(protein, 0.1 / T, source="Borrow lysosomal ZnT 10 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    reductase: 1 * U, channel: 1 * U, ferric: 0 * U, ferrous: 0 * U, radical: 0 * U,
}
