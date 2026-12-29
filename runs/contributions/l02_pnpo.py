"""An optional PMP pulse activates a finite cytosolic ALT1 cohort.

R03 Q9NVS9 row 716878 (IDA), GO:0010181, EC 1.4.3.5. Count FMN-loaded
PNPO. Oxygen and water buffered. One peroxide enters the existing cytosolic
pool per oxidation. PMID 32788630 supports PLP product inhibition in human
PNPO. Use a simple decreasing activity factor without fitting inhibition type.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class B6Salvage(Component):
    source = (
        "Q9NVS9. Assume product halves effective activity at 1 U and "
        "choose unit oxidation and loading hazards per T at unit reactants. "
        "ALT1 sites are stable over 4 T and retain one cofactor per site."
    )
    enzyme: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    plp: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * enzyme * pmp / (1 + inhibition * plp),
        per_cycle=[spend(1, pmp), form(1, plp), form(1, peroxide), form(1, ammonium)],
        publish_extent=True,
    )
    load = cycle(
        rate=loading * apo * plp,
        per_cycle=[spend(1, apo), spend(1, plp), form(1, holo)],
    )


class Transamination(Component):
    source = (
        "NCBI Gene 2875, cytosolic GPT. Follow only forward turnover "
        "during an alanine challenge, assuming prompt product removal. "
        "Borrow the 1/T scale at unit inputs from B6Salvage. Share "
        "2-oxoglutarate with BBOX1 at up to two pools per T."
    )
    active: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * ala * acceptor,
        per_cycle=[spend(1, ala), spend(1, acceptor), form(1, pyr), form(1, glu)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_pnpo", U)
pmp = cell.stock(cytosol, "pyridoxamine_phosphate", U)
plp = cell.stock(cytosol, "pyridoxal_phosphate", U)
ammonium = cell.stock(cytosol, "pnpo_ammonium", U)
apo = cell.stock(cytosol, "apo_alt1_sites", U)
holo = cell.stock(cytosol, "plp_alt1_sites", U)
salvage = B6Salvage(enzyme=enzyme, pmp=pmp, plp=plp, peroxide=cytosolic,
                     ammonium=ammonium, apo=apo, holo=holo)
alt = Transamination(active=holo, ala=alanine, acceptor=keto, pyr=pyruvate, glu=glutamate)
parts: tuple[Component, ...] = (
    salvage, alt,
    synthesis(enzyme, 0.1 * U / T, source="Effective flavin-loaded arrival balancing idle loss."),
    degradation(enzyme, 0.1 / T, source="Assumed 10 T lifetime spanning the pulse."),
)
# Compare alanine use after a 1 U PMP pulse with oxidation disabled or active.
# PMP + free PLP + holo is fixed. No added vitamin cohort by default.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, pmp: 0 * U, plp: 0 * U, ammonium: 0 * U, apo: 1 * U, holo: 0 * U,
}
