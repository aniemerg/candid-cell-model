"""PMID 31057087: human Gld2 biochemical and HEK293 evidence
supports direct inhibitory S116 phosphorylation by PKA and AKT1.
The OmniPath PRKACG assignment is not established at isoform level.
Use the existing active cytosolic PKA alpha pool as a representative
PKA catalytic subunit, without adding testis-specific gamma activity.
Ignore other sites. Assume the marked fraction cannot add adenylate
until phosphatase reset. Reduced active TENT2 changes the miR-122
cohort entering long AGO2 residence. Total protein is the sum of free
and modified states. Both retire with the original 10 T lifetime.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l03_pkig as pka, l04_brf1_akt as akt, l04_tent2 as writer
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TENT2Switch(Component):
    source = (
        "Assume equal dilute phosphorylation rates as for PKA on PLN "
        "and a 2 T residence on S116. Phosphatase and water buffered."
    )
    pka_active: Stock = reads_amount(U)
    akt_active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    pka_rate = parameter(0.25 / (U * U * T), nonnegative=True)
    akt_rate = parameter(0.25 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(
        rate=(pka_rate * pka_active + akt_rate * akt_active) * free * atp,
        per_cycle=[move(1, free, modified), move(1, atp, adp)], publish_extent=True,
    )
    recover = cycle(rate=off * modified, per_cycle=[move(1, modified, free), form(1, phosphate)])


modified = cell.stock(cytosol, "tent2_ps116", U)
parts: tuple[Component, ...] = (
    Access(pool=writer.active).named("unmodified_tent2_access"),
    Access(pool=modified).named("modified_tent2_access"),
    TENT2Switch(pka_active=pka.active, akt_active=akt.active, free=writer.active, modified=modified,
                atp=energy.atp_c, adp=energy.adp_c, phosphate=ions.phosphate_c),
    degradation(modified, 0.1 / T, source="Retire modified protein with its phosphate like free TENT2."),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
