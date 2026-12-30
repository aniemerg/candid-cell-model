"""GART in l12_pfas supplies AIR. Compare ATP demand, CAD access
to Asp and fumarate supply to FH with PAICS on/off. Count AIR, bound
CAIR, SAICAR and AICAR together. One Asp carbon skeleton leaves as
fumarate, its nitrogen remains in AICAR. Track both PAICS site forms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l01_aspg import asp
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import adsl, fumarate
from runs.contributions.l12_pfas import air
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PaicsChannel(Component):
    source = (
        "P22234 human octamer PMID 17224163. Biochemistry 61 (2022) "
        "575 supports channeling. Assume complete retention until "
        "MAR04810 ligation, independent 1 U midpoints, 1/T loading "
        "and ligation, buffered Mg and protons. P30566 SAICAR cleavage "
        "borrows dilute adenylosuccinate coefficient from l12_impdh1."
    )
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    loading = parameter(1 / T, nonnegative=True)
    ligation = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    carboxylate = cycle(
        rate=loading * vacant * precursor / (precursor + 1 * U) * carbon / (carbon + 1 * U),
        per_cycle=[move(1, vacant, loaded), spend(1, precursor), spend(1, carbon)], publish_extent=True,
    )
    ligate = cycle(
        rate=ligation * loaded * amino / (amino + 1 * U) * atp / (atp + 1 * U),
        per_cycle=[move(1, loaded, vacant), spend(1, amino), move(1, atp, adp),
                   form(1, pi), form(1, intermediate)], publish_extent=True,
    )
    split = cycle(
        rate=cleavage * lyase * intermediate,
        per_cycle=[move(1, intermediate, product), form(1, acid)], publish_extent=True,
    )


vacant, loaded, saicar, aicar = (
    cell.stock(cytosol, name, U) for name in ("paics_sites", "paics_bound_cair", "saicar", "aicar")
)
route = PaicsChannel(vacant=vacant, loaded=loaded, precursor=air, carbon=gas, amino=asp,
                     atp=atp_c, adp=adp_c, pi=phosphate_c, intermediate=saicar,
                     lyase=adsl, product=aicar, acid=fumarate)
parts: tuple[Component, ...] = (
    route, Access(pool=vacant).named("vacant_paics_access"),
    synthesis(vacant, 0.05 * U / T, source="Assume 1 U competent sites. Hepatocyte total 211000 copies/cell "
              "(PMID 35579278) does not resolve assembly or copies/U."),
    degradation(vacant, 0.05 / T, source="Assume 20 T vacant lifetime and protection during transit."),
)
start: dict[Stock, Quantity] = {vacant: 1 * U, loaded: 0 * U, saicar: 0 * U, aicar: 0 * U}


# Human PAICS, UniProtKB 2026_04 P22234. Release one free cytosolic chain per translation
# completion.
# UniProtKB P22234, RHEA:22628, reviewed subunit annotation, PMID 17224163.
# Count 8 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
# Only vacant sites can dissociate. Treat sites in CAIR-bound particles as protected.
# Retain the existing allocation for the mature pool.
paics_assembly, expression_birth = assemble_supply(
    parts, "PAICS", vacant, cytosol, ((1, 1, 2), (2, 2, 4), (4, 4, 8)),
    route="rapid", existing_message=True, shared=True,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=1 / U, loss=0.025 / T,
    source="PAICS precursor loss is illustrative. UniProtKB P22234 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
