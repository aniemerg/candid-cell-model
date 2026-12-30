"""Finite GDP-mannose for the fucose branch or the ER mannose donor.

R03 O60547 IDA 57001, RHEA:23820. PMID 10462046, recombinant human
GMDS: retain bound NADP and borrow noncompetitive GDP-L-fucose feedback.
Do not consume free reducing equivalents for dehydration. The keto sugar
still requires GFUS for conversion to fucose. Water is implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.bridge_supply import assemble_supply
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l12_pigb import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannosePartition(Component):
    source = (
        "NCBI Gene 8813: DPM1-dependent transfer on the ER cytosolic side. "
        "Count mature DPM synthase units. Assume rapid flip into the existing "
        "luminal donor pool. Match branch hazards at unit stocks before "
        "feedback. Assume half inhibition at 1 U GDP-fucose and a shared "
        "ceiling of twice the single-branch unit demand per substrate."
    )
    gmds: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sugars = share(sugar, capacity=ceiling * sugar, grant=proportional)
    carriers = share(carrier, capacity=ceiling * carrier, grant=proportional)
    sensitivity = parameter(1 / U, nonnegative=True)
    dehydration = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # GMDS O60547, human apparent Km 80 uM for GDP-mannose, PMID 9525924.
    # Assume 100 micromolar per U for gdp_mannose. Retain the original low-substrate slope.
    apparent_gmds_sugar = parameter(0.8 * U, within=(1e-8, 100000))
    dehydrate = cycle(
        rate=(dehydration * gmds * sugar / (1 + sensitivity * inhibitor))
                 * apparent_gmds_sugar / (apparent_gmds_sugar + sugar),
        per_cycle=[spend(1, sugar), form(1, keto)], publish_extent=True,
    )
    reload = cycle(
        rate=transfer * synthase * sugar * carrier,
        per_cycle=[spend(1, sugar), spend(1, carrier), form(1, charged), form(1, gdp)],
        publish_extent=True,
    )


mannose = cell.stock(cytosol, "gdp_mannose", U)
keto = cell.stock(cytosol, "gdp_4_keto_6_deoxymannose", U)
fucose = cell.stock(cytosol, "gdp_fucose", U)
gmds = cell.stock(cytosol, "active_gmds", U)
dpm = cell.stock(cytosol, "er_dpm_synthase", U)
partition = MannosePartition(
    gmds=gmds, synthase=dpm, sugar=mannose, keto=keto, inhibitor=fucose,
    carrier=dol_p, charged=donor, gdp=gdp,
)
parts: tuple[Component, ...] = (partition,) + tuple(
    rule for enzyme in (gmds, dpm) for rule in (
        synthesis(enzyme, 0.05 * U / T, source="Balance active assembly at unit supply."),
        degradation(enzyme, 0.05 / T, source="Illustrative 20 T active lifetime."),
    )
)
# Preload mannose for a pulse and compare with added fucose for feedback.
start: dict[Stock, Quantity] = {
    mannose: 0 * U, keto: 0 * U, fucose: 0 * U, gmds: 1 * U, dpm: 1 * U,
}


# Human GMDS, UniProtKB 2026_04 O60547. Release one free cytosolic chain per translation
# completion.
# UniProtKB O60547, RHEA:23820, PDB 1T2A biological assembly 1 assigned by the authors.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
gmds_assembly, expression_birth = assemble_supply(
    parts, "GMDS", gmds, cytosol, ((1, 1, 2), (2, 2, 4)),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="GMDS precursor loss is illustrative. PDB 1T2A supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
