"""Cortical fascin bundling after PKC exposure.

Q16658, PMID 21685497 supports two major sites and inhibition of
bundling after Ser39 phosphorylation. Select PKC-alpha as a local
family representative. Resolve only mobile substrate modification
and allow marked fascin to engage one filament via the other site.
This residual attachment is a hypothesis. Keep the cortical kinase
separate from nuclear and distal-tubule cohorts.

Compare bridge abundance and polymer available to nexilin at equal
FSCN1 pulses with different kinase inputs. Add one ACTB per single
and two per bridge. Each marked form holds one ATP phosphate.
PMID 35579278 hepatocyte total (~106000 copies/cell) does not set
a cortical U amount or active fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_nexn import NexilinContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FascinMark(Component):
    source = (
        "Borrow KLHL3 low-load PKC transfer at unit partners in 1 T. "
        "Count one ATP per monomer and omit reversal over this pulse."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * free * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


free, single, bridge, marked, attached, kinase = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_fscn1", "fscn1_actb", "fscn1_actb_pair", "fscn1_ps39",
        "fscn1_ps39_actb", "active_cortical_prkca",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("fscn1_access"),
    Access(pool=single).named("fscn1_second_site_access"),
    synthesis(kinase, 0 * U / T, source="Optional supply of active cortical kinase."),
    degradation(kinase, 0.1 / T, source="Borrow nuclear PRKCA 10 T lifetime."),
    FascinMark(kinase=kinase, free=free, marked=marked, atp=atp_c, adp=adp_c),
    NexilinContact(receptor=free, sites=filament, occupied=single).named("fscn1_first"),
    NexilinContact(receptor=single, sites=filament, occupied=bridge).named("fscn1_second"),
    NexilinContact(receptor=marked, sites=filament, occupied=attached).named("fscn1_residual"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
