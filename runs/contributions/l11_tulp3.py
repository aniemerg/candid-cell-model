"""Optional ciliated cell with one membrane receptor pulse.

Supply free adaptor, core sites and surface GPCR together. Follow the sum
of surface, loaded and ciliary receptor. A loaded complex holds one site
and adaptor until entry. Use the shared peripheral IFT-A stock as a
possible enhancer of train availability, not the TULP3 binding site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_cplane import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TulpRecruitment(Component):
    source = (
        "R03 O75386 rows 67914 and 67946-48 (IDA). PMID 20889716, "
        "human RPE cells: TULP3 links IFT-A and phosphoinositides to "
        "localization of selected GPCRs. Assume permissive membrane lipids "
        "and concerted loading. Use one capacity unit per GPCR and the "
        "CPLANE unit-input recruitment timescale of one T."
    )
    adaptor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(
        rate=loading * adaptor * core * receptor,
        per_cycle=[spend(1, adaptor), spend(1, core), spend(1, receptor), form(1, loaded)],
    )


class CiliaryDelivery(Component):
    source = (
        "PMC4978421 separates peripheral IFT-A recruitment from core "
        "availability. Keep basal entry. Assume a two-T transition "
        "shortened to one T with unit peripheral recruitment. Pool "
        "membrane entry and rapid adaptor reuse without modeling tip "
        "travel, motor costs, receptor exit or turnover over this pulse."
    )
    peripheral: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(0.5 / (U * T), nonnegative=True)
    enter = cycle(
        rate=(basal + assisted * peripheral) * loaded,
        per_cycle=[spend(1, loaded), form(1, inside), form(1, adaptor), form(1, core)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "available_tulp3", U)
core = cell.stock(cytosol, "ift_a_core_adaptor_sites", U)
surface = cell.stock(cytosol, "tulp3_surface_gpcr", U)
loaded = cell.stock(cytosol, "tulp3_ift_a_gpcr", U)
inside = cell.stock(cilium, "tulp3_delivered_gpcr", U)
capture = TulpRecruitment(adaptor=free, core=core, receptor=surface, loaded=loaded)
entry = CiliaryDelivery(peripheral=localized, adaptor=free, core=core, loaded=loaded, inside=inside)
parts: tuple[Component, ...] = (capture, entry)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, core, surface, loaded, inside)}
