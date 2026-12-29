"""Q8NHG8, PMID 22797923. Full-length alpha1 ubiquitylation in vitro
and membrane-dependent association in human cells motivate an optional
sorting pulse. Treat the ATP1A1 cohort as accessible during membrane
cycling. Hypothesize temporary withdrawal after marking. Surface loss
was observed in a specific challenge context, so no constitutive loss
is inferred. Track the intact ATP1A1:ATP1B1:FXYD6 assembly throughout.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import active as pump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PumpTagging(Tagging):
    source = (
        "Use the shared charged E2 budget as one effective package per "
        "ATP1A1. Ubc13-Uev1a or UbcH5a supported in vitro. No assignment "
        "of linkage. Borrow l09_spop unit tagging scale."
    )


class MembraneSwitch(Component):
    source = (
        "PMID 22797923. Pool AKT-dependent phosphorylation and 14-3-3 "
        "capture assuming permissive adaptor. Use one ATP per release. "
        "Assume 1/T unit encounter and an effective two-T pump recycling "
        "delay. Retain the removed Ub package as a separate equivalent."
    )
    kinase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    release = cycle(rate=activation * kinase * ligase * atp,
                    per_cycle=[move(1, ligase, soluble), move(1, atp, adp)])
    recycle = cycle(rate=recovery * internal,
                    per_cycle=[move(1, internal, surface), form(1, removed)], publish_extent=True)


active = cell.stock(cytosol, "membrane_znrf2", U)
soluble = cell.stock(cytosol, "soluble_phospho_znrf2", U)
internal = cell.stock(cytosol, "ub_atp1a1_pump_internal", U)
removed = cell.stock(cytosol, "atp1a1_removed_ub_packages", U)
tag = PumpTagging(ligase=active, donor=donor, client=pump, tagged=internal)
route = MembraneSwitch(kinase=akt, ligase=active, soluble=soluble, atp=atp_c, adp=adp_c,
                       internal=internal, surface=pump, removed=removed)
parts: tuple[Component, ...] = (
    tag, route, Access(pool=pump).named("atp1a1_pump_access"),
    Access(pool=active).named("membrane_znrf2_access"),
    synthesis(active, 0 * U / T, source="Optional membrane-competent cohort only."),
    degradation(active, 0.1 / T, source="Borrow free pump lifetime, soluble form retained."),
)
# Compare pump transport at matched input. Count internal with active
# pump and soluble with membrane ZNRF2, allowing ordinary free losses.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, soluble, internal, removed)}
