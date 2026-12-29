"""Optional exported compact pre-U2, before any Sm loading.

Human snRNA folding and assembly (doi:10.1038/s41467-023-42324-0)
support Gemin3-assisted opening of structure around the Sm site.
Select U2 given evidence of differential dependence on Gemins 3-5.
Do not impose that dependence on U1. Model only the compact cohort,
separate from existing partially assembled inputs. Couple opening
to immediate Sm capture, with DDX20 available to another SMN slot
after release. One loaded SMN slot goes to either U1 or U2. One Sm
set travels with each new U2 to nuclear recognition. Other U2 proteins
and cap maturation are implicit in delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_smn as assembly, l04_u2af as recognition
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class U2Opening(Component):
    source = (
        "Q9UHI6, RHEA:13065. Assume one ATP per productive opening. "
        "Borrow 1 T U1 kinetics at unit partners and 2/T SMN ceiling. "
        "Treat ATP and RNA as dilute and DDX20 as SMN-accessible."
    )
    enzyme: Stock = reads_amount(U)
    compact: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    assemble = cycle(
        rate=activity * enzyme * loaded * compact * atp,
        per_cycle=[spend(1, loaded), spend(1, compact), spend(1, atp), form(1, free),
                   form(1, particle), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )
    deliver = flow(source=particle, target=nuclear, rate=assembly.delivery.transit * particle)


active = cell.stock(cytosol, "available_ddx20", U)
compact = cell.stock(cytosol, "compact_exported_pre_u2", U)
particle = cell.stock(cytosol, "assembled_cytoplasmic_u2", U)
parts: tuple[Component, ...] = (
    U2Opening(enzyme=active, compact=compact, loaded=assembly.loaded, free=assembly.smn,
              particle=particle, nuclear=recognition.free_u2, atp=energy.atp_c,
              adp=energy.adp_c, phosphate=ions.phosphate_c),
    synthesis(active, 0.01 * U / T, source="Borrow SMN supply for accessible Gemin3."),
    degradation(active, 0.04 / T, source="Assume SMN-like 25 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, compact: 0 * U, particle: 0 * U}
