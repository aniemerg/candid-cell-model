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

P57678. PMID 10725331 supports direct Gemin4 association with
Gemin3. Represent one of each in a competent unit and resolve only
this assisted branch. The absolute requirement is unresolved. Assume
a 1 T binding delay at 0.25 U partner and 2 T residence. Compare
0.025 and 0.25 U Gemin4 for nuclear U2 and SMN available for U1.
Include pair in both totals, with only free DDX20 subject to loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_smn as assembly, l04_u2af as recognition
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GeminPair(Component):
    source = "P57678. Reversible cytosolic assembly with 2/T free DDX20 access."
    helicase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(4 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(helicase, capacity=ceiling * helicase, grant=proportional)
    bind = cycle(rate=association * helicase * partner,
                 per_cycle=[spend(1, helicase), spend(1, partner), form(1, paired)])
    release = cycle(rate=off * paired,
                    per_cycle=[spend(1, paired), form(1, helicase), form(1, partner)])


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
gemin4 = cell.stock(cytosol, "free_gemin4", U)
paired = cell.stock(cytosol, "ddx20_gemin4", U)
compact = cell.stock(cytosol, "compact_exported_pre_u2", U)
particle = cell.stock(cytosol, "assembled_cytoplasmic_u2", U)
parts: tuple[Component, ...] = (
    GeminPair(helicase=active, partner=gemin4, paired=paired),
    U2Opening(enzyme=paired, compact=compact, loaded=assembly.loaded, free=assembly.smn,
              particle=particle, nuclear=recognition.free_u2, atp=energy.atp_c,
              adp=energy.adp_c, phosphate=ions.phosphate_c),
    synthesis(active, 0.01 * U / T, source="Borrow SMN supply for accessible Gemin3."),
    degradation(active, 0.04 / T, source="Assume SMN-like 25 T lifetime."),
)
start: dict[Stock, Quantity] = {gemin4: 0.25 * U, paired: 0 * U, active: 0.25 * U, compact: 0 * U, particle: 0 * U}
