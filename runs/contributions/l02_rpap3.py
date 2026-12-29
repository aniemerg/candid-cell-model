"""Competition between two cytosolic assembly intermediates for RPAP3.

R03 Q9H6T3 row 687120 (IDA, R2TP) and GO:1990062. Follow only the
RPAP3-bearing R2TP fraction inside newly assembled l02_paq PAQosomes.
PMC4333224 supports a role in cytoplasmic Pol II assembly. PMID 28515276
links PRPF8 assembly intermediates to HSP90/R2TP by quantitative proteomics.
Use of the same intact PAQosome for both is a hypothesis. Each supplied
precursor unit includes one set of all remaining partners, including the
cognate RNA for U5, held in reserve until maturation.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs import accessibility
from runs.contributions import l02_paq, l04_u46
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Recruitment(Component):
    source = (
        "Q9H6T3. One RPAP3-bearing assembly slot per PAQosome. Assume "
        "HSP90 availability. Pool ATP-dependent remodeling, completion and "
        "nuclear arrival into a productive release costing one ATP budget "
        "unit per client. True coupling unresolved. Equal synthetic capture "
        "and release hazards of 1/T at unit free assembly and ATP."
    )
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=capture * precursor * available,
        per_cycle=[spend(1, precursor), spend(1, available), form(1, engaged)],
    )
    mature = cycle(
        rate=completion * engaged * atp,
        per_cycle=[spend(1, engaged), form(1, available), form(1, nuclear),
                   spend(1, atp), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


class RPAP3Access(Component):
    source = "Assume two pool equivalents per T at most. Stable complex cohort as in l02_paq."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


pol_sets = cell.stock(cytosol, "pol_ii_assembly_sets", U)
u5_sets = cell.stock(cytosol, "u5_assembly_sets", U)
pol_bound = cell.stock(cytosol, "rpap3_pol_ii", U)
u5_bound = cell.stock(cytosol, "rpap3_u5", U)
pol = Recruitment(precursor=pol_sets, available=l02_paq.paqosome, engaged=pol_bound,
                  nuclear=accessibility.free, atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("rpap3_pol")
u5 = Recruitment(precursor=u5_sets, available=l02_paq.paqosome, engaged=u5_bound,
                 nuclear=l04_u46.u5, atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("rpap3_u5")
parts: tuple[Component, ...] = (RPAP3Access(available=l02_paq.paqosome), pol, u5)
# Add both bound stocks to PAQosome totals. Add maturation extents to
# nuclear inventories. Compare U5 arrival at fixed PAQosome and U5 pulses
# with and without Pol II sets. No supplemental precursors by default.
start: dict[Stock, Quantity] = {pol_sets: 0 * U, u5_sets: 0 * U, pol_bound: 0 * U, u5_bound: 0 * U}
