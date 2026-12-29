"""Partner choice in the same ER ClC-3a and ClC-3c cohorts.

At fixed subunit supply compare recycling-endosome proton use and
late chloride delivery as ClC-4 varies. Count two ClC-3 per homodimer
and one per heterodimer. Include the existing ClC-4 exchanges in
chloride and H+ totals. No ER transport by unmatched chains.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_clcn4 as cl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ClcThreeTargeting(Component):
    source = (
        "P51790 PMID 28972156 expression systems, ClC-3 splice-specific "
        "sorting and ClC-4 association. Assume stable homodimers reach "
        "the same destinations with one half-unit dimer flux per T "
        "at 1 U free chains, matching heterodimer unit chain use."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * T), nonnegative=True)
    deliver = cycle(rate=rate * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])


class ClcThreeExchange(cl.ChlorideAccumulation):
    source = (
        "doi:10.1152/physrev.00047.2017 ClC-3 exchange and rectification. "
        "Borrow 2 Cl- per H+ and permissive voltage from ClC-4. Assume "
        "independent pores with 0.25/(U T) per ClC-3 site. In a mixed "
        "dimer count only the site omitted from l09_clcn4."
    )


late = cell.stock(cytosol, "late_clcn3a_homodimer", U)
recycling = cell.stock(cytosol, "recycling_clcn3c_homodimer", U)
parts: tuple[Component, ...] = tuple(
    component for chain, homo, mixed, lumen, proton, label in (
        (cl.a, late, cl.late, cl.loaded, cl.acid, "late"),
        (cl.c, recycling, cl.recycling, cl.chloride, cl.protons, "recycling"),
    ) for component in (
        Access(pool=chain).named("clcn3_partner_" + label),
        synthesis(chain, 0 * U / T, source="Optional ER splice cohort."),
        ClcThreeTargeting(chain=chain, dimer=homo).named("clcn3_target_" + label),
        degradation(homo, 0.1 / T, source="Borrow ClC-4 mixed dimer 10 T lifetime."),
        ClcThreeExchange(carrier=homo, cyt=cl.chloride_in, lumen=lumen, proton=proton,
                         returned=cl.h_in, turnover=0.5 / (U * T)).named("clcn3_homo_" + label),
        ClcThreeExchange(carrier=mixed, cyt=cl.chloride_in, lumen=lumen, proton=proton,
                         returned=cl.h_in).named("clcn3_mixed_" + label),
    )
)
start: dict[Stock, Quantity] = {late: 0 * U, recycling: 0 * U}
