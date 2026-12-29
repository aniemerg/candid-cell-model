"""At fixed external NAD+, more ENPP5 supplies CD73 and competes
indirectly with dTMP hydrolysis. Count the two nucleotide moieties
as one AMP and one NMN. No cytosolic nucleotide access despite the
shared outside-stock naming convention. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nt5e import amp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EctoNadCleavage(Component):
    source = (
        "Q9UJA9 RHEA:11800. PMID 28898552 reports NPP5 NAD cleavage. "
        "Restrict to outward-facing mature sites and available NAD+, "
        "without broad ATP hydrolysis or implicit NMN uptake. Assume "
        "1/T at unit enzyme in the dilute limit, matching the timescale "
        "of downstream NT5E."
    )
    enzyme: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nmn: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * nad,
                   per_cycle=[spend(1, nad), form(1, nmn), form(1, amp)], publish_extent=True)


active = cell.stock(cytosol, "surface_enpp5_sites", U)
nad = cell.stock(cytosol, "nad_outside", U)
nmn = cell.stock(cytosol, "nmn_outside", U)
route = EctoNadCleavage(enzyme=active, nad=nad, nmn=nmn, amp=amp)
# Outside NAD+ is now contested: CD73 cuts it as well, in l05b_nt5e_nad
# (R-HSA-8940070), so the pool needs the one share policy it lacked. It
# is declared here, with the stock.
parts: tuple[Component, ...] = (
    route, Access(pool=nad).named("nad_outside_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced surface delivery at 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T surface lifetime beyond bath pulse."),
)
start: dict[Stock, Quantity] = {active: 1 * U, nad: 0 * U, nmn: 0 * U}
