"""An extracted dimer can return to the lattice or enter IFT74 traffic.

Compare IFT74 loading with and without KATNA1 during a finite pulse
of susceptible positions in existing polymer. Count soluble and polymer
tubulin independently from the positional markers. A gap accepts one
repair dimer or resolves to a pair of ends. Only extraction and repair
change polymer mass. No extra polymer is introduced with the sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LatticeDamage(Component):
    source = (
        "O75449 and PMID 30139843 support dimer extraction and competing "
        "repair. Assume a limiting defect at a vulnerable junction, "
        "one effective ATP debit per extraction as in l09_spast, and "
        "rapid nucleotide renewal as in IFT74. The molecular ATP cost is "
        "unknown. Use 1 T extraction at unit inputs, 1 T repair at unit "
        "soluble dimer and 2 T break time. Assume 2/T shared access and "
        "stable repairs for the remainder of this short pulse."
    )
    enzyme: Stock = reads_amount(U)
    position: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    fixed: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(gap, capacity=ceiling * gap, grant=proportional)
    turnover = parameter(1 / (U * U * U * T), nonnegative=True)
    fill = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.5 / T, nonnegative=True)
    extract = cycle(
        rate=turnover * enzyme * position * lattice * atp,
        per_cycle=[move(1, lattice, mobile), move(1, position, gap), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    repair = cycle(rate=fill * gap * mobile,
                   per_cycle=[move(1, mobile, lattice), move(1, gap, fixed)], publish_extent=True)
    sever = cycle(rate=loss * gap, per_cycle=[spend(1, gap), form(2, ends)], publish_extent=True)


active, positions, gap, repaired, ends = (
    cell.stock(cytosol, name, U) for name in (
        "active_katna1_rings", "katanin_eligible_sites", "katanin_gaps", "katanin_repairs", "katanin_ends",
    )
)
route = LatticeDamage(enzyme=active, position=positions, lattice=polymer, mobile=soluble,
                      gap=gap, fixed=repaired, ends=ends, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional assembled katanin pulse."),
    degradation(active, 0.05 / T, source="Borrow spastin 20 T active lifetime."),
    # Retirement here and ASPM capture in l12b_aspm_katna1 both draw on rings.
    Access(pool=active).named("active_katna1_rings_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, positions, gap, repaired, ends)}
