"""Surface CTL1, Q8WWI5 RHEA:75463 and PMID 33789160 Fig 2.

The 26.9 nmol/min/mg value is total ethanolamine uptake per mg
protein in control human fibroblasts expressing CTL1 and CTL2.
It cannot define CTL1-specific choline turnover. Use shared outside
choline with CHT1 and CTL2. Both delivered headgroups face CHKB.
Restrict to net uptake over an inward substrate pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_chkb import choline, ethanolamine
from runs.contributions.l08_cht1 import outside
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceHeadgroupEntry(Component):
    source = (
        "Assume one countertransported proton equivalent per choline "
        "and extend that assumption to ethanolamine. Coupling number "
        "unresolved. Borrow CTL2 turnover 1/T and equal 1 U reference "
        "occupancies for competing substrates and exchangeable protons."
    )
    carrier: Stock = reads_amount(U)
    cho: Stock = reads_amount(U)
    etn: Stock = reads_amount(U)
    inside_cho: Stock = reads_amount(U)
    inside_etn: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * carrier * hi / (1 * U + hi) / (1 * U + cho + etn)
    choline_entry = cycle(
        rate=_available * cho, per_cycle=[move(1, cho, inside_cho), move(1, hi, ho)],
        publish_extent=True,
    )
    ethanolamine_entry = cycle(
        rate=_available * etn, per_cycle=[move(1, etn, inside_etn), move(1, hi, ho)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc44a1", U)
etn = cell.stock(cytosol, "ethanolamine_outside", U)
entry = SurfaceHeadgroupEntry(carrier=active, cho=outside, etn=etn, inside_cho=choline,
                              inside_etn=ethanolamine, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    entry,
    synthesis(active, 0.1 * U / T, source="Assume delivery balances unit surface abundance."),
    degradation(active, 0.1 / T, source="Borrow CTL2 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, etn: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_slc44a1 = measured_lifetime("SLC44A1", active)
parts = life_slc44a1.renew(parts)
start.update(life_slc44a1.start)
