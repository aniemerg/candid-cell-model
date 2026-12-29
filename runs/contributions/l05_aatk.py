"""Q6ZMQ8. PMID 31628178 supports neuronal LMTK1 interaction
with TBC1D9B and regulation of Rab11A. PMC4230784 links TBC1D9B
GAP activity to IgA transcytosis in MDCK cells. Test their overlap
only in a compatible recycling compartment. Assume a single
effective activating phosphorylation without assigning a residue.
Borrow 1/T unit marking and hydrolysis hazards and 2/T shared
free Rab11A access. Keep a closed GAP cohort and protect cargo-bound
Rab11A. One GDP remains on each reset Rab and one phosphate enters
cytosol. Compare FIP5 cargo delivery before nucleotide reloading."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class RecyclingGap(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(rab, capacity=ceiling * rab, grant=proportional)
    mark = cycle(rate=transfer * active * resting * atp,
                 per_cycle=[move(1, resting, gap), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=hydrolysis * gap * rab,
                  per_cycle=[move(1, rab, off), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_endosomal_aatk", U)
resting = cell.stock(cytosol, "resting_tbc1d9b", U)
gap = cell.stock(cytosol, "active_tbc1d9b", U)
off = cell.stock(cytosol, "targeting_rab11a_gdp", U)
reaction = RecyclingGap(
    active=active,
    resting=resting,
    gap=gap,
    off=off,
    rab=rab,
    atp=atp_c,
    adp=adp_c,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    resting: 0 * U,
    gap: 0 * U,
    off: 0 * U,
}
