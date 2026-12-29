"""Q03001 and P16144. Recruitment of Rac1 to epithelial BPAG1e.

PMID 19403692 reports beta4-associated Rac1 and Rac1 activity depend
on BPAG1e in keratinocytes. Use a short cortical comparison before
secondary keratin anchoring. Represent the observed direction through
GDP-Rac1 recruitment and local nucleotide exchange. Exchange factor
identity and nucleotide state at recruitment remain unknown. Supply
only a conditional local GEF activity, separate from diffuse enzymes.

At equal beta4 input vary BP230 and follow RAC1-GTP, WAVE2 engagement
and access to the second keratin contact. Held retains a full plaque
as in l12_dst.recruited plus one Rac1-GDP. Activation returns that
plaque, releases one GDP and delivers one GTP-loaded Rac1. No direct
GEF action by DST or ITGB4, and no polarity prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dst import recruited
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlaqueRac(TransContact):
    source = "Borrow BP230 contact 1/(U T), 2 T residence and one Rac1 contact per plaque."


class LocalExchange(Component):
    source = (
        "Assume 1/T maximal turnover per active local GEF with "
        "1 U midpoints for GTP and docked Rac1. Shared RAC1 "
        "hydrolysis follows release."
    )
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    plaque: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    switch = cycle(rate=turnover * enzyme * held / (1 * U + held) * donor / (1 * U + donor),
                   per_cycle=[move(1, held, plaque), form(1, active), move(1, donor, displaced)],
                   publish_extent=True)


gef = cell.stock(cytosol, "epidermal_plaque_rac_gef_activity", U)
held = cell.stock(cytosol, "beta4_bp180_bp230_rac1_gdp", U)
parts: tuple[Component, ...] = (
    PlaqueRac(receptor=recruited, sites=inactive, occupied=held),
    LocalExchange(enzyme=gef, held=held, plaque=recruited, active=rac, donor=gtp, displaced=gdp),
    Access(pool=held).named("bp230_rac_access"),
    synthesis(gef, 0 * U / T, source="Optional local exchange capacity."),
    degradation(gef, 0.1 / T, source="Assume 10 T active residence like Kalirin."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, held: 0 * U}
