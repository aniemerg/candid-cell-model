"""Glutamine has first access to ATB0+ in the shared cell.

MAR06865. PMC11980831 supports SLC6A14 asparagine uptake.
Choose the three-Na neutral mode of l06_slc6a14 over the
two-Na reconstruction for this amide, by analogy to glutamine.
Count one chloride and one asparagine with those three sodium.
Compare NARS1 charging as external histidine competes for
residual sites, retaining the cationic histidine pulse convention.

Compare HARS1 charging and Na pump demand at matched histidine supply
with varied glutamine outside. Per entry count one bath histidine,
two Na and one chloride transferred to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_aspg import asn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_snat1 import outside
from runs.contributions.l06_slc6a14 import carrier, chloride_out, chloride_in
from runs.contributions.l08_snat5 import bath, his
from runs.contributions.l10_nak import sodium_out, sodium_in


class HistidineEntry(Component):
    source = (
        "Human-GEM MAR09593 and Q9UN76 histidine-specific equation. Use "
        "two Na for this cargo, retaining l06_slc6a14 three for glutamine "
        "given substrate-dependent coupling (doi:10.1021/acs.biochem.5c00118). "
        "Assume histidine can use only the fraction left after glutamine "
        "occupancy. Borrow 0.3 U amino acid midpoint, 1 U ion midpoints "
        "and 1/T maximum turnover from that inward model."
    )
    surface: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.3 * U, within=(0.001, 1000))
    _residual = surface * (0.3 * U) / (0.3 * U + gln)
    _na = no / (1 * U + no)
    # Equal histidine and asparagine occupancy scales as a comparison.
    _base = turnover * _residual / (half + external + ao) * _na * _na * co / (1 * U + co)
    asn_entry = cycle(
        rate=_base * ao * _na,
        per_cycle=[move(1, ao, ai), move(3, no, ni), move(1, co, ci)],
        publish_extent=True,
    )
    entry = cycle(
        rate=_base * external,
        per_cycle=[move(1, external, internal), move(2, no, ni), move(1, co, ci)],
        publish_extent=True,
    )


asn_out = cell.stock(cytosol, "outside_asparagine", U)
parts: tuple[Component, ...] = (
    HistidineEntry(surface=carrier, gln=outside, external=bath, internal=his,
                   no=sodium_out, ni=sodium_in, co=chloride_out, ci=chloride_in, ao=asn_out, ai=asn),
)
start: dict[Stock, Quantity] = {asn_out: 0 * U}
