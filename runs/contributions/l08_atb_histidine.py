"""Glutamine has first access to ATB0+ in the shared cell.

MAR09591. PMC13188214 SLC6A14 reversal potentials favor three
Na and one chloride per L-alanine. Extend the Trp affinity class
to L-alanine based on PMC8637194. Compare ASCT2 exchange and
AARS1 charging. Assume the same neutral coupling for beta-alanine.

MAR07595. PMC8637194 HEK293 transport indicates high apparent
affinity for tryptophan. Assume twice the threonine weight and
the same three-Na neutral mode. Compare WARS1 supply and LAT2
glycine exchange at fixed external Trp and varied threonine.

MAR07593. Use the three-Na neutral mode for threonine as for
asparagine, with one Cl. Assume its half scale matches histidine.
Compare TARS1 and YRDC consumption against SNAT2 sodium demand.

MAR06865. PMC11980831 supports SLC6A14 asparagine uptake.
Choose the three-Na neutral mode of l06_slc6a14 over the
two-Na reconstruction for this amide, by analogy to glutamine.
Count one chloride and one asparagine with those three sodium.
Compare NARS1 charging as external histidine competes for
residual sites, retaining the cationic histidine pulse convention.

Compare HARS1 charging and Na pump demand at matched histidine supply
with varied glutamine outside. Per entry count one bath histidine,
two Na and one chloride transferred to cytosol.
MAR09601 adds beta-alanine with neutral cargo coupling. Compare
HARS1 and CARNS1 as external CNDP1 releases both competing products.
Count each imported beta-alanine separately from PAT1 influx.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_aspg import asn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_cndp1 import beta as beta_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_lat2 import alanine, outside_ala
from runs.contributions.l12_upb1 import beta
from runs.contributions.l05_snat1 import outside
from runs.contributions.l06_wars1 import trp
from runs.contributions.l06_snat2 import thr, outside as thr_out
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
    lo: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    # Human SLC6A14 in oocytes, Fig 3 doi:10.1113/jphysiol.2008.154500
    # beta-alanine Km 2.1 ± 0.9 mM at PAT1's assumed 0.1 mM/U.
    kb = parameter(21 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.3 * U, within=(0.001, 1000))
    _residual = surface * (0.3 * U) / (0.3 * U + gln)
    _na = no / (1 * U + no)
    # Equal histidine and asparagine occupancy scales as a comparison.
    _capacity = turnover * _residual * _na * _na * co / (1 * U + co)
    _available = _capacity / (1 + (external + ao + to + 2 * (wo + lo)) / half + bo / kb)
    _base = _available / half
    ala_entry = cycle(
        rate=_base * 2 * lo * _na,
        per_cycle=[move(1, lo, li), move(3, no, ni), move(1, co, ci)], publish_extent=True,
    )
    beta_entry = cycle(
        rate=_available * bo / kb * _na,
        per_cycle=[move(1, bo, bi), move(3, no, ni), move(1, co, ci)], publish_extent=True,
    )
    trp_entry = cycle(
        rate=_base * 2 * wo * _na,
        per_cycle=[move(1, wo, wi), move(3, no, ni), move(1, co, ci)], publish_extent=True,
    )
    thr_entry = cycle(
        rate=_base * to * _na,
        per_cycle=[move(1, to, ti), move(3, no, ni), move(1, co, ci)], publish_extent=True,
    )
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


trp_o = cell.stock(cytosol, "tryptophan_outside", U)
asn_out = cell.stock(cytosol, "outside_asparagine", U)
parts: tuple[Component, ...] = (
    HistidineEntry(surface=carrier, gln=outside, external=bath, internal=his,
                   bo=beta_out, bi=beta, no=sodium_out, ni=sodium_in, co=chloride_out, ci=chloride_in,
                   ao=asn_out, ai=asn, to=thr_out, ti=thr, wo=trp_o, wi=trp,
                   lo=outside_ala, li=alanine),
    Access(pool=beta_out).named("external_beta_alanine_access"),
)
start: dict[Stock, Quantity] = {asn_out: 0 * U, trp_o: 0 * U}
