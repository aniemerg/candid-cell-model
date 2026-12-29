"""Human-GEM MAR03381. Select HADHB within assembled
trifunctional protein. Use the free C12 monoene for the
VLCAD entry route, converging with ECI1 processing of the
C12 diene at trans-2,cis-6. No isomerization of the monoene.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l03_acads as ref
from runs.contributions.l03_decr1 import enoyl
from runs.contributions.l03_long_chain import LongSplit, sites
from runs.contributions.l03_oleate import OleateEntry, vlcad
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ReverseThiolysis(Component):
    source = (
        "Use the dilute forward coefficient times 1.1e-5 from "
        "the C4 ACAT1 comparison in l03_acat1_condense. A proxy "
        "for unfavorable condensation, not C14 thermodynamic data."
    )
    sites: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    association = parameter(0.000011 / (U * U * T), nonnegative=True)
    condense = cycle(rate=association * sites * shorter * acetyl,
                     per_cycle=[move(1, shorter, longer), move(1, acetyl, free)],
                     publish_extent=True)


keto = cell.stock(matrix, "oxo_3_cis_8_c14_coa", U)
shorter = cell.stock(matrix, "cis_6_dodecenoyl_coa", U)
parts: tuple[Component, ...] = (
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=shorter,
              c2=ref.acetyl_coa).named("hadhb_cis8_c14"),
    ReverseThiolysis(sites=sites, shorter=shorter, acetyl=ref.acetyl_coa, longer=keto, free=ref.coa),
    Access(pool=shorter).named("cis6_c12_access"),
    OleateEntry(active=vlcad, donor=shorter, enoyl=enoyl, oxidized=ref.oxidized,
                radical=ref.radical).named("vlcad_cis6_c12"),
)
# Compare ester recovery under limiting ETF. Every net C14
# cleavage consumes a CoA and supplies one C2 to citrate synthase.
start: dict[Stock, Quantity] = {keto: 0 * U, shorter: 0 * U}
