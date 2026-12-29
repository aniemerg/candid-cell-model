"""Lateral retention of ankyrin-bound E-cadherin by beta-II spectrin.

Q12955, PMID 17620337 implicates ankyrin-G and beta-II spectrin
in lateral E-cadherin accumulation in epithelial cells. Select an
epithelial ANK3 pulse and assume one accessible SPTBN1 site per
assembled contact. Use preassembled spectrin opportunity counts,
without assigning spectrin oligomer stoichiometry or adding actin.

At equal ANK3 vary local spectrin and compare CDH1 pair release
and nuclear CTNNB1 delivery. Retained holds one entire existing
CDH1–CTNNB1–ANK3 contact plus one spectrin opportunity. Require
spectrin release before ankyrin dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ank3 import anchored
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralRetention(TransContact):
    source = "Borrow ankyrin capture 1/(U T) and 4 T mean residence."


sites = cell.stock(cytosol, "lateral_sptbn1_sites", U)
held = cell.stock(cytosol, "cdh1_ctnnb1_ank3_sptbn1", U)
parts: tuple[Component, ...] = (
    Access(pool=anchored).named("cdh1_ank3_access"),
    LateralRetention(receptor=anchored, sites=sites, occupied=held, dissociation=0.25 / T),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
