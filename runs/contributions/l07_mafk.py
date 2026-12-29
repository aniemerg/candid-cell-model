"""O60675. PMID 11013233 reports suppression of NQO1 ARE output
by excess small Maf proteins in HepG2 cells. Select the MafK
homodimer hypothesis. Keep the established acetyl-NRF2 coactivator
route without generalizing a positive sign to all heterodimers.
Model competition for the same accessible ARE, with no contribution
to the induced increment from homodimer occupancy.

Compare limiting and excess MafK with available CHD6 and a fixed
NRF2 pulse. Additional MafK can supply the productive heterodimer
but can also withhold promoter sites. Follow NQO1 RNA and NADH
oxidation. Add twice the soluble and bound homodimers to the MafK
ledger and the occupied state to promoter balance. Maintain the
closed MafK pulse and existing NQO1 turnover owner.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_chd6 import NqoSite, mafk, site
from runs.contributions.l07_e47 import E47Pairing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MafPair(E47Pairing):
    source = "Assume 1/(U T) homodimerization and 2 T residence matching NRF2-MafK exchange."


pair = cell.stock(nucleus, "mafk_homodimer", U)
blocked = cell.stock(nucleus, "nqo1_mafk_homodimer", U)
parts: tuple[Component, ...] = (
    MafPair(chain=mafk, dimer=pair),
    NqoSite(free=pair, vacant=site, bound=blocked, opened=ac.opened,
            closed=ac.closed).named("nqo1_mafk_repression"),
    *(RemodelerAccess(pool=s).named("mafk_partition_" + label)
      for label, s in (("monomer", mafk), ("dimer", pair), ("site", site))),
)
start: dict[Stock, Quantity] = {pair: 0 * U, blocked: 0 * U}
